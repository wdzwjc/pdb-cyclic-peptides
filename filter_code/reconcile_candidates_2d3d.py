#!/usr/bin/env python3
"""Reconcile all 222 Candidate Review entries against full git removal/merge history,
generate 100%-coverage 2D SVGs + clickable a2d + lazy-loaded 2D/3D detail files for every
active reviewable and quarantined candidate, emit canonical historical_exclusions.json,
and update site/data/corpus_audit.json + site/data/summary.json without touching confirmed atlas entries.
"""

from __future__ import annotations

import gzip
import json
import os
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Draw
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

BASE = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder")
SITE = BASE / "site"
DATA = SITE / "data"
CAND_DIR = DATA / "candidates"

DATA_VERSION = "20261207-1100-cand-reconciled-2d3d"

# 16 DKP target fixes where the earlier best_subchain heuristic picked a cofactor (HEM/GTP/ANP)
DKP_TARGET_FIXES = {
    "1QZR": {"from_ccd": "ANP", "from_asym": "D", "to_ccd": "CDX", "to_asym": "F", "note": "Retargeted from ATP analog cofactor ANP (asym D) to bis-dioxopiperazine ligand CDX (dexrazoxane, asym F)."},
    "3G5H": {"from_ccd": "HEM", "from_asym": "B", "to_ccd": "YTT", "to_asym": "C", "note": "Retargeted from heme cofactor HEM (asym B) to cyclo(L-Tyr-L-Tyr) DKP substrate YTT (asym C)."},
    "5C8Y": {"from_ccd": "GTP", "from_asym": "G", "to_ccd": "PN6", "to_asym": "M", "note": "Retargeted from nucleotide cofactor GTP (asym G) to Plinabulin DKP ligand PN6 (asym M, R)."},
    "5WP2": {"from_ccd": "HEM", "from_asym": "B", "to_ccd": "YTT", "to_asym": "C", "note": "Retargeted from heme cofactor HEM (asym B) to cyclo(L-Tyr-L-Tyr) DKP substrate YTT (asym C)."},
    "5XI5": {"from_ccd": "GTP", "from_asym": "G", "to_ccd": "PN6", "to_asym": "O", "note": "Retargeted from nucleotide cofactor GTP (asym G) to Plinabulin DKP ligand PN6 (asym O, U)."},
    "6S8K": {"from_ccd": "GTP", "from_asym": "D", "to_ccd": "PN6", "to_asym": "F", "note": "Retargeted from nucleotide cofactor GTP (asym D) to Plinabulin DKP ligand PN6 (asym F)."},
    "6S8L": {"from_ccd": "GTP", "from_asym": "D", "to_ccd": "PN6", "to_asym": "F", "note": "Retargeted from nucleotide cofactor GTP (asym D) to Plinabulin DKP ligand PN6 (asym F)."},
    "6VZA": {"from_ccd": "HEM", "from_asym": "F", "to_ccd": "QRP", "to_asym": "G", "note": "Retargeted from heme cofactor HEM (asym F) to Brevianamide F cyclo(L-Trp-L-Pro) DKP ligand QRP (asym G, H)."},
    "6XAI": {"from_ccd": "HEM", "from_asym": "C", "to_ccd": "QRP", "to_asym": "D", "note": "Retargeted from heme cofactor HEM (asym C) to Brevianamide F cyclo(L-Trp-L-Pro) DKP ligand QRP (asym D, E, J, K)."},
    "6XAK": {"from_ccd": "HEM", "from_asym": "C", "to_ccd": "UYM", "to_asym": "E", "note": "Retargeted from heme cofactor HEM (asym C) to cyclo(L-Trp-L-Trp) DKP ligand UYM (asym E, J); co-bound Brevianamide F QRP (asym D, I) is also present in 6XAK."},
    "7S3J": {"from_ccd": "HEM", "from_asym": "C", "to_ccd": "QRP", "to_asym": "D", "note": "Retargeted from heme cofactor HEM (asym C) to Brevianamide F cyclo(L-Trp-L-Pro) DKP ligand QRP (asym D, E, H, I)."},
    "7S3T": {"from_ccd": "HEM", "from_asym": "B", "to_ccd": "QRP", "to_asym": "C", "note": "Retargeted from heme cofactor HEM (asym B) to Brevianamide F cyclo(L-Trp-L-Pro) DKP ligand QRP (asym C, D)."},
    "8Q6Y": {"from_ccd": "HEM", "from_asym": "C", "to_ccd": "YTT", "to_asym": "D", "note": "Retargeted from heme cofactor HEM (asym C) to cyclo(L-Tyr-L-Tyr) DKP substrate YTT (asym D)."},
    "8TDP": {"from_ccd": "HEM", "from_asym": "E", "to_ccd": "YTT", "to_asym": "F", "note": "Retargeted from heme cofactor HEM (asym E) to cyclo(L-Tyr-L-Tyr) DKP substrate YTT (asym F)."},
    "8TDQ": {"from_ccd": "HEM", "from_asym": "F", "to_ccd": "YTT", "to_asym": "G", "note": "Retargeted from heme cofactor HEM (asym F) to cyclo(L-Tyr-L-Tyr) DKP substrate YTT (asym G)."},
    "8TWU": {"from_ccd": "HEM", "from_asym": "B", "to_ccd": "RQB", "to_asym": "C", "note": "Retargeted from heme cofactor HEM (asym B) to N1-methyl-brevianamide F DKP ligand RQB (asym C, D)."},
}

# Explicit extra disclosures (never inventing bonds/atoms)
EXTRA_DISCLOSURES = {
    "5UI7": [
        "Deposited mmCIF omits the _struct_conn macrolactam isopeptide record for Lasso Peptide Klebsidin (Gly1.N ↔ Glu8.CD is 1.72 Å in 3D with Glu8.OE1 retained at 1.57 Å). Displayed open using actual deposited bonds and coordinates without inventing a closed ring."
    ],
    "6XAK": [
        "6XAK is a ternary NzeB complex containing BOTH cyclo(L-Trp-L-Trp) (UYM, asym E & J — displayed here) and Brevianamide F cyclo(L-Trp-L-Pro) (QRP, asym D & I; also inspectable in 6XAI/7S3J/7S3T)."
    ],
    "1HOY": [
        "Quarantined linear-clash artifact: deposited chain B (14-mer mimotope) has zero _struct_conn cyclization bonds. Earlier 3D-distance heuristics inferred a false 13-atom ring solely from an NMR steric clash (B:GLU9.O ↔ B:PRO13.CD = 1.35 Å)."
    ],
    "3O24": [
        "Quarantined non-candidate apo structure: 3O24 (apo FtmPT1) contains only MES crystallization buffer (12 HA) and NO diketopiperazine or cyclic peptide ligand."
    ],
    "4Y5T": [
        "Quarantined non-candidate apo structure: 4Y5T (apo FtmOx1 with Fe(II)) contains only MES crystallization buffer (12 HA) and NO diketopiperazine or cyclic peptide ligand."
    ],
}

# Quarantined ambiguous / excluded-class-precedent / non-candidate artifacts (separated out of Active Review, still 2D/3D inspectable)
QUARANTINE_SPECS = {
    "2WFU": {
        "code": "ambiguous_insulin_family_homolog",
        "related_historical_ids": ["CP03058", "CP03059", "CP03038"],
        "related_historical_pdbs": ["6BFC", "7RZF"],
        "related_commit": "96c29c5",
        "reason": "Drosophila insulin-like peptide 5 (DILP5 variant DB, 334 HA, 2 chains A+B, canonical insulin 3-disulfide 81-atom ring). Distinct sequence from curator-rejected human Insulin CP03058/CP03059 (6BFC), so quarantined for separate curator review under the insulin/relaxin/INSL two-chain hormone exclusion boundary.",
    },
    "2WFV": {
        "code": "ambiguous_insulin_family_homolog",
        "related_historical_ids": ["CP03058", "CP03059", "CP03038"],
        "related_historical_pdbs": ["6BFC", "7RZF"],
        "related_commit": "96c29c5",
        "reason": "Drosophila insulin-like peptide 5 (DILP5 variant C4, 340 HA, 2 chains A+B, canonical insulin 3-disulfide 81-atom ring). Distinct sequence from curator-rejected human Insulin CP03058/CP03059 (6BFC), so quarantined for separate curator review under the insulin/relaxin/INSL two-chain hormone exclusion boundary.",
    },
    "5BV0": {
        "code": "ambiguous_unk_trace_symm_clash",
        "related_historical_ids": ["CP03115", "CP03111", "CP03061"],
        "related_historical_pdbs": ["2PPS", "31IB"],
        "related_commit": "96c29c5",
        "reason": "SNARE Nyv1 chain C (231 HA) contains 15 UNK placeholder residues with bogus crystallographic symmetry clashes (UNK167.C ↔ UNK179.C, d=1.18 Å). Distinct protein from curator-removed Photosystem I UNK trace CP03115 (2PPS), so quarantined as an UNK-trace/symmetry-clash precedent.",
    },
    "8AN9": {
        "code": "ambiguous_zdc_linear_peptide_family",
        "related_historical_ids": ["CP03090", "CP01330"],
        "related_historical_pdbs": ["7NEW"],
        "related_commit": "110d70c",
        "reason": "Explicitly titled linear mixed-chirality ZDC-fucosylated peptide FHP5 (DLY-LYS-LEU-LEU-...-DLE-NH2-ZDC) from the same LecB ZDC-fucosylated linear-peptide series as curator-removed CP03090 (7NEW, commit 110d70c), triggered only by bogus Leu sidechain symmetry clashes (DLE112.CD2 ↔ LEU107.CD2, 1.49 Å). Quarantined for separate review.",
    },
    "6S7G": {
        "code": "ambiguous_zdc_linear_peptide_family",
        "related_historical_ids": ["CP03090", "CP01330"],
        "related_historical_pdbs": ["7NEW"],
        "related_commit": "110d70c",
        "reason": "C-fucosylated ZDC linker pentapeptide SBL1 (LYS-ALA-LYS-ALA-CYS-NH2-ZDC) bound to LecB, from the same ZDC-fucosylated linear-peptide family as curator-removed CP03090 (7NEW, commit 110d70c), forming an intermolecular symmetry-mate disulfide (F:CYS6.SG ↔ G:CYS6.SG, 1_565). Quarantined for separate review.",
    },
    "1HOY": {
        "code": "ambiguous_linear_steric_clash_artifact",
        "related_historical_ids": ["CP03077..CP03121 (34 linear removals)"],
        "related_historical_pdbs": ["1W5U", "2IZQ", "6G69"],
        "related_commit": "e910974",
        "reason": "Linear 14-mer alpha-bungarotoxin mimotope peptide (chain B, 131 HA) with zero _struct_conn cyclization bonds; only flagged as cyclic by 3D-distance heuristics due to an NMR steric clash (B:GLU9.O ↔ B:PRO13.CD = 1.35 Å), matching the linear steric-clash false-positive class removed in e910974. Quarantined for separate review.",
    },
    "3O24": {
        "code": "non_candidate_apo_buffer_only",
        "related_historical_ids": [],
        "related_historical_pdbs": [],
        "related_commit": "",
        "reason": "Apo FtmPT1 structure containing ONLY MES crystallization buffer (12 HA) and NO brevianamide F / DKP ligand; swept into small_ring_dkp_6_to_8 solely via enzyme title keyword. Quarantined out of active candidates.",
    },
    "4Y5T": {
        "code": "non_candidate_apo_buffer_only",
        "related_historical_ids": [],
        "related_historical_pdbs": [],
        "related_commit": "",
        "reason": "Apo FtmOx1 structure with Fe(II) containing ONLY MES crystallization buffer (12 HA) and NO fumitremorgin / DKP ligand; swept into small_ring_dkp_6_to_8 solely via enzyme title keyword. Quarantined out of active candidates.",
    },
}

# Insulin two-chain entities matching curator-rejected CP03058/CP03059 (6BFC) & CP03038 (7RZF) in commit 96c29c5
INSULIN_REMOVED_IDS = ["CP03058", "CP03059", "CP03038"]
INSULIN_REMOVED_PDBS = ["6BFC", "7RZF"]


def seq_tokens(seq: str) -> list[str]:
    return [t for t in (seq or "").replace("/", "-").replace(" ", "-").split("-") if t]


def kmers(seq: str, k: int = 4) -> set[str]:
    ts = seq_tokens(seq)
    if len(ts) < k:
        return set()
    return {"-".join(ts[i : i + k]) for i in range(len(ts) - k + 1)}


def generate_2d_svg_and_a2d(
    mol_block: str,
    ring_atoms_1based: list[int],
    symm_anchors_1based: list[int],
    rec_anchors_1based: list[int],
    width: int = 560,
    height: int = 400,
) -> tuple[str, list[list[float]]]:
    """Generate clean RDKit 2D SVG + per-atom SVG (x, y) coords matching 3D MOL atom indices 1:1."""
    mol = Chem.MolFromMolBlock(mol_block, sanitize=False, removeHs=False)
    if mol is None:
        raise ValueError("RDKit failed to parse mol_block")
    try:
        mol_copy = Chem.Mol(mol)
        Chem.SanitizeMol(mol_copy)
        mol_draw = mol_copy
    except Exception:
        mol_draw = Chem.Mol(mol)
        try:
            mol_draw.UpdatePropertyCache(strict=False)
            Chem.GetSymmSSSR(mol_draw)
        except Exception:
            pass

    # Compute 2D depiction coords (prefer CoordGen for macrocycles, fallback to standard 2D)
    try:
        from rdkit.Chem import rdCoordGen
        rdCoordGen.AddCoords(mol_draw)
    except Exception:
        AllChem.Compute2DCoords(mol_draw)

    nat = mol_draw.GetNumAtoms()
    ring_0 = [i - 1 for i in ring_atoms_1based if 1 <= i <= nat]
    symm_0 = [i - 1 for i in symm_anchors_1based if 1 <= i <= nat]
    rec_0 = [i - 1 for i in rec_anchors_1based if 1 <= i <= nat]

    highlight_atoms = []
    highlight_colors: dict[int, tuple[float, float, float]] = {}
    highlight_radii: dict[int, float] = {}
    for idx in ring_0:
        highlight_atoms.append(idx)
        highlight_colors[idx] = (0.145, 0.388, 0.922)  # soft blue ring highlight
        highlight_radii[idx] = 0.25
    for idx in symm_0:
        if idx not in highlight_colors:
            highlight_atoms.append(idx)
        highlight_colors[idx] = (0.96, 0.62, 0.04)  # amber for symmetry-link anchor
        highlight_radii[idx] = 0.38
    for idx in rec_0:
        if idx not in highlight_colors:
            highlight_atoms.append(idx)
        highlight_colors[idx] = (0.85, 0.27, 0.94)  # magenta for severed receptor link anchor
        highlight_radii[idx] = 0.38

    ring_set = set(ring_0)
    highlight_bonds = []
    highlight_bond_colors: dict[int, tuple[float, float, float]] = {}
    for b in mol_draw.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if u in ring_set and v in ring_set:
            bi = b.GetIdx()
            highlight_bonds.append(bi)
            highlight_bond_colors[bi] = (0.23, 0.51, 0.96)

    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.addStereoAnnotation = False
    opts.clearBackground = False
    opts.padding = 0.08
    opts.bondLineWidth = 1.6 if nat <= 120 else 1.2
    opts.minFontSize = 7 if nat <= 180 else 5
    opts.maxFontSize = 14
    try:
        opts.useBWAtomPalette()
        opts.updateAtomPalette({
            6: (0.118, 0.161, 0.231),   # crisp dark slate carbon on white card
            7: (0.114, 0.306, 0.847),   # crisp deep blue nitrogen
            8: (0.863, 0.149, 0.149),   # crisp red oxygen
            16: (0.706, 0.325, 0.035),  # crisp dark amber sulfur
            15: (0.761, 0.255, 0.047),  # crisp dark orange phosphorus
            9: (0.082, 0.502, 0.239),   # crisp green halogen
            17: (0.082, 0.502, 0.239),
            35: (0.573, 0.251, 0.055),
            53: (0.427, 0.157, 0.851),
            34: (0.706, 0.325, 0.035),
            0: (0.200, 0.255, 0.333),
        })
    except Exception:
        pass

    try:
        rdMolDraw2D.PrepareAndDrawMolecule(
            drawer,
            mol_draw,
            highlightAtoms=highlight_atoms,
            highlightBonds=highlight_bonds,
            highlightAtomColors=highlight_colors,
            highlightBondColors=highlight_bond_colors,
            highlightAtomRadii=highlight_radii,
        )
    except Exception:
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        opts = drawer.drawOptions()
        opts.clearBackground = False
        drawer.DrawMolecule(mol_draw)

    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    # Extract exact per-atom 2D pixel coordinates BEFORE closing drawer (flat [x0, y0, x1, y1, ...])
    a2d: list[float] = []
    for i in range(nat):
        pt = drawer.GetDrawCoords(i)
        a2d.append(round(float(pt.x), 1))
        a2d.append(round(float(pt.y), 1))

    # Compact SVG whitespace & strip XML header
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", svg)
    svg = re.sub(r"<!--.*?-->", "", svg, flags=re.S)
    svg = svg.replace("width='560px' height='400px'", "viewBox='0 0 560 400'")
    if "viewBox=" not in svg:
        svg = svg.replace("<svg ", f"<svg viewBox='0 0 {width} {height}' ", 1)
    svg = re.sub(r"\n\s*", "", svg).strip()
    return svg, a2d


def build_historical_exclusions() -> dict[str, Any]:
    """Assemble canonical historical exclusions & merges ledger across all 32 git commits + review exports."""
    events = json.load(open(BASE / "historical_git_events_full.json"))
    m41 = {r["group_id"]: r for r in json.load(open(BASE / "manual_reviews_41.json"))}
    m28 = {r["group_id"]: r for r in json.load(open("/home/wdzwjc/.hermes/profiles/telegram2/cache/documents/native-inputs/06f06f55aee41bbf8192e93df2189f1d62598c6804c80ac5df7bc2b81fb55968/doc_8631ba074dd5_pdb_cp_manual_reviews_28.json"))}
    cur91 = json.load(open(BASE / "audit_20261206/curated_removed_91.json"))
    cur91_by_gid = {r.get("gid") or r.get("id"): r for r in (cur91.get("removed_groups") if isinstance(cur91, dict) else cur91)}

    def infer_rationale(e: dict[str, Any]) -> tuple[str, str]:
        gid = e["gid"]
        c = e["commit"]
        if gid in m41:
            note = m41[gid].get("note") or m41[gid].get("reason") or "Curator manual review verdict=remove"
            return "curator_manual_removal_41", f"manual_reviews_41.json (verdict=remove): {note}"
        if c == "e910974":
            return "curator_confirmed_linear_34", "Permanently removed user-confirmed linear / non-cyclic peptide (34-entry linear sweep, commit e910974)."
        if c == "0b1e35d":
            return "metal_bridged_zn_finger_fp", "Removed metal-bridged Zn-finger false disulfide (commit 0b1e35d)."
        if c == "110d70c":
            return "curator_manual_removal_5", "Curator-removed non-CP / steric-clash / linear ZDC-peptide / peptidoglycan fragment (commit 110d70c)."
        if c == "6daba55":
            return "curator_confirmed_fp_sec61b", "User-confirmed false positive Sec61b linear transmembrane fragment (commit 6daba55)."
        if c == "59929af":
            return "nmr_average_companion_dedup", "NMR average/representative companion PDB deduplicated from unique PDB count (commit 59929af)."
        if c == "51e2f93":
            return "altloc_microhet_unk_cleanup", "Removed during altloc/microheterogeneity/UNK-trace/gapped-CP cleanup (commit 51e2f93)."
        if c == "a317f87":
            return "overlap_cleanup", "Removed during 2-chain and split-altloc overlap cleanup (commit a317f87)."
        if gid in cur91_by_gid:
            return "curated_removed_91", str(cur91_by_gid[gid].get("reason") or e["commit_subject"])
        return "historical_removal", e["commit_subject"]

    rejected: list[dict[str, Any]] = []
    merged: list[dict[str, Any]] = []
    seen_rej = set()
    seen_mer = set()

    for e in events:
        act = e["action"]
        if act in ("removed_rejected", "pdb_removed_from_group") and not e["still_in_head_by_pdb"]:
            k = (e["gid"], tuple(e["pdbs"]), e["commit"])
            if k in seen_rej:
                continue
            seen_rej.add(k)
            cat, rat = infer_rationale(e)
            rejected.append({
                "gid": e["gid"],
                "action_type": "rejection",
                "event_kind": act,
                "exclusion_category": cat,
                "commit": e["commit"],
                "date": e["date"],
                "commit_subject": e["commit_subject"],
                "pdbs": e["pdbs"],
                "title": e["title"],
                "smiles": e["smiles"],
                "inchikey": e["inchikey"],
                "inchikey_14": e["inchikey_14"],
                "sequence": e["sequence"],
                "ha": e["ha"],
                "mr": e["mr"],
                "rationale": rat,
            })
        elif act == "merged_or_remapped":
            k = (e["gid"], tuple(e["target_gids"]), e["commit"])
            if k in seen_mer:
                continue
            seen_mer.add(k)
            merged.append({
                "old_gid": e["gid"],
                "action_type": "merge_or_remap",
                "target_gids": e["target_gids"],
                "still_in_head_by_pdb": e["still_in_head_by_pdb"],
                "commit": e["commit"],
                "date": e["date"],
                "commit_subject": e["commit_subject"],
                "pdbs": e["pdbs"],
                "title": e["title"],
                "inchikey": e["inchikey"],
            })

    ledger = {
        "schema_version": "1.0",
        "generated_at": DATA_VERSION,
        "summary": {
            "total_rejected_events_absent_from_head": len(rejected),
            "unique_rejected_gids": len({r["gid"] for r in rejected}),
            "unique_rejected_pdbs": len({p for r in rejected for p in r["pdbs"]}),
            "total_merged_or_remapped_events": len(merged),
            "unique_merged_old_gids": len({m["old_gid"] for m in merged}),
            "rejected_by_category": dict(Counter(r["exclusion_category"] for r in rejected)),
        },
        "excluded_entity_rules": [
            {
                "rule_id": "exact_removed_pdb_and_entity",
                "description": "Any candidate matching a historically rejected PDB ID + entity context or exact SMILES / InChIKey / InChIKey-14 of a curator-rejected entry is excluded.",
            },
            {
                "rule_id": "two_chain_insulin_hormone_cp03058_cp03059",
                "description": "Two-chain Insulin hormone structures (>= 50% 4-mer sequence containment vs curator-rejected Insulin CP03058/CP03059 [6BFC] or CP03038 [7RZF], commit 96c29c5) are excluded as previously removed molecular entities.",
                "reference_gids": INSULIN_REMOVED_IDS,
                "reference_pdbs": INSULIN_REMOVED_PDBS,
                "reference_commit": "96c29c5",
            },
            {
                "rule_id": "merges_distinguished_from_rejections",
                "description": "Historical ID merges/remaps (e.g., 1NIL CP03055 -> merged group, 6W17 CP03072 -> merged group, 4CPS split from CP02756) are NOT rejections and are tracked separately in merged_or_remapped_entities.",
            },
        ],
        "rejected_or_removed_entities": rejected,
        "merged_or_remapped_entities": merged,
    }
    return ledger


def main() -> None:
    print("1. Building canonical site/data/historical_exclusions.json ...")
    ledger = build_historical_exclusions()
    with open(DATA / "historical_exclusions.json", "w") as f:
        json.dump(ledger, f, indent=2)
    print(f"   Rejected events={ledger['summary']['total_rejected_events_absent_from_head']} (unique GIDs={ledger['summary']['unique_rejected_gids']}, unique PDBs={ledger['summary']['unique_rejected_pdbs']}); Merged/remapped={ledger['summary']['total_merged_or_remapped_events']}")

    # Load current corpus_audit.json (222 candidates) + confirmed atlas index.json (3,022) + extracted 222
    ca = json.load(open(DATA / "corpus_audit.json"))
    orig_cands = ca["candidates"]
    assert len(orig_cands) == 222, f"Expected 222 starting candidates, got {len(orig_cands)}"

    atlas = json.load(open(DATA / "index.json"))
    atl_by_seq = defaultdict(list)
    atl_kmers = []
    for g in atlas:
        sn = "-".join(seq_tokens(g.get("seq", "")))
        if sn and len(sn.split("-")) >= 3:
            atl_by_seq[sn].append(g)
            atl_kmers.append((kmers(sn, 4), g))

    # Build Insulin reference 4-mer sets from curator-removed CP03058/CP03059/CP03038
    ins_refs = [
        r for r in ledger["rejected_or_removed_entities"]
        if r["gid"] in INSULIN_REMOVED_IDS and r["commit"] == "96c29c5"
    ]
    ins_ref_kmers = [(r["gid"], r["pdbs"][0], kmers(r["sequence"], 4)) for r in ins_refs]

    rem_by_ik14 = defaultdict(list)
    rem_by_smi = defaultdict(list)
    rem_by_pdb = defaultdict(list)
    for r in ledger["rejected_or_removed_entities"]:
        if r["inchikey_14"]:
            rem_by_ik14[r["inchikey_14"]].append(r)
        if r["smiles"]:
            rem_by_smi[r["smiles"]].append(r)
        for p in r["pdbs"]:
            rem_by_pdb[p].append(r)

    ext: dict[str, dict[str, Any]] = {}
    with gzip.open(BASE / "candidates_222_extracted.jsonl.gz", "rt") as f:
        for line in f:
            d = json.loads(line)
            ext[d["pdb_id"]] = d
    assert len(ext) == 222

    # Clean output directory for candidate 2D/3D detail JSONs
    if CAND_DIR.exists():
        shutil.rmtree(CAND_DIR)
    CAND_DIR.mkdir(parents=True, exist_ok=True)

    active_cands: list[dict[str, Any]] = []
    excluded_matches: list[dict[str, Any]] = []
    quarantined_cands: list[dict[str, Any]] = []

    svg_ok = 0
    total_copies_written = 0
    total_models_written = 0

    print("2. Reconciling all 222 candidates & generating 2D SVGs + 3D detail JSONs ...")
    for orig in orig_cands:
        pid = orig["pdb_id"]
        e = ext[pid]
        assert not e.get("error"), f"Extraction error for {pid}: {e.get('error')}"
        c0 = e["copies"][e["default_copy_idx"]]
        seq0 = c0["sequence"]
        c0_k4 = kmers(seq0, 4)

        # Check 1: Direct entity-level match against historically removed entities
        # (PDB+entity, SMILES, IK14, or >= 0.50 4-mer containment vs curator-rejected Insulin CP03058/CP03059/CP03038)
        ins_scores = []
        if c0_k4:
            for rgid, rpdb, rk4 in ins_ref_kmers:
                if not rk4:
                    continue
                inter = len(c0_k4 & rk4)
                cont = inter / min(len(c0_k4), len(rk4))
                if cont >= 0.50 and inter >= 5:
                    ins_scores.append((rgid, rpdb, round(cont, 3), inter))

        exact_rem_hits = []
        if pid in rem_by_pdb:
            exact_rem_hits.extend(("PDB", r) for r in rem_by_pdb[pid])
        if c0["inchikey_14"] and c0["inchikey_14"] in rem_by_ik14:
            exact_rem_hits.extend(("IK14", r) for r in rem_by_ik14[c0["inchikey_14"]])
        if c0["smiles"] and c0["smiles"] in rem_by_smi:
            exact_rem_hits.extend(("SMI", r) for r in rem_by_smi[c0["smiles"]])

        if ins_scores or exact_rem_hits:
            matched_ids = sorted({x[0] for x in ins_scores} | {r["gid"] for _, r in exact_rem_hits})
            matched_pdbs = sorted({x[1] for x in ins_scores} | {p for _, r in exact_rem_hits for p in r["pdbs"]})
            ev_parts = [f"{gid} ({rpdb}): {int(round(sc*100))}% 4-mer containment ({n} shared 4-mers)" for gid, rpdb, sc, n in ins_scores]
            ev_parts.extend(f"{kind} match to {r['gid']} ({','.join(r['pdbs'])})" for kind, r in exact_rem_hits)
            excluded_matches.append({
                "pdb_id": pid,
                "original_category": orig["category"],
                "original_priority": orig["priority"],
                "title": orig.get("title", ""),
                "chain": ",".join(c0["auth_chains"]),
                "asym": ",".join(c0["asym_ids"]),
                "n_heavy": c0["n_heavy"],
                "max_ring": c0["max_ring_size"],
                "seq": seq0,
                "reconciliation_status": "excluded_previously_removed",
                "action_type": "rejection",
                "matched_historical_ids": matched_ids,
                "matched_historical_pdbs": matched_pdbs,
                "matched_commit": "96c29c5" if ins_scores else exact_rem_hits[0][1]["commit"],
                "match_evidence": "; ".join(ev_parts),
                "exclusion_rationale": (
                    "Two-chain Insulin hormone entity (A+B chains, 81-atom canonical disulfide macrocycle) "
                    "matching curator-rejected Insulin entries CP03058/CP03059 (6BFC) and CP03038 (7RZF) "
                    "(manual_reviews_41.json verdict=remove, commit 96c29c5) and the insulin/relaxin/INSL exclusion policy. "
                    "Previously missed by title-keyword filtering because PDB titles omitted 'insulin' or routed to symmetry_mate_crosslinked_peptide."
                ),
            })
            continue

        # Check confirmed-atlas relatedness (clearly marked as confirmed-atlas context, NOT a rejection!)
        atlas_related: list[dict[str, Any]] = []
        sn0 = "-".join(seq_tokens(seq0))
        if sn0 and sn0 in atl_by_seq:
            for g in atl_by_seq[sn0]:
                atlas_related.append({
                    "gid": g["id"],
                    "pdbs": g.get("pdbs", [])[:4],
                    "name": g.get("n", ""),
                    "match_type": "exact_sequence_in_confirmed_atlas",
                    "score": 1.0,
                })
        elif c0_k4 and len(seq_tokens(seq0)) >= 5:
            best_g = (0.0, None)
            for ak4, ag in atl_kmers:
                if not ak4:
                    continue
                inter = len(c0_k4 & ak4)
                if inter:
                    jac = inter / len(c0_k4 | ak4)
                    if jac > best_g[0]:
                        best_g = (jac, ag)
            if best_g[0] >= 0.70 and best_g[1] is not None:
                ag = best_g[1]
                atlas_related.append({
                    "gid": ag["id"],
                    "pdbs": ag.get("pdbs", [])[:4],
                    "name": ag.get("n", ""),
                    "match_type": "related_sequence_in_confirmed_atlas",
                    "score": round(best_g[0], 2),
                })

        is_quarantined = pid in QUARANTINE_SPECS
        status = "quarantined_ambiguous" if is_quarantined else "active_reviewable"

        # Generate 2D SVG + a2d for default copy AND any copy with a different graph/atom-count
        def_idx = e["default_copy_idx"]
        def_svg, def_a2d = generate_2d_svg_and_a2d(
            c0["mol_block"],
            c0.get("ring_atoms", []),
            c0.get("symm_anchor_atoms", []),
            c0.get("receptor_anchor_atoms", []),
        )
        assert len(def_a2d) == 2 * c0["n_heavy"], f"{pid}: a2d len {len(def_a2d)} != 2*n_heavy {2 * c0['n_heavy']}"

        copies_payload: list[dict[str, Any]] = []
        for ci, cp in enumerate(e["copies"]):
            same_as_default = (
                ci == def_idx
                or (
                    cp["n_heavy"] == c0["n_heavy"]
                    and cp["smiles"] == c0["smiles"]
                    and cp["sequence"] == c0["sequence"]
                    and len(cp["symm_anchor_atoms"]) == len(c0["symm_anchor_atoms"])
                    and cp["symm_anchor_atoms"] == c0["symm_anchor_atoms"]
                )
            )
            if ci == def_idx:
                cp_svg, cp_a2d = None, None  # uses top-level svg/a2d
            elif same_as_default:
                cp_svg, cp_a2d = None, None  # shares exact same atom order & 2D coords
            else:
                cp_svg, cp_a2d = generate_2d_svg_and_a2d(
                    cp["mol_block"],
                    cp.get("ring_atoms", []),
                    cp.get("symm_anchor_atoms", []),
                    cp.get("receptor_anchor_atoms", []),
                )
                assert len(cp_a2d) == 2 * cp["n_heavy"], f"{pid} copy {ci}: a2d mismatch"

            ens = cp.get("ensemble")
            ens_out = None
            if ens and e["n_models"] > 1:
                ens_out = {
                    "coords": ens.get("coords") or ens.get("model_coords") or {},
                    "missing_by_model": ens.get("missing_by_model", {}),
                    "metals_by_model": ens.get("metals_by_model", {}),
                }

            cp_obj: dict[str, Any] = {
                "copy_idx": ci,
                "auth_chains": cp["auth_chains"],
                "asym_ids": cp["asym_ids"],
                "n_heavy": cp["n_heavy"],
                "mol_weight": cp["mol_weight"],
                "max_ring_size": cp["max_ring_size"],
                "n_frags": cp["n_frags"],
                "smiles": cp["smiles"],
                "conn_smiles": cp["conn_smiles"],
                "inchikey": cp["inchikey"],
                "sequence": cp["sequence"],
                "ccd_ids": cp["ccd_ids"],
                "mol_block": cp["mol_block"],
                "res_atoms": cp["res_atoms"],
                "ring_atoms": cp["ring_atoms"],
                "overlap_atoms": cp["overlap_atoms"],
                "n_overlaps": cp["n_overlaps"],
                "max_bond_len": cp["max_bond_len"],
                "n_stretched_bonds": cp["n_stretched_bonds"],
                "n_outliers": cp["n_outliers"],
                "mean_bfactor": cp["mean_bfactor"],
                "mean_occupancy": cp["mean_occupancy"],
                "metals": cp.get("metals", []),
                "has_receptor": cp.get("has_receptor", False),
                "binding_partners": cp.get("binding_partners", []),
                "partner_chains": cp.get("partner_chains", {}),
                "covalent_to_receptor": cp.get("covalent_to_receptor", False),
                "missing_residues": cp.get("missing_residues", []),
                "missing_heavy_atoms": cp.get("missing_heavy_atoms", []),
                "symm_links": cp.get("symm_links", []),
                "symm_anchor_atoms": cp.get("symm_anchor_atoms", []),
                "covalent_to_receptor_links": cp.get("covalent_to_receptor_links", []),
                "receptor_anchor_atoms": cp.get("receptor_anchor_atoms", []),
                "non_bonded_close_contacts": cp.get("non_bonded_close_contacts", []),
            }
            if cp_svg is not None:
                cp_obj["svg"] = cp_svg
                cp_obj["a2d"] = cp_a2d
            if ens_out is not None:
                cp_obj["ensemble"] = ens_out
            copies_payload.append(cp_obj)
            total_copies_written += 1
            total_models_written += e["n_models"]

        detail_obj = {
            "pdb_id": pid,
            "reconciliation_status": status,
            "category": orig["category"],
            "priority": orig["priority"],
            "title": orig.get("title", ""),
            "method": orig.get("method", []),
            "res": orig.get("res"),
            "release": orig.get("release", ""),
            "reason": orig.get("reason", ""),
            "terms": orig.get("terms", []),
            "raw_terms": orig.get("raw_terms", []),
            "sources": orig.get("sources", []),
            "target_fixed": DKP_TARGET_FIXES.get(pid),
            "quarantine_info": QUARANTINE_SPECS.get(pid),
            "atlas_related": atlas_related,
            "extra_disclosures": EXTRA_DISCLOSURES.get(pid, []),
            "default_copy_idx": def_idx,
            "n_copies": e["n_copies"],
            "n_models": e["n_models"],
            "model_nums": e["model_nums"],
            "svg": def_svg,
            "a2d": def_a2d,
            "copies": copies_payload,
        }
        with open(CAND_DIR / f"{pid}.json", "w") as f:
            json.dump(detail_obj, f, separators=(",", ":"))
        svg_ok += 1

        # Enriched candidate summary row for corpus_audit.json
        miss_res = c0.get("missing_residues") or []
        has_miss = bool(len(miss_res) > 0 or c0.get("missing_heavy_atoms"))
        row = dict(orig)
        row["reconciliation_status"] = status
        row["chain"] = ",".join(c0["auth_chains"])
        row["asym"] = ",".join(c0["asym_ids"])
        row["seq"] = seq0
        row["n_heavy"] = c0["n_heavy"]
        row["max_ring"] = c0["max_ring_size"]
        row["n_frags"] = c0["n_frags"]
        row["n_copies"] = e["n_copies"]
        row["n_models"] = e["n_models"]
        row["binding_partners"] = c0.get("binding_partners", [])
        row["has_2d3d"] = True
        row["detail_file"] = f"data/candidates/{pid}.json"
        row["has_missing_disclosure"] = has_miss
        row["has_symm_links"] = bool(c0.get("symm_links"))
        row["has_receptor_links"] = bool(c0.get("covalent_to_receptor_links"))
        row["has_nb_close_contacts"] = bool(c0.get("non_bonded_close_contacts"))
        if pid in DKP_TARGET_FIXES:
            row["target_fixed"] = DKP_TARGET_FIXES[pid]
        if atlas_related:
            row["atlas_related"] = atlas_related
        if is_quarantined:
            qspec = QUARANTINE_SPECS[pid]
            row["quarantine_code"] = qspec["code"]
            row["related_historical_ids"] = qspec["related_historical_ids"]
            row["related_historical_pdbs"] = qspec["related_historical_pdbs"]
            row["related_commit"] = qspec["related_commit"]
            row["quarantine_reason"] = qspec["reason"]
            quarantined_cands.append(row)
        else:
            active_cands.append(row)

    # Sanity check exact accounting
    assert len(active_cands) + len(excluded_matches) + len(quarantined_cands) == 222
    print(f"   Reconciled: starting=222 -> active={len(active_cands)}, excluded={len(excluded_matches)}, quarantined={len(quarantined_cands)}")
    print(f"   2D/3D files generated: {svg_ok} / {len(active_cands) + len(quarantined_cands)} (100% coverage; {total_copies_written} copies, {total_models_written} copy×models)")

    # Update corpus_audit.json cleanly
    cat_counts = Counter(c["category"] for c in active_cands)
    ca["candidates"] = active_cands
    ca["excluded_historical_matches"] = excluded_matches
    ca["quarantined_ambiguous"] = quarantined_cands
    ca["reconciliation"] = {
        "reconciled_at": DATA_VERSION,
        "starting_candidates": 222,
        "active_reviewable_count": len(active_cands),
        "excluded_previously_removed_count": len(excluded_matches),
        "quarantined_ambiguous_count": len(quarantined_cands),
        "dkp_target_corrections_count": len(DKP_TARGET_FIXES),
        "candidates_with_2d3d_views": svg_ok,
        "active_by_category": dict(cat_counts),
        "total_inspectable_copies": total_copies_written,
        "total_inspectable_copy_models": total_models_written,
        "historical_ledger_file": "data/historical_exclusions.json",
        "historical_rejected_events_checked": ledger["summary"]["total_rejected_events_absent_from_head"],
        "historical_rejected_gids_checked": ledger["summary"]["unique_rejected_gids"],
        "historical_rejected_pdbs_checked": ledger["summary"]["unique_rejected_pdbs"],
        "historical_merged_events_distinguished": ledger["summary"]["total_merged_or_remapped_events"],
        "regression_check": "filter_code/test_candidate_reconciliation.py",
    }

    # Update term.counts.candidate_review_pdbs to match reconciled active candidates!
    term_cand_counts = Counter()
    for c in active_cands:
        for tid in c.get("terms", []):
            term_cand_counts[tid] += 1
    for t in ca.get("terms", []):
        if "counts" in t:
            t["counts"]["candidate_review_pdbs"] = term_cand_counts.get(t["id"], 0)

    if "summary" in ca and isinstance(ca["summary"], dict):
        ca["summary"]["starting_candidate_entries_before_reconciliation"] = 222
        ca["summary"]["candidate_entries_for_review"] = len(active_cands)
        ca["summary"]["excluded_previously_removed_candidates"] = len(excluded_matches)
        ca["summary"]["quarantined_ambiguous_candidates"] = len(quarantined_cands)
        ca["summary"]["candidates_by_category"] = dict(cat_counts)

    with open(DATA / "corpus_audit.json", "w") as f:
        json.dump(ca, f, separators=(",", ":"))

    # Update summary.json (keep confirmed atlas counts 3,022 / 3,580 untouched!)
    summ = json.load(open(DATA / "summary.json"))
    summ["data_version"] = DATA_VERSION
    summ["corpus_audit_candidates_starting"] = 222
    summ["corpus_audit_candidates_active"] = len(active_cands)
    summ["corpus_audit_candidates_excluded_historical"] = len(excluded_matches)
    summ["corpus_audit_candidates_quarantined"] = len(quarantined_cands)
    summ["corpus_audit_candidates_with_2d3d"] = svg_ok
    with open(DATA / "summary.json", "w") as f:
        json.dump(summ, f, indent=2)

    print("3. Wrote site/data/corpus_audit.json, site/data/summary.json, site/data/historical_exclusions.json, and site/data/candidates/*.json!")
    print("   Active category breakdown:", dict(sorted(cat_counts.items())))


if __name__ == "__main__":
    main()
