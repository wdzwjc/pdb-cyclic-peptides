#!/usr/bin/env python3
"""Restore the 48 temporarily removed 2D graphs from commit ad6e738 for manual inspection,
and enrich ALL 3,128 groups with:
  - exact 1-based macrocycle ring atom serials (`ring_atoms`) for 3Dmol.js highlighting
  - diagnostic flags (`n_frags`, `n_overlaps`, `max_bond_len`, `audit_note`)
  - clean `class='macro-ring-bond'` / `class='macro-ring-atom'` tags in 2D SVGs so
    Inspection Mode can toggle bold high-contrast 2D ring highlighting instantaneously.
"""

from __future__ import annotations

import json
import math
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import networkx as nx
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REPO = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder/site")
DATA_DIR = REPO / "data"

# Specific audit explanations for the 48 temporarily restored entries
SPECIFIC_REMOVAL_NOTES = {
    "6W17": "Collateral drop (real Phalloidin): PDB _struct_conn mis-annotated head-to-tail bond to carbonyl oxygen CYS O instead of CYS C; rejected by oxygen valence guard. Phalloidin is still present in CP00001 (37 other PDBs).",
    "2WHY": "Collateral drop (real Bacillibactin cyclic trilactone siderophore): unannotated ester lactone bond fell below the 1.10 A distance threshold.",
    "5TGH": "PDB clash artifact: _struct_conn linked LYS 11 C to SER 14 OG at 1.18 A (pentavalent carbon clash in linear IncE peptide).",
    "2PPS": "CA-only UNK backbone trace (111 disconnected single CA atoms of Photosystem I with a bogus CA-CA _struct_conn).",
    "7TO8": "Altloc-mixing artifact: antiparallel linear peptide altlocs A (res 2-8) and B (res 9-14) were mixed across halves, superimposing atoms.",
    "7TO7": "Altloc-mixing artifact: antiparallel linear peptide altlocs A and B superimposed atoms.",
    "7TO9": "Altloc-mixing artifact: antiparallel linear peptide altlocs A and B superimposed atoms.",
    "3L8L": "Microheterogeneity artifact in linear Gramicidin D: alternate residue types at the same seq_id overlapped and formed a fake ring.",
    "1W5U": "Microheterogeneity artifact in linear Gramicidin D: alternate residue types at the same seq_id overlapped and formed a fake ring.",
    "1ALX": "Microheterogeneity artifact in linear Gramicidin A (TYR 11 / TRP 11 at same seq_id) overlapped and formed a fake ring.",
    "1ALZ": "Microheterogeneity artifact in linear Ile-Gramicidin C: alternate residues overlapped and formed a fake ring.",
    "2IZQ": "Microheterogeneity artifact in linear Gramicidin D: alternate residues overlapped and formed a fake ring.",
    "7BBP": "Skipped sequence number in linear Histone H4 peptide (8 C -> 10 N had |s1-s2|=2), falsely triggering gapped_annotated_cp.",
    "5CGG": "Branched linear Carfilzomib analog (res 3 ACY is side-chain branch on res 2; backbone 2 C -> 4 N had |s1-s2|=2).",
    "5LVS": "Branched/skipped numbering in linear aromatic foldamer (1->3, 2->4).",
    "5DGF": "Ribosomal peptidyl-tRNA fragment (CH-CH-8AN-PRO-PRO) with branched numbering (3 8AN -> 5 PRO).",
    "8IZZ": "Linear amyloid fibril (DIP-2I8I): adjacent stacked fibril chains were falsely merged by 3D distance fallback.",
    "8IY7": "Linear amyloid fibril (DIP-2I8I): adjacent stacked fibril chains were falsely merged by 3D distance fallback.",
    "7NEW": "Linear fucosylated heterochiral peptide Fdln69 falsely merged with overlapping neighbor.",
    "5CTV": "Linear peptidoglycan fragment falsely merged via overlapping atoms.",
    "2MIP": "2-chain antiparallel superposition (HIV protease linear inhibitor BI-LA-398): chains E (occ=0.55) and G (occ=0.45) sit on top of each other with bogus inter-chain _struct_conn bonds.",
    "7QFF": "2-chain partial-occupancy superposition: chains C (ACE-VAL-ALA-CYS-LYS, occ=0.5) and D (GLU-TYR-SER, occ=0.5) sit in the same pocket with 5 bogus inter-chain _struct_conn bonds.",
    "5L3O": "2-chain antiparallel superposition of linear aromatic foldamer: chains E (altloc B, occ=0.5) and F (altloc A, occ=0.5) linked by 5 bogus inter-chain _struct_conn bonds.",
    "31IB": "2-chain opposite-polarity Cryo-EM model of unknown linear substrate: chains G (13 UNK, occ=0.5) and H (13 UNK, occ=0.5) linked by bogus inter-chain _struct_conn bonds.",
    "7MFS": "2-chain competing small-molecule ligands in the same pocket: LRY (altloc A, occ=0.5) and RFW (altloc B, occ=0.5) linked by 5 bogus inter-chain _struct_conn bonds.",
    "9NTC": "2-chain overlapping small-molecule ligand poses in Cryo-EM pocket: A1B1J and A1B1I (23 atoms each) linked by 5 bogus inter-chain _struct_conn bonds.",
    "8P0D": "Split-altloc single chain: residues 4-7 exist ONLY in altloc A (occ=0.5) and residues 24-27 ONLY in altloc B (occ=0.5) in the same pocket; keeping only conformer A yields a linear 4-mer.",
    "7E9K": "Register-shifted linear peptide in one chain: residues 4-10 exist ONLY in altloc B and residues 18-23 ONLY in altloc A; keeping only conformer A yields a linear glycopeptide.",
}


def git_show_json(commit: str, rel_path: str) -> Any:
    raw = subprocess.check_output(["git", "-C", str(REPO), "show", f"{commit}:{rel_path}"])
    return json.loads(raw.decode("utf-8"))


def analyze_mol_block(mol_block: str) -> dict[str, Any]:
    """Compute exact 1-based macrocycle ring atom serials, overlap pairs, and max bond length from a 3D MOL block."""
    if not mol_block:
        return {"ring_atoms": [], "overlap_atoms": [], "n_overlaps": 0, "max_bond_len": 0.0, "n_stretched_bonds": 0}
    lines = mol_block.splitlines()
    if len(lines) < 5:
        return {"ring_atoms": [], "overlap_atoms": [], "n_overlaps": 0, "max_bond_len": 0.0, "n_stretched_bonds": 0}
    try:
        nat = int(lines[3][:3])
        nbd = int(lines[3][3:6])
    except Exception:
        return {"ring_atoms": [], "overlap_atoms": [], "n_overlaps": 0, "max_bond_len": 0.0, "n_stretched_bonds": 0}

    coords: list[tuple[float, float, float]] = []
    for ln in lines[4 : 4 + nat]:
        coords.append((float(ln[0:10]), float(ln[10:20]), float(ln[20:30])))

    g = nx.Graph()
    g.add_nodes_from(range(1, nat + 1))
    max_bond_len = 0.0
    n_stretched = 0
    for ln in lines[4 + nat : 4 + nat + nbd]:
        try:
            u = int(ln[0:3])
            v = int(ln[3:6])
        except Exception:
            continue
        if 1 <= u <= nat and 1 <= v <= nat and u != v:
            g.add_edge(u, v)
            d = math.dist(coords[u - 1], coords[v - 1])
            if d > max_bond_len:
                max_bond_len = d
            if d > 2.25:
                n_stretched += 1

    # Compute macrocycle ring atoms (1-based serials for 3Dmol.js `serial` selection)
    ring_atoms: set[int] = set()
    core = nx.k_core(g, k=2)
    if core.number_of_nodes() >= 9:
        cyc = core.number_of_edges() - core.number_of_nodes() + nx.number_connected_components(core)
        if cyc <= 20:
            mcb = nx.minimum_cycle_basis(core)
        else:
            mol = Chem.MolFromMolBlock(mol_block, sanitize=False, removeHs=False)
            mcb = [[i + 1 for i in r] for r in Chem.GetSymmSSSR(mol)] if mol is not None else []
        macro = [c for c in mcb if len(c) >= 12]
        if macro:
            for c in macro:
                ring_atoms.update(c)
        elif mcb:
            largest = max(mcb, key=len)
            if len(largest) >= 9:
                ring_atoms.update(largest)

    # Detect overlapping heavy atoms (< 0.85 A)
    overlap_atoms: set[int] = set()
    n_overlaps = 0
    for i in range(nat):
        xi, yi, zi = coords[i]
        for j in range(i + 1, nat):
            d2 = (xi - coords[j][0]) ** 2 + (yi - coords[j][1]) ** 2 + (zi - coords[j][2]) ** 2
            if d2 < 0.85 * 0.85:
                n_overlaps += 1
                overlap_atoms.add(i + 1)
                overlap_atoms.add(j + 1)

    return {
        "ring_atoms": sorted(ring_atoms),
        "overlap_atoms": sorted(overlap_atoms),
        "n_overlaps": n_overlaps,
        "max_bond_len": round(max_bond_len, 2),
        "n_stretched_bonds": n_stretched,
    }


def tag_svg_ring_classes(svg: str) -> str:
    """Tag RDKit macrocycle highlight styles in SVG so CSS Inspection Mode can boldly emphasize them."""
    if not svg or "388EF4" not in svg:
        return svg
    # Find CSS classes whose rule references RDKit highlight color #388EF4 (bond halo & atom halo)
    bond_classes = re.findall(r"\.(s\d+)\{[^}]*#388EF459[^}]*\}", svg)
    atom_classes = re.findall(r"\.(s\d+)\{[^}]*#388EF42D[^}]*\}", svg)
    for cls in set(bond_classes):
        svg = svg.replace(f"class='{cls}'", f"class='{cls} mr-bond'")
    for cls in set(atom_classes):
        svg = svg.replace(f"class='{cls}'", f"class='{cls} mr-atom'")
    return svg


def build_audit_note(it: dict[str, Any], is_restored: bool, diag: dict[str, Any]) -> str:
    if is_restored:
        for pid in it["all_pdbs"]:
            if pid in SPECIFIC_REMOVAL_NOTES:
                return SPECIFIC_REMOVAL_NOTES[pid]
        if diag["n_overlaps"] > 0:
            return f"Proposed removal: {diag['n_overlaps']} overlapping heavy-atom pairs (<0.85 A) from superimposed partial-occupancy/altloc linear chains falsely welded into a ring."
        return f"Proposed removal: flagged in previous scan ({it['r']}) and eliminated by updated altloc/valence/gapped-CP guards."

    c = it["c"]
    r = it["r"]
    if c == "review":
        if r == "gapped_annotated_cp":
            return "Manually Examined: real PDB-annotated cyclic peptide (_struct_conn cyclization) with missing/disordered loop residues in 3D coordinates."
        if r == "overlapping_atoms_review":
            return f"Manually Examined: {diag['n_overlaps']} overlapping heavy-atom pairs (<0.85 A) detected in PDB coordinates."
        if r == "disconnected_fragments_review":
            return f"Manually Examined: resolved structure contains {it['smi'].count('.') + 1} disconnected fragments."
    if c == "low":
        return f"Lower Confidence ({r}): complete single-component 3D structure that is chemically borderline (e.g. 1-2 ring amides or 9-11 atom small ring)."
    return f"High Confidence ({r}): complete single-component cyclic peptide / macrocycle."


def main() -> None:
    # 1. Load current (cleaned 3,080) index, SVGs, details
    cur_index = json.loads((DATA_DIR / "index.json").read_text())
    cur_summary = json.loads((DATA_DIR / "summary.json").read_text())
    cur_smis = {x["smi"] for x in cur_index}
    cur_pdbs = {p for x in cur_index for p in x["all_pdbs"]}

    cur_svgs: dict[str, str] = {}
    for p in sorted((DATA_DIR / "svgs").glob("chunk_*.json")):
        cur_svgs.update(json.loads(p.read_text()))

    cur_details: dict[str, dict[str, Any]] = {}
    for p in sorted((DATA_DIR / "details").glob("chunk_*.json")):
        cur_details.update(json.loads(p.read_text()))

    # 2. Load old (commit ad6e738) index and find the 48 truly dropped entries
    old_index = git_show_json("ad6e738", "data/index.json")
    old_dropped = [
        x for x in old_index
        if x["smi"] not in cur_smis and not any(p in cur_pdbs for p in x["all_pdbs"])
    ]
    print(f"Found {len(old_dropped)} temporarily removed entries to restore from commit ad6e738")

    # Fetch their SVGs and details from commit ad6e738
    old_svg_cache: dict[int, dict[str, str]] = {}
    old_det_cache: dict[int, dict[str, Any]] = {}
    restored_items: list[dict[str, Any]] = []

    next_num = len(cur_index) + 1
    for x in sorted(old_dropped, key=lambda r: r["id"]):
        old_gid = x["id"]
        sc = x["sc"]
        dc = x["dc"]
        if sc not in old_svg_cache:
            old_svg_cache[sc] = git_show_json("ad6e738", f"data/svgs/chunk_{sc:03d}.json")
        if dc not in old_det_cache:
            old_det_cache[dc] = git_show_json("ad6e738", f"data/details/chunk_{dc:03d}.json")

        new_gid = f"CP{next_num:05d}"
        next_num += 1

        svg = old_svg_cache[sc].get(old_gid, "")
        # Update scoped CSS class in SVG from old_gid to new_gid
        svg = svg.replace(f"g{old_gid}", f"g{new_gid}")
        det = dict(old_det_cache[dc][old_gid])
        det["id"] = new_gid
        det["old_id"] = old_gid
        det["confidence"] = "removed"
        det["prev_confidence"] = "high" if x["c"] == 1 else "low"
        det["reasons"] = sorted(set(det.get("reasons", [])) | {"proposed_removal_audit"})

        item = dict(x)
        item["id"] = new_gid
        item["old_id"] = old_gid
        item["c"] = "removed"
        item["orig_r"] = x["r"]
        item["r"] = "proposed_removal_audit"

        cur_svgs[new_gid] = svg
        cur_details[new_gid] = det
        restored_items.append(item)

    all_items = cur_index + restored_items
    svg_chunk_size = 100
    detail_chunk_size = 50

    # 3. Enrich EVERY entry with ring_atoms, overlap_atoms, n_frags, max_bond_len, audit_note, and tagged SVGs
    for idx_pos, it in enumerate(all_items):
        gid = it["id"]
        it["sc"] = idx_pos // svg_chunk_size
        it["dc"] = idx_pos // detail_chunk_size
        det = cur_details[gid]

        # Tag 2D SVG ring highlight classes
        cur_svgs[gid] = tag_svg_ring_classes(cur_svgs.get(gid, ""))

        # Analyze 3D coordinates for every instance that has a mol_block
        first_diag = None
        for inst in det["instances"]:
            mb = inst.get("mol_block", "")
            diag = analyze_mol_block(mb)
            inst["ring_atoms"] = diag["ring_atoms"]
            inst["overlap_atoms"] = diag["overlap_atoms"]
            inst["n_overlaps"] = diag["n_overlaps"]
            inst["max_bond_len"] = diag["max_bond_len"]
            inst["n_stretched_bonds"] = diag["n_stretched_bonds"]
            if first_diag is None and mb:
                first_diag = diag
        if first_diag is None:
            first_diag = {"ring_atoms": [], "overlap_atoms": [], "n_overlaps": 0, "max_bond_len": 0.0, "n_stretched_bonds": 0}

        n_frags = it["smi"].count(".") + 1
        note = build_audit_note(it, is_restored=(it["c"] == "removed"), diag=first_diag)

        it["nf"] = n_frags
        it["ov"] = first_diag["n_overlaps"]
        it["mbl"] = first_diag["max_bond_len"]
        it["note"] = note
        det["n_frags"] = n_frags
        det["n_overlaps"] = first_diag["n_overlaps"]
        det["max_bond_len"] = first_diag["max_bond_len"]
        det["audit_note"] = note

    # 4. Write updated index, SVG chunks, detail chunks, and summary
    for p in (DATA_DIR / "svgs").glob("chunk_*.json"):
        p.unlink()
    for p in (DATA_DIR / "details").glob("chunk_*.json"):
        p.unlink()

    with open(DATA_DIR / "index.json", "w", encoding="utf-8") as f:
        json.dump(all_items, f, separators=(",", ":"), ensure_ascii=False)

    svg_chunks: dict[int, dict[str, str]] = defaultdict(dict)
    det_chunks: dict[int, dict[str, Any]] = defaultdict(dict)
    for it in all_items:
        svg_chunks[it["sc"]][it["id"]] = cur_svgs[it["id"]]
        det_chunks[it["dc"]][it["id"]] = cur_details[it["id"]]

    for cid, payload in svg_chunks.items():
        with open(DATA_DIR / "svgs" / f"chunk_{cid:03d}.json", "w", encoding="utf-8") as f:
            json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)
    for cid, payload in det_chunks.items():
        with open(DATA_DIR / "details" / f"chunk_{cid:03d}.json", "w", encoding="utf-8") as f:
            json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)

    # Update summary
    all_pdbs = {p for it in all_items for p in it["all_pdbs"]}
    reason_counts = Counter(it["r"] for it in all_items)
    cur_summary.update(
        {
            "unique_pdb_entries": len(all_pdbs),
            "unique_2d_graphs": len(all_items),
            "high_confidence_graphs": sum(1 for it in all_items if it["c"] == "high"),
            "low_confidence_graphs": sum(1 for it in all_items if it["c"] == "low"),
            "review_graphs": sum(1 for it in all_items if it["c"] == "review"),
            "proposed_removal_graphs": sum(1 for it in all_items if it["c"] == "removed"),
            "reason_counts": dict(reason_counts.most_common()),
            "num_svg_chunks": len(svg_chunks),
            "num_detail_chunks": len(det_chunks),
        }
    )
    with open(DATA_DIR / "summary.json", "w", encoding="utf-8") as f:
        json.dump(cur_summary, f, indent=2)

    print("ENRICHED SUMMARY:", json.dumps(cur_summary, indent=2))


if __name__ == "__main__":
    main()
