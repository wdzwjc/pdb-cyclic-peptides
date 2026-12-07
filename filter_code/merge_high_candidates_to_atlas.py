#!/usr/bin/env python3
"""Move 6RK9 to Historical Exclusions and merge all 75 high-priority candidates into the Confirmed Atlas.

Preserves:
- All existing 3,022 confirmed atlas 2D graphs (CP00001..CP03132), chunks 000..060,
  SVGs 000..030, prior curator flags (57 conformers), and reviews untouched.
- Exact deposited 3D coordinates, ALL AU copies (site/data/copies/<GID>.json),
  and ALL NMR ensemble models (site/data/ensembles/<GID>.json).
- Exact 2D molecular graph deduplication across the 75 high-priority PDBs
  (yielding 64 unique 2D graphs: CP03133..CP03196, including 11 two-PDB pairs).
- Complete accounting in corpus_audit.json: 88 active + 0 quarantined + 59 excluded + 75 merged = 222.
"""

from __future__ import annotations

import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem import Descriptors

SITE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = SITE_DIR / "data"
CAND_DIR = DATA_DIR / "candidates"
COPIES_DIR = DATA_DIR / "copies"
ENS_DIR = DATA_DIR / "ensembles"
DET_DIR = DATA_DIR / "details"
SVG_DIR = DATA_DIR / "svgs"

sys.path.insert(0, str(SITE_DIR / "filter_code"))
from build_candidate_svg_chunks import compact_svg  # noqa: E402

CANONICAL_L_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

AMIDE_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")
ESTER_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[OX2][#6]")
DISULFIDE_SMARTS = Chem.MolFromSmarts("[SX2][SX2]")
THIOETHER_SMARTS = Chem.MolFromSmarts("[#6][SX2][#6]")
AA_MOTIF_SMARTS = Chem.MolFromSmarts("[NX3][CX4][CX3](=[OX1])")


def compute_mol_features(mol_block: str, seq: str, res_atoms: list[Any], category: str) -> dict[str, Any]:
    mol = Chem.MolFromMolBlock(mol_block, sanitize=False, removeHs=False)
    if mol is None:
        raise ValueError("RDKit failed to parse mol_block")
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        mol.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol)

    ri = mol.GetRingInfo()
    atom_rings = ri.AtomRings()
    bond_rings = ri.BondRings()
    macro_atom_rings = [r for r in atom_rings if len(r) >= 9]
    macro_atoms_0 = {a for r in macro_atom_rings for a in r}
    macro_bonds_0 = {b for br in bond_rings if len(br) >= 9 for b in br}
    max_ring = max((len(r) for r in atom_rings), default=0)
    n_macro_rings = len(macro_atom_rings)

    # Ring motif counts
    def count_in_macro_bonds(smarts) -> int:
        if smarts is None:
            return 0
        hits = mol.GetSubstructMatches(smarts)
        cnt = 0
        for m in hits:
            b = mol.GetBondBetweenAtoms(m[0], m[-1]) if len(m) == 2 else mol.GetBondBetweenAtoms(m[0], m[2])
            if b is not None and b.GetIdx() in macro_bonds_0:
                cnt += 1
        return cnt

    # Amide: C(=O)-N bond is m[0]-m[2]
    amide_hits = mol.GetSubstructMatches(AMIDE_SMARTS)
    n_amides_total = len(amide_hits)
    n_amides_in_ring = sum(
        1 for m in amide_hits
        if (b := mol.GetBondBetweenAtoms(m[0], m[2])) is not None and b.GetIdx() in macro_bonds_0
    )
    # Ester: C(=O)-O-C bond C-O is m[0]-m[2]
    ester_hits = mol.GetSubstructMatches(ESTER_SMARTS)
    n_esters_in_ring = sum(
        1 for m in ester_hits
        if (b := mol.GetBondBetweenAtoms(m[0], m[2])) is not None and b.GetIdx() in macro_bonds_0
    )
    # Disulfide: S-S is m[0]-m[1]
    disulf_hits = mol.GetSubstructMatches(DISULFIDE_SMARTS)
    n_disulf_in_ring = sum(
        1 for m in disulf_hits
        if (b := mol.GetBondBetweenAtoms(m[0], m[1])) is not None and b.GetIdx() in macro_bonds_0
    )
    # Thioether: C-S-C where both C-S bonds in macrocycle
    thio_hits = mol.GetSubstructMatches(THIOETHER_SMARTS)
    n_thio_in_ring = sum(
        1 for m in thio_hits
        if (b1 := mol.GetBondBetweenAtoms(m[0], m[1])) is not None
        and (b2 := mol.GetBondBetweenAtoms(m[1], m[2])) is not None
        and b1.GetIdx() in macro_bonds_0 and b2.GetIdx() in macro_bonds_0
    )
    # AA motif: N-CA-C(=O) with N-CA and CA-C in macro_bonds_0
    aa_hits = mol.GetSubstructMatches(AA_MOTIF_SMARTS)
    n_aa_in_ring = sum(
        1 for m in aa_hits
        if (b1 := mol.GetBondBetweenAtoms(m[0], m[1])) is not None
        and (b2 := mol.GetBondBetweenAtoms(m[1], m[2])) is not None
        and b1.GetIdx() in macro_bonds_0 and b2.GetIdx() in macro_bonds_0
    )

    # Residue counts
    n_res = len(res_atoms)
    res_names = [r[1] for r in res_atoms]
    n_pep_res = sum(1 for rn in res_names if rn in CANONICAL_L_AA)
    is_canon = (n_res >= 2) and all(rn in CANONICAL_L_AA for rn in res_names)

    # Cyclization types
    cyc_types = []
    if n_macro_rings >= 2:
        cyc_types.append("bicyclic_or_polycyclic")
    if n_disulf_in_ring > 0:
        cyc_types.append("disulfide")
    if n_thio_in_ring > 0:
        cyc_types.append("thioether")
    if n_esters_in_ring > 0:
        cyc_types.append("depsipeptide_ester")
    if n_res == 1:
        cyc_types.append("non_polymer_macrocycle")
    elif n_amides_in_ring >= 3 and n_disulf_in_ring == 0 and n_thio_in_ring == 0 and n_esters_in_ring == 0:
        cyc_types.append("head_to_tail")
    elif not cyc_types:
        cyc_types.append("sidechain_or_staple")

    # Confidence & reason matching existing atlas taxonomy
    is_polypep = (category != "borderline_1amide_macrolactam_le256") or (n_res >= 5 and n_amides_in_ring >= 3)
    if is_polypep:
        conf = "high"
        reason = "polypeptide_macrocycle"
    else:
        conf = "low"
        reason = "low_amide_hybrid_macrocycle"

    n_heavy = mol.GetNumHeavyAtoms()
    try:
        mw = round(Descriptors.MolWt(mol), 2)
    except Exception:
        mw = round(sum(a.GetMass() for a in mol.GetAtoms()), 2)

    vilya_bb = len(macro_atoms_0)
    vilya_like = bool(is_polypep and n_heavy <= 96 and n_amides_in_ring >= 2)

    return {
        "n_heavy": n_heavy,
        "mol_weight": mw,
        "max_ring_size": max_ring,
        "n_macro_rings": n_macro_rings,
        "n_amides_in_ring": n_amides_in_ring,
        "n_amides_total": n_amides_total,
        "n_esters_in_ring": n_esters_in_ring,
        "n_disulfides_in_ring": n_disulf_in_ring,
        "n_thioethers_in_ring": n_thio_in_ring,
        "n_aa_motifs_in_ring": n_aa_in_ring,
        "vilya_bb_atoms": vilya_bb,
        "n_residues": n_res,
        "n_peptide_residues": n_pep_res,
        "is_canonical": is_canon,
        "vilya_riptides_like": vilya_like,
        "cyclization_types": cyc_types,
        "confidence": conf,
        "reason": reason,
    }


def compute_model_mbl_outliers(mol_block: str, coords_flat: list[float]) -> tuple[float, int]:
    mol = Chem.MolFromMolBlock(mol_block, sanitize=False, removeHs=False)
    mbl = 0.0
    n_out = 0
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        x1, y1, z1 = coords_flat[3 * u : 3 * u + 3]
        x2, y2, z2 = coords_flat[3 * v : 3 * v + 3]
        if x1 is None or y1 is None or z1 is None or x2 is None or y2 is None or z2 is None:
            continue
        d = math.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
        if d > mbl:
            mbl = d
        if d > 2.25 or d < 1.05:
            n_out += 1
    return round(mbl, 2), n_out


def main() -> None:
    ca_path = DATA_DIR / "corpus_audit.json"
    idx_path = DATA_DIR / "index.json"
    sum_path = DATA_DIR / "summary.json"

    ca = json.load(open(ca_path))
    idx = json.load(open(idx_path))
    summ = json.load(open(sum_path))

    # Sanity check starting state
    assert len(idx) == 3022, f"Expected 3022 atlas graphs, got {len(idx)}"
    max_gid_num = max(int(g["id"][2:]) for g in idx)
    assert max_gid_num == 3132, f"Expected max_gid CP03132, got CP{max_gid_num:05d}"

    # 1. Partition active candidates: 6RK9 -> excluded; high -> merge; medium -> stay active
    kept_active = []
    high_to_merge = []
    removed_6rk9 = None
    for c in ca["candidates"]:
        if c["pdb_id"] == "6RK9":
            removed_6rk9 = c
        elif c.get("priority") == "high":
            high_to_merge.append(c)
        else:
            kept_active.append(c)

    assert removed_6rk9 is not None, "6RK9 not found in active candidates"
    assert len(high_to_merge) == 75, f"Expected 75 high candidates, got {len(high_to_merge)}"
    assert len(kept_active) == 88, f"Expected 88 remaining medium candidates, got {len(kept_active)}"

    # Move 6RK9 to Historical Exclusions (read-only 2D/3D preserved)
    excls = ca["excluded_historical_matches"]
    excl_6rk9 = {
        "pdb_id": "6RK9",
        "original_category": removed_6rk9["category"],
        "original_priority": removed_6rk9.get("priority", "high"),
        "title": removed_6rk9.get("title", ""),
        "chain": removed_6rk9.get("chain", ""),
        "asym": removed_6rk9.get("asym", ""),
        "n_heavy": removed_6rk9.get("n_heavy"),
        "max_ring": removed_6rk9.get("max_ring"),
        "n_copies": removed_6rk9.get("n_copies", 1),
        "n_models": removed_6rk9.get("n_models", 1),
        "seq": removed_6rk9.get("seq", ""),
        "has_2d3d": True,
        "detail_file": removed_6rk9["detail_file"],
        "reconciliation_status": "excluded_curator_decision",
        "action_type": "rejection",
        "matched_historical_ids": ["CURATOR_EXCLUDE_6RK9"],
        "matched_historical_pdbs": [],
        "matched_commit": "2026-12-07",
        "match_evidence": "Curator exclusion (2026-12-07): remove 6RK9 before merging high-priority candidates",
        "exclusion_rationale": (
            "Removed per curator decision (2026-12-07). Deposited AspH factor X mimic lacks the 3-atom N-terminal "
            "chloroacetyl thioether linker (–C(=O)–CH2–) between C:DAL253.N and C:CYS262.SG (3.38 Å), leaving an open "
            "chain in deposited coordinates. Preserved read-only with 2D/3D inspection."
        ),
    }
    excls.append(excl_6rk9)
    dp_6rk9 = SITE_DIR / removed_6rk9["detail_file"]
    det_6rk9 = json.load(open(dp_6rk9))
    det_6rk9["reconciliation_status"] = "excluded_curator_decision"
    det_6rk9["exclusion_info"] = {
        "action_type": "rejection",
        "matched_historical_ids": excl_6rk9["matched_historical_ids"],
        "matched_historical_pdbs": [],
        "matched_commit": "2026-12-07",
        "match_evidence": excl_6rk9["match_evidence"],
        "exclusion_rationale": excl_6rk9["exclusion_rationale"],
    }
    with open(dp_6rk9, "w") as f:
        json.dump(det_6rk9, f, separators=(",", ":"))

    # 2. Group 75 high-priority candidates by exact 2D molecular graph (inchikey, fallback smiles)
    grouped: dict[str, list[tuple[dict[str, Any], dict[str, Any], dict[str, Any]]]] = defaultdict(list)
    group_order: list[str] = []
    for c in high_to_merge:
        det = json.load(open(SITE_DIR / c["detail_file"]))
        cp = det["copies"][det["default_copy_idx"]]
        key = cp.get("inchikey") or cp.get("smiles") or c["pdb_id"]
        if key not in grouped:
            group_order.append(key)
        grouped[key].append((c, det, cp))

    assert len(group_order) == 64, f"Expected 64 unique 2D graphs, got {len(group_order)}"

    # Sort groups deterministically: polypeptide/7K2I/multi-PDB first, then by HA asc, then PDB
    def grp_sort_key(k: str):
        m0 = grouped[k][0]
        is_pep = 0 if m0[0]["category"] != "borderline_1amide_macrolactam_le256" else 1
        return (is_pep, -len(grouped[k]), m0[2]["n_heavy"], m0[0]["pdb_id"])

    group_order.sort(key=grp_sort_key)

    # Check stereoisomer pairs (same IK14) among the 64 new graphs
    ik14_to_gids: dict[str, list[str]] = defaultdict(list)
    gid_for_key: dict[str, str] = {}
    for i, k in enumerate(group_order, start=1):
        gid = f"CP{max_gid_num + i:05d}"
        gid_for_key[k] = gid
        ik = grouped[k][0][2].get("inchikey") or ""
        if len(ik) >= 14:
            ik14_to_gids[ik[:14]].append(gid)

    # New chunk indices (leave existing chunks 000..060 & svgs 000..030 untouched!)
    NEW_SVG_CHUNK = 31
    new_svgs: dict[str, str] = {}
    new_det_chunks: dict[int, dict[str, Any]] = {61: {}, 62: {}}
    new_index_rows: list[dict[str, Any]] = []
    merged_map: dict[str, str] = {}

    for g_idx, k in enumerate(group_order):
        gid = gid_for_key[k]
        dc = 61 if g_idx < 50 else 62
        members = grouped[k]

        # Sort PDB instances inside group: lowest resolution first, then newest release, then PDB ID
        def inst_sort_key(item):
            c, det, cp = item
            r = det.get("res")
            return (0 if r is not None else 1, r if r is not None else 999.0, c["pdb_id"])

        members.sort(key=inst_sort_key)
        rep_c, rep_det, rep_cp = members[0]
        feats = compute_mol_features(rep_cp["mol_block"], rep_cp["sequence"], rep_cp["res_atoms"], rep_c["category"])

        # Compact SVG for card grid (and modal)
        comp_svg = compact_svg(rep_det["svg"], gid)
        new_svgs[gid] = comp_svg

        # Build instances + copies/<GID>.json + ensembles/<GID>.json
        instances = []
        copies_file_payload: dict[str, dict[str, Any]] = {}
        ens_file_payload: dict[str, dict[str, Any]] = {}

        all_pdbs = []
        all_methods = []
        all_terms = set()
        any_bp = any_bd = any_br = any_u = any_cov = False
        all_metals = set()
        best_res = None
        newest_dt = ""
        worst_nf = 1
        worst_ov = 0
        worst_mbl = 0.0
        extra_notes = []

        for c, det, def_cp in members:
            pid = c["pdb_id"]
            merged_map[pid] = gid
            all_pdbs.append(pid)
            for t in (c.get("terms") or []):
                all_terms.add(t)
            meth_str = ", ".join(det.get("method") or []) or "X-RAY DIFFRACTION"
            for m in (det.get("method") or ["X-RAY DIFFRACTION"]):
                if m not in all_methods:
                    all_methods.append(m)
            res_v = det.get("res")
            if res_v is not None and (best_res is None or res_v < best_res):
                best_res = res_v
            rel_dt = det.get("release") or ""
            if rel_dt > newest_dt:
                newest_dt = rel_dt

            def_idx = det.get("default_copy_idx", 0)
            n_copies = det.get("n_copies", len(det["copies"]))
            n_models = det.get("n_models", 1)
            model_nums = det.get("model_nums") or [str(i + 1) for i in range(n_models)]

            all_auth_chains = []
            all_asym_ids = []
            copies_meta = []
            pdb_bp_set = set()
            has_extra_copies = n_copies > 1

            for ci, cp_i in enumerate(det["copies"]):
                for ch in (cp_i.get("auth_chains") or []):
                    if ch not in all_auth_chains:
                        all_auth_chains.append(ch)
                for ay in (cp_i.get("asym_ids") or []):
                    if ay not in all_asym_ids:
                        all_asym_ids.append(ay)
                bps = list(cp_i.get("binding_partners") or [])
                if not bps:
                    any_u = True
                for bp in bps:
                    pdb_bp_set.add(bp)
                    if bp == "protein":
                        any_bp = True
                    elif bp == "dna":
                        any_bd = True
                    elif bp == "rna":
                        any_br = True
                if cp_i.get("covalent_to_receptor"):
                    any_cov = True
                    any_bp = True
                cp_met_els = sorted({m["el"] for m in (cp_i.get("metals") or [])})
                for mel in cp_met_els:
                    all_metals.add(mel)
                copies_meta.append({
                    "ch": cp_i.get("auth_chains") or [],
                    "asym": cp_i.get("asym_ids") or [],
                    "def": 1 if ci == def_idx else 0,
                    "bp": bps,
                    "met": cp_met_els,
                    "mbl": cp_i.get("max_bond_len"),
                    "no": cp_i.get("n_outliers", 0),
                    "ov": cp_i.get("n_overlaps", 0),
                })

                if has_extra_copies:
                    copies_file_payload.setdefault(pid, {})[str(ci)] = {
                        "auth_chains": cp_i.get("auth_chains") or [],
                        "asym_ids": cp_i.get("asym_ids") or [],
                        "mol_block": cp_i["mol_block"],
                        "res_atoms": cp_i["res_atoms"],
                        "ring_atoms": cp_i["ring_atoms"],
                        "overlap_atoms": cp_i.get("overlap_atoms") or [],
                        "n_overlaps": cp_i.get("n_overlaps", 0),
                        "max_bond_len": cp_i.get("max_bond_len", 0.0),
                        "n_stretched_bonds": cp_i.get("n_stretched_bonds", 0),
                        "mean_bfactor": cp_i.get("mean_bfactor"),
                        "mean_occupancy": cp_i.get("mean_occupancy", 1.0),
                        "has_receptor": bool(cp_i.get("has_receptor", False)),
                        "binding_partners": bps,
                        "partner_chains": cp_i.get("partner_chains") or {},
                        "metals": cp_i.get("metals") or [],
                    }

                if n_models > 1 and cp_i.get("ensemble"):
                    ens = cp_i["ensemble"]
                    coords_map = ens.get("coords") or {}
                    model_mbl = {}
                    model_nout = {}
                    for mn, flat in coords_map.items():
                        mbl_m, nout_m = compute_model_mbl_outliers(cp_i["mol_block"], flat)
                        model_mbl[str(mn)] = mbl_m
                        model_nout[str(mn)] = nout_m
                    ens_file_payload.setdefault(pid, {"model_nums": model_nums, "copies": {}})["copies"][str(ci)] = {
                        "coords": coords_map,
                        "missing_by_model": ens.get("missing_by_model") or {},
                        "metals_by_model": ens.get("metals_by_model") or {},
                        "model_mbl": model_mbl,
                        "model_n_outliers": model_nout,
                    }

            if def_cp.get("n_frags", 1) > worst_nf:
                worst_nf = def_cp.get("n_frags", 1)
            if def_cp.get("n_overlaps", 0) > worst_ov:
                worst_ov = def_cp.get("n_overlaps", 0)
            if (def_cp.get("max_bond_len") or 0.0) > worst_mbl:
                worst_mbl = def_cp.get("max_bond_len") or 0.0

            curation_override = None
            if det.get("extra_disclosures"):
                curation_override = " ".join(det["extra_disclosures"])
                extra_notes.append(curation_override)

            inst_obj: dict[str, Any] = {
                "pdb_id": pid,
                "auth_chains": all_auth_chains,
                "asym_ids": all_asym_ids,
                "n_copies": n_copies,
                "resolution": res_v,
                "method": meth_str,
                "release_date": rel_dt,
                "confidence": feats["confidence"],
                "reason": feats["reason"],
                "has_receptor": bool(def_cp.get("has_receptor", False)),
                "covalent_to_receptor": bool(def_cp.get("covalent_to_receptor", False)),
                "mean_bfactor": def_cp.get("mean_bfactor"),
                "title": det.get("title") or "",
                "entity_desc": det.get("title") or "",
                "sequence": def_cp.get("sequence") or "",
                "mol_block": def_cp["mol_block"],
                "ring_atoms": def_cp["ring_atoms"],
                "overlap_atoms": def_cp.get("overlap_atoms") or [],
                "n_overlaps": def_cp.get("n_overlaps", 0),
                "max_bond_len": def_cp.get("max_bond_len", 0.0),
                "n_stretched_bonds": def_cp.get("n_stretched_bonds", 0),
                "res_atoms": def_cp["res_atoms"],
                "displayed_chains": def_cp.get("auth_chains") or all_auth_chains[:1],
                "default_copy_idx": def_idx,
                "n_models": n_models,
                "model_nums": model_nums,
                "has_extra_copies": has_extra_copies,
                "has_ensemble": n_models > 1 and pid in ens_file_payload,
                "copies_meta": copies_meta,
                "binding_partners": list(def_cp.get("binding_partners") or []),
                "partner_chains": def_cp.get("partner_chains") or {},
                "metals": def_cp.get("metals") or [],
            }
            if len(pdb_bp_set) > len(inst_obj["binding_partners"]):
                inst_obj["pdb_binding_partners"] = sorted(pdb_bp_set)
            if curation_override:
                inst_obj["curation_override"] = curation_override
            instances.append(inst_obj)

        if copies_file_payload:
            with open(COPIES_DIR / f"{gid}.json", "w") as f:
                json.dump(copies_file_payload, f, separators=(",", ":"))
        if ens_file_payload:
            with open(ENS_DIR / f"{gid}.json", "w") as f:
                json.dump(ens_file_payload, f, separators=(",", ":"))

        ik = rep_cp.get("inchikey") or ""
        ik14 = ik[:14] if len(ik) >= 14 else ""
        stereos = [g for g in ik14_to_gids.get(ik14, []) if g != gid]

        audit_note = (
            f"Promoted from High-Priority Candidate Review ({rep_c['category']}, 2026-12-07). "
            + (extra_notes[0] if extra_notes else f"Complete {feats['n_heavy']}-HA macrocycle ({feats['max_ring_size']}-atom ring).")
        )

        det_obj = {
            "id": gid,
            "name": rep_det.get("title") or rep_cp.get("sequence") or gid,
            "smiles": rep_cp["smiles"],
            "conn_smiles": rep_cp.get("conn_smiles") or rep_cp["smiles"],
            "inchikey": ik,
            "inchikey_14": ik14,
            "confidence": feats["confidence"],
            "reasons": [feats["reason"]],
            "cyclization_types": feats["cyclization_types"],
            "is_canonical": feats["is_canonical"],
            "vilya_riptides_like": feats["vilya_riptides_like"],
            "n_heavy": feats["n_heavy"],
            "mol_weight": feats["mol_weight"],
            "n_residues": feats["n_residues"],
            "n_peptide_residues": feats["n_peptide_residues"],
            "sequence": rep_cp.get("sequence") or "",
            "max_ring_size": feats["max_ring_size"],
            "n_macro_rings": feats["n_macro_rings"],
            "vilya_bb_atoms": feats["vilya_bb_atoms"],
            "n_amides_in_ring": feats["n_amides_in_ring"],
            "n_amides_total": feats["n_amides_total"],
            "n_esters_in_ring": feats["n_esters_in_ring"],
            "n_disulfides_in_ring": feats["n_disulfides_in_ring"],
            "n_thioethers_in_ring": feats["n_thioethers_in_ring"],
            "n_aa_motifs_in_ring": feats["n_aa_motifs_in_ring"],
            "stereoisomers": stereos,
            "n_pdbs": len(all_pdbs),
            "instances": instances,
            "n_frags": worst_nf,
            "n_overlaps": worst_ov,
            "max_bond_len": round(worst_mbl, 2),
            "audit_note": audit_note,
            "a2d": rep_det["a2d"],
        }
        new_det_chunks[dc][gid] = det_obj

        idx_row: dict[str, Any] = {
            "id": gid,
            "n": det_obj["name"],
            "c": feats["confidence"],
            "r": feats["reason"],
            "ct": feats["cyclization_types"],
            "can": 1 if feats["is_canonical"] else 0,
            "vr": 1 if feats["vilya_riptides_like"] else 0,
            "ha": feats["n_heavy"],
            "mw": feats["mol_weight"],
            "nr": feats["n_residues"],
            "mr": feats["max_ring_size"],
            "nmr": feats["n_macro_rings"],
            "ar": feats["n_amides_in_ring"],
            "er": feats["n_esters_in_ring"],
            "dr": feats["n_disulfides_in_ring"],
            "tr": feats["n_thioethers_in_ring"],
            "np": len(all_pdbs),
            "pdbs": all_pdbs[:6],
            "all_pdbs": all_pdbs,
            "res": best_res,
            "dt": newest_dt,
            "m": all_methods,
            "b": 1 if (any_bp or any_bd or any_br) else 0,
            "u": 1 if any_u else 0,
            "cov": 1 if any_cov else 0,
            "seq": rep_cp.get("sequence") or "",
            "smi": rep_cp["smiles"],
            "ik": ik,
            "sc": NEW_SVG_CHUNK,
            "dc": dc,
            "iso": len(stereos),
            "nf": worst_nf,
            "ov": worst_ov,
            "mbl": round(worst_mbl, 2),
            "note": audit_note,
            "bp": 1 if any_bp else 0,
            "bd": 1 if any_bd else 0,
            "br": 1 if any_br else 0,
            "af_n": 0,
            "af_e": 0,
            "tm": sorted(all_terms),
        }
        if all_metals:
            idx_row["met"] = sorted(all_metals)
        new_index_rows.append(idx_row)

    # Write new SVG chunk & detail chunks
    with open(SVG_DIR / f"chunk_{NEW_SVG_CHUNK:03d}.json", "w") as f:
        json.dump(new_svgs, f, separators=(",", ":"))
    for dc_id, dc_map in new_det_chunks.items():
        with open(DET_DIR / f"chunk_{dc_id:03d}.json", "w") as f:
            json.dump(dc_map, f, separators=(",", ":"))

    # Append new index rows & save index.json
    idx.extend(new_index_rows)
    with open(idx_path, "w") as f:
        json.dump(idx, f, separators=(",", ":"))

    # Update summary.json
    all_unique_pdbs = {p for g in idx for p in g.get("all_pdbs", [])}
    summ["unique_2d_graphs"] = len(idx)
    summ["unique_pdb_entries"] = len(all_unique_pdbs)
    summ["high_confidence_graphs"] = sum(1 for g in idx if g["c"] == "high")
    summ["low_confidence_graphs"] = sum(1 for g in idx if g["c"] == "low")
    summ["max_heavy_atoms"] = max(g["ha"] for g in idx)
    summ["promoted_high_candidates_pdbs"] = len(high_to_merge)
    summ["promoted_high_candidates_graphs"] = len(new_index_rows)
    summ["data_version"] = "20261207-1445-merge-high-cands"
    with open(sum_path, "w") as f:
        json.dump(summ, f, indent=2)

    # Update corpus_audit.json (preserving exact 222-candidate accounting!)
    ca["candidates"] = kept_active
    ca["excluded_historical_matches"] = excls
    ca["merged_into_atlas"] = [
        {"pdb_id": pid, "gid": gid}
        for pid, gid in sorted(merged_map.items(), key=lambda kv: (kv[1], kv[0]))
    ]
    ca["reconciliation"]["active_reviewable_count"] = len(kept_active)
    ca["reconciliation"]["quarantined_ambiguous_count"] = len(ca["quarantined_ambiguous"])
    ca["reconciliation"]["excluded_previously_removed_count"] = len(excls)
    ca["reconciliation"]["merged_into_atlas_count"] = len(merged_map)
    ca["reconciliation"]["merged_into_atlas_graphs"] = len(new_index_rows)
    ca["summary"]["candidate_count"] = len(kept_active)
    ca["summary"]["candidate_by_category"] = dict(Counter(c["category"] for c in kept_active))
    ca["summary"]["candidate_by_priority"] = dict(Counter(c["priority"] for c in kept_active))
    with open(ca_path, "w") as f:
        json.dump(ca, f, separators=(",", ":"))

    print(
        f"MERGE COMPLETE! Confirmed atlas: {len(idx)} graphs ({summ['high_confidence_graphs']} high, {summ['low_confidence_graphs']} low), "
        f"{len(all_unique_pdbs)} unique PDBs, max_ha={summ['max_heavy_atoms']}. "
        f"New GIDs: CP{max_gid_num+1:05d}..CP{max_gid_num+len(new_index_rows):05d}. "
        f"Candidates: active={len(kept_active)}, quarantined={len(ca['quarantined_ambiguous'])}, excluded={len(excls)}, merged={len(merged_map)} "
        f"(total={len(kept_active)+len(ca['quarantined_ambiguous'])+len(excls)+len(merged_map)})."
    )


if __name__ == "__main__":
    main()
