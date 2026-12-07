#!/usr/bin/env python3
"""Promote curator-approved 5EFM (reconstructed C3-symmetric 3-chain cyclic disulfide trimer
of Beclin 1 FHD 157-171, 390 HA, 69-atom macrocycle ring + central virtual SO4 ion) from
Active Candidates into Confirmed Atlas as CP03201.
"""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

SITE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = SITE_DIR / "data"
CAND_DIR = DATA_DIR / "candidates"
DET_DIR = DATA_DIR / "details"
SVG_DIR = DATA_DIR / "svgs"

sys.path.insert(0, str(SITE_DIR / "filter_code"))
from build_candidate_svg_chunks import compact_svg  # noqa: E402
from merge_approved_review_34 import build_instance_from_candidate  # noqa: E402
from merge_high_candidates_to_atlas import compute_mol_features  # noqa: E402


def main() -> None:
    ca_path = DATA_DIR / "corpus_audit.json"
    idx_path = DATA_DIR / "index.json"
    sum_path = DATA_DIR / "summary.json"
    dc62_path = DET_DIR / "chunk_062.json"
    svg31_path = SVG_DIR / "chunk_031.json"

    ca = json.loads(ca_path.read_text(encoding="utf-8"))
    idx = json.loads(idx_path.read_text(encoding="utf-8"))
    summ = json.loads(sum_path.read_text(encoding="utf-8"))
    dchunk_62 = json.loads(dc62_path.read_text(encoding="utf-8"))
    svg_31 = json.loads(svg31_path.read_text(encoding="utf-8"))

    # Idempotency guard
    if any(g["id"] == "CP03201" for g in idx):
        print("CP03201 (5EFM) is already in Confirmed Atlas; skipping.")
        return

    assert len(idx) == 3075, f"Expected 3075 atlas graphs, got {len(idx)}"
    max_gid_num = max(int(g["id"][2:]) for g in idx)
    assert max_gid_num == 3200, f"Expected max_gid CP03200, got CP{max_gid_num:05d}"

    kept_active = []
    cand_5efm = None
    for c in ca["candidates"]:
        if c["pdb_id"].upper() == "5EFM":
            cand_5efm = c
        else:
            kept_active.append(c)
    assert cand_5efm is not None, "5EFM not found in corpus_audit.json active candidates!"

    cdet_path = SITE_DIR / cand_5efm["detail_file"]
    cdet = json.loads(cdet_path.read_text(encoding="utf-8"))
    cp0 = cdet["copies"][cdet.get("default_copy_idx", 0)]
    assert cp0["auth_chains"] == ["A", "A#2", "A#3"]
    assert cp0["n_heavy"] == 390
    assert cp0["max_ring_size"] == 69
    assert cp0["n_frags"] == 1
    assert len(cp0.get("metals") or []) == 1 and cp0["metals"][0]["el"] == "SO4"

    gid = "CP03201"
    feats = compute_mol_features(cp0["mol_block"], cp0["sequence"], cp0["res_atoms"], cand_5efm["category"])
    feats["confidence"] = "high"
    feats["reason"] = "polypeptide_macrocycle"

    inst_obj, copies_for_pdb, pdb_bp_set, all_metals, any_unbound = build_instance_from_candidate(
        cand_5efm, cdet, feats, ref_mol_block_for_map2d=None
    )
    assert copies_for_pdb is None  # 1 copy

    # Compact SVG for CP03201 -> svgs/chunk_031.json
    svg_31[gid] = compact_svg(cdet["svg"], gid)

    ik = cp0.get("inchikey") or ""
    ik14 = ik[:14] if len(ik) >= 14 else ""
    stereos = [g["id"] for g in idx if len(g.get("ik") or "") >= 14 and (g["ik"][:14] == ik14)]

    extra_note = " ".join(cdet.get("extra_disclosures") or [])
    audit_note = (
        f"Promoted from Candidate Review (2026-12-07; curator-approved >256 HA 3-chain symmetry exception). "
        f"{extra_note}"
    )

    det_obj: dict[str, Any] = {
        "id": gid,
        "name": cdet.get("title") or cp0.get("sequence") or gid,
        "smiles": cp0["smiles"],
        "conn_smiles": cp0.get("conn_smiles") or cp0["smiles"],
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
        "sequence": cp0.get("sequence") or "",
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
        "n_pdbs": 1,
        "instances": [inst_obj],
        "n_frags": cp0.get("n_frags", 1),
        "n_overlaps": cp0.get("n_overlaps", 0),
        "max_bond_len": cp0.get("max_bond_len", 0.0),
        "audit_note": audit_note,
        "a2d": cdet["a2d"],
    }
    dchunk_62[gid] = det_obj

    any_bp = "protein" in pdb_bp_set
    any_bd = "dna" in pdb_bp_set
    any_br = "rna" in pdb_bp_set
    any_cov = bool(cp0.get("covalent_to_receptor", False))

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
        "np": 1,
        "pdbs": ["5EFM"],
        "all_pdbs": ["5EFM"],
        "res": cdet.get("res"),
        "dt": cdet.get("release") or "",
        "m": list(cdet.get("method") or ["X-RAY DIFFRACTION"]),
        "b": 1 if (any_bp or any_bd or any_br) else 0,
        "u": 1 if any_unbound else 0,
        "cov": 1 if any_cov else 0,
        "seq": cp0.get("sequence") or "",
        "smi": cp0["smiles"],
        "ik": ik,
        "sc": 31,
        "dc": 62,
        "iso": len(stereos),
        "nf": cp0.get("n_frags", 1),
        "ov": cp0.get("n_overlaps", 0),
        "mbl": cp0.get("max_bond_len", 0.0),
        "note": audit_note,
        "bp": 1 if any_bp else 0,
        "bd": 1 if any_bd else 0,
        "br": 1 if any_br else 0,
        "af_n": 0,
        "af_e": 0,
        "tm": sorted(cand_5efm.get("terms") or []),
        "met": sorted(all_metals),
    }
    idx.append(idx_row)

    # Mark candidate detail file as merged
    cdet["reconciliation_status"] = "merged_into_atlas"
    cdet["merged_atlas_gid"] = gid
    cdet_path.write_text(json.dumps(cdet, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")

    # Update corpus_audit.json (exact 222 conservation: 24 + 0 + 131 + 67 = 222)
    merged_records = list(ca.get("merged_into_atlas") or [])
    merged_records.append({"pdb_id": "5EFM", "gid": gid})
    merged_records.sort(key=lambda r: (r["gid"], r["pdb_id"]))
    ca["candidates"] = kept_active
    ca["merged_into_atlas"] = merged_records
    rec = ca["reconciliation"]
    rec["active_reviewable_count"] = len(kept_active)
    rec["merged_into_atlas_count"] = len(merged_records)
    rec["merged_into_atlas_graphs"] = len({r["gid"] for r in merged_records})
    ca["summary"]["candidate_count"] = len(kept_active)
    ca["summary"]["candidate_by_category"] = dict(Counter(c["category"] for c in kept_active))
    ca["summary"]["candidate_by_priority"] = dict(Counter(c["priority"] for c in kept_active))

    # Update summary.json (preserving stereo_audit_summary verbatim!)
    all_unique_pdbs = {p for g in idx for p in (g.get("all_pdbs") or g.get("pdbs") or [])}
    summ["unique_2d_graphs"] = len(idx)
    summ["unique_pdb_entries"] = len(all_unique_pdbs)
    summ["high_confidence_graphs"] = sum(1 for g in idx if g["c"] == "high")
    summ["low_confidence_graphs"] = sum(1 for g in idx if g["c"] == "low")
    summ["max_heavy_atoms"] = max(g["ha"] for g in idx)
    summ["data_version"] = "20261207-2035-merge-5efm-cp03201"
    if "virtual_ions_summary" in summ:
        vis = summ["virtual_ions_summary"]
        vis["atlas_graphs_with_nonmetal_ions"] = 39
        vis["atlas_pdbs_with_nonmetal_ions"] = 32
        vis["atlas_copies_with_nonmetal_ions"] = 105
        vis["atlas_nonmetal_ions_added"] = 108
        vis["atlas_by_ion"]["SO4"] = 55
        vis["active_candidates_with_nonmetal_ions"] = []

    dc62_path.write_text(json.dumps(dchunk_62, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    svg31_path.write_text(json.dumps(svg_31, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    idx_path.write_text(json.dumps(idx, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    ca_path.write_text(json.dumps(ca, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    sum_path.write_text(json.dumps(summ, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(
        f"PROMOTED 5EFM -> {gid} (HA={feats['n_heavy']}, ring={feats['max_ring_size']}, met={sorted(all_metals)})\n"
        f"Confirmed Atlas: {len(idx)} graphs ({summ['high_confidence_graphs']} high / {summ['low_confidence_graphs']} low), "
        f"{len(all_unique_pdbs)} unique PDBs, max_ha={summ['max_heavy_atoms']}.\n"
        f"Candidates: active={len(kept_active)}, excluded={len(ca['excluded_historical_matches'])}, "
        f"quarantined={len(ca['quarantined_ambiguous'])}, merged={len(merged_records)}."
    )


if __name__ == "__main__":
    main()
