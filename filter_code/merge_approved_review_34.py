#!/usr/bin/env python3
"""Apply curator decisions from pdb_cp_candidate_reviews_34.json:
- Move 5 newly rejected candidates (1VWF, 1V6Q, 1V7H, 1A3I, 1A3J) to Historical Exclusions (126 -> 131).
- Deduplicate & merge 3 exact-2D-graph matches into existing Confirmed Atlas graphs:
    * 6UF4 -> CP00868 (6UDZ + 6UF4, 2 copies + exact chiral map2d)
    * 6UDR -> CP00968 (6UDW + 6UDR, exact chiral map2d)
    * 6UF9 -> CP02298 (6UFA + 6UF9, exact chiral map2d)
- Promote 5 novel approved cyclic peptides into Confirmed Atlas (CP03196..CP03200):
    * CP03196: 6UGB (C3 3-chain Baby Basil, 78 HA, 27-atom ring, 2 copies, 5 virtual metals per copy)
    * CP03197: 6UF7 (S2 2-chain Uncle Fester, 82 HA, 30-atom ring)
    * CP03198: 6UF8 (S2 2-chain London Bridge, 96 HA, 36-atom ring)
    * CP03199: 5LXM (stapled CP fragment, 138 HA, 21-atom ring, bad for training + missing-res & >256 HA disclosure)
    * CP03200: 6S0Y (2-chain doubly-disulfide-bridged M2e cyclic dimer, 223 HA, 22-atom ring)
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

SITE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = SITE_DIR / "data"
CAND_DIR = DATA_DIR / "candidates"
COPIES_DIR = DATA_DIR / "copies"
DET_DIR = DATA_DIR / "details"
SVG_DIR = DATA_DIR / "svgs"

sys.path.insert(0, str(SITE_DIR / "filter_code"))
from build_candidate_svg_chunks import compact_svg  # noqa: E402
from merge_high_candidates_to_atlas import compute_mol_features  # noqa: E402

UNCHARGER = rdMolStandardize.Uncharger()

REJECT_NEW = {"1VWF", "1V6Q", "1V7H", "1A3I", "1A3J"}
APPROVE_DEDUP = {
    "6UF4": "CP00868",
    "6UDR": "CP00968",
    "6UF9": "CP02298",
}
APPROVE_NOVEL_ORDER = ["6UGB", "6UF7", "6UF8", "5LXM", "6S0Y"]


def compute_chiral_map2d(ref_mol_block: str, cand_mol_block: str) -> list[int]:
    ref_mol = UNCHARGER.uncharge(Chem.MolFromMolBlock(ref_mol_block, sanitize=True, removeHs=False))
    Chem.SanitizeMol(ref_mol)
    Chem.AssignStereochemistryFrom3D(ref_mol)

    cand_mol = UNCHARGER.uncharge(Chem.MolFromMolBlock(cand_mol_block, sanitize=True, removeHs=False))
    Chem.SanitizeMol(cand_mol)
    Chem.AssignStereochemistryFrom3D(cand_mol)

    match = cand_mol.GetSubstructMatch(ref_mol, useChirality=True)
    assert len(match) == ref_mol.GetNumAtoms(), (
        f"Chiral map2d match failed: {len(match)} != {ref_mol.GetNumAtoms()}"
    )
    return [int(idx) + 1 for idx in match]


def build_instance_from_candidate(
    c: dict[str, Any],
    det: dict[str, Any],
    feats: dict[str, Any],
    ref_mol_block_for_map2d: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any] | None, set[str], set[str], bool]:
    """Build Confirmed Atlas instance dict + optional extra copies payload."""
    pid = c["pdb_id"]
    def_idx = det.get("default_copy_idx", 0)
    def_cp = det["copies"][def_idx]
    n_copies = det.get("n_copies", len(det["copies"]))
    n_models = det.get("n_models", 1)
    model_nums = det.get("model_nums") or [str(i + 1) for i in range(n_models)]
    meth_str = ", ".join(det.get("method") or []) or "X-RAY DIFFRACTION"

    all_auth_chains: list[str] = []
    all_asym_ids: list[str] = []
    copies_meta: list[dict[str, Any]] = []
    pdb_bp_set: set[str] = set()
    all_metals: set[str] = set()
    any_unbound = False
    has_extra_copies = n_copies > 1
    copies_for_pdb: dict[str, Any] = {}
    def_map2d: list[int] | None = None

    for ci, cp_i in enumerate(det["copies"]):
        for ch in (cp_i.get("auth_chains") or []):
            if ch not in all_auth_chains:
                all_auth_chains.append(ch)
        for ay in (cp_i.get("asym_ids") or []):
            if ay not in all_asym_ids:
                all_asym_ids.append(ay)
        bps = list(cp_i.get("binding_partners") or [])
        if not bps:
            any_unbound = True
        for bp in bps:
            pdb_bp_set.add(bp)
        cp_met_els = sorted({m["el"] for m in (cp_i.get("metals") or [])})
        for mel in cp_met_els:
            all_metals.add(mel)
        cp_map2d = compute_chiral_map2d(ref_mol_block_for_map2d, cp_i["mol_block"]) if ref_mol_block_for_map2d else None
        if ci == def_idx:
            def_map2d = cp_map2d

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
            c_entry: dict[str, Any] = {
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
            if cp_map2d is not None:
                c_entry["map2d"] = cp_map2d
            copies_for_pdb[str(ci)] = c_entry

    curation_override = " ".join(det["extra_disclosures"]) if det.get("extra_disclosures") else None

    inst_obj: dict[str, Any] = {
        "pdb_id": pid,
        "auth_chains": all_auth_chains,
        "asym_ids": all_asym_ids,
        "n_copies": n_copies,
        "resolution": det.get("res"),
        "method": meth_str,
        "release_date": det.get("release") or "",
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
        "has_ensemble": False,
        "copies_meta": copies_meta,
        "binding_partners": list(def_cp.get("binding_partners") or []),
        "partner_chains": def_cp.get("partner_chains") or {},
        "metals": def_cp.get("metals") or [],
    }
    if def_map2d is not None:
        inst_obj["map2d"] = def_map2d
    if len(pdb_bp_set) > len(inst_obj["binding_partners"]):
        inst_obj["pdb_binding_partners"] = sorted(pdb_bp_set)
    if curation_override:
        inst_obj["curation_override"] = curation_override
    if det.get("training_flags"):
        inst_obj["training_flags"] = det["training_flags"]

    return inst_obj, (copies_for_pdb if has_extra_copies else None), pdb_bp_set, all_metals, any_unbound


def main() -> None:
    ca_path = DATA_DIR / "corpus_audit.json"
    idx_path = DATA_DIR / "index.json"
    sum_path = DATA_DIR / "summary.json"

    ca = json.load(open(ca_path))
    idx = json.load(open(idx_path))
    summ = json.load(open(sum_path))

    assert len(idx) == 3070, f"Expected 3070 atlas graphs, got {len(idx)}"
    max_gid_num = max(int(g["id"][2:]) for g in idx)
    assert max_gid_num == 3195, f"Expected max_gid CP03195, got CP{max_gid_num:05d}"

    approve_all = set(APPROVE_DEDUP) | set(APPROVE_NOVEL_ORDER)
    kept_active = []
    to_reject = []
    to_approve: dict[str, dict[str, Any]] = {}

    for c in ca["candidates"]:
        pid = c["pdb_id"]
        if pid in REJECT_NEW:
            to_reject.append(c)
        elif pid in approve_all:
            to_approve[pid] = c
        else:
            kept_active.append(c)

    assert len(to_reject) == 5, f"Expected 5 rejected, got {len(to_reject)}"
    assert len(to_approve) == 8, f"Expected 8 approved, got {len(to_approve)}"
    assert len(kept_active) == 25, f"Expected 25 remaining active, got {len(kept_active)}"

    # 1. Move 5 newly rejected candidates into Historical Exclusions
    excls = ca["excluded_historical_matches"]
    for c in to_reject:
        pid = c["pdb_id"]
        excl_row = {
            "pdb_id": pid,
            "original_category": c["category"],
            "original_priority": c.get("priority", "medium"),
            "title": c.get("title", ""),
            "chain": c.get("chain", ""),
            "asym": c.get("asym", ""),
            "n_heavy": c.get("n_heavy"),
            "max_ring": c.get("max_ring"),
            "n_copies": c.get("n_copies", 1),
            "n_models": c.get("n_models", 1),
            "seq": c.get("seq", ""),
            "has_2d3d": True,
            "detail_file": c["detail_file"],
            "reconciliation_status": "excluded_curator_decision",
            "action_type": "rejection",
            "matched_historical_ids": ["CURATOR_REVIEW_34_REJECT"],
            "matched_historical_pdbs": [],
            "matched_commit": "2026-12-07",
            "match_evidence": f"Curator rejection in pdb_cp_candidate_reviews_34.json (2026-12-07; category={c['category']})",
            "exclusion_rationale": f"Curator rejected from Active Candidates (pdb_cp_candidate_reviews_34.json, 2026-12-07). {c.get('reason', '')} Preserved read-only with deposited 2D/3D coordinates.",
        }
        excls.append(excl_row)
        dp = SITE_DIR / c["detail_file"]
        det = json.load(open(dp))
        det["reconciliation_status"] = "excluded_curator_decision"
        det["exclusion_info"] = {
            "action_type": "rejection",
            "matched_historical_ids": excl_row["matched_historical_ids"],
            "matched_historical_pdbs": [],
            "matched_commit": "2026-12-07",
            "match_evidence": excl_row["match_evidence"],
            "exclusion_rationale": excl_row["exclusion_rationale"],
        }
        with open(dp, "w") as f:
            json.dump(det, f, separators=(",", ":"))

    idx_by_gid = {g["id"]: g for g in idx}
    merged_records = list(ca.get("merged_into_atlas") or [])

    # 2. Deduplicate & merge 6UF4 -> CP00868, 6UDR -> CP00968, 6UF9 -> CP02298
    for pid, target_gid in APPROVE_DEDUP.items():
        c = to_approve[pid]
        cdet = json.load(open(SITE_DIR / c["detail_file"]))
        g = idx_by_gid[target_gid]
        dc = g["dc"]
        dc_path = DET_DIR / f"chunk_{dc:03d}.json"
        dchunk = json.load(open(dc_path))
        gdet = dchunk[target_gid]

        assert pid not in g["all_pdbs"], f"{pid} already in {target_gid}"
        ref_mb = gdet["instances"][0]["mol_block"]
        cp0 = cdet["copies"][cdet.get("default_copy_idx", 0)]
        feats = compute_mol_features(cp0["mol_block"], cp0["sequence"], cp0["res_atoms"], c["category"])
        inst_obj, copies_for_pdb, pdb_bp_set, all_metals, any_unbound = build_instance_from_candidate(
            c, cdet, feats, ref_mol_block_for_map2d=ref_mb
        )

        gdet["instances"].append(inst_obj)
        gdet["n_pdbs"] = len(gdet["instances"])
        if inst_obj.get("max_bond_len", 0.0) > (gdet.get("max_bond_len") or 0.0):
            gdet["max_bond_len"] = inst_obj["max_bond_len"]
        if inst_obj.get("n_overlaps", 0) > (gdet.get("n_overlaps") or 0):
            gdet["n_overlaps"] = inst_obj["n_overlaps"]
        gdet["audit_note"] = (
            (gdet.get("audit_note") or "").rstrip()
            + f" | Deduplicated symmetry-expanded sister structure {pid} merged into {target_gid} (2026-12-07)."
        )
        dchunk[target_gid] = gdet
        with open(dc_path, "w") as f:
            json.dump(dchunk, f, separators=(",", ":"))

        if copies_for_pdb:
            cp_file = COPIES_DIR / f"{target_gid}.json"
            existing_cp_map = json.load(open(cp_file)) if cp_file.is_file() else {}
            existing_cp_map[pid] = copies_for_pdb
            with open(cp_file, "w") as f:
                json.dump(existing_cp_map, f, separators=(",", ":"))

        # Update index row for target_gid
        g["all_pdbs"] = list(g.get("all_pdbs") or g.get("pdbs") or []) + [pid]
        g["pdbs"] = g["all_pdbs"][:6]
        g["np"] = len(g["all_pdbs"])
        if cdet.get("res") is not None and (g.get("res") is None or cdet["res"] < g["res"]):
            g["res"] = cdet["res"]
        if (cdet.get("release") or "") > (g.get("dt") or ""):
            g["dt"] = cdet["release"]
        for m in (cdet.get("method") or []):
            if m not in g["m"]:
                g["m"].append(m)
        if any_unbound:
            g["u"] = 1
        if "protein" in pdb_bp_set:
            g["bp"] = 1
            g["b"] = 1
        if "dna" in pdb_bp_set:
            g["bd"] = 1
            g["b"] = 1
        if "rna" in pdb_bp_set:
            g["br"] = 1
            g["b"] = 1
        if all_metals:
            g["met"] = sorted(set(g.get("met") or []) | all_metals)
        if c.get("terms"):
            g["tm"] = sorted(set(g.get("tm") or []) | set(c["terms"]))
        if inst_obj.get("max_bond_len", 0.0) > (g.get("mbl") or 0.0):
            g["mbl"] = inst_obj["max_bond_len"]
        g["note"] = gdet["audit_note"]

        merged_records.append({"pdb_id": pid, "gid": target_gid})
        print(f"DEDUP MERGED {pid} -> existing {target_gid} (all_pdbs={g['all_pdbs']}, has_extra_copies={inst_obj['has_extra_copies']})")

    # 3. Promote 5 novel approved cyclic peptides into Confirmed Atlas (CP03196..CP03200)
    dc_62_path = DET_DIR / "chunk_062.json"
    dchunk_62 = json.load(open(dc_62_path))
    svg_31_path = SVG_DIR / "chunk_031.json"
    svg_31 = json.load(open(svg_31_path))

    # Build IK14 map across entire atlas for stereoisomer cross-links
    ik14_existing: dict[str, list[str]] = {}
    for g in idx:
        ik = g.get("ik") or ""
        if len(ik) >= 14:
            ik14_existing.setdefault(ik[:14], []).append(g["id"])

    new_gids = []
    for offset, pid in enumerate(APPROVE_NOVEL_ORDER, start=1):
        gid = f"CP{max_gid_num + offset:05d}"
        new_gids.append(gid)
        c = to_approve[pid]
        cdet = json.load(open(SITE_DIR / c["detail_file"]))
        cp0 = cdet["copies"][cdet.get("default_copy_idx", 0)]
        assert cp0["n_heavy"] <= 256, f"{pid} exceeds 256 HA cap!"
        assert cp0["n_frags"] == 1, f"{pid} expected 1 connected fragment!"

        feats = compute_mol_features(cp0["mol_block"], cp0["sequence"], cp0["res_atoms"], c["category"])
        # All 5 approved novel candidates are confirmed cyclic peptides -> high confidence
        feats["confidence"] = "high"
        feats["reason"] = "polypeptide_macrocycle"

        inst_obj, copies_for_pdb, pdb_bp_set, all_metals, any_unbound = build_instance_from_candidate(
            c, cdet, feats, ref_mol_block_for_map2d=None
        )

        if copies_for_pdb:
            with open(COPIES_DIR / f"{gid}.json", "w") as f:
                json.dump({pid: copies_for_pdb}, f, separators=(",", ":"))

        comp_svg = compact_svg(cdet["svg"], gid)
        svg_31[gid] = comp_svg

        ik = cp0.get("inchikey") or ""
        ik14 = ik[:14] if len(ik) >= 14 else ""
        stereos = [eg for eg in ik14_existing.get(ik14, []) if eg != gid]
        if ik14:
            ik14_existing.setdefault(ik14, []).append(gid)

        extra_note = " ".join(cdet.get("extra_disclosures") or [])
        audit_note = (
            f"Promoted from Candidate Review (pdb_cp_candidate_reviews_34.json, 2026-12-07). "
            + (extra_note if extra_note else f"Complete {feats['n_heavy']}-HA macrocycle ({feats['max_ring_size']}-atom ring).")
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
            "pdbs": [pid],
            "all_pdbs": [pid],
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
            "af_e": 1 if cdet.get("training_flags") else 0,
            "tm": sorted(c.get("terms") or []),
        }
        if all_metals:
            idx_row["met"] = sorted(all_metals)
        if cdet.get("training_flags"):
            ch_lbl = ",".join(cp0.get("auth_chains") or ["D"])
            idx_row["bad_conf"] = [
                f"{pid} Ch {ch_lbl} Model 1 [bad for training; truncated CP fragment — 5 unmodeled internal residues D:ASP23-D:ASP27; whole chain >256 HA]"
            ]
        idx.append(idx_row)
        merged_records.append({"pdb_id": pid, "gid": gid})
        print(
            f"NEW ATLAS GRAPH {gid} ({pid}): HA={feats['n_heavy']}, ring={feats['max_ring_size']}, "
            f"copies={inst_obj['n_copies']}, metals={sorted(all_metals)}, bad_for_training={bool(cdet.get('training_flags'))}"
        )

    # Save details/chunk_062.json, svgs/chunk_031.json, index.json
    with open(dc_62_path, "w") as f:
        json.dump(dchunk_62, f, separators=(",", ":"))
    with open(svg_31_path, "w") as f:
        json.dump(svg_31, f, separators=(",", ":"))
    with open(idx_path, "w") as f:
        json.dump(idx, f, separators=(",", ":"))

    # Update summary.json
    all_unique_pdbs = {p for g in idx for p in (g.get("all_pdbs") or g.get("pdbs") or [])}
    summ["unique_2d_graphs"] = len(idx)
    summ["unique_pdb_entries"] = len(all_unique_pdbs)
    summ["high_confidence_graphs"] = sum(1 for g in idx if g["c"] == "high")
    summ["low_confidence_graphs"] = sum(1 for g in idx if g["c"] == "low")
    summ["max_heavy_atoms"] = max(g["ha"] for g in idx)
    summ["data_version"] = "20261207-1625-merge-review-34"
    with open(sum_path, "w") as f:
        json.dump(summ, f, indent=2)

    # Update corpus_audit.json (exact 222-candidate accounting!)
    merged_records.sort(key=lambda r: (r["gid"], r["pdb_id"]))
    ca["candidates"] = kept_active
    ca["excluded_historical_matches"] = excls
    ca["merged_into_atlas"] = merged_records
    rec = ca["reconciliation"]
    rec["active_reviewable_count"] = len(kept_active)
    rec["quarantined_ambiguous_count"] = len(ca["quarantined_ambiguous"])
    rec["excluded_previously_removed_count"] = len(excls)
    rec["merged_into_atlas_count"] = len(merged_records)
    rec["merged_into_atlas_graphs"] = len({r["gid"] for r in merged_records})
    ca["summary"]["candidate_count"] = len(kept_active)
    ca["summary"]["candidate_by_category"] = dict(Counter(c["category"] for c in kept_active))
    ca["summary"]["candidate_by_priority"] = dict(Counter(c["priority"] for c in kept_active))
    with open(ca_path, "w") as f:
        json.dump(ca, f, separators=(",", ":"))

    print(
        f"\nALL DONE! Confirmed Atlas: {len(idx)} graphs ({summ['high_confidence_graphs']} high / {summ['low_confidence_graphs']} low), "
        f"{len(all_unique_pdbs)} unique PDBs, max_ha={summ['max_heavy_atoms']}. "
        f"Candidates: active={len(kept_active)}, quarantined={len(ca['quarantined_ambiguous'])}, "
        f"excluded={len(excls)}, merged={len(merged_records)} "
        f"(total={len(kept_active)+len(ca['quarantined_ambiguous'])+len(excls)+len(merged_records)})."
    )


if __name__ == "__main__":
    main()
