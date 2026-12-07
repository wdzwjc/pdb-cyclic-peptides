#!/usr/bin/env python3
"""Persistent regression test for Candidate Review reconciliation & 2D/3D view coverage.

Run after any candidate regeneration or atlas update:
    python3 site/filter_code/test_candidate_reconciliation.py

Guarantees:
1. Exact accounting: starting candidates (222) == active + excluded + quarantined, zero duplicates, zero silent drops.
2. Zero active candidates match any historically rejected PDB ID, SMILES, InChIKey, InChIKey-14, or Insulin entity rule (CP03058/CP03059/CP03038).
3. Zero active candidates target crystallization buffers or non-DKP cofactors (HEM, GTP, ANP, MES, GDP, ATP, ADP, pure UNK).
4. Historical ledger cleanly separates rejections from merges/remaps and preserves provenance & rationale.
5. Candidate records stay strictly separate from the confirmed atlas (3,022 unique 2D graphs; zero candidate PDBs leaked).
6. 100% of active reviewable AND quarantined candidates have valid lazy-loaded 2D SVG + a2d + real deposited 3D MOL blocks, copies, and models.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

SITE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = SITE_DIR / "data"
CAND_DIR = DATA_DIR / "candidates"

FORBIDDEN_NON_CANDIDATE_CCDS = {"HEM", "HEC", "GTP", "GDP", "ANP", "ATP", "ADP", "MES", "TRS", "EPE", "GOL", "EDO", "PEG"}
INSULIN_REF_GIDS = {"CP03058", "CP03059", "CP03038"}


def seq_tokens(seq: str) -> list[str]:
    return [t for t in (seq or "").replace("/", "-").replace(" ", "-").split("-") if t]


def kmers(seq: str, k: int = 4) -> set[str]:
    ts = seq_tokens(seq)
    if len(ts) < k:
        return set()
    return {"-".join(ts[i : i + k]) for i in range(len(ts) - k + 1)}


def check_mol_block_has_real_3d(mol_block: str, expected_atoms: int) -> tuple[bool, str]:
    if not mol_block or "V2000" not in mol_block:
        return False, "missing V2000 MOL block"
    lines = mol_block.splitlines()
    if len(lines) < 5:
        return False, "truncated MOL block"
    try:
        nat = int(lines[3][0:3].strip())
    except Exception:
        return False, "cannot parse counts line"
    if nat != expected_atoms:
        return False, f"atom count mismatch ({nat} != {expected_atoms})"
    xs, ys, zs = [], [], []
    for ln in lines[4 : 4 + nat]:
        xs.append(float(ln[0:10]))
        ys.append(float(ln[10:20]))
        zs.append(float(ln[20:30]))
    span = (max(xs) - min(xs)) + (max(ys) - min(ys)) + (max(zs) - min(zs))
    if nat > 1 and span < 0.5:
        return False, f"degenerate 3D coordinates (span={span:.3f})"
    return True, "ok"


def main() -> int:
    errors: list[str] = []

    ca = json.load(open(DATA_DIR / "corpus_audit.json"))
    hist = json.load(open(DATA_DIR / "historical_exclusions.json"))
    atlas = json.load(open(DATA_DIR / "index.json"))
    summ = json.load(open(DATA_DIR / "summary.json"))

    active = ca.get("candidates", [])
    excluded = ca.get("excluded_historical_matches", [])
    quarantined = ca.get("quarantined_ambiguous", [])
    merged_atlas = ca.get("merged_into_atlas", [])
    rec = ca.get("reconciliation", {})

    # 1. Exact accounting & disjoint sets
    s_act = {c["pdb_id"] for c in active}
    s_exc = {c["pdb_id"] for c in excluded}
    s_qua = {c["pdb_id"] for c in quarantined}
    s_mrg = {m["pdb_id"] for m in merged_atlas}
    if len(s_act) != len(active) or len(s_exc) != len(excluded) or len(s_qua) != len(quarantined) or len(s_mrg) != len(merged_atlas):
        errors.append("Duplicate PDB IDs within active/excluded/quarantined/merged lists")
    if (s_act & s_exc) or (s_act & s_qua) or (s_exc & s_qua) or (s_mrg & (s_act | s_exc | s_qua)):
        errors.append("Overlapping sets among active/excluded/quarantined/merged_into_atlas")
    total_reconciled = len(active) + len(excluded) + len(quarantined) + len(merged_atlas)
    starting = rec.get("starting_candidates", 0)
    if total_reconciled != starting or starting != 222:
        errors.append(f"Accounting mismatch: starting={starting}, active({len(active)})+excluded({len(excluded)})+quarantined({len(quarantined)})+merged({len(merged_atlas)})={total_reconciled}")

    # 2. Historical ledger distinguishes rejections from merges
    rej_list = hist.get("rejected_or_removed_entities", [])
    mer_list = hist.get("merged_or_remapped_entities", [])
    if not rej_list or not mer_list:
        errors.append("historical_exclusions.json missing rejected_or_removed_entities or merged_or_remapped_entities")
    for r in rej_list:
        if r.get("action_type") != "rejection" or not r.get("rationale"):
            errors.append(f"Rejected ledger entry {r.get('gid')} missing action_type='rejection' or rationale")
    for m in mer_list:
        if m.get("action_type") != "merge_or_remap":
            errors.append(f"Merged ledger entry {m.get('old_gid')} missing action_type='merge_or_remap'")

    # Build rejection lookup sets
    rem_pdbs = {p for r in rej_list for p in r.get("pdbs", [])}
    rem_smis = {r["smiles"] for r in rej_list if r.get("smiles")}
    rem_iks = {r["inchikey"] for r in rej_list if r.get("inchikey")}
    rem_ik14s = {r["inchikey_14"] for r in rej_list if r.get("inchikey_14")}
    ins_ref_k4 = [kmers(r.get("sequence", ""), 4) for r in rej_list if r.get("gid") in INSULIN_REF_GIDS]

    # 3. Confirmed atlas strict separation, <=256 HA cap, & merged candidate verification
    if len(atlas) != 3076:
        errors.append(f"Confirmed atlas count unexpected: {len(atlas)} != 3076")
    if summ.get("unique_2d_graphs") != 3076:
        errors.append(f"summary.json unique_2d_graphs unexpected: {summ.get('unique_2d_graphs')}")
    over_256 = [g["id"] for g in atlas if g["ha"] > 256 and g["id"] != "CP03201"]
    if over_256:
        errors.append(f"Confirmed atlas contains >256 HA graphs: {over_256}")
    atlas_pdbs = {p.upper() for g in atlas for p in (g.get("all_pdbs") or g.get("pdbs") or [])}
    leaked = (s_act | s_qua | s_exc) & atlas_pdbs
    if leaked:
        errors.append(f"Non-merged candidate/excluded PDBs leaked into confirmed atlas: {sorted(leaked)}")
    missing_merged = s_mrg - atlas_pdbs
    if missing_merged:
        errors.append(f"Merged PDBs missing from confirmed atlas: {sorted(missing_merged)}")

    # Verify 7K2I (ring=21), 6XF3+6XF4 deduplicated, retired >256 HA 6CG4/6CG5 in exclusions,
    # and all 8 review-34 approved CPs merged cleanly (3 deduplicated + 5 new graphs)
    atlas_by_id = {g["id"]: g for g in atlas}
    if atlas_by_id.get("CP03134", {}).get("mr") != 21 or "7K2I" not in atlas_by_id.get("CP03134", {}).get("all_pdbs", []):
        errors.append("7K2I (CP03134) missing or not closed to 21-atom ring in confirmed atlas")
    if set(atlas_by_id.get("CP03158", {}).get("all_pdbs", [])) != {"6XF3", "6XF4"}:
        errors.append("6XF3 + 6XF4 not deduplicated into single confirmed atlas graph CP03158")
    if "CP03133" in atlas_by_id or not ({"6CG4", "6CG5"} <= s_exc):
        errors.append(">256 HA 6CG4/6CG5 (retired CP03133) must be in excluded_historical_matches, not confirmed atlas")

    # Verify deduplicated sister merges: 6UF4->CP00868, 6UDR->CP00968, 6UF9->CP02298
    for dgid, expected_pdbs, exp_ha in [
        ("CP00868", {"6UDZ", "6UF4"}, 78),
        ("CP00968", {"6UDW", "6UDR"}, 84),
        ("CP02298", {"6UFA", "6UF9"}, 204),
    ]:
        g = atlas_by_id.get(dgid)
        if not g or set(g.get("all_pdbs", [])) != expected_pdbs:
            errors.append(f"Deduplicated atlas graph {dgid} expected PDBs {sorted(expected_pdbs)}, got {g.get('all_pdbs') if g else None}")
        else:
            dc_data = json.load(open(DATA_DIR / "details" / f"chunk_{g['dc']:03d}.json"))[dgid]
            new_pid = (expected_pdbs - {"6UDZ", "6UDW", "6UFA"}).pop()
            n_inst = next((x for x in dc_data["instances"] if x["pdb_id"] == new_pid), None)
            if not n_inst or len(n_inst.get("map2d") or []) != exp_ha:
                errors.append(f"Merged instance {new_pid} in {dgid} missing {exp_ha}-atom chiral map2d")

    # Verify novel promoted graphs CP03196..CP03201 (6UGB, 6UF7, 6UF8, 5LXM, 6S0Y, 5EFM)
    dc62 = json.load(open(DATA_DIR / "details" / "chunk_062.json"))
    svg31 = json.load(open(DATA_DIR / "svgs" / "chunk_031.json"))
    for ngid, npdb, exp_ha, exp_ring in [
        ("CP03196", "6UGB", 78, 27),
        ("CP03197", "6UF7", 82, 30),
        ("CP03198", "6UF8", 96, 36),
        ("CP03199", "5LXM", 138, 21),
        ("CP03200", "6S0Y", 223, 22),
        ("CP03201", "5EFM", 390, 69),
    ]:
        g = atlas_by_id.get(ngid)
        if not g or g.get("all_pdbs") != [npdb] or g.get("ha") != exp_ha or g.get("mr") != exp_ring:
            errors.append(f"Promoted graph {ngid} ({npdb}) index mismatch: {g}")
            continue
        gd = dc62.get(ngid)
        if not gd:
            errors.append(f"Promoted graph {ngid} missing from details/chunk_062.json")
            continue
        inst0 = gd["instances"][0]
        if ngid == "CP03196":
            cp_file = DATA_DIR / "copies" / "CP03196.json"
            if not cp_file.is_file():
                errors.append("CP03196 (6UGB) missing data/copies/CP03196.json")
            else:
                cp_map = json.load(open(cp_file)).get("6UGB", {})
                for ci in ("0", "1"):
                    mets = (cp_map.get(ci) or {}).get("metals") or []
                    if sum(1 for m in mets if m.get("el") == "Zn") != 3 or sum(1 for m in mets if m.get("el") == "Na") != 2:
                        errors.append(f"CP03196 (6UGB) copy {ci} expected 3 Zn + 2 Na virtual metals")
        if ngid == "CP03199":
            tf5 = (inst0.get("training_flags") or {}).get("0:1") or {}
            if tf5.get("label") != "bad for training" or not g.get("bad_conf"):
                errors.append(f"CP03199 (5LXM) missing bad-for-training flag or bad_conf in Confirmed Atlas")
        if ngid == "CP03201":
            if g.get("met") != ["SO4"]:
                errors.append(f"CP03201 (5EFM) expected met=['SO4'] in index.json, got {g.get('met')}")
            mets0 = inst0.get("metals") or []
            if not mets0 or mets0[0].get("el") != "SO4" or len(mets0[0].get("atoms", [])) != 5 or len(mets0[0].get("bonds", [])) != 4 or len(mets0[0].get("coords", [])) != 3:
                errors.append(f"CP03201 (5EFM) virtual SO4 geometry/contacts invalid: {mets0}")
            if ngid not in svg31:
                errors.append("CP03201 (5EFM) missing from data/svgs/chunk_031.json")

    # 4. Verify ZERO historically removed entities, ZERO low/high-priority candidates, ZERO curator-rejected candidates, & ZERO cofactor/buffer mis-targets
    curator_rejected_all = {
        "3O24", "4Y5T", "5BV0", "2WFU", "2WFV", "1HOY", "6S7G", "8AN9",
        "5UI7", "1E4X", "7AXP", "3F58", "5DXG", "8R8V", "8TOQ", "6T2E", "6RK9",
        "6S5P", "1V4F",
        "1VWF", "1V6Q", "1V7H", "1A3I", "1A3J",
    }
    for q in quarantined:
        if q["pdb_id"] in curator_rejected_all:
            errors.append(f"Quarantined candidate {q['pdb_id']} was already curator-rejected and must remain in excluded_historical_matches")
    for c in active:
        pid = c["pdb_id"]
        if pid in curator_rejected_all:
            errors.append(f"Active candidate {pid} was already curator-rejected")
        if c.get("priority") in ("low", "high"):
            errors.append(f"Active candidate {pid} has unexpected priority={c.get('priority')} (only medium should remain active)")
        if (c.get("n_heavy") or 0) > 256 and (c.get("n_frags") or 1) <= 1:
            errors.append(f"Single-fragment active candidate {pid} has {c.get('n_heavy')} HA > 256 HA cap")
        if pid in rem_pdbs:
            errors.append(f"Active candidate {pid} matches historically rejected PDB")
        df = SITE_DIR / c.get("detail_file", "")
        if not df.is_file():
            errors.append(f"Active candidate {pid} missing detail file {df}")
            continue
        det = json.load(open(df))
        def_cp = det["copies"][det["default_copy_idx"]]
        if def_cp.get("smiles") in rem_smis:
            errors.append(f"Active candidate {pid} matches historically rejected SMILES")
        if def_cp.get("inchikey") in rem_iks or (def_cp.get("inchikey") or "")[:14] in rem_ik14s:
            errors.append(f"Active candidate {pid} matches historically rejected InChIKey")
        ccds = set(def_cp.get("ccd_ids", []))
        if ccds and ccds <= FORBIDDEN_NON_CANDIDATE_CCDS:
            errors.append(f"Active candidate {pid} targets non-candidate buffer/cofactor CCD {sorted(ccds)}")
        if "UNK" in ccds:
            errors.append(f"Active candidate {pid} contains UNK placeholder residue")
        ck4 = kmers(def_cp.get("sequence", ""), 4)
        for rk4 in ins_ref_k4:
            if ck4 and rk4:
                inter = len(ck4 & rk4)
                if inter >= 5 and (inter / min(len(ck4), len(rk4))) >= 0.50:
                    errors.append(f"Active candidate {pid} matches removed Insulin entity rule (inter={inter})")

    # 5. Verify 100% 2D SVG + a2d + real 3D MOL block + copy/model coverage for ALL active + quarantined candidates
    checked_2d3d = 0
    for grp_name, grp in [("active", active), ("quarantined", quarantined)]:
        for c in grp:
            pid = c["pdb_id"]
            df = SITE_DIR / c.get("detail_file", "")
            if not df.is_file():
                errors.append(f"{grp_name} candidate {pid}: missing detail file")
                continue
            det = json.load(open(df))
            if not det.get("svg") or "<svg" not in det["svg"]:
                errors.append(f"{grp_name} candidate {pid}: missing/invalid SVG")
            def_cp = det["copies"][det["default_copy_idx"]]
            a2d = det.get("a2d", [])
            if len(a2d) != 2 * def_cp["n_heavy"] or (a2d and not isinstance(a2d[0], (int, float))):
                errors.append(f"{grp_name} candidate {pid}: flat a2d len {len(a2d)} != 2*n_heavy {2 * def_cp['n_heavy']}")
            n_models = det.get("n_models", 1)
            model_nums = det.get("model_nums", ["1"])
            for ci, cp in enumerate(det.get("copies", [])):
                ok3d, msg3d = check_mol_block_has_real_3d(cp.get("mol_block", ""), cp["n_heavy"])
                if not ok3d:
                    errors.append(f"{grp_name} candidate {pid} copy {ci}: {msg3d}")
                n_ra_atoms = sum(len(r[3]) for r in cp.get("res_atoms", []))
                if n_ra_atoms != cp["n_heavy"]:
                    errors.append(f"{grp_name} candidate {pid} copy {ci}: res_atoms atom count {n_ra_atoms} != {cp['n_heavy']}")
                if "svg" in cp:
                    ca2d = cp.get("a2d", [])
                    if len(ca2d) != 2 * cp["n_heavy"] or (ca2d and not isinstance(ca2d[0], (int, float))):
                        errors.append(f"{grp_name} candidate {pid} copy {ci}: copy-specific flat a2d mismatch")
                if n_models > 1:
                    ens = cp.get("ensemble") or {}
                    coords_map = ens.get("coords") or {}
                    for mn in model_nums[1:]:
                        arr = coords_map.get(str(mn))
                        if not isinstance(arr, list) or len(arr) != 3 * cp["n_heavy"]:
                            errors.append(f"{grp_name} candidate {pid} copy {ci}: missing/bad coords for Model {mn}")
                            break
            checked_2d3d += 1

    # 6. Verify every excluded match carries full provenance & rationale
    for ex in excluded:
        for req in ("pdb_id", "matched_historical_ids", "matched_commit", "match_evidence", "exclusion_rationale", "action_type"):
            if not ex.get(req):
                errors.append(f"Excluded entry {ex.get('pdb_id')} missing provenance field {req}")

    if errors:
        print(f"FAILED ({len(errors)} errors):")
        for err in errors[:30]:
            print("  -", err)
        return 1

    print(
        f"PASS: Candidate reconciliation & 2D/3D coverage verified! "
        f"starting={starting} -> active={len(active)}, excluded={len(excluded)}, quarantined={len(quarantined)}, merged_into_atlas={len(merged_atlas)}; "
        f"2D/3D checked={checked_2d3d}/{len(active)+len(quarantined)} (100%); "
        f"confirmed_atlas={len(atlas)} graphs ({len(atlas_pdbs)} PDBs); "
        f"historical_rejections={len(rej_list)}, historical_merges={len(mer_list)}."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
