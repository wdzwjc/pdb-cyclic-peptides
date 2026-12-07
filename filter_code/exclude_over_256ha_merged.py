#!/usr/bin/env python3
"""Move newly merged confirmed-atlas graphs with > 256 heavy atoms into read-only Historical Exclusions.

- Only touches graphs created by merge_high_candidates_to_atlas.py (CP03133..CP03196).
- Retired GIDs are NOT reused; remaining GIDs stay stable. Each excluded PDB records its former GID.
- Candidate detail JSONs (data/candidates/<PDB>.json) keep deposited 2D/3D coordinates for read-only inspection.
- Exact 222-candidate accounting is preserved: active + quarantined + excluded + merged_into_atlas.
"""

from __future__ import annotations

import json
from pathlib import Path

SITE_DIR = Path(__file__).resolve().parent.parent
DATA = SITE_DIR / "data"
HA_CAP = 256
FIRST_NEW, LAST_NEW = 3133, 3196


def main() -> None:
    idx = json.load(open(DATA / "index.json"))
    summ = json.load(open(DATA / "summary.json"))
    ca = json.load(open(DATA / "corpus_audit.json"))

    over = [g for g in idx if FIRST_NEW <= int(g["id"][2:]) <= LAST_NEW and g["ha"] > HA_CAP]
    over_ids = {g["id"] for g in over}
    old_over = [g for g in idx if int(g["id"][2:]) < FIRST_NEW and g["ha"] > HA_CAP]
    assert not old_over, f"Unexpected pre-existing >256 HA graphs: {[g['id'] for g in old_over]}"
    print(f"Graphs > {HA_CAP} HA to retire: {len(over)} -> {sorted(over_ids)}")

    pdb_to_gid = {p: g["id"] for g in over for p in g["all_pdbs"]}
    gid_ha = {g["id"]: g["ha"] for g in over}

    # 1. Remove from index.json + clean stereoisomer links
    idx = [g for g in idx if g["id"] not in over_ids]
    with open(DATA / "index.json", "w") as f:
        json.dump(idx, f, separators=(",", ":"))

    # 2. Remove from details/svgs chunks, clean stereoisomer references
    for dc in (61, 62):
        p = DATA / "details" / f"chunk_{dc:03d}.json"
        chunk = json.load(open(p))
        chunk = {k: v for k, v in chunk.items() if k not in over_ids}
        for det in chunk.values():
            det["stereoisomers"] = [s for s in det.get("stereoisomers", []) if s not in over_ids]
        with open(p, "w") as f:
            json.dump(chunk, f, separators=(",", ":"))
    sp = DATA / "svgs" / "chunk_031.json"
    svgs = {k: v for k, v in json.load(open(sp)).items() if k not in over_ids}
    with open(sp, "w") as f:
        json.dump(svgs, f, separators=(",", ":"))
    for g in idx:
        if int(g["id"][2:]) >= FIRST_NEW:
            g["iso"] = g.get("iso", 0)

    # 3. Remove lazy-load copies / ensembles files for retired GIDs
    removed_files = []
    for gid in over_ids:
        for sub in ("copies", "ensembles"):
            fp = DATA / sub / f"{gid}.json"
            if fp.exists():
                fp.unlink()
                removed_files.append(f"{sub}/{gid}.json")

    # 4. Move PDBs from merged_into_atlas -> excluded_historical_matches
    merged = ca.get("merged_into_atlas", [])
    kept_merged = [m for m in merged if m["pdb_id"] not in pdb_to_gid]
    moved = [m for m in merged if m["pdb_id"] in pdb_to_gid]
    assert len(moved) == len(pdb_to_gid), f"merged rows {len(moved)} != PDBs {len(pdb_to_gid)}"

    excls = ca["excluded_historical_matches"]
    for m in sorted(moved, key=lambda r: (r["gid"], r["pdb_id"])):
        pid = m["pdb_id"]
        gid = pdb_to_gid[pid]
        dp = DATA / "candidates" / f"{pid}.json"
        det = json.load(open(dp))
        cp = det["copies"][det["default_copy_idx"]]
        rationale = (
            f"Removed from Confirmed Atlas per curator decision (2026-12-07): {cp['n_heavy']} heavy atoms exceeds the "
            f"atlas cap of {HA_CAP} HA. Briefly merged as {gid} (retired; ID not reused). "
            f"Original candidate rationale: {det.get('reason', '')} Preserved read-only with deposited 2D/3D coordinates."
        )
        row = {
            "pdb_id": pid,
            "original_category": det.get("category"),
            "original_priority": det.get("priority", "high"),
            "title": det.get("title", ""),
            "chain": ",".join(cp.get("auth_chains") or []),
            "asym": ",".join(cp.get("asym_ids") or []),
            "n_heavy": cp["n_heavy"],
            "max_ring": cp.get("max_ring_size"),
            "n_copies": det.get("n_copies", 1),
            "n_models": det.get("n_models", 1),
            "seq": cp.get("sequence", ""),
            "has_2d3d": True,
            "detail_file": f"data/candidates/{pid}.json",
            "reconciliation_status": "excluded_curator_decision",
            "action_type": "rejection",
            "former_gid": gid,
            "matched_historical_ids": ["CURATOR_HA_CAP_256", gid],
            "matched_historical_pdbs": [],
            "matched_commit": "2026-12-07",
            "match_evidence": f"Curator decision (2026-12-07): newly merged graph {gid} has {gid_ha[gid]} HA > {HA_CAP} HA cap",
            "exclusion_rationale": rationale,
        }
        excls.append(row)
        det["reconciliation_status"] = "excluded_curator_decision"
        det["exclusion_info"] = {k: row[k] for k in ("action_type", "matched_historical_ids", "matched_historical_pdbs", "matched_commit", "match_evidence", "exclusion_rationale")}
        with open(dp, "w") as f:
            json.dump(det, f, separators=(",", ":"))

    rec = ca["reconciliation"]
    ca["merged_into_atlas"] = kept_merged
    rec["merged_into_atlas_count"] = len(kept_merged)
    rec["merged_into_atlas_graphs"] = len({m["gid"] for m in kept_merged})
    rec["excluded_previously_removed_count"] = len(excls)
    rec["excluded_ha_cap_from_atlas_count"] = len(moved)
    rec["retired_gids_ha_cap"] = sorted(over_ids)
    with open(DATA / "corpus_audit.json", "w") as f:
        json.dump(ca, f, separators=(",", ":"))

    # 5. summary.json
    pdbs = {p for g in idx for p in g.get("all_pdbs", [])}
    summ["unique_2d_graphs"] = len(idx)
    summ["unique_pdb_entries"] = len(pdbs)
    summ["high_confidence_graphs"] = sum(1 for g in idx if g["c"] == "high")
    summ["low_confidence_graphs"] = sum(1 for g in idx if g["c"] == "low")
    summ["max_heavy_atoms"] = max(g["ha"] for g in idx)
    summ["promoted_high_candidates_pdbs"] = len(kept_merged)
    summ["promoted_high_candidates_graphs"] = rec["merged_into_atlas_graphs"]
    summ["retired_gids_ha_cap"] = sorted(over_ids)
    summ["data_version"] = "20261207-1525-ha-cap-256"
    with open(DATA / "summary.json", "w") as f:
        json.dump(summ, f, indent=2)

    total = len(ca["candidates"]) + len(ca["quarantined_ambiguous"]) + len(excls) + len(kept_merged)
    print(
        f"DONE: atlas={len(idx)} graphs ({summ['high_confidence_graphs']} high / {summ['low_confidence_graphs']} low), "
        f"{len(pdbs)} PDBs, max_ha={summ['max_heavy_atoms']}; moved {len(moved)} PDBs ({len(over_ids)} graphs) to exclusions; "
        f"removed files={len(removed_files)}; candidates active={len(ca['candidates'])}, quarantined={len(ca['quarantined_ambiguous'])}, "
        f"excluded={len(excls)}, merged={len(kept_merged)} (total={total})"
    )


if __name__ == "__main__":
    main()
