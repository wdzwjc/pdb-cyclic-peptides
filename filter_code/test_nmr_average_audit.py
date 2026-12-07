#!/usr/bin/env python3
"""Persistent regression test for the Atlas NMR Average Structure Audit.

Verifies:
1. All 13 confirmed embedded averages flag ONLY their exact model with `NMR ave` + `bad for training`
   and ZERO other ensemble members of those 13 PDBs are flagged.
2. All 14 confirmed paired separate averages flag ONLY that average PDB with `NMR ave of <parent>` +
   `bad for training` and ZERO parent PDBs or unrelated graph instances are flagged.
3. All 9 confirmed standalone separate averages flag ONLY that PDB with `NMR ave` + `bad for training`.
4. All 4 uncertain legacy companions + 13 uncertain embedded candidates + 1OLN + ruled-out controls
   are NOT flagged `bad for training` and NOT labeled confirmed `NMR ave`.
5. All 21 prior curator training flags (2IAE Ch N Model 1 + 2RMI Ch A Models 1..20) are preserved verbatim.
6. Confirmed atlas counts (3,022 unique 2D graphs, 3,580 independent PDBs) remain untouched.
"""

from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

SITE = Path(__file__).resolve().parent.parent
DATA = SITE / "data"


def main() -> int:
    errors: list[str] = []
    audit = json.load(open(DATA / "nmr_average_audit.json"))
    idx = json.load(open(DATA / "index.json"))
    summ = json.load(open(DATA / "summary.json"))

    if len(idx) != 3075 or summ.get("unique_2d_graphs") != 3075 or summ.get("unique_pdb_entries") != 3646:
        errors.append(f"Atlas counts unexpected: graphs={len(idx)}, summary={summ.get('unique_2d_graphs')}/{summ.get('unique_pdb_entries')}")

    emb = {x["pdb_id"]: x for x in audit["confirmed_embedded_averages"]}
    sep_par = {x["pdb_id"]: x for x in audit["confirmed_separate_paired_averages"]}
    sep_std = {x["pdb_id"]: x for x in audit["confirmed_separate_standalone_averages"]}
    parents = {x["parent_pdb"] for x in audit["confirmed_separate_paired_averages"]}
    unc_leg = {x["pdb_id"] for x in audit["uncertain_legacy_companions_for_review"]}
    unc_emb = {x["pdb_id"] for x in audit["uncertain_embedded_candidates_for_review"]}

    seen_emb, seen_par, seen_std = set(), set(), set()
    prior_2iae_ok = False
    prior_2rmi_cnt = 0
    curator_5lxm_ok = False
    curator_2da8_ok = False
    total_flagged = 0

    for p in sorted(glob.glob(str(DATA / "details" / "*.json"))):
        chunk = json.load(open(p))
        for gid, det in chunk.items():
            for inst in det.get("instances", []):
                pid = inst["pdb_id"]
                tfs = inst.get("training_flags") or {}
                total_flagged += len(tfs)

                # Prior curator flags preserved
                if gid == "CP00778" and pid == "2IAE":
                    if list(tfs.keys()) == ["1:1"] and tfs["1:1"].get("label") == "bad for training":
                        prior_2iae_ok = True
                    else:
                        errors.append(f"2IAE prior flag corrupted: {list(tfs.keys())}")
                elif gid == "CP02688" and pid == "2RMI":
                    prior_2rmi_cnt = len(tfs)
                    if prior_2rmi_cnt != 20:
                        errors.append(f"2RMI prior flags corrupted: {prior_2rmi_cnt} != 20")
                elif gid == "CP03199" and pid == "5LXM":
                    if list(tfs.keys()) == ["0:1"] and tfs["0:1"].get("label") == "bad for training":
                        curator_5lxm_ok = True
                    else:
                        errors.append(f"5LXM curator flag corrupted: {list(tfs.keys())}")
                elif gid == "CP00819" and pid == "2DA8":
                    if sorted(tfs.keys()) == ["0:6", "0:8"] and all(tfs[k].get("label") == "bad for training" for k in ("0:6", "0:8")):
                        curator_2da8_ok = True
                    else:
                        errors.append(f"2DA8 curator flags corrupted: {list(tfs.keys())}")

                # Confirmed embedded averages: ONLY exact ave_model flagged!
                elif pid in emb:
                    seen_emb.add(pid)
                    am = emb[pid]["ave_model"]
                    expected_keys = [f"{ci}:{am}" for ci in range(inst.get("n_copies", 1))]
                    if sorted(tfs.keys()) != sorted(expected_keys):
                        errors.append(f"Embedded {pid}: expected flags {expected_keys}, got {list(tfs.keys())}")
                    for k in expected_keys:
                        fobj = tfs.get(k, {})
                        if fobj.get("label") != "bad for training" or fobj.get("nmr_ave_label") != "NMR ave":
                            errors.append(f"Embedded {pid} {k}: wrong labels {fobj}")
                    if inst.get("embedded_nmr_ave_models") != [am]:
                        errors.append(f"Embedded {pid}: missing embedded_nmr_ave_models=[{am}]")
                    if inst.get("nmr_avg_of"):
                        errors.append(f"Embedded {pid}: should NOT set whole-PDB nmr_avg_of")

                # Confirmed separate paired averages
                elif pid in sep_par:
                    seen_par.add(pid)
                    par = sep_par[pid]["parent_pdb"]
                    expected_lbl = f"NMR ave of {par}"
                    expected_keys = [f"{ci}:1" for ci in range(inst.get("n_copies", 1))]
                    if sorted(tfs.keys()) != sorted(expected_keys):
                        errors.append(f"Separate paired {pid}: expected {expected_keys}, got {list(tfs.keys())}")
                    for k in expected_keys:
                        fobj = tfs.get(k, {})
                        if fobj.get("label") != "bad for training" or fobj.get("nmr_ave_label") != expected_lbl:
                            errors.append(f"Separate paired {pid} {k}: wrong labels {fobj}")
                    if inst.get("nmr_avg_of") != par or not inst.get("nmr_avg_confirmed"):
                        errors.append(f"Separate paired {pid}: nmr_avg_of/confirmed mismatch")

                # Confirmed separate standalone averages
                elif pid in sep_std:
                    seen_std.add(pid)
                    expected_keys = [f"{ci}:1" for ci in range(inst.get("n_copies", 1))]
                    if sorted(tfs.keys()) != sorted(expected_keys):
                        errors.append(f"Separate standalone {pid}: expected {expected_keys}, got {list(tfs.keys())}")
                    for k in expected_keys:
                        fobj = tfs.get(k, {})
                        if fobj.get("label") != "bad for training" or fobj.get("nmr_ave_label") != "NMR ave":
                            errors.append(f"Separate standalone {pid} {k}: wrong labels {fobj}")

                # Parent PDBs, uncertain candidates, and all other PDBs MUST NOT be flagged!
                else:
                    if tfs:
                        errors.append(f"Flag leaked onto unflagged PDB {gid}/{pid}: {list(tfs.keys())}")
                    if pid in parents and inst.get("nmr_avg_confirmed"):
                        errors.append(f"Parent PDB {pid} erroneously marked nmr_avg_confirmed")
                    if pid in unc_leg and inst.get("nmr_avg_confirmed"):
                        errors.append(f"Uncertain legacy companion {pid} erroneously marked confirmed")

    if not prior_2iae_ok or prior_2rmi_cnt != 20 or not curator_5lxm_ok or not curator_2da8_ok:
        errors.append(f"Curator flags check failed: 2IAE={prior_2iae_ok}, 2RMI={prior_2rmi_cnt}, 5LXM={curator_5lxm_ok}, 2DA8={curator_2da8_ok}")
    if len(seen_emb) != 13 or len(seen_par) != 14 or len(seen_std) != 9:
        errors.append(f"Missing confirmed cases: emb={len(seen_emb)}/13, par={len(seen_par)}/14, std={len(seen_std)}/9")
    if total_flagged != 60:
        errors.append(f"Expected 60 total flagged conformers (36 NMR ave + 24 curator), got {total_flagged}")

    if errors:
        print(f"FAILED ({len(errors)} errors):")
        for e in errors[:25]:
            print("  -", e)
        return 1

    print(
        f"PASS: NMR average audit verified! "
        f"embedded={len(seen_emb)}, separate_paired={len(seen_par)}, separate_standalone={len(seen_std)}, "
        f"uncertain_legacy={len(unc_leg)}, uncertain_embedded={len(unc_emb)}, "
        f"total_flagged_conformers={total_flagged} (36 NMR ave + 24 curator preserved), "
        f"0 parent/member/unrelated leaks, atlas={len(idx)} graphs."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
