#!/usr/bin/env python3
"""Fix CP00481 (GALLICHROME, PDB 1EFD, N:GCR503):
1. Correct the 4-atom upstream PDB 1EFD atom-label permutation in N:GCR503
   (deposited C36 sits at the octahedral Ga3+ center 2.05-2.28 Å from all 6 hydroxamate
   oxygens; deposited GA sits at the terminal acetyl methyl C36 1.53 Å from carbonyl carbon
   deposited as O10; deposited C3 sits at hydroxamate oxygen O10 1.39 Å from N5 and 2.05 Å
   from Ga3+). Reassigning these 4 exact deposited coordinates eliminates all 4 covalent
   bond/angle outliers (max covalent bond = 1.56 Å, zero bad angles).
2. Separate Ga3+ out of the covalent 2D graph into a clickable +Virtual Ga metal ion
   coordinating all 6 hydroxamate oxygens (2.05-2.28 Å), matching Ferrichrome (CP00068).
3. Regenerate 2D SVG (svgs/chunk_004.json) & flat a2d, update details/chunk_009.json,
   index.json, structural_audit.json, and summary.json.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.inchi import MolToInchiKey
from rdkit.Chem.MolStandardize import rdMolStandardize

BASE_DIR = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder")
SITE_DIR = BASE_DIR / "site"
DATA_DIR = SITE_DIR / "data"

sys.path.insert(0, str(BASE_DIR))
sys.path.insert(0, str(SITE_DIR / "filter_code"))
from build_candidates_2d3d_site import generate_2d_svg_and_a2d  # noqa: E402
from build_candidate_svg_chunks import compact_svg  # noqa: E402

UNCHARGER = rdMolStandardize.Uncharger()


def flatten_a2d(a2d: Any) -> list[float]:
    if a2d and isinstance(a2d[0], (list, tuple)):
        return [float(x) for pt in a2d for x in pt]
    return [float(x) for x in a2d]


def main() -> None:
    idx_path = DATA_DIR / "index.json"
    dc_path = DATA_DIR / "details" / "chunk_009.json"
    svg_path = DATA_DIR / "svgs" / "chunk_004.json"
    sa_path = DATA_DIR / "structural_audit.json"
    sum_path = DATA_DIR / "summary.json"

    idx = json.load(open(idx_path))
    dchunk = json.load(open(dc_path))
    svgs = json.load(open(svg_path))
    sa = json.load(open(sa_path))
    summ = json.load(open(sum_path))

    g = next(x for x in idx if x["id"] == "CP00481")
    det = dchunk["CP00481"]
    inst = det["instances"][0]
    assert inst["pdb_id"] == "1EFD"

    orig_mol = Chem.MolFromMolBlock(inst["mol_block"], sanitize=False, removeHs=False)
    orig_conf = orig_mol.GetConformer()
    orig_names = [tok.split("@")[0] for _, _, _, ns in inst["res_atoms"] for tok in ns]
    assert len(orig_names) == orig_mol.GetNumAtoms() == 49

    pos_by_name = {orig_names[i]: orig_conf.GetAtomPosition(i) for i in range(orig_mol.GetNumAtoms())}

    # Exact deposited coordinate swap: true atom name -> deposited 1EFD atom name
    swap = {"GA": "C36", "C36": "GA", "C3": "O10", "O10": "C3"}
    ga_pos = pos_by_name[swap["GA"]]  # (25.104, 7.358, 29.967)
    ga_orig_idx = orig_names.index("GA")

    rw = Chem.RWMol()
    conf = Chem.Conformer()
    old_to_new: dict[int, int] = {}
    new_names: list[str] = []

    for i in range(orig_mol.GetNumAtoms()):
        if i == ga_orig_idx:
            continue
        at = orig_mol.GetAtomWithIdx(i)
        na = Chem.Atom(at.GetAtomicNum())
        na.SetFormalCharge(0)
        ni = rw.AddAtom(na)
        old_to_new[i] = ni
        nm = orig_names[i]
        new_names.append(nm)
        p = pos_by_name[swap.get(nm, nm)]
        conf.SetAtomPosition(ni, (p.x, p.y, p.z))

    for b in orig_mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if u in old_to_new and v in old_to_new:
            rw.AddBond(old_to_new[u], old_to_new[v], b.GetBondType())

    mol = rw.GetMol()
    mol.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol)
    mol = UNCHARGER.uncharge(mol)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    conf = mol.GetConformer()

    n_heavy = mol.GetNumHeavyAtoms()
    assert n_heavy == 48, f"Expected 48 HA apo-Gallichrome, got {n_heavy}"

    ri = mol.GetRingInfo()
    atom_rings = ri.AtomRings()
    macro_rings = [r for r in atom_rings if len(r) >= 9]
    max_ring = max((len(r) for r in atom_rings), default=0)
    assert max_ring == 18 and len(macro_rings) == 1, f"Expected 1x 18-atom ring, got {len(macro_rings)}x {max_ring}"
    macro_atoms = sorted({a + 1 for r in macro_rings for a in r})

    # Verify zero covalent bond outliers
    blens = []
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        d = conf.GetAtomPosition(u).Distance(conf.GetAtomPosition(v))
        blens.append(d)
    max_bl = round(max(blens), 2)
    assert max_bl < 1.65, f"Unexpected covalent bond length {max_bl} Å"

    # Build virtual Ga3+ ion coordinating the 6 hydroxamate oxygens (O3, O6, O8, O10, O11, O14)
    ga_coords = []
    for onm in ("O3", "O6", "O8", "O10", "O11", "O14"):
        oidx = new_names.index(onm)
        p = conf.GetAtomPosition(oidx)
        d = math.sqrt((p.x - ga_pos.x) ** 2 + (p.y - ga_pos.y) ** 2 + (p.z - ga_pos.z) ** 2)
        assert 1.9 <= d <= 2.4, f"Unexpected Ga-{onm} distance {d:.3f} Å"
        ga_coords.append([oidx + 1, round(d, 2)])
    ga_coords.sort(key=lambda x: (x[1], x[0]))

    virtual_ga = [{
        "el": "Ga",
        "comp": "GCR",
        "chain": "N",
        "seq": "503",
        "name": "GA",
        "x": round(ga_pos.x, 3),
        "y": round(ga_pos.y, 3),
        "z": round(ga_pos.z, 3),
        "occ": 1.0,
        "coords": ga_coords,
    }]

    mb = Chem.MolToMolBlock(mol, kekulize=True)
    assert Chem.MolFromMolBlock(mb, sanitize=True, removeHs=False) is not None
    smi = Chem.MolToSmiles(mol, isomericSmiles=True)
    csmi = Chem.MolToSmiles(mol, isomericSmiles=False)
    ik = MolToInchiKey(mol)
    mw = round(Descriptors.MolWt(mol), 2)

    svg_raw, a2d_raw = generate_2d_svg_and_a2d(mb, macro_atoms, [], [])
    a2d = flatten_a2d(a2d_raw)
    svg_compact = compact_svg(svg_raw, "CP00481")

    curation_note = (
        "Upstream PDB 1EFD Atom-Label Permutation Fixed & Ga3+ Separated as Virtual Metal Ion: "
        "In deposited 1EFD (N:GCR503, 2000-04-05), four atom labels were permuted (C36 sat at the octahedral Ga3+ "
        "center 2.05-2.28 Å from all 6 hydroxamate oxygens; GA sat on the acetyl methyl carbon 1.53 Å from the "
        "carbonyl carbon labeled O10; C3 sat on hydroxamate oxygen O10). Reassigning these 4 exact deposited "
        "coordinates (GA↔C36, C3↔O10; zero coordinates invented) restores ideal covalent geometry (max bond 1.56 Å, "
        "0 outliers) and octahedral Ga3+ coordination (6 Ga–O bonds: 2.05-2.28 Å). Ga3+ is displayed as a clickable "
        "virtual metal ion (+Virtual Ga) outside the 48-HA apo cyclic hexapeptide graph (same apo scaffold as "
        "Ferrichrome CP00068)."
    )

    # 1. Update details/chunk_009.json["CP00481"]
    inst["mol_block"] = mb
    inst["res_atoms"] = [["N", "GCR", "503", new_names]]
    inst["ring_atoms"] = macro_atoms
    inst["overlap_atoms"] = []
    inst["n_overlaps"] = 0
    inst["max_bond_len"] = max_bl
    inst["n_stretched_bonds"] = 0
    inst["metals"] = virtual_ga
    inst["curation_override"] = curation_note

    det["smiles"] = smi
    det["conn_smiles"] = csmi
    det["inchikey"] = ik
    det["inchikey_14"] = ik[:14]
    det["cyclization_types"] = ["head_to_tail", "non_polymer_macrocycle"]
    det["n_heavy"] = n_heavy
    det["mol_weight"] = mw
    det["max_ring_size"] = max_ring
    det["n_macro_rings"] = 1
    det["vilya_bb_atoms"] = len(macro_atoms)
    det["max_bond_len"] = max_bl
    det["n_overlaps"] = 0
    det["a2d"] = a2d
    det["audit_note"] = f"High Confidence (peptidic_macrocycle_3plus_amides): Gallichrome (1EFD, 48 HA + virtual Ga3+). {curation_note}"
    dchunk["CP00481"] = det
    with open(dc_path, "w") as f:
        json.dump(dchunk, f, separators=(",", ":"))

    # 2. Update svgs/chunk_004.json["CP00481"]
    svgs["CP00481"] = svg_compact
    with open(svg_path, "w") as f:
        json.dump(svgs, f, separators=(",", ":"))

    # 3. Remove resolved CP00481 findings from structural_audit.json & update counts accurately
    removed_findings = sa["by_gid"].pop("CP00481", [])
    if removed_findings:
        ss = sa["summary"]
        n_rem = len(removed_findings)
        ss["total_distinct_findings"] -= n_rem
        ss["findings_by_status"]["new"] -= n_rem
        ss["affected_counts"]["newly_suspected"]["graphs"] -= 1
        ss["affected_counts"]["newly_suspected"]["pdb_instances"] -= 1
        ss["affected_counts"]["newly_suspected"]["deposited_copies"] -= 1
        ss["affected_counts"]["newly_suspected"]["conformers"] -= 1
        ss["affected_counts"]["any_finding"]["graphs"] -= 1
        ss["affected_counts"]["any_finding"]["pdb_instances"] -= 1
        ss["affected_counts"]["any_finding"]["deposited_copies"] -= 1
        ss["affected_counts"]["any_finding"]["conformers"] -= 1
        ss["affected_counts"]["clean_no_findings"]["graphs"] += 1
        ss["affected_counts"]["clean_no_findings"]["pdb_instances"] += 1
        ss["affected_counts"]["clean_no_findings"]["deposited_copies"] += 1
        ss["affected_counts"]["clean_no_findings"]["conformers"] += 1
        for fobj in removed_findings:
            r = fobj["reason"]
            sev = fobj["severity"]
            ss["by_reason_newly_suspected"][r] -= 1
            ss["by_reason_all"][r] -= 1
            ss["by_severity_newly_suspected"][sev] -= 1
            ss["by_severity_all"][sev] -= 1
            for ev in fobj.get("ev_tags") or []:
                ss["by_evidence_newly_suspected"][ev] -= 1
                ss["by_evidence_all"][ev] -= 1
        with open(sa_path, "w") as f:
            json.dump(sa, f, separators=(",", ":"))

    # 4. Update index.json row for CP00481
    g["ct"] = ["head_to_tail", "non_polymer_macrocycle"]
    g["ha"] = n_heavy
    g["mw"] = mw
    g["mr"] = max_ring
    g["nmr"] = 1
    g["smi"] = smi
    g["ik"] = ik
    g["mbl"] = max_bl
    g["ov"] = 0
    g["met"] = ["Ga"]
    g["note"] = det["audit_note"]
    g["af_n"] = 0
    g["af_e"] = 0
    for k in ("af_sev", "af_nr", "af_nev", "af_asev", "af_r", "af_ev"):
        g.pop(k, None)
    with open(idx_path, "w") as f:
        json.dump(idx, f, separators=(",", ":"))

    # 5. Update summary.json
    if "structural_audit" in summ and removed_findings:
        summ["structural_audit"]["newly_suspected_graphs"] = sa["summary"]["affected_counts"]["newly_suspected"]["graphs"]
        summ["structural_audit"]["newly_suspected_findings"] = sa["summary"]["findings_by_status"]["new"]
    summ["data_version"] = "20261207-1635-fix-cp00481-1efd"
    with open(sum_path, "w") as f:
        json.dump(summ, f, indent=2)

    print(
        f"FIXED CP00481 (1EFD GALLICHROME): HA={n_heavy}, MW={mw}, ring={max_ring}, max_bond={max_bl} Å, "
        f"IK={ik}, virtual_Ga={ga_coords}, removed_audit_findings={len(removed_findings)}, "
        f"newly_suspected={sa['summary']['affected_counts']['newly_suspected']['graphs']} graphs / {sa['summary']['findings_by_status']['new']} findings."
    )


if __name__ == "__main__":
    main()
