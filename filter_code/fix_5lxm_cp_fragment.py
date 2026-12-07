#!/usr/bin/env python3
"""Keep only the hydrocarbon-stapled cyclic-peptide fragment of 5LXM (D:THR28-NH244,
138 HA, 21-atom ring), clearly label the missing internal residues (D:ASP23-D:ASP27),
note that the full Chain D peptide is >256 HA as a whole (272 modeled HA + 5 unmodeled
residues), and flag it explicitly as 'bad for training'.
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
CAND_DIR = DATA_DIR / "candidates"

sys.path.insert(0, str(BASE_DIR))
from build_candidates_2d3d_site import generate_2d_svg_and_a2d  # noqa: E402

UNCHARGER = rdMolStandardize.Uncharger()


def flatten_a2d(a2d: Any) -> list[float]:
    if a2d and isinstance(a2d[0], (list, tuple)):
        return [float(x) for pt in a2d for x in pt]
    return [float(x) for x in a2d]


def main() -> None:
    dp = CAND_DIR / "5LXM.json"
    det = json.load(open(dp))
    cp0 = det["copies"][0]

    orig_mol = Chem.MolFromMolBlock(cp0["mol_block"], sanitize=True, removeHs=False)
    assert orig_mol is not None, "Failed to parse original 5LXM mol_block"
    orig_conf = orig_mol.GetConformer()

    # Identify connected fragments and select the one containing the 21-atom stapled ring
    frag_idx_lists = Chem.GetMolFrags(orig_mol, asMols=False)
    assert len(frag_idx_lists) == 2, f"Expected 2 fragments in 5LXM, got {len(frag_idx_lists)}"

    ri_orig = orig_mol.GetRingInfo()
    macro_atom_set = {a for r in ri_orig.AtomRings() if len(r) >= 9 for a in r}
    cp_frag_indices = None
    for flist in frag_idx_lists:
        if set(flist) & macro_atom_set:
            cp_frag_indices = list(flist)
            break
    assert cp_frag_indices is not None, "Could not locate cyclic-peptide fragment in 5LXM"
    keep_set = set(cp_frag_indices)

    # Map original atom index -> new atom index preserving order
    old_to_new: dict[int, int] = {}
    rw = Chem.RWMol()
    conf = Chem.Conformer()
    for old_idx in cp_frag_indices:
        at = orig_mol.GetAtomWithIdx(old_idx)
        new_at = Chem.Atom(at.GetAtomicNum())
        new_at.SetFormalCharge(at.GetFormalCharge())
        new_at.SetChiralTag(at.GetChiralTag())
        new_at.SetNoImplicit(at.GetNoImplicit())
        new_at.SetNumExplicitHs(at.GetNumExplicitHs())
        new_at.SetIsAromatic(at.GetIsAromatic())
        new_idx = rw.AddAtom(new_at)
        old_to_new[old_idx] = new_idx
        p = orig_conf.GetAtomPosition(old_idx)
        conf.SetAtomPosition(new_idx, (p.x, p.y, p.z))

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

    # Rebuild res_atoms keeping only atoms in keep_set (order preserved)
    new_res_atoms: list[Any] = []
    seq_list: list[str] = []
    ccd_set: set[str] = set()
    cur_idx = 0
    for r_ch, r_res, r_seq, r_names in cp0["res_atoms"]:
        kept_names = []
        for tok in r_names:
            if cur_idx in keep_set:
                kept_names.append(tok)
            cur_idx += 1
        if kept_names:
            new_res_atoms.append([r_ch, r_res, r_seq, kept_names])
            seq_list.append(r_res)
            ccd_set.add(r_res)

    n_heavy = mol.GetNumHeavyAtoms()
    assert n_heavy == 138, f"Expected 138 HA for 5LXM CP fragment, got {n_heavy}"
    assert sum(len(r[3]) for r in new_res_atoms) == n_heavy, "res_atoms count mismatch"

    ri = mol.GetRingInfo()
    atom_rings = ri.AtomRings()
    max_ring = max((len(r) for r in atom_rings), default=0)
    assert max_ring == 21, f"Expected 21-atom ring, got {max_ring}"
    macro_atoms = sorted({a + 1 for r in atom_rings if len(r) >= 9 for a in r})
    n_frags = len(Chem.GetMolFrags(mol))
    assert n_frags == 1, f"Expected 1 connected fragment, got {n_frags}"

    blens = []
    n_stretched = 0
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        p1, p2 = conf.GetAtomPosition(u), conf.GetAtomPosition(v)
        d = math.sqrt((p1.x - p2.x) ** 2 + (p1.y - p2.y) ** 2 + (p1.z - p2.z) ** 2)
        blens.append(d)
        if d > 2.25:
            n_stretched += 1

    ov_atoms = set()
    n_ov = 0
    for i in range(n_heavy):
        pi = conf.GetAtomPosition(i)
        for j in range(i + 1, n_heavy):
            pj = conf.GetAtomPosition(j)
            d = math.sqrt((pi.x - pj.x) ** 2 + (pi.y - pj.y) ** 2 + (pi.z - pj.z) ** 2)
            if d < 0.85:
                ov_atoms.add(i + 1)
                ov_atoms.add(j + 1)
                n_ov += 1

    mb = Chem.MolToMolBlock(mol, kekulize=True)
    assert Chem.MolFromMolBlock(mb, sanitize=True, removeHs=False) is not None
    smi = Chem.MolToSmiles(mol, isomericSmiles=True)
    csmi = Chem.MolToSmiles(mol, isomericSmiles=False)
    ik = MolToInchiKey(mol)
    mw = round(Descriptors.MolWt(mol), 2)
    seq_str = "-".join(seq_list)

    svg, a2d = generate_2d_svg_and_a2d(mb, macro_atoms, [], [])
    a2d = flatten_a2d(a2d)

    training_reason = (
        "Retains only the hydrocarbon-stapled cyclic-peptide fragment (D:THR28-D:NH244, 138 HA, 21-atom ring) "
        "because 5 internal residues (D:ASP23-D:ASP27; label_seq_id 18-22) are unmodeled in 5LXM, splitting "
        "Chain D from its N-terminal linear tail (D:SER6-D:LEU22, 134 HA). As a whole, Chain D is over 256 HA "
        "(272 modeled HA across 34 modeled residues + 5 unmodeled internal residues = 39 residues total) and "
        "is truncated due to missing residues — flagged bad for training."
    )

    # Update copy 0 with CP-only fragment + accurate auth_seq_id missing residues
    cp0["n_heavy"] = n_heavy
    cp0["mol_weight"] = mw
    cp0["max_ring_size"] = max_ring
    cp0["n_frags"] = n_frags
    cp0["smiles"] = smi
    cp0["conn_smiles"] = csmi
    cp0["inchikey"] = ik
    cp0["sequence"] = seq_str
    cp0["ccd_ids"] = sorted(ccd_set)
    cp0["mol_block"] = mb
    cp0["res_atoms"] = new_res_atoms
    cp0["ring_atoms"] = macro_atoms
    cp0["overlap_atoms"] = sorted(ov_atoms)
    cp0["n_overlaps"] = n_ov
    cp0["max_bond_len"] = round(max(blens), 2) if blens else 0.0
    cp0["n_stretched_bonds"] = n_stretched
    cp0["n_outliers"] = n_stretched
    cp0["missing_residues"] = [
        {"chain": "D", "asym": "B", "seq_id": "23", "comp": "ASP", "pos": "internal"},
        {"chain": "D", "asym": "B", "seq_id": "24", "comp": "ASP", "pos": "internal"},
        {"chain": "D", "asym": "B", "seq_id": "25", "comp": "GLU", "pos": "internal"},
        {"chain": "D", "asym": "B", "seq_id": "26", "comp": "GLY", "pos": "internal"},
        {"chain": "D", "asym": "B", "seq_id": "27", "comp": "ASP", "pos": "internal"},
    ]

    det["copies"] = [cp0]
    det["svg"] = svg
    det["a2d"] = a2d
    det["whole_over_256_ha"] = True
    det["whole_chain_modeled_ha"] = 272
    det["bad_for_training"] = True
    det["training_flags"] = {
        "0:1": {
            "label": "bad for training",
            "reason": training_reason,
        }
    }
    det["reason"] = (
        "Stapled cyclic-peptide fragment only (D:THR28-D:NH244, 138 HA, 21-atom ring); "
        "5 unmodeled internal residues (D:ASP23-D:ASP27) split Chain D (omitting N-terminal tail D:SER6-D:LEU22, 134 HA); "
        "whole Chain D is >256 HA (272 modeled HA + 5 unmodeled residues) — flagged bad for training."
    )
    det["extra_disclosures"] = [
        "Whole Chain >256 HA & Missing-Residue Fragmentation (Flagged Bad for Training): "
        "Deposited Chain D (39 residues total) is over 256 HA as a whole (272 modeled HA + 5 unmodeled internal residues "
        "D:ASP23, D:ASP24, D:GLU25, D:GLY26, D:ASP27 in _pdbx_unobs_or_zero_occ_residues). Because that 5-residue gap "
        "disconnects Chain D into two fragments, only the intact hydrocarbon-stapled cyclic-peptide fragment "
        "(D:THR28-D:NH244, 138 HA, 21-atom ring via MK8 37.CE-MK8 41.CE) is retained here; the disconnected linear "
        "N-terminal segment (D:SER6-D:LEU22, 134 HA) is omitted. Flagged bad for training."
    ]

    with open(dp, "w") as f:
        json.dump(det, f, separators=(",", ":"))

    # Update corpus_audit.json row for 5LXM
    ca_path = DATA_DIR / "corpus_audit.json"
    ca = json.load(open(ca_path))
    row = next(c for c in ca["candidates"] if c["pdb_id"] == "5LXM")
    row["n_heavy"] = n_heavy
    row["max_ring"] = max_ring
    row["n_frags"] = n_frags
    row["seq"] = seq_str
    row["has_missing_disclosure"] = True
    row["whole_over_256_ha"] = True
    row["whole_chain_modeled_ha"] = 272
    row["bad_for_training"] = True
    row["training_flag_label"] = "bad for training"
    row["training_flag_reason"] = training_reason
    row["reason"] = det["reason"]

    with open(ca_path, "w") as f:
        json.dump(ca, f, separators=(",", ":"))

    # Bump summary.json data_version
    sp = DATA_DIR / "summary.json"
    sd = json.load(open(sp))
    sd["data_version"] = "20261207-1608-5lxm-cp-frag"
    with open(sp, "w") as f:
        json.dump(sd, f, indent=2)

    print(
        f"5LXM UPDATED: HA={n_heavy} (whole chain 272 modeled HA + 5 unmodeled > 256 HA), "
        f"ring={max_ring}, frags={n_frags}, MW={mw}, IK={ik}, bad_for_training=True"
    )


if __name__ == "__main__":
    main()
