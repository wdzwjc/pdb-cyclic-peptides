#!/usr/bin/env python3
"""Move curator-rejected 6S5P & 1V4F to Historical Exclusions, reconstruct all 8
crystallographic-symmetry multi-chain cyclic peptides (6UGB, 6UF4, 6UF7, 6UDR,
6UF8, 6UF9, 1VWF, 6S0Y) directly from deposited mmCIF symmetry operators, and
document 5LXM's unmodeled internal loop (ASP23-ASP27).
"""

from __future__ import annotations

import json
import math
import sys
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Any

import gemmi
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.inchi import MolToInchiKey
from rdkit.Chem.MolStandardize import rdMolStandardize

UNCHARGER = rdMolStandardize.Uncharger()

BASE_DIR = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder")
SITE_DIR = BASE_DIR / "site"
DATA_DIR = SITE_DIR / "data"
CAND_DIR = DATA_DIR / "candidates"

sys.path.insert(0, str(BASE_DIR))
from build_candidates_2d3d_site import generate_2d_svg_and_a2d  # noqa: E402
from fix_multichain_metals import find_symmetry_metals_for_copy  # noqa: E402


def flatten_a2d(a2d: Any) -> list[float]:
    if a2d and isinstance(a2d[0], (list, tuple)):
        return [float(x) for pt in a2d for x in pt]
    return [float(x) for x in a2d]


def fetch_structure(pdb_id: str) -> tuple[gemmi.cif.Block, gemmi.Structure]:
    url = f"https://files.rcsb.org/download/{pdb_id}.cif"
    txt = urllib.request.urlopen(url, timeout=25).read().decode("utf-8", "replace")
    blk = gemmi.cif.read_string(txt).sole_block()
    st = gemmi.make_structure_from_block(blk)
    return blk, st


def find_atom_in_res_atoms(res_atoms: list[Any], ch: str, seq: str, atom_name: str) -> int:
    idx = 0
    for r_ch, _r_res, r_seq, names in res_atoms:
        for tok in names:
            nm = tok.split("@")[0]
            if r_ch == ch and str(r_seq) == str(seq) and nm == atom_name:
                return idx
            idx += 1
    raise ValueError(f"Atom not found: {ch}:{seq}.{atom_name}")


def build_multimer_copy_from_au(
    base_cp: dict[str, Any],
    st: gemmi.Structure,
    chain_transforms: list[tuple[str, str, Any]],
    extra_bonds: list[tuple[tuple[str, str, str], tuple[str, str, str]]],
    other_cp_by_chain: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Assemble a closed symmetry-expanded multi-chain cyclic peptide from AU copy MOL blocks.

    chain_transforms: list of (source_chain_in_au, new_label_chain, transform_fn(pos)->pos)
    extra_bonds: list of ((new_ch1, seq1, atom1), (new_ch2, seq2, atom2))
    """
    other_cp_by_chain = other_cp_by_chain or {}
    rw = Chem.RWMol()
    conf = Chem.Conformer()

    new_res_atoms: list[Any] = []
    new_auth_chains: list[str] = []
    new_asym_ids: list[str] = []
    seq_parts: list[str] = []
    ccd_set: set[str] = set()
    bfacs: list[float] = []
    occs: list[float] = []

    atom_offset = 0
    for src_ch, dst_ch, xform in chain_transforms:
        src_cp = other_cp_by_chain.get(src_ch, base_cp)
        mol_i = Chem.MolFromMolBlock(src_cp["mol_block"], sanitize=False, removeHs=False)
        conf_i = mol_i.GetConformer()
        n_i = mol_i.GetNumAtoms()

        for ai in range(n_i):
            at = mol_i.GetAtomWithIdx(ai)
            new_at = Chem.Atom(at.GetAtomicNum())
            new_at.SetFormalCharge(at.GetFormalCharge())
            new_at.SetChiralTag(at.GetChiralTag())
            new_at.SetNoImplicit(at.GetNoImplicit())
            new_at.SetNumExplicitHs(at.GetNumExplicitHs())
            new_at.SetIsAromatic(at.GetIsAromatic())
            new_idx = rw.AddAtom(new_at)
            p = conf_i.GetAtomPosition(ai)
            gp = xform(gemmi.Position(p.x, p.y, p.z))
            conf.SetAtomPosition(new_idx, (gp.x, gp.y, gp.z))

        for b in mol_i.GetBonds():
            rw.AddBond(atom_offset + b.GetBeginAtomIdx(), atom_offset + b.GetEndAtomIdx(), b.GetBondType())

        for _rch, rres, rseq, rnames in src_cp["res_atoms"]:
            new_res_atoms.append([dst_ch, rres, rseq, list(rnames)])
        new_auth_chains.append(dst_ch)
        for ay in (src_cp.get("asym_ids") or []):
            tag = ay if dst_ch == src_ch else f"{ay}#{dst_ch.split('#')[-1]}"
            if tag not in new_asym_ids:
                new_asym_ids.append(tag)
        if src_cp.get("sequence"):
            seq_parts.append(src_cp["sequence"])
        for cid in (src_cp.get("ccd_ids") or []):
            ccd_set.add(cid)
        if src_cp.get("mean_bfactor") is not None:
            bfacs.append(float(src_cp["mean_bfactor"]))
        if src_cp.get("mean_occupancy") is not None:
            occs.append(float(src_cp["mean_occupancy"]))

        atom_offset += n_i

    # Add inter-chain symmetry covalent bonds
    added_bond_dists = []
    for (c1, s1, a1), (c2, s2, a2) in extra_bonds:
        i1 = find_atom_in_res_atoms(new_res_atoms, c1, s1, a1)
        i2 = find_atom_in_res_atoms(new_res_atoms, c2, s2, a2)
        if rw.GetBondBetweenAtoms(i1, i2) is None:
            rw.AddBond(i1, i2, Chem.BondType.SINGLE)
        p1, p2 = conf.GetAtomPosition(i1), conf.GetAtomPosition(i2)
        d = math.sqrt((p1.x - p2.x) ** 2 + (p1.y - p2.y) ** 2 + (p1.z - p2.z) ** 2)
        added_bond_dists.append((f"{c1}:{s1}.{a1}-{c2}:{s2}.{a2}", round(d, 3)))

    mol = rw.GetMol()
    mol.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol)
    mol = UNCHARGER.uncharge(mol)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    conf = mol.GetConformer()

    ri = mol.GetRingInfo()
    atom_rings = ri.AtomRings()
    max_ring = max((len(r) for r in atom_rings), default=0)
    macro_atoms = sorted({a + 1 for r in atom_rings if len(r) >= 9 for a in r})
    n_frags = len(Chem.GetMolFrags(mol))
    n_heavy = mol.GetNumHeavyAtoms()

    blens = []
    n_stretched = 0
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        p1, p2 = conf.GetAtomPosition(u), conf.GetAtomPosition(v)
        d = math.sqrt((p1.x - p2.x) ** 2 + (p1.y - p2.y) ** 2 + (p1.z - p2.z) ** 2)
        blens.append(d)
        if d > 2.25:
            n_stretched += 1

    # Overlap check (< 0.85 A)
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
    assert Chem.MolFromMolBlock(mb, sanitize=True, removeHs=False) is not None, "Re-sanitizing MOL block failed"
    smi = Chem.MolToSmiles(mol, isomericSmiles=True)
    csmi = Chem.MolToSmiles(mol, isomericSmiles=False)
    try:
        ik = MolToInchiKey(mol)
    except Exception:
        ik = ""
    try:
        mw = round(Descriptors.MolWt(mol), 2)
    except Exception:
        mw = round(sum(a.GetMass() for a in mol.GetAtoms()), 2)

    svg, a2d = generate_2d_svg_and_a2d(mb, macro_atoms, [], [])
    a2d = flatten_a2d(a2d)

    return {
        "copy_obj": {
            "copy_idx": 0,
            "auth_chains": new_auth_chains,
            "asym_ids": new_asym_ids,
            "n_heavy": n_heavy,
            "mol_weight": mw,
            "max_ring_size": max_ring,
            "n_frags": n_frags,
            "smiles": smi,
            "conn_smiles": csmi,
            "inchikey": ik,
            "sequence": " / ".join(seq_parts),
            "ccd_ids": sorted(ccd_set),
            "mol_block": mb,
            "res_atoms": new_res_atoms,
            "ring_atoms": macro_atoms,
            "overlap_atoms": sorted(ov_atoms),
            "n_overlaps": n_ov,
            "max_bond_len": round(max(blens), 2) if blens else 0.0,
            "n_stretched_bonds": n_stretched,
            "n_outliers": n_stretched,
            "mean_bfactor": round(sum(bfacs) / len(bfacs), 2) if bfacs else base_cp.get("mean_bfactor"),
            "mean_occupancy": round(sum(occs) / len(occs), 3) if occs else 1.0,
            "metals": find_symmetry_metals_for_copy(st, mb, cutoff=2.85),
            "has_receptor": bool(base_cp.get("has_receptor", False)),
            "binding_partners": list(base_cp.get("binding_partners") or []),
            "partner_chains": dict(base_cp.get("partner_chains") or {}),
            "covalent_to_receptor": False,
            "missing_residues": [],
            "missing_heavy_atoms": list(base_cp.get("missing_heavy_atoms") or []),
            "symm_links": [],
            "symm_anchor_atoms": [],
            "covalent_to_receptor_links": [],
            "receptor_anchor_atoms": [],
            "non_bonded_close_contacts": [],
        },
        "svg": svg,
        "a2d": a2d,
        "added_bond_dists": added_bond_dists,
    }


def make_nearest_image_transform(st: gemmi.Structure, ch1: str, seq1: str, a1: str, ch2: str, seq2: str, a2: str):
    m0 = st[0]
    p1 = m0[ch1][seq1][0].find_atom(a1, "*").pos
    p2 = m0[ch2][seq2][0].find_atom(a2, "*").pos
    ni = st.cell.find_nearest_image(p1, p2)
    f_op = st.cell.images[ni.sym_idx - 1]
    shift = ni.pbc_shift

    def xform(pos: gemmi.Position) -> gemmi.Position:
        f = st.cell.fractionalize(pos)
        ft = f_op.apply(f)
        ft.x += shift[0]
        ft.y += shift[1]
        ft.z += shift[2]
        return st.cell.orthogonalize(ft)

    return xform, ni.dist()


def make_sym_op_transform(st: gemmi.Structure, triplet: str):
    op = gemmi.Op(triplet)

    def xform(pos: gemmi.Position) -> gemmi.Position:
        f = st.cell.fractionalize(pos)
        xyz = op.apply_to_xyz([f.x, f.y, f.z])
        return st.cell.orthogonalize(gemmi.Fractional(*xyz))

    return xform


def id_xform(pos: gemmi.Position) -> gemmi.Position:
    return pos


def main() -> None:
    ca_path = DATA_DIR / "corpus_audit.json"
    idx_path = DATA_DIR / "index.json"
    ca = json.load(open(ca_path))
    atlas = json.load(open(idx_path))
    atlas_by_ik = {g["ik"]: g for g in atlas if g.get("ik")}

    # 1. Move 6S5P and 1V4F to Historical Exclusions
    REJ_NEW = {"6S5P", "1V4F"}
    kept_active = []
    excls = ca["excluded_historical_matches"]
    moved = []
    for c in ca["candidates"]:
        if c["pdb_id"] in REJ_NEW:
            moved.append(c)
        else:
            kept_active.append(c)
    assert len(moved) == 2, f"Expected 2 rejected (6S5P, 1V4F), got {len(moved)}"

    for c in moved:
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
            "matched_historical_ids": ["CURATOR_REVIEW_27_REJECT"],
            "matched_historical_pdbs": [],
            "matched_commit": "2026-12-07",
            "match_evidence": f"Curator rejection in pdb_cp_candidate_reviews_27.json (2026-12-07; category={c['category']})",
            "exclusion_rationale": f"Curator rejected from Active Candidates (pdb_cp_candidate_reviews_27.json, 2026-12-07). {c.get('reason', '')} Preserved read-only with deposited 2D/3D coordinates.",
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

    # 2. Document 5LXM's 2-fragment unmodeled loop clearly
    dp_5lxm = CAND_DIR / "5LXM.json"
    d5 = json.load(open(dp_5lxm))
    note_5lxm = (
        "Verified Missing-Residue Disconnection: Chain D (44 residues) has 5 unmodeled internal residues "
        "(D:ASP23, D:ASP24, D:GLU25, D:GLY26, D:ASP27 in _pdbx_unobs_or_zero_occ_residues), splitting Chain D "
        "into Fragment 1 (linear N-terminal tail SER6-LEU22, 134 HA) and Fragment 2 (complete hydrocarbon-stapled "
        "cyclic peptide THR28-NH244, 138 HA, 21-atom ring via MK8 37.CE-MK8 41.CE). Deposited coordinates are preserved faithfully."
    )
    if note_5lxm not in (d5.get("extra_disclosures") or []):
        d5["extra_disclosures"] = list(d5.get("extra_disclosures") or []) + [note_5lxm]
        with open(dp_5lxm, "w") as f:
            json.dump(d5, f, separators=(",", ":"))

    # 3. Reconstruct all 8 crystallographic-symmetry multi-chain cyclic peptides!
    # Specs define how each independent assembly copy is built from the deposited AU copies.
    SYMM_SPECS: dict[str, list[dict[str, Any]]] = {
        "6UGB": [
            {
                "src_copy_idx": 0, "src_ch": "A",
                "nearest_image_c3": ("A", "1", "N", "A", "3", "C"),
                "bonds": [(("A", "1", "N"), ("A#2", "3", "C")), (("A#2", "1", "N"), ("A#3", "3", "C")), (("A#3", "1", "N"), ("A", "3", "C"))],
                "note": "C3-symmetric 3-chain cyclic peptide (Baby Basil, 9 residues, 27-atom macrocycle) reconstructed from AU Chain A via crystallographic C3 symmetry ops (author_defined_assembly 1; all 3 peptide bonds = 1.339 Å).",
            },
            {
                "src_copy_idx": 1, "src_ch": "B",
                "nearest_image_c3": ("B", "1", "N", "B", "3", "C"),
                "bonds": [(("B", "1", "N"), ("B#2", "3", "C")), (("B#2", "1", "N"), ("B#3", "3", "C")), (("B#3", "1", "N"), ("B", "3", "C"))],
                "note": "C3-symmetric 3-chain cyclic peptide (Assembly 2, AU Chain B).",
            },
        ],
        "6UF4": [
            {
                "src_copy_idx": 0, "src_ch": "A",
                "nearest_image": ("A", "1", "N", "A", "5", "C"),
                "dst_ch2": "A#2",
                "bonds": [(("A", "1", "N"), ("A#2", "5", "C")), (("A#2", "1", "N"), ("A", "5", "C"))],
                "note": "S2-symmetric 2-chain cyclic peptide (Pugsley crystal form 2, 10 residues, 30-atom macrocycle) reconstructed from AU Chain A via crystallographic inversion op (author_defined_assembly 1; both peptide bonds = 1.359 Å). Matches confirmed atlas CP00868 (6UDZ crystal form 1).",
            },
            {
                "src_copy_idx": 1, "src_ch": "B",
                "nearest_image": ("B", "1", "N", "B", "5", "C"),
                "dst_ch2": "B#2",
                "bonds": [(("B", "1", "N"), ("B#2", "5", "C")), (("B#2", "1", "N"), ("B", "5", "C"))],
                "note": "S2-symmetric 2-chain cyclic peptide (Assembly 2, AU Chain B).",
            },
        ],
        "6UF7": [
            {
                "src_copy_idx": 0, "src_ch": "A",
                "transforms": [("A", "A", "x,y,z"), ("A", "A#2", "-x+1,-y+1,-z+1")],
                "bonds": [(("A", "1", "N"), ("A#2", "5", "C")), (("A#2", "1", "N"), ("A", "5", "C"))],
                "note": "S2-symmetric 2-chain cyclic peptide (Uncle Fester, 10 residues, 30-atom macrocycle) reconstructed from AU Chain A via inversion op (-x+1,-y+1,-z+1; author_defined_assembly 1; both peptide bonds = 1.334 Å).",
            },
        ],
        "6UDR": [
            {
                "src_copy_idx": 0, "src_ch": "A",
                "transforms": [("A", "A", "x,y,z"), ("A", "A#2", "-x,-y,-z")],
                "bonds": [(("A", "1", "N"), ("A#2", "5", "C")), (("A#2", "1", "N"), ("A", "5", "C"))],
                "note": "S2-symmetric 2-chain cyclic peptide (Lurch crystal form 1, 10 residues, 30-atom macrocycle) reconstructed from AU Chain A via inversion op (-x,-y,-z; author_defined_assembly 1; both peptide bonds = 1.329 Å). Matches confirmed atlas CP00968 (6UDW crystal form 2).",
            },
        ],
        "6UF8": [
            {
                "src_copy_idx": 0, "src_ch": "A",
                "transforms": [("A", "A", "x,y,z"), ("A", "A#2", "-x+2/3,-y+1/3,-z+1/3")],
                "bonds": [(("A", "1", "N"), ("A#2", "6", "C")), (("A#2", "1", "N"), ("A", "6", "C"))],
                "note": "S2-symmetric 2-chain cyclic peptide (London Bridge, 12 residues, 36-atom macrocycle) reconstructed from AU Chain A via inversion op (-x+2/3,-y+1/3,-z+1/3; author_defined_assembly 1; both peptide bonds = 1.339 Å).",
            },
        ],
        "6UF9": [
            {
                "src_copy_idx": 0, "src_ch": "A",
                "transforms": [("A", "A", "x,y,z"), ("A", "A#2", "-x,-y,z")],
                "bonds": [(("A", "1", "N"), ("A#2", "12", "C")), (("A#2", "1", "N"), ("A", "12", "C"))],
                "note": "S4-symmetric 2-chain cyclic peptide (Tim apo form, 24 residues, 72-atom macrocycle) reconstructed from AU Chain A via 2-fold op (-x,-y,z; author_and_software_defined_assembly 1; both peptide bonds = 1.345 Å). Matches confirmed atlas CP02298 (6UFA Zn-bound form).",
            },
        ],
        "1VWF": [
            {
                "src_copy_idx": 0, "src_ch": "P",
                "nearest_image": ("P", "1", "SG", "P", "8", "SG"),
                "dst_ch2": "P#2",
                "bonds": [(("P", "1", "SG"), ("P#2", "8", "SG")), (("P#2", "1", "SG"), ("P", "8", "SG"))],
                "note": "2-chain disulfide-swapped cyclic dimer of AC-CHPQGPPC-NH2 (120 HA, 52-atom macrocycle) reconstructed from AU Chain P via crystallographic 2-fold op from _struct_conn disulf1 (both inter-chain CYS1.SG-CYS8.SG bonds = 2.593 Å).",
            },
        ],
        "6S0Y": [
            {
                "src_copy_idx": 0, "src_ch": "C", "src_ch2": "D",
                "nearest_image": ("C", "17", "SG", "D", "17", "SG"),
                "dst_ch2": "D#2",
                "bonds": [(("C", "17", "SG"), ("D#2", "17", "SG")), (("C", "19", "SG"), ("D#2", "19", "SG"))],
                "note": "2-chain parallel doubly-disulfide-bridged influenza M2e cyclic dimer (223 HA, 22-atom disulfide ring via C:CYS17-D#2:CYS17 1.994 Å and C:CYS19-D#2:CYS19 2.693 Å) reconstructed from AU Chains C & D via _struct_conn disulf5/disulf6 symmetry operator.",
            },
        ],
    }

    cand_by_pdb = {c["pdb_id"]: c for c in kept_active}

    for pid, copy_specs in SYMM_SPECS.items():
        blk, st = fetch_structure(pid)
        dp = CAND_DIR / f"{pid}.json"
        det = json.load(open(dp))
        orig_copies = det["copies"]
        cp_by_chain = {cp["auth_chains"][0]: cp for cp in orig_copies if cp.get("auth_chains")}

        new_copies = []
        def_svg, def_a2d = None, None
        primary_note = copy_specs[0]["note"]
        primary_dists = []

        for ci, spec in enumerate(copy_specs):
            base_cp = orig_copies[spec["src_copy_idx"]]
            if "nearest_image_c3" in spec:
                c1, s1, a1, c2, s2, a2 = spec["nearest_image_c3"]
                xf2, _ = make_nearest_image_transform(st, c1, s1, a1, c2, s2, a2)
                xf3 = lambda pos, f=xf2: f(f(pos))
                sc = spec["src_ch"]
                xforms = [(sc, sc, id_xform), (sc, f"{sc}#2", xf2), (sc, f"{sc}#3", xf3)]
            elif "nearest_image" in spec:
                c1, s1, a1, c2, s2, a2 = spec["nearest_image"]
                xf2, _ = make_nearest_image_transform(st, c1, s1, a1, c2, s2, a2)
                src2 = spec.get("src_ch2", spec["src_ch"])
                xforms = [(spec["src_ch"], spec["src_ch"], id_xform), (src2, spec["dst_ch2"], xf2)]
            else:
                xforms = [
                    (sch, dch, id_xform if trip == "x,y,z" else make_sym_op_transform(st, trip))
                    for sch, dch, trip in spec["transforms"]
                ]

            res = build_multimer_copy_from_au(base_cp, st, xforms, spec["bonds"], cp_by_chain)
            cp_obj = res["copy_obj"]
            cp_obj["copy_idx"] = ci
            # Verify all inter-chain bonds are physically real (< 2.8 A)!
            for bname, bdist in res["added_bond_dists"]:
                assert bdist < 2.8, f"{pid} copy {ci}: bogus symmetry bond {bname} dist={bdist} A"
            assert cp_obj["n_frags"] == 1, f"{pid} copy {ci}: expected 1 connected fragment, got {cp_obj['n_frags']}"
            assert cp_obj["max_ring_size"] >= 18, f"{pid} copy {ci}: expected macrocycle >=18, got {cp_obj['max_ring_size']}"

            if ci == 0:
                def_svg, def_a2d = res["svg"], res["a2d"]
                primary_dists = res["added_bond_dists"]
            else:
                cp_obj["svg"] = res["svg"]
                cp_obj["a2d"] = res["a2d"]
            new_copies.append(cp_obj)

        det["copies"] = new_copies
        det["default_copy_idx"] = 0
        det["n_copies"] = len(new_copies)
        det["svg"] = def_svg
        det["a2d"] = def_a2d
        ex_disc = [d for d in (det.get("extra_disclosures") or []) if "Symmetry-Expanded Multi-Chain" not in d]
        ex_disc.append(f"Symmetry-Expanded Multi-Chain Cyclic Peptide Reconstruction: {primary_note}")
        det["extra_disclosures"] = ex_disc

        # Check exact InChIKey match in confirmed atlas!
        ik0 = new_copies[0]["inchikey"]
        atlas_rel = list(det.get("atlas_related") or [])
        if ik0 and ik0 in atlas_by_ik:
            g = atlas_by_ik[ik0]
            atlas_rel = [ar for ar in atlas_rel if ar.get("gid") != g["id"]]
            atlas_rel.insert(0, {
                "gid": g["id"],
                "pdbs": g.get("pdbs", [])[:4],
                "name": g.get("n", ""),
                "match_type": "exact_2d_graph_in_confirmed_atlas",
                "score": 1.0,
            })
        det["atlas_related"] = atlas_rel

        with open(dp, "w") as f:
            json.dump(det, f, separators=(",", ":"))

        # Update corpus_audit candidate row
        c0 = new_copies[0]
        row = cand_by_pdb[pid]
        row["chain"] = ",".join(c0["auth_chains"])
        row["asym"] = ",".join(c0["asym_ids"])
        row["n_heavy"] = c0["n_heavy"]
        row["max_ring"] = c0["max_ring_size"]
        row["n_frags"] = c0["n_frags"]
        row["n_copies"] = len(new_copies)
        row["seq"] = c0["sequence"]
        row["has_symm_links"] = False
        row["atlas_related"] = atlas_rel
        row["reason"] = f"[Symmetry-reconstructed {len(c0['auth_chains'])}-chain cyclic peptide: {c0['n_heavy']} HA, {c0['max_ring_size']}-atom ring] " + primary_note

        atlas_hit_str = f" == ATLAS {atlas_by_ik[ik0]['id']} ({atlas_by_ik[ik0]['all_pdbs']})" if ik0 in atlas_by_ik else ""
        print(
            f"RECONSTRUCTED {pid}: copies={len(new_copies)}, chains={c0['auth_chains']}, HA={c0['n_heavy']}, "
            f"ring={c0['max_ring_size']}, frags={c0['n_frags']}, bonds={primary_dists}, IK={ik0}{atlas_hit_str}"
        )

    # Save updated corpus_audit.json & summary.json
    ca["candidates"] = kept_active
    ca["excluded_historical_matches"] = excls
    rec = ca["reconciliation"]
    rec["active_reviewable_count"] = len(kept_active)
    rec["excluded_previously_removed_count"] = len(excls)
    rec["reconstructed_symmetry_multimers"] = sorted(SYMM_SPECS.keys())
    ca["summary"]["candidate_count"] = len(kept_active)
    ca["summary"]["candidate_by_category"] = dict(Counter(c["category"] for c in kept_active))
    ca["summary"]["candidate_by_priority"] = dict(Counter(c["priority"] for c in kept_active))
    with open(ca_path, "w") as f:
        json.dump(ca, f, separators=(",", ":"))

    sp = DATA_DIR / "summary.json"
    sd = json.load(open(sp))
    sd["data_version"] = "20261207-1552-symm-cp-fix"
    with open(sp, "w") as f:
        json.dump(sd, f, indent=2)

    print(
        f"\nALL DONE: active={len(kept_active)}, quarantined={len(ca['quarantined_ambiguous'])}, "
        f"excluded={len(excls)}, merged={len(ca['merged_into_atlas'])} "
        f"(total={len(kept_active)+len(ca['quarantined_ambiguous'])+len(excls)+len(ca['merged_into_atlas'])})"
    )


if __name__ == "__main__":
    main()
