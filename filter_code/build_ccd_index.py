#!/usr/bin/env python3
"""Build a fast lookup index from the wwPDB Chemical Component Dictionary (components.cif.gz).

Extracts intra-monomer heavy-atom elements, formal charges, covalent bonds/bond orders,
monomer types (peptide-linking, nucleic, saccharide, non-polymer), and pre-computes
ring/amide properties for standalone non-polymer macrocycles.
"""

from __future__ import annotations

import argparse
import pickle
import sys
import time
from pathlib import Path

import gemmi
import networkx as nx
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

CANONICAL_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS",
    "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
}

BOND_ORDER_MAP = {
    "SING": 1,
    "DOUB": 2,
    "TRIP": 3,
    "QUAD": 4,
    "AROM": 12,  # Chem.BondType.AROMATIC
}

RDKIT_BOND_TYPE = {
    1: Chem.BondType.SINGLE,
    2: Chem.BondType.DOUBLE,
    3: Chem.BondType.TRIPLE,
    4: Chem.BondType.QUADRUPLE,
    12: Chem.BondType.AROMATIC,
}

WATER_IDS = {"HOH", "DOD", "WAT", "H2O"}


def clean_val(val: str | None) -> str:
    if val is None:
        return ""
    s = gemmi.cif.as_string(val).strip()
    if s in (".", "?"):
        return ""
    return s


def parse_charge(val: str | None) -> int:
    s = clean_val(val)
    if not s:
        return 0
    try:
        return int(float(s))
    except ValueError:
        return 0


def compute_ccd_ring_summary(
    atoms: dict[str, tuple[str, int]],
    bonds: list[tuple[str, str, int, bool]],
) -> tuple[int, int]:
    """Return (max_mcb_ring, has_any_ring_ge9) for a standalone CCD monomer."""
    n_heavy = len(atoms)
    if n_heavy < 9 or n_heavy > 256 or len(bonds) < 9:
        return 0, 0
    g = nx.Graph()
    for a in atoms:
        g.add_node(a)
    for a1, a2, _, _ in bonds:
        if a1 in atoms and a2 in atoms and a1 != a2:
            g.add_edge(a1, a2)
    core = nx.k_core(g, k=2)
    if core.number_of_nodes() < 9:
        return 0, 0
    cyclomatic = core.number_of_edges() - core.number_of_nodes() + nx.number_connected_components(core)
    if cyclomatic > 45:
        # Dense cage / fullerene / cluster — use fast C++ RDKit SymmSSSR
        nodes = list(core.nodes())
        idx_map = {n: i for i, n in enumerate(nodes)}
        rw = Chem.RWMol()
        for _ in nodes:
            rw.AddAtom(Chem.Atom(6))
        for u, v in core.edges():
            rw.AddBond(idx_map[u], idx_map[v], Chem.BondType.SINGLE)
        mcb = [list(r) for r in Chem.GetSymmSSSR(rw.GetMol())]
    else:
        mcb = nx.minimum_cycle_basis(core)
    if not mcb:
        return 0, 0
    max_ring = max(len(c) for c in mcb)
    big_cycles = [c for c in mcb if len(c) >= 7]
    bridged_ge12 = 0
    if max_ring < 12 and len(big_cycles) >= 2:
        union_nodes = set().union(*big_cycles)
        if len(union_nodes) >= 12:
            bridged_ge12 = 1
    return max_ring, int(max_ring >= 9 or bridged_ge12 == 1)


def build_index(ccd_path: Path, out_path: Path) -> None:
    t0 = time.time()
    print(f"Reading CCD from {ccd_path} ...", flush=True)
    doc = gemmi.cif.read(str(ccd_path))
    print(f"Parsed {len(doc)} CCD blocks in {time.time() - t0:.1f}s", flush=True)

    index: dict[str, dict] = {}
    n_macro_nonpoly = 0
    n_peptide_monomers = 0

    for block in doc:
        comp_id = clean_val(block.find_value("_chem_comp.id")) or block.name
        comp_id = comp_id.upper()
        if comp_id in WATER_IDS:
            continue

        comp_type = clean_val(block.find_value("_chem_comp.type")).upper()
        comp_name = clean_val(block.find_value("_chem_comp.name"))

        # Heavy atoms only
        atoms: dict[str, tuple[str, int]] = {}
        atom_table = block.find(
            "_chem_comp_atom.",
            ["atom_id", "type_symbol", "charge"],
        )
        for row in atom_table:
            el = clean_val(row[1]).upper()
            if el in ("H", "D", "T", ""):
                continue
            aid = clean_val(row[0])
            chg = parse_charge(row[2])
            # Normalize element capitalization (e.g. CL -> Cl, FE -> Fe)
            el_norm = el[0] + el[1:].lower() if len(el) > 1 else el
            atoms[aid] = (el_norm, chg)

        bonds: list[tuple[str, str, int, bool]] = []
        bond_table = block.find(
            "_chem_comp_bond.",
            ["atom_id_1", "atom_id_2", "value_order", "pdbx_aromatic_flag"],
        )
        for row in bond_table:
            a1 = clean_val(row[0])
            a2 = clean_val(row[1])
            if a1 not in atoms or a2 not in atoms or a1 == a2:
                continue
            order_str = clean_val(row[2]).upper()
            arom = clean_val(row[3]).upper() == "Y"
            order = BOND_ORDER_MAP.get(order_str, 1)
            if arom and order == 1:
                # Keep kekulized order from value_order when SING/DOUB is given,
                # flag aromatic separately for fallback handling
                pass
            bonds.append((a1, a2, order, arom))

        is_peptide = "PEPTIDE" in comp_type
        is_nucleic = ("DNA" in comp_type or "RNA" in comp_type) and not is_peptide
        is_saccharide = "SACCHARIDE" in comp_type
        is_canonical_aa = comp_id in CANONICAL_AA

        max_mcb_ring, has_ring_ge9 = compute_ccd_ring_summary(atoms, bonds)
        if is_peptide:
            n_peptide_monomers += 1
        if not is_peptide and max_mcb_ring >= 12:
            n_macro_nonpoly += 1

        index[comp_id] = {
            "name": comp_name,
            "type": comp_type,
            "atoms": atoms,
            "bonds": bonds,
            "n_heavy": len(atoms),
            "is_peptide": is_peptide,
            "is_nucleic": is_nucleic,
            "is_saccharide": is_saccharide,
            "is_canonical_aa": is_canonical_aa,
            "max_mcb_ring": max_mcb_ring,
            "has_ring_ge9": bool(has_ring_ge9),
        }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "wb") as f:
        pickle.dump(index, f, protocol=pickle.HIGHEST_PROTOCOL)

    elapsed = time.time() - t0
    print(
        f"Saved {len(index)} CCD entries to {out_path} in {elapsed:.1f}s "
        f"(peptide_monomers={n_peptide_monomers}, nonpoly_ring>=12={n_macro_nonpoly})",
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Build wwPDB CCD lookup pickle.")
    parser.add_argument("--ccd", type=Path, required=True, help="Path to components.cif.gz")
    parser.add_argument("--out", type=Path, required=True, help="Output pickle path")
    args = parser.parse_args()
    build_index(args.ccd, args.out)


if __name__ == "__main__":
    main()
