#!/usr/bin/env python3
"""High-recall Cyclic Peptide (CP) & Macrocyclic Peptide detector for PDB mmCIF files.

Follows Vilya's operational definitions (Vilya-1 arXiv:2607.09998; Vilya-2 / Riptides
arXiv:2607.25156) while adding a tiered confidence classification (`high` vs `low`)
so that no true cyclic peptide (<= 256 heavy atoms) is missed.

Key capabilities:
  - Builds exact all-atom molecular graphs from PDB mmCIF Model 1 coordinates using
    wwPDB Chemical Component Dictionary (CCD) bond orders/charges + polymer peptide
    bonds + `_struct_conn` (`covale`/`disulf`) + strict 3D covalent-distance fallback.
  - Merges covalently linked small chains (e.g., peptide + chemical staple/linker like
    TBMB/TATA, peptide + N/C caps, disulfide-bridged multi-chain peptide dimers) while
    isolating ligands covalently attached to large receptor proteins (> 256 heavy atoms).
  - Classifies cyclic peptides into `high` confidence and `low` (borderline) confidence
    with explicit reason tags and cyclization annotations.
  - Canonicalizes the 2D molecular graph (uncharged canonical isomeric SMILES +
    connectivity-only SMILES + InChIKey) and exports 3D V2000 MOL blocks directly from
    the experimental PDB coordinates.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import gemmi
import networkx as nx
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

MAX_HEAVY_ATOMS = 256
MIN_HEAVY_ATOMS = 12  # cyclo-(Gly-Gly-Gly) = 12 heavy atoms

WATER_IDS = {"HOH", "DOD", "WAT", "H2O"}

CANONICAL_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS",
    "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
}

PEPTIDE_POLY_TYPES = {
    "polypeptide(L)",
    "polypeptide(D)",
    "cyclic-pseudo-peptide",
    "peptide nucleic acid",
}

NUCLEIC_POLY_TYPES = {
    "polydeoxyribonucleotide",
    "polyribonucleotide",
    "polydeoxyribonucleotide/polyribonucleotide hybrid",
}

# Approximate covalent radii (Angstroms) for fallback 3D bond detection
COV_RADIUS = {
    "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "SE": 1.20, "Se": 1.20,
    "P": 1.07, "F": 0.57, "Cl": 1.02, "Br": 1.20, "I": 1.39, "B": 0.84,
    "Si": 1.11,
}

# Maximum neutral valence guard when adding 3D distance fallback bonds
MAX_VALENCE = {
    "C": 4, "N": 4, "O": 2, "S": 6, "Se": 6, "P": 5,
    "F": 1, "Cl": 1, "Br": 1, "I": 1, "B": 4, "Si": 4,
}

RDKIT_BOND_TYPE = {
    1: Chem.BondType.SINGLE,
    2: Chem.BondType.DOUBLE,
    3: Chem.BondType.TRIPLE,
    4: Chem.BondType.QUADRUPLE,
    12: Chem.BondType.AROMATIC,
}

# Precompiled SMARTS patterns for chemical classification
SMARTS_INTERNAL_AMIDE = Chem.MolFromSmarts("[#6][CX3](=[OX1])[NX3;!H2][#6]")
SMARTS_ANY_AMIDE = Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")
SMARTS_THIOAMIDE = Chem.MolFromSmarts("[CX3](=[SX1])[NX3]")
SMARTS_INTERNAL_ESTER = Chem.MolFromSmarts("[#6][CX3](=[OX1])[OX2][#6]")
SMARTS_ANY_ESTER = Chem.MolFromSmarts("[CX3](=[OX1])[OX2]")
SMARTS_AA_ALPHA = Chem.MolFromSmarts("[NX3][CX4][CX3](=[OX1])")
SMARTS_AA_DEHYDRO = Chem.MolFromSmarts("[NX3][CX3]=[CX3][CX3](=[OX1])")
SMARTS_AA_BETA = Chem.MolFromSmarts("[NX3][CX4][CX4][CX3](=[OX1])")
SMARTS_SULFONAMIDE = Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])[NX3]")
SMARTS_UREA = Chem.MolFromSmarts("[NX3][CX3](=[OX1])[NX3]")
SMARTS_AZOLE = Chem.MolFromSmarts("[c,C]1[n,N][c,C][c,C][o,s,O,S]1")
SMARTS_TRIAZOLE = Chem.MolFromSmarts("c1nnnc1")
SMARTS_PHOSPHODIESTER = Chem.MolFromSmarts("[OX2][PX4](=[OX1])[OX2]")
SMARTS_PYRANOSE = Chem.MolFromSmarts("[CX4]1[OX2][CX4]([OX2])[CX4][CX4][CX4]1")
SMARTS_PYRROLE_LIKE = Chem.MolFromSmarts("[#7;r5]1[#6;r5][#6;r5][#6;r5][#6;r5]1")
SMARTS_GLYCOLURIL = Chem.MolFromSmarts("[#7]1[#6](=[OX1])[#7][#6]2[#6]1[#7][#6](=[OX1])[#7]2")

_UNCHARGER = rdMolStandardize.Uncharger()


def _clean_cif_str(val: str | None) -> str:
    if val is None:
        return ""
    s = gemmi.cif.as_string(val).strip()
    return "" if s in (".", "?") else s


def _norm_element(el: str) -> str:
    el = el.strip()
    if not el:
        return "C"
    if len(el) == 1:
        return el.upper()
    return el[0].upper() + el[1:].lower()


@dataclass
class AtomRec:
    idx: int
    asym_id: str
    auth_asym_id: str
    seq_key: str
    seq_num: int
    comp_id: str
    atom_name: str
    element: str
    charge: int
    x: float
    y: float
    z: float
    bfactor: float
    occ: float = 1.0
    auth_seq: str = ""
    altloc: str = ""


@dataclass
class SubchainInfo:
    asym_id: str
    auth_asym_id: str
    entity_id: str
    entity_type: str
    poly_type: str
    entity_desc: str
    residues: list[dict[str, Any]] = field(default_factory=list)
    n_heavy: int = 0
    coords: np.ndarray | None = None
    bbox_min: np.ndarray | None = None
    bbox_max: np.ndarray | None = None
    is_peptide_chain: bool = False
    is_nucleic_chain: bool = False
    has_macro_ccd: bool = False
    has_unknown_ccd: bool = False
    n_peptide_res: int = 0
    alt_set: set[str] = field(default_factory=set)
    has_shared_alt: bool = True


def _extract_pdb_metadata(block: gemmi.cif.Block, pdb_id: str) -> dict[str, Any]:
    title = _clean_cif_str(block.find_value("_struct.title"))

    # Release date: earliest revision date, fallback to deposition date
    rev_dates = [
        _clean_cif_str(v)
        for v in block.find_values("_pdbx_audit_revision_history.revision_date")
    ]
    rev_dates = [d for d in rev_dates if len(d) >= 10]
    if rev_dates:
        release_date = min(rev_dates)[:10]
    else:
        release_date = _clean_cif_str(
            block.find_value("_pdbx_database_status.recvd_initial_deposition_date")
        )[:10]

    methods = [
        _clean_cif_str(v) for v in block.find_values("_exptl.method")
    ]
    method = "; ".join(m for m in methods if m) or "UNKNOWN"

    resolution = None
    for tag in (
        "_refine.ls_d_res_high",
        "_em_3d_reconstruction.resolution",
        "_reflns.d_resolution_high",
    ):
        val = _clean_cif_str(block.find_value(tag))
        if val:
            try:
                resolution = round(float(val), 2)
                break
            except ValueError:
                pass

    return {
        "pdb_id": pdb_id.upper(),
        "title": title,
        "release_date": release_date,
        "method": method,
        "resolution": resolution,
    }


def _parse_entities_and_conns(block: gemmi.cif.Block):
    entity_type: dict[str, str] = {}
    entity_desc: dict[str, str] = {}
    for row in block.find("_entity.", ["id", "type", "?pdbx_description"]):
        eid = _clean_cif_str(row[0])
        entity_type[eid] = _clean_cif_str(row[1]).lower()
        entity_desc[eid] = _clean_cif_str(row[2]) if row.has(2) else ""

    poly_type: dict[str, str] = {}
    for row in block.find("_entity_poly.", ["entity_id", "type"]):
        poly_type[_clean_cif_str(row[0])] = _clean_cif_str(row[1])

    asym_to_entity: dict[str, str] = {}
    for row in block.find("_struct_asym.", ["id", "entity_id"]):
        asym_to_entity[_clean_cif_str(row[0])] = _clean_cif_str(row[1])

    # Explicit covalent / disulfide bonds (intra-ASU only)
    struct_conns: list[dict[str, str]] = []
    conn_table = block.find(
        "_struct_conn.",
        [
            "conn_type_id",
            "ptnr1_label_asym_id",
            "ptnr1_label_seq_id",
            "ptnr1_label_comp_id",
            "ptnr1_label_atom_id",
            "?ptnr1_symmetry",
            "ptnr2_label_asym_id",
            "ptnr2_label_seq_id",
            "ptnr2_label_comp_id",
            "ptnr2_label_atom_id",
            "?ptnr2_symmetry",
            "?ptnr1_auth_asym_id",
            "?ptnr1_auth_seq_id",
            "?ptnr2_auth_asym_id",
            "?ptnr2_auth_seq_id",
            "?pdbx_ptnr1_label_alt_id",
            "?pdbx_ptnr2_label_alt_id",
        ],
    )
    for row in conn_table:
        ctype = _clean_cif_str(row[0]).lower()
        if ctype not in ("covale", "disulf", "metalc"):
            continue
        sym1 = _clean_cif_str(row[5]) if row.has(5) else "1_555"
        sym2 = _clean_cif_str(row[10]) if row.has(10) else "1_555"
        if sym1 not in ("", "1_555") or sym2 not in ("", "1_555"):
            continue
        struct_conns.append(
            {
                "type": ctype,
                "a1": _clean_cif_str(row[1]),
                "s1": _clean_cif_str(row[2]),
                "c1": _clean_cif_str(row[3]).upper(),
                "at1": _clean_cif_str(row[4]),
                "a2": _clean_cif_str(row[6]),
                "s2": _clean_cif_str(row[7]),
                "c2": _clean_cif_str(row[8]).upper(),
                "at2": _clean_cif_str(row[9]),
                "auth_a1": _clean_cif_str(row[11]) if row.has(11) else "",
                "auth_s1": _clean_cif_str(row[12]) if row.has(12) else "",
                "auth_a2": _clean_cif_str(row[13]) if row.has(13) else "",
                "auth_s2": _clean_cif_str(row[14]) if row.has(14) else "",
                "alt1": _clean_cif_str(row[15]) if row.has(15) else "",
                "alt2": _clean_cif_str(row[16]) if row.has(16) else "",
            }
        )

    return entity_type, entity_desc, poly_type, asym_to_entity, struct_conns


def _choose_subchain_primary_altloc(sc: gemmi.ResidueSpan) -> str:
    """Choose a single consistent primary non-empty altloc across an entire subchain
    so we never mix altloc 'A' on one half of a chain with antiparallel altloc 'B' on the other.
    """
    alt_occ_sum: dict[str, float] = {}
    alt_counts: dict[str, int] = {}
    for res in sc:
        for atom in res:
            if atom.element.is_hydrogen:
                continue
            alt = atom.altloc if atom.altloc not in ("\x00", " ") else ""
            if alt:
                alt_occ_sum[alt] = alt_occ_sum.get(alt, 0.0) + float(atom.occ)
                alt_counts[alt] = alt_counts.get(alt, 0) + 1
    if not alt_occ_sum:
        return ""
    # Prefer highest total occupancy across the whole subchain; tie-break alphabetically ('A' before 'B')
    return min(alt_occ_sum.keys(), key=lambda a: (-round(alt_occ_sum[a], 2), -alt_counts[a], a))


def _deduplicate_microheterogeneity(sc: gemmi.ResidueSpan, primary_alt: str) -> list[gemmi.Residue]:
    """When multiple residues share the same label_seq (microheterogeneity, e.g. TYR/TRP at seq 11
    or N2C/NCY in echinomycin), keep only one primary residue per label_seq.
    """
    out: list[gemmi.Residue] = []
    by_seq: dict[int, list[gemmi.Residue]] = {}
    seq_order: list[int | None] = []
    none_res: list[gemmi.Residue] = []
    for res in sc:
        if res.label_seq is None:
            none_res.append(res)
            seq_order.append(None)
        else:
            if res.label_seq not in by_seq:
                by_seq[res.label_seq] = []
                seq_order.append(res.label_seq)
            by_seq[res.label_seq].append(res)

    def _res_score(r: gemmi.Residue) -> tuple:
        alts = {a.altloc if a.altloc not in ("\x00", " ") else "" for a in r if not a.element.is_hydrogen}
        matches_primary = 0 if (primary_alt and primary_alt in alts) or ("" in alts) else 1
        occ_sum = sum(float(a.occ) for a in r if not a.element.is_hydrogen)
        min_alt = min(alts) if alts else ""
        return (matches_primary, -round(occ_sum, 3), min_alt)

    none_iter = iter(none_res)
    for key in seq_order:
        if key is None:
            out.append(next(none_iter))
        else:
            cands = by_seq[key]
            if len(cands) == 1:
                out.append(cands[0])
            else:
                out.append(min(cands, key=_res_score))
    return out


def _select_primary_atoms(
    res: gemmi.Residue,
    primary_alt: str = "",
    primary_alt_coords: np.ndarray | None = None,
) -> list[gemmi.Atom]:
    """Select one primary conformer per heavy atom name using the chain-consistent primary_alt.

    If a chain has a chosen primary_alt (e.g. 'A'), any residue whose heavy atoms belong
    EXCLUSIVELY to competing non-empty altloc(s) (e.g. 'B'-only) is dropped IF AND ONLY IF
    it sterically overlaps (<1.10 A) with the primary_alt atoms (eliminating register-shifted
    or split-frame overlaps like 8P0D and 7E9K, while preserving non-overlapping split-labeled
    symmetric cyclic peptides like 9DYZ).
    """
    heavy_atoms = [a for a in res if not a.element.is_hydrogen]
    if not heavy_atoms:
        return []

    if primary_alt:
        has_compatible = any(
            (a.altloc in ("\x00", " ", "") or a.altloc == primary_alt)
            for a in heavy_atoms
        )
        if not has_compatible:
            if primary_alt_coords is not None and len(primary_alt_coords) > 0:
                rpts = np.array([(a.pos.x, a.pos.y, a.pos.z) for a in heavy_atoms], dtype=np.float32)
                diff = rpts[:, None, :] - primary_alt_coords[None, :, :]
                min_d2 = float(np.sum(diff * diff, axis=-1).min())
                if min_d2 < 1.10 * 1.10:
                    # Competing altloc-only residue spatially overlaps primary conformer -> drop
                    return []

    best: dict[str, gemmi.Atom] = {}
    for atom in heavy_atoms:
        name = atom.name.strip()
        alt_new = atom.altloc if atom.altloc not in ("\x00", " ") else ""
        if name not in best:
            best[name] = atom
            continue
        prev = best[name]
        alt_old = prev.altloc if prev.altloc not in ("\x00", " ") else ""
        # Priority: empty altloc > matches chain primary_alt > higher occupancy > earlier letter
        rank_new = (0 if alt_new == "" else (1 if primary_alt and alt_new == primary_alt else 2), -round(atom.occ, 3), alt_new)
        rank_old = (0 if alt_old == "" else (1 if primary_alt and alt_old == primary_alt else 2), -round(prev.occ, 3), alt_old)
        if rank_new < rank_old:
            best[name] = atom
    return list(best.values())


def _are_chains_superimposed(sc1: SubchainInfo, sc2: SubchainInfo) -> bool:
    """Return True if two small subchains represent superimposed alternative poses
    (disjoint pure altlocs like 'A' vs 'B', or sterically overlapping coordinates <0.95 A
    or >=2 heavy-atom pairs <1.15 A). Such chains must NEVER be welded together — even if
    wwPDB's automated _struct_conn table mistakenly added inter-chain covale records between them.
    """
    if (
        not sc1.has_shared_alt
        and not sc2.has_shared_alt
        and sc1.alt_set
        and sc2.alt_set
        and not (sc1.alt_set & sc2.alt_set)
    ):
        return True
    if sc1.coords is None or sc2.coords is None or len(sc1.coords) == 0 or len(sc2.coords) == 0:
        return False
    if np.any(sc1.bbox_max + 1.2 < sc2.bbox_min) or np.any(sc2.bbox_max + 1.2 < sc1.bbox_min):
        return False
    diff = sc1.coords[:, None, :] - sc2.coords[None, :, :]
    d2 = np.sum(diff * diff, axis=-1)
    min_d2 = float(d2.min())
    if min_d2 < 0.95 * 0.95 or int(np.sum(d2 < 1.15 * 1.15)) >= 2:
        return True
    return False


def _is_covalent_pair(el1: str, el2: str, dist: float, strict: bool = True) -> bool:
    if dist < 1.02:
        return False
    pair = tuple(sorted((el1, el2)))
    if pair == ("S", "S"):
        return dist <= (2.35 if strict else 2.50)
    if pair == ("C", "S") or pair == ("S", "Se") or pair == ("Se", "Se"):
        return dist <= (2.05 if strict else 2.15)
    if pair == ("C", "N"):
        return dist <= (1.68 if strict else 1.85)
    if pair == ("C", "O"):
        return dist <= (1.62 if strict else 1.80)
    if pair == ("C", "C"):
        return dist <= (1.68 if strict else 1.80)
    if pair == ("N", "N") or pair == ("N", "O"):
        return dist <= (1.60 if strict else 1.75)
    r1 = COV_RADIUS.get(el1)
    r2 = COV_RADIUS.get(el2)
    if r1 is None or r2 is None:
        return False
    tol = 0.25 if strict else 0.35
    return dist <= r1 + r2 + tol


def _fast_cycle_basis(g: nx.Graph) -> list[list[int]]:
    """Compute exact minimum cycle basis on the 2-core, with fast RDKit SymmSSSR fallback
    for dense metal clusters / fullerenes / cages so it never stalls.
    """
    if g.number_of_nodes() < 3 or g.number_of_edges() < 3:
        return []
    core = nx.k_core(g, k=2)
    if core.number_of_nodes() < 3:
        return []
    cyclomatic = core.number_of_edges() - core.number_of_nodes() + nx.number_connected_components(core)
    if cyclomatic <= 45:
        return nx.minimum_cycle_basis(core)
    nodes = list(core.nodes())
    idx_map = {n: i for i, n in enumerate(nodes)}
    rw = Chem.RWMol()
    for _ in nodes:
        rw.AddAtom(Chem.Atom(6))
    for u, v in core.edges():
        rw.AddBond(idx_map[u], idx_map[v], Chem.BondType.SINGLE)
    return [[nodes[i] for i in r] for r in Chem.GetSymmSSSR(rw.GetMol())]


def _vilya_backbone_atoms(g: nx.Graph, mcb: list[list[int]]) -> set[int]:
    """Vilya-2 macrocycle backbone atom definition (arXiv:2607.25156)."""
    if not mcb:
        return set()
    largest = max(mcb, key=len)
    s = set(largest)
    changed = True
    while changed:
        changed = False
        for c in mcb:
            c_set = set(c)
            if (c_set & s) and not c_set.issubset(s):
                s.update(c_set)
                changed = True
    neighbors = set()
    for node in s:
        neighbors.update(g.neighbors(node))
    s.update(neighbors)
    return s


def _build_rdkit_mol(
    atoms: list[AtomRec],
    bonds: list[tuple[int, int, int, bool]],
    inter_res_atom_indices: set[int],
) -> tuple[Chem.Mol | None, bool]:
    """Build and sanitize an RDKit 3D Mol from atoms and bonds."""
    rw = Chem.RWMol()
    for a in atoms:
        rd_atom = Chem.Atom(a.element)
        rd_atom.SetFormalCharge(a.charge)
        rw.AddAtom(rd_atom)

    seen_bonds: set[tuple[int, int]] = set()
    arom_edges: list[tuple[int, int]] = []
    atom_bond_order_sum: dict[int, int] = {i: 0 for i in range(len(atoms))}

    for i, j, order, is_arom in bonds:
        if i == j:
            continue
        key = (min(i, j), max(i, j))
        if key in seen_bonds:
            continue
        seen_bonds.add(key)
        btype = RDKIT_BOND_TYPE.get(order, Chem.BondType.SINGLE)
        rw.AddBond(i, j, btype)
        if is_arom:
            arom_edges.append((i, j))
        ord_val = order if order <= 4 else 1
        atom_bond_order_sum[i] += ord_val
        atom_bond_order_sum[j] += ord_val

    # Adjust CCD formal charges on atoms participating in inter-residue covalent bonds
    for idx in inter_res_atom_indices:
        rd_atom = rw.GetAtomWithIdx(idx)
        el = atoms[idx].element
        chg = rd_atom.GetFormalCharge()
        bsum = atom_bond_order_sum[idx]
        if el == "O" and chg == -1 and bsum >= 2:
            rd_atom.SetFormalCharge(0)
        elif el == "N" and chg == 1 and bsum <= 3:
            rd_atom.SetFormalCharge(0)
        elif el == "N" and chg == 0 and bsum == 4:
            rd_atom.SetFormalCharge(1)
        elif el == "S" and chg == -1 and bsum >= 2:
            rd_atom.SetFormalCharge(0)
        elif el == "C" and chg != 0 and bsum == 4:
            rd_atom.SetFormalCharge(0)

    # Also fix obvious valence mismatches on any atom (e.g. missing OXT or protonation mismatch)
    for idx, a in enumerate(atoms):
        rd_atom = rw.GetAtomWithIdx(idx)
        bsum = atom_bond_order_sum[idx]
        chg = rd_atom.GetFormalCharge()
        if a.element == "N" and chg == 0 and bsum == 4:
            rd_atom.SetFormalCharge(1)
        elif a.element == "O" and chg == 0 and bsum == 3:
            rd_atom.SetFormalCharge(1)

    # Attach 3D conformer
    conf = Chem.Conformer(len(atoms))
    for i, a in enumerate(atoms):
        conf.SetAtomPosition(i, (float(a.x), float(a.y), float(a.z)))
    rw.AddConformer(conf, assignId=True)

    # Try full sanitization
    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistryFrom3D(mol)
        return mol, True
    except Exception:
        pass

    # Fallback 1: mark flagged aromatic edges as AROMATIC and sanitize
    if arom_edges:
        try:
            rw2 = Chem.RWMol(rw)
            for i, j in arom_edges:
                b = rw2.GetBondBetweenAtoms(i, j)
                if b is not None:
                    b.SetBondType(Chem.BondType.AROMATIC)
                    b.SetIsAromatic(True)
            mol2 = rw2.GetMol()
            Chem.SanitizeMol(mol2)
            Chem.AssignStereochemistryFrom3D(mol2)
            return mol2, True
        except Exception:
            pass

    # Fallback 2: partial sanitization (skip strict valence/kekulize failure so we never drop a CP)
    try:
        mol3 = rw.GetMol()
        Chem.SanitizeMol(
            mol3,
            sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
        )
        mol3.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol3)
        Chem.AssignStereochemistryFrom3D(mol3)
        return mol3, False
    except Exception:
        return None, False


def _canonicalize_2d(mol: Chem.Mol, sanitized: bool) -> tuple[str, str, str]:
    """Return (canonical_isomeric_smiles, canonical_connectivity_smiles, inchikey)."""
    m_copy = Chem.Mol(mol)
    # Remove 3D conformers for pure 2D canonicalization (stereochemistry already assigned on atoms/bonds)
    m_copy.RemoveAllConformers()
    if sanitized:
        try:
            m_copy = _UNCHARGER.uncharge(m_copy)
            Chem.SanitizeMol(m_copy)
        except Exception:
            pass
    try:
        iso_smi = Chem.MolToSmiles(m_copy, isomericSmiles=True, canonical=True)
        conn_smi = Chem.MolToSmiles(m_copy, isomericSmiles=False, canonical=True)
    except Exception:
        iso_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        conn_smi = Chem.MolToSmiles(mol, isomericSmiles=False, canonical=True)
    try:
        ik = Chem.MolToInchiKey(m_copy) or ""
    except Exception:
        ik = ""
    return iso_smi, conn_smi, ik


def _classify_component(
    mol: Chem.Mol,
    sanitized: bool,
    atoms: list[AtomRec],
    bonds: list[tuple[int, int, int, bool]],
    subchains: list[SubchainInfo],
    ccd_index: dict[str, dict],
    has_explicit_disulf: bool,
    has_explicit_head_to_tail: bool,
    has_gapped_cyclic_annot: bool,
    covalent_to_receptor: bool,
) -> dict[str, Any] | None:
    """Classify a connected molecular component as High-CP, Low-CP, or Non-CP."""
    n_heavy = len(atoms)
    if n_heavy > MAX_HEAVY_ATOMS:
        return None
    if n_heavy < MIN_HEAVY_ATOMS and not has_gapped_cyclic_annot:
        return None

    # Build heavy-atom NetworkX graph for exact cycle-basis analysis
    g = nx.Graph()
    for i in range(n_heavy):
        g.add_node(i)
    for i, j, _, _ in bonds:
        if i != j:
            g.add_edge(i, j)

    mcb = _fast_cycle_basis(g)
    max_mcb_ring = max((len(c) for c in mcb), default=0)

    # Check transannularly bridged macrocycles (e.g., two >=7-atom rings forming a >=12-atom envelope)
    macro_rings = [c for c in mcb if len(c) >= 12]
    bridged_ring_size = 0
    if max_mcb_ring >= 7 and max_mcb_ring < 12:
        med_cycles = [c for c in mcb if len(c) >= 7]
        if len(med_cycles) >= 2:
            # Build graph of cycle intersections
            cg = nx.Graph()
            for idx_c in range(len(med_cycles)):
                cg.add_node(idx_c)
            for a in range(len(med_cycles)):
                sa = set(med_cycles[a])
                for b in range(a + 1, len(med_cycles)):
                    if len(sa & set(med_cycles[b])) >= 2:
                        cg.add_edge(a, b)
            for comp in nx.connected_components(cg):
                if len(comp) >= 2:
                    union_nodes = set()
                    for idx_c in comp:
                        union_nodes.update(med_cycles[idx_c])
                    if len(union_nodes) >= 12:
                        bridged_ring_size = max(bridged_ring_size, len(union_nodes))

    effective_max_ring = max(max_mcb_ring, bridged_ring_size)

    # Collect atoms belonging to macrocyclic rings (>=12, or >=9 for small-ring peptides)
    macro_ring_atoms: set[int] = set()
    for c in macro_rings:
        macro_ring_atoms.update(c)
    if not macro_ring_atoms and bridged_ring_size >= 12:
        for c in mcb:
            if len(c) >= 7:
                macro_ring_atoms.update(c)
    small_ring_atoms: set[int] = set()
    for c in mcb:
        if 9 <= len(c) <= 11:
            small_ring_atoms.update(c)

    eval_ring_atoms = macro_ring_atoms if macro_ring_atoms else small_ring_atoms

    # Residue composition metrics
    all_residues = []
    for sc in subchains:
        all_residues.extend(sc.residues)
    n_residues = len(all_residues)
    n_peptide_residues = 0
    n_canonical_aa = 0
    n_saccharide_res = 0
    n_nucleic_res = 0
    has_peptide_poly = any(sc.poly_type in PEPTIDE_POLY_TYPES for sc in subchains)
    has_cyclic_pseudo = any(sc.poly_type == "cyclic-pseudo-peptide" for sc in subchains)
    all_nucleic_poly = all(sc.poly_type in NUCLEIC_POLY_TYPES for sc in subchains if sc.entity_type == "polymer") and any(
        sc.entity_type == "polymer" for sc in subchains
    )

    for r in all_residues:
        cid = r["comp_id"]
        info = ccd_index.get(cid)
        if info is not None:
            if info["is_peptide"]:
                n_peptide_residues += 1
            if info["is_canonical_aa"]:
                n_canonical_aa += 1
            if info["is_saccharide"]:
                n_saccharide_res += 1
            if info["is_nucleic"]:
                n_nucleic_res += 1
        elif cid in CANONICAL_AA:
            n_peptide_residues += 1
            n_canonical_aa += 1

    if has_peptide_poly and n_peptide_residues == 0:
        # Count polymer residues from polypeptide chains even if custom CCD
        n_peptide_residues = sum(
            len(sc.residues) for sc in subchains if sc.poly_type in PEPTIDE_POLY_TYPES
        )

    # Chemical SMARTS motif counts on RDKit Mol
    def _matches(pat):
        if pat is None:
            return ()
        try:
            return mol.GetSubstructMatches(pat)
        except Exception:
            return ()

    internal_amides = _matches(SMARTS_INTERNAL_AMIDE)
    any_amides = _matches(SMARTS_ANY_AMIDE)
    thioamides = _matches(SMARTS_THIOAMIDE)
    internal_esters = _matches(SMARTS_INTERNAL_ESTER)
    aa_alpha = _matches(SMARTS_AA_ALPHA)
    aa_dehydro = _matches(SMARTS_AA_DEHYDRO)
    aa_beta = _matches(SMARTS_AA_BETA)
    sulfonamides = _matches(SMARTS_SULFONAMIDE)
    ureas = _matches(SMARTS_UREA)
    azoles = _matches(SMARTS_AZOLE)
    triazoles = _matches(SMARTS_TRIAZOLE)
    phosphodiesters = _matches(SMARTS_PHOSPHODIESTER)
    pyranoses = _matches(SMARTS_PYRANOSE)
    pyrroles = _matches(SMARTS_PYRROLE_LIKE)
    glycolurils = _matches(SMARTS_GLYCOLURIL)

    # Count motifs whose key bond atoms lie inside the macrocyclic ring.
    # Because any atom in a cycle has degree >= 2, checking both C and N of [C](=[O])[N]
    # inside eval_ring_atoms matches every internal ring amide (secondary, tertiary/N-Me,
    # Pro, aromatic-linked) while excluding primary -CONH2 side chains.
    ring_amide_carbons = {
        m[0] for m in any_amides if m[0] in eval_ring_atoms and m[2] in eval_ring_atoms
    }
    ring_thioamide_carbons = {
        m[0] for m in thioamides if m[0] in eval_ring_atoms and m[2] in eval_ring_atoms
    }
    n_ring_amides_eff = len(ring_amide_carbons | ring_thioamide_carbons)

    # Internal ring esters: [C](=[O])[O] with C and O both in eval_ring_atoms
    any_esters = _matches(SMARTS_ANY_ESTER)
    ring_ester_carbons = {
        m[0] for m in any_esters if m[0] in eval_ring_atoms and m[2] in eval_ring_atoms
    }
    n_esters_in_ring = len(ring_ester_carbons)

    # Count distinct peptide residues contributing atoms directly to the macrocyclic ring
    pep_res_keys_in_ring = set()
    for idx in eval_ring_atoms:
        a = atoms[idx]
        ccd_info = ccd_index.get(a.comp_id)
        is_pep_r = (ccd_info is not None and ccd_info["is_peptide"]) or (a.comp_id in CANONICAL_AA)
        if is_pep_r:
            pep_res_keys_in_ring.add((a.asym_id, a.seq_key, a.seq_num, a.comp_id))
    n_pep_res_in_ring = len(pep_res_keys_in_ring)

    # AA backbone units in ring
    aa_ring_carbons = set()
    for m in aa_alpha:
        if m[0] in eval_ring_atoms and m[1] in eval_ring_atoms and m[2] in eval_ring_atoms:
            aa_ring_carbons.add(m[1])
    for m in aa_dehydro:
        if m[0] in eval_ring_atoms and m[1] in eval_ring_atoms and m[3] in eval_ring_atoms:
            aa_ring_carbons.add(m[1])
    for m in aa_beta:
        if m[0] in eval_ring_atoms and m[1] in eval_ring_atoms and m[2] in eval_ring_atoms and m[3] in eval_ring_atoms:
            aa_ring_carbons.add(m[1])
    n_aa_motifs_in_ring = len(aa_ring_carbons)

    # Peptidomimetic bioisosteres in ring
    n_sulfonamides_in_ring = sum(
        1 for m in sulfonamides if m[0] in eval_ring_atoms and m[3] in eval_ring_atoms
    )
    n_ureas_in_ring = sum(
        1 for m in ureas if m[0] in eval_ring_atoms and m[1] in eval_ring_atoms and m[3] in eval_ring_atoms
    )
    n_azoles_in_ring = sum(
        1 for m in azoles if len(set(m) & eval_ring_atoms) >= 2
    )
    n_triazoles_in_ring = sum(
        1 for m in triazoles if len(set(m) & eval_ring_atoms) >= 2
    )

    # Disulfide and thioether bonds in macrocyclic ring
    n_disulfides_in_ring = 0
    n_thioethers_in_ring = 0
    for i, j, _, _ in bonds:
        if i in eval_ring_atoms and j in eval_ring_atoms:
            if atoms[i].element == "S" and atoms[j].element == "S":
                n_disulfides_in_ring += 1
    # Count thioether S atoms in ring bonded to two carbons
    for idx in eval_ring_atoms:
        if atoms[idx].element == "S":
            nbrs = list(g.neighbors(idx))
            c_nbrs = [n for n in nbrs if atoms[n].element == "C"]
            if len(c_nbrs) >= 2:
                n_thioethers_in_ring += 1

    # --- Hard Exclusions (Non-Peptide Macrocycles) ---
    # 1. Tetrapyrrole / Heme / Chlorophyll / Corrin / Vitamin B12
    n_pyrroles_in_ring = sum(1 for m in pyrroles if len(set(m) & eval_ring_atoms) >= 3)
    if n_pyrroles_in_ring >= 4 and n_ring_amides_eff < 2 and n_peptide_residues == 0:
        return None

    # 2. Circular DNA/RNA / Cyclic dinucleotides
    n_phospho_in_ring = sum(
        1 for m in phosphodiesters if m[0] in eval_ring_atoms and m[1] in eval_ring_atoms and m[3] in eval_ring_atoms
    )
    if all_nucleic_poly:
        return None
    if (n_nucleic_res > 0 and n_peptide_residues == 0 and n_ring_amides_eff == 0):
        return None
    if n_phospho_in_ring >= 2 and n_peptide_residues == 0 and n_ring_amides_eff == 0:
        return None

    # 3. Cyclodextrins / Cyclic oligosaccharides
    if n_saccharide_res > 0 and n_saccharide_res == n_residues and n_ring_amides_eff == 0:
        return None
    if len(pyranoses) >= 3 and n_peptide_residues == 0 and n_ring_amides_eff == 0:
        return None

    # 4. Cucurbiturils / glycoluril cyclic-urea hosts (route to low tier rather than high)
    is_cucurbituril = len(glycolurils) >= 3 and n_aa_motifs_in_ring == 0 and n_peptide_residues == 0

    # --- Tiered Confidence Classification ---
    confidence = None
    reason = None

    has_macro_ge12 = effective_max_ring >= 12
    has_small_ring_9_11 = (not has_macro_ge12) and (9 <= max_mcb_ring <= 11)

    if is_cucurbituril and has_macro_ge12:
        confidence = "low"
        reason = "cucurbituril_glycoluril_macrocycle"

    # TIER 1: HIGH-CONFIDENCE CYCLIC PEPTIDES
    if confidence is None and has_macro_ge12:
        if (
            (n_peptide_residues >= 3 or (has_peptide_poly and n_residues >= 3))
            and (n_ring_amides_eff >= 1 or n_pep_res_in_ring >= 2)
            and (len(internal_amides) >= 2 or n_ring_amides_eff >= 1)
        ):
            confidence = "high"
            reason = "polypeptide_macrocycle"
        elif n_ring_amides_eff >= 3:
            confidence = "high"
            reason = "peptidic_macrocycle_3plus_amides"
        elif n_ring_amides_eff >= 2 and n_esters_in_ring >= 1:
            confidence = "high"
            reason = "cyclic_depsipeptide"
        elif n_ring_amides_eff >= 2 and n_aa_motifs_in_ring >= 2:
            confidence = "high"
            reason = "peptidic_macrocycle_aa_motifs"
        elif n_ring_amides_eff >= 2 and (n_azoles_in_ring >= 1 or n_disulfides_in_ring >= 1 or n_thioethers_in_ring >= 1):
            confidence = "high"
            reason = "modified_cyclic_peptide_ripp"

    # TIER 2: LOWER-CONFIDENCE / BORDERLINE CYCLIC PEPTIDES (zero-miss safety net)
    if confidence is None:
        if has_small_ring_9_11:
            if (n_pep_res_in_ring >= 2 or n_ring_amides_eff >= 2) and (
                len(internal_amides) >= 2 or n_ring_amides_eff >= 2 or has_explicit_disulf or n_disulfides_in_ring >= 1
            ):
                confidence = "low"
                reason = "small_ring_9_11_cp"
        elif has_macro_ge12:
            if n_ring_amides_eff >= 2:
                confidence = "low"
                reason = "low_amide_peptidomimetic_2amides"
            elif n_ring_amides_eff == 1 and (
                n_aa_motifs_in_ring >= 1
                or n_peptide_residues >= 1
                or n_esters_in_ring >= 1
                or n_sulfonamides_in_ring >= 1
                or n_ureas_in_ring >= 1
                or n_azoles_in_ring >= 1
                or n_triazoles_in_ring >= 1
            ):
                confidence = "low"
                reason = "low_amide_hybrid_macrocycle"
            elif (n_azoles_in_ring + n_ureas_in_ring + n_sulfonamides_in_ring + n_triazoles_in_ring) >= 2 and (
                n_ring_amides_eff >= 1 or len(any_amides) >= 2 or n_aa_motifs_in_ring >= 1
            ):
                confidence = "low"
                reason = "peptidomimetic_heterocycle_macrocycle"
            elif (has_peptide_poly or n_peptide_residues >= 2) and (n_pep_res_in_ring >= 2 or n_ring_amides_eff >= 1):
                confidence = "low"
                reason = "unusual_polypeptide_cycle"
        elif has_gapped_cyclic_annot and (has_peptide_poly or n_peptide_residues >= 2):
            confidence = "review"
            reason = "gapped_annotated_cp"

    if confidence is None:
        return None

    # Determine cyclization type tags
    cyc_types: list[str] = []
    if has_explicit_head_to_tail:
        cyc_types.append("head_to_tail")
    if n_disulfides_in_ring >= 1 or has_explicit_disulf:
        cyc_types.append("disulfide")
    if n_thioethers_in_ring >= 1:
        cyc_types.append("thioether")
    if n_esters_in_ring >= 1:
        cyc_types.append("depsipeptide_ester")
    if len(macro_rings) >= 2:
        cyc_types.append("bicyclic_or_polycyclic")
    if n_residues == 1 and all(sc.entity_type == "non-polymer" for sc in subchains):
        cyc_types.append("non_polymer_macrocycle")
    if not cyc_types:
        if reason == "gapped_annotated_cp":
            cyc_types.append("gapped_cyclic")
        elif n_ring_amides_eff >= 2 and n_residues >= 2:
            cyc_types.append("sidechain_or_staple")
        else:
            cyc_types.append("other_macrocycle")

    # Canonical vs Non-canonical
    is_canonical = (
        n_residues >= 2
        and n_canonical_aa == n_residues
        and all(sc.poly_type == "polypeptide(L)" for sc in subchains)
    )

    # Canonical 2D graph identifiers
    iso_smi, conn_smi, inchikey = _canonicalize_2d(mol, sanitized)
    if not iso_smi:
        return None

    # Quality guard: demote disconnected graphs or structures with severe atom overlaps (<0.85 A)
    # into the separate 'review' (Manually Examined / Incomplete) tier so High & Low tiers stay spotless.
    has_disconnected = "." in iso_smi
    has_atom_overlap = False
    if len(atoms) >= 2:
        pts = np.array([(a.x, a.y, a.z) for a in atoms], dtype=np.float32)
        diff_ov = pts[:, None, :] - pts[None, :, :]
        d2_ov = np.sum(diff_ov * diff_ov, axis=-1)
        np.fill_diagonal(d2_ov, 999.0)
        if int(np.sum(d2_ov < 0.85 * 0.85)) >= 2:
            has_atom_overlap = True

    if confidence != "review" and (has_disconnected or has_atom_overlap):
        confidence = "review"
        if has_atom_overlap:
            reason = "overlapping_atoms_review"
        else:
            reason = "disconnected_fragments_review"

    # Molecular weight
    try:
        from rdkit.Chem import Descriptors
        mol_weight = round(float(Descriptors.MolWt(mol)), 2)
    except Exception:
        mol_weight = 0.0

    # Vilya backbone atom count
    vilya_bb_n = len(_vilya_backbone_atoms(g, mcb))

    # Vilya Riptides-style flag
    vilya_riptides_like = bool(effective_max_ring >= 12 and n_residues <= 20 and confidence == "high")

    # Export 3D MOL block (V2000)
    try:
        mol_block = Chem.MolToMolBlock(mol, forceV3000=False)
    except Exception:
        try:
            mol_block = Chem.MolToMolBlock(mol, forceV3000=True)
        except Exception:
            mol_block = ""

    # Compact sequence string
    seq_list = [r["comp_id"] for r in all_residues]
    seq_str = "-".join(seq_list)

    return {
        "confidence": confidence,
        "reason": reason,
        "cyclization_types": cyc_types,
        "is_canonical": is_canonical,
        "vilya_riptides_like": vilya_riptides_like,
        "covalent_to_receptor": covalent_to_receptor,
        "sanitized": sanitized,
        "n_heavy": n_heavy,
        "mol_weight": mol_weight,
        "n_residues": n_residues,
        "n_peptide_residues": n_peptide_residues,
        "n_canonical_aa": n_canonical_aa,
        "sequence": seq_str,
        "max_ring_size": effective_max_ring,
        "max_mcb_ring": max_mcb_ring,
        "n_macro_rings": len(macro_rings),
        "vilya_bb_atoms": vilya_bb_n,
        "n_amides_in_ring": n_ring_amides_eff,
        "n_amides_total": len(internal_amides),
        "n_esters_in_ring": n_esters_in_ring,
        "n_disulfides_in_ring": n_disulfides_in_ring,
        "n_thioethers_in_ring": n_thioethers_in_ring,
        "n_aa_motifs_in_ring": n_aa_motifs_in_ring,
        "canonical_isomeric_smiles": iso_smi,
        "canonical_connectivity_smiles": conn_smi,
        "inchikey": inchikey,
        "inchikey_14": inchikey[:14] if inchikey else "",
        "mol_block": mol_block,
    }


def scan_mmcif_file(cif_path: Path, ccd_index: dict[str, dict]) -> list[dict[str, Any]]:
    """Scan a single PDB mmCIF (.cif or .cif.gz) file and return all detected CP instances."""
    pdb_id = cif_path.name.split(".")[0].upper()
    doc = gemmi.cif.read(str(cif_path))
    block = doc.sole_block()

    entity_type, entity_desc, poly_type, asym_to_entity, all_struct_conns = _parse_entities_and_conns(block)
    struct_conns = [c for c in all_struct_conns if c["type"] in ("covale", "disulf")]
    metalc_conns = [c for c in all_struct_conns if c["type"] == "metalc"]
    st = gemmi.make_structure_from_block(block)
    if len(st) == 0:
        return []
    model = st[0]

    # Collect all non-water subchains and all metal ion 3D coordinates (to reject false
    # metal-bridged S-S disulfides in zinc fingers / zinc knuckles / zinc ribbons).
    subchains_by_id: dict[str, SubchainInfo] = {}
    large_receptor_coords: list[tuple[str, str, np.ndarray]] = []
    dna_receptor_coords: list[tuple[str, str, np.ndarray]] = []
    rna_receptor_coords: list[tuple[str, str, np.ndarray]] = []
    metal_coords_list: list[tuple[float, float, float]] = []
    metal_atom_keys: set[tuple[str, str, str]] = set()

    for chain in model:
        for sc in chain.subchains():
            asym_id = sc.subchain_id()
            if not asym_id:
                continue
            eid = asym_to_entity.get(asym_id, "")
            etype = entity_type.get(eid, "")
            if etype == "water":
                continue

            ptype = poly_type.get(eid, "")
            edesc = entity_desc.get(eid, "")

            residues_data = []
            coords_list = []
            n_heavy = 0
            n_pep_res = 0
            has_macro_ccd = False
            has_unknown_ccd = False

            primary_alt = _choose_subchain_primary_altloc(sc)
            dedup_residues = _deduplicate_microheterogeneity(sc, primary_alt)
            primary_alt_coords = None
            if primary_alt:
                p_pts = [
                    (a.pos.x, a.pos.y, a.pos.z)
                    for r in dedup_residues
                    for a in r
                    if not a.element.is_hydrogen and a.altloc == primary_alt
                ]
                if p_pts:
                    primary_alt_coords = np.asarray(p_pts, dtype=np.float32)
            sc_alt_set: set[str] = set()
            sc_has_shared_alt = False

            for idx_r, res in enumerate(dedup_residues):
                cid = res.name.strip().upper()
                if cid in WATER_IDS:
                    continue
                prim_atoms = _select_primary_atoms(res, primary_alt, primary_alt_coords)
                if not prim_atoms:
                    continue
                for at in prim_atoms:
                    alt_c = at.altloc if at.altloc not in ("\x00", " ") else ""
                    if alt_c == "":
                        sc_has_shared_alt = True
                    else:
                        sc_alt_set.add(alt_c)
                n_heavy += len(prim_atoms)
                ccd = ccd_index.get(cid)
                if ccd is not None:
                    if ccd["is_peptide"]:
                        n_pep_res += 1
                    if ccd["has_ring_ge9"]:
                        has_macro_ccd = True
                else:
                    has_unknown_ccd = True

                seq_key = str(res.label_seq) if res.label_seq is not None else ""
                atom_tuples = []
                for at in prim_atoms:
                    el = _norm_element(at.element.name)
                    pos = at.pos
                    alt_c = at.altloc if at.altloc not in ("\x00", " ") else ""
                    atom_name_s = at.name.strip()
                    atom_tuples.append((atom_name_s, el, pos.x, pos.y, pos.z, at.b_iso, float(at.occ), alt_c))
                    coords_list.append((pos.x, pos.y, pos.z))
                    if at.element.is_metal:
                        metal_coords_list.append((pos.x, pos.y, pos.z))
                        metal_atom_keys.add((asym_id, seq_key, atom_name_s))

                residues_data.append(
                    {
                        "asym_id": asym_id,
                        "auth_asym_id": chain.name,
                        "seq_key": seq_key,
                        "auth_seq": str(res.seqid.num),
                        "seq_num": res.label_seq if res.label_seq is not None else idx_r + 1,
                        "comp_id": cid,
                        "atoms": atom_tuples,
                    }
                )

            if n_heavy == 0:
                continue

            # Skip CA-only / UNK-only backbone trace polymers (e.g. Photosystem I UNK traces)
            if etype == "polymer" and len(residues_data) >= 4 and (n_heavy / len(residues_data)) < 2.5:
                continue

            # Track DNA / RNA polymer chains (>=2 nucleotides, regardless of heavy-atom count)
            # for exact 3D heavy-atom contact binding-partner annotation.
            if ptype == "polydeoxyribonucleotide" and len(residues_data) >= 2:
                dna_receptor_coords.append((asym_id, chain.name, np.asarray(coords_list, dtype=np.float32)))
            elif ptype == "polyribonucleotide" and len(residues_data) >= 2:
                rna_receptor_coords.append((asym_id, chain.name, np.asarray(coords_list, dtype=np.float32)))
            elif ptype == "polydeoxyribonucleotide/polyribonucleotide hybrid" and len(residues_data) >= 2:
                hyb_dna_pts: list[tuple[float, float, float]] = []
                hyb_rna_pts: list[tuple[float, float, float]] = []
                for rd in residues_data:
                    rcid = rd["comp_id"]
                    anames = {t[0].upper() for t in rd["atoms"]}
                    if rcid in ("DA", "DC", "DG", "DT", "DU", "DI", "5CM", "CBR", "BRU", "5IU"):
                        is_rna_res = False
                    elif rcid in ("A", "C", "G", "U", "I", "PSU", "5MU", "H2U", "M2G", "1MA", "7MG"):
                        is_rna_res = True
                    else:
                        is_rna_res = ("O2'" in anames or "O2*" in anames)
                    target_pts = hyb_rna_pts if is_rna_res else hyb_dna_pts
                    for t in rd["atoms"]:
                        target_pts.append((t[2], t[3], t[4]))
                if hyb_dna_pts:
                    dna_receptor_coords.append((asym_id, chain.name, np.asarray(hyb_dna_pts, dtype=np.float32)))
                if hyb_rna_pts:
                    rna_receptor_coords.append((asym_id, chain.name, np.asarray(hyb_rna_pts, dtype=np.float32)))

            # Track large protein chains (>=50 residues, >256 heavy atoms) for bound/unbound annotation
            if n_heavy > MAX_HEAVY_ATOMS:
                if ptype in PEPTIDE_POLY_TYPES and len(residues_data) >= 50:
                    large_receptor_coords.append((asym_id, chain.name, np.asarray(coords_list, dtype=np.float32)))
                subchains_by_id[asym_id] = SubchainInfo(
                    asym_id=asym_id,
                    auth_asym_id=chain.name,
                    entity_id=eid,
                    entity_type=etype,
                    poly_type=ptype,
                    entity_desc=edesc,
                    residues=[],  # Don't retain atom lists for large chains
                    n_heavy=n_heavy,
                )
                continue

            # Skip single-atom ions/metals unless covalently linked (checked below)
            coords_arr = np.asarray(coords_list, dtype=np.float32)
            info = SubchainInfo(
                asym_id=asym_id,
                auth_asym_id=chain.name,
                entity_id=eid,
                entity_type=etype,
                poly_type=ptype,
                entity_desc=edesc,
                residues=residues_data,
                n_heavy=n_heavy,
                coords=coords_arr,
                bbox_min=coords_arr.min(axis=0),
                bbox_max=coords_arr.max(axis=0),
                is_peptide_chain=(ptype in PEPTIDE_POLY_TYPES or n_pep_res >= 2),
                is_nucleic_chain=(ptype in NUCLEIC_POLY_TYPES),
                has_macro_ccd=has_macro_ccd,
                has_unknown_ccd=has_unknown_ccd,
                n_peptide_res=n_pep_res,
                alt_set=sc_alt_set,
                has_shared_alt=sc_has_shared_alt,
            )
            subchains_by_id[asym_id] = info

    metal_coords_arr = np.asarray(metal_coords_list, dtype=np.float32) if metal_coords_list else None
    metalc_by_donor: dict[tuple[str, str, str], set[tuple[str, str, str]]] = {}
    for mc in metalc_conns:
        k1 = (mc["a1"], mc["s1"], mc["at1"])
        k2 = (mc["a2"], mc["s2"], mc["at2"])
        m1 = k1 in metal_atom_keys
        m2 = k2 in metal_atom_keys
        if m1 and not m2:
            metalc_by_donor.setdefault(k2, set()).add(k1)
        elif m2 and not m1:
            metalc_by_donor.setdefault(k1, set()).add(k2)
        else:
            # Fallback when metal seq_key is "." vs "": record both directions
            metalc_by_donor.setdefault(k1, set()).add(k2)
            metalc_by_donor.setdefault(k2, set()).add(k1)

    def _share_coordinated_metal(au: AtomRec, av: AtomRec) -> bool:
        """Return True if au and av both coordinate the SAME metal ion (via _struct_conn metalc
        or 3D coordination <= 2.85 A). Two thiolates coordinating the same Zn/Fe/etc. ion
        (e.g. CCHC/C2H2 zinc fingers like 9BV0, 9B0Z, 2KVH, 9OUK, 2DI2) cannot form a disulfide.
        """
        ku = (au.asym_id, au.seq_key, au.atom_name)
        kv = (av.asym_id, av.seq_key, av.atom_name)
        mu = metalc_by_donor.get(ku)
        mv = metalc_by_donor.get(kv)
        if mu and mv and (mu & mv):
            return True
        if metal_coords_arr is not None:
            pu = np.array([au.x, au.y, au.z], dtype=np.float32)
            pv = np.array([av.x, av.y, av.z], dtype=np.float32)
            du2 = np.sum((metal_coords_arr - pu) ** 2, axis=-1)
            dv2 = np.sum((metal_coords_arr - pv) ** 2, axis=-1)
            if bool(np.any((du2 <= 2.85 * 2.85) & (dv2 <= 2.85 * 2.85))):
                return True
        return False

    small_ids = [
        aid for aid, sc in subchains_by_id.items()
        if sc.n_heavy <= MAX_HEAVY_ATOMS and not sc.is_nucleic_chain
    ]
    if not small_ids:
        return []

    # Fast pre-check: are there ANY peptide chains, macrocycle CCDs, unknown CCDs,
    # or inter-small-chain _struct_conn links?
    small_set = set(small_ids)
    has_small_conn = any(
        (c["a1"] in small_set and c["a2"] in small_set and c["a1"] != c["a2"])
        for c in struct_conns
    )
    has_any_candidate = has_small_conn or any(
        sc.is_peptide_chain or sc.has_macro_ccd or sc.has_unknown_ccd
        for aid, sc in subchains_by_id.items()
        if aid in small_set
    )
    if not has_any_candidate:
        return []

    # Build covalent connected components across small subchains
    comp_graph = nx.Graph()
    for aid in small_ids:
        comp_graph.add_node(aid)

    covalent_to_receptor_asims: set[str] = set()
    intra_small_conns: list[dict[str, str]] = []

    for c in struct_conns:
        a1, a2 = c["a1"], c["a2"]
        in1, in2 = a1 in small_set, a2 in small_set
        if in1 and in2:
            if a1 != a2:
                # Guard against bogus wwPDB _struct_conn bonds linking two superimposed alternative poses
                # (e.g. 2MIP, 7QFF, 5L3O, 31IB, 7MFS, 9NTC)
                if _are_chains_superimposed(subchains_by_id[a1], subchains_by_id[a2]):
                    continue
                comp_graph.add_edge(a1, a2)
            intra_small_conns.append(c)
        elif in1 and a2 in subchains_by_id and subchains_by_id[a2].n_heavy > MAX_HEAVY_ATOMS:
            covalent_to_receptor_asims.add(a1)
        elif in2 and a1 in subchains_by_id and subchains_by_id[a1].n_heavy > MAX_HEAVY_ATOMS:
            covalent_to_receptor_asims.add(a2)

    # 3D covalent distance merge safety net between small peptide chains and nearby small chains
    pep_small_ids = [aid for aid in small_ids if subchains_by_id[aid].is_peptide_chain]
    if pep_small_ids:
        for i, aid1 in enumerate(pep_small_ids):
            sc1 = subchains_by_id[aid1]
            for aid2 in small_ids:
                if aid1 == aid2 or comp_graph.has_edge(aid1, aid2):
                    continue
                sc2 = subchains_by_id[aid2]
                if sc2.n_heavy < 2:
                    continue
                if _are_chains_superimposed(sc1, sc2):
                    continue
                # Fast bounding box check (+2.5 A margin)
                if np.any(sc1.bbox_max + 2.5 < sc2.bbox_min) or np.any(sc2.bbox_max + 2.5 < sc1.bbox_min):
                    continue
                # Exact atom-pair check
                diff = sc1.coords[:, None, :] - sc2.coords[None, :, :]
                d2 = np.sum(diff * diff, axis=-1)
                if float(d2.min()) <= 2.35 * 2.35:
                    # Verify element-aware strict covalent threshold
                    linked = False
                    a1_list = [a for r in sc1.residues for a in r["atoms"]]
                    a2_list = [a for r in sc2.residues for a in r["atoms"]]
                    pairs = np.argwhere(d2 <= 2.35 * 2.35)
                    for p1, p2 in pairs:
                        dist = math.sqrt(float(d2[p1, p2]))
                        if _is_covalent_pair(a1_list[p1][1], a2_list[p2][1], dist, strict=True):
                            linked = True
                            break
                    if linked:
                        comp_graph.add_edge(aid1, aid2)

    meta = None
    results: list[dict[str, Any]] = []

    for comp_asims in nx.connected_components(comp_graph):
        comp_asims_sorted = sorted(comp_asims)
        sc_list = [subchains_by_id[a] for a in comp_asims_sorted]
        total_heavy = sum(sc.n_heavy for sc in sc_list)
        if total_heavy > MAX_HEAVY_ATOMS or total_heavy < MIN_HEAVY_ATOMS:
            continue

        # Quick skip: single non-polymer chain without macrocycle CCD and not unknown/peptide
        if len(sc_list) == 1:
            sc0 = sc_list[0]
            if (not sc0.is_peptide_chain) and (not sc0.has_macro_ccd) and (not sc0.has_unknown_ccd):
                continue

        # Flatten atoms for this component and create lookup maps
        atoms: list[AtomRec] = []
        atom_lookup: dict[tuple[str, str, str], int] = {}
        atom_lookup_auth: dict[tuple[str, str, str], int] = {}
        atom_lookup_asym_atom: dict[tuple[str, str], int] = {}
        res_atom_indices: list[list[int]] = []
        res_meta_list: list[dict[str, Any]] = []
        bonds: list[tuple[int, int, int, bool]] = []
        bond_set: set[tuple[int, int]] = set()
        inter_res_atoms: set[int] = set()

        def _add_bond(u: int, v: int, order: int = 1, arom: bool = False, inter_res: bool = False):
            if u == v:
                return
            k = (min(u, v), max(u, v))
            if k in bond_set:
                return
            bond_set.add(k)
            bonds.append((u, v, order, arom))
            if inter_res:
                inter_res_atoms.add(u)
                inter_res_atoms.add(v)

        for sc in sc_list:
            for r in sc.residues:
                cid = r["comp_id"]
                ccd = ccd_index.get(cid)
                ccd_atoms = ccd["atoms"] if ccd else {}
                r_indices: list[int] = []
                local_map: dict[str, int] = {}
                for aname, el, x, y, z, bf, occ, alt_c in r["atoms"]:
                    chg = ccd_atoms[aname][1] if aname in ccd_atoms else 0
                    idx = len(atoms)
                    atoms.append(
                        AtomRec(
                            idx=idx,
                            asym_id=r["asym_id"],
                            auth_asym_id=r["auth_asym_id"],
                            seq_key=r["seq_key"],
                            seq_num=r["seq_num"],
                            comp_id=cid,
                            atom_name=aname,
                            element=el,
                            charge=chg,
                            x=x,
                            y=y,
                            z=z,
                            bfactor=bf,
                            occ=occ,
                            auth_seq=r["auth_seq"],
                            altloc=alt_c,
                        )
                    )
                    r_indices.append(idx)
                    local_map[aname] = idx
                    atom_lookup[(r["asym_id"], r["seq_key"], aname)] = idx
                    atom_lookup_auth[(r["auth_asym_id"], r["auth_seq"], aname)] = idx
                    if len(sc.residues) == 1:
                        atom_lookup_asym_atom[(r["asym_id"], aname)] = idx

                res_atom_indices.append(r_indices)
                res_meta_list.append(r)

                # Intra-residue bonds from CCD, with a geometric sanity guard that rejects
                # impossible diagonal chord errors in wwPDB CCD definitions (e.g. A1IK5 in 9GH1,
                # where wwPDB erroneously added a 2.391 A CAY-SBI chord across a 5-membered
                # benzothiazole ring and mis-assigned SBI as S+).
                if ccd and ccd["bonds"]:
                    raw_ccd_bonds = []
                    for a1_name, a2_name, order, arom in ccd["bonds"]:
                        # Documented upstream wwPDB/EBI CCD regioisomer misassignment in 4CPS (1T8):
                        # De Rosa et al. (J. Med. Chem. 2014, 57, 6444; SI DOI 10.1021/jm500434q.s001,
                        # pp. S6-S7, S11, S16, S23, S29) show 4CPS is compound 10a (4-(pyridin-4-yl)benzyl),
                        # whereas CCD 1T8 was derived from 4CPT (compound 10b, 4-(pyridin-3-yl)benzyl).
                        # Anchoring 4CPS's para-N onto 1T8's NBG shifted pyridine atom names by +1 vertex
                        # (CBU-CAQ = 1.395 A true ipso bond; CBU-CBT = 2.417 A 1,3-diagonal). Preserve
                        # deposited 3D coordinates and raw atom names verbatim while reconnecting CBU-CAQ.
                        if pdb_id == "4CPS" and cid == "1T8" and {a1_name, a2_name} == {"CBU", "CBT"}:
                            a1_name, a2_name = "CBU", "CAQ"
                        if a1_name in local_map and a2_name in local_map:
                            u_i, v_i = local_map[a1_name], local_map[a2_name]
                            au, av = atoms[u_i], atoms[v_i]
                            d_uv = math.dist((au.x, au.y, au.z), (av.x, av.y, av.z))
                            raw_ccd_bonds.append((a1_name, a2_name, u_i, v_i, order, arom, d_uv))

                    # Build graph of physically normal bonds (<=2.15 A) to detect impossible >2.25 A ring chords
                    g_loc = nx.Graph()
                    for _, _, u_i, v_i, _, _, d_uv in raw_ccd_bonds:
                        if d_uv <= 2.15:
                            g_loc.add_edge(u_i, v_i)

                    dropped_chord_atoms: set[int] = set()
                    for a1_name, a2_name, u_i, v_i, order, arom, d_uv in raw_ccd_bonds:
                        au, av = atoms[u_i], atoms[v_i]
                        is_nonmetal = (au.element in COV_RADIUS and av.element in COV_RADIUS)
                        if (
                            is_nonmetal
                            and {au.element, av.element} != {"S", "S"}
                            and d_uv > 2.25
                            and u_i in g_loc
                            and v_i in g_loc
                            and nx.has_path(g_loc, u_i, v_i)
                            and nx.shortest_path_length(g_loc, u_i, v_i) <= 3
                        ):
                            dropped_chord_atoms.add(u_i)
                            dropped_chord_atoms.add(v_i)
                            continue
                        # Restore IUPAC / 3D-planar Kekule bond orders on A1IK5 after dropping its bogus CAY-SBI chord
                        if cid == "A1IK5":
                            pair_names = {a1_name, a2_name}
                            if pair_names in ({"CAY", "CBJ"}, {"CBB", "CBC"}, {"CBH", "NBG"}):
                                order = 2
                            elif pair_names == {"CBC", "CBJ"}:
                                order = 1
                        # When carboxylic acid DBH forms an amide by losing O9 instead of O17 (e.g. 2WHY Bacillibactin),
                        # remaining O17 is the carbonyl oxygen C21=O17.
                        if cid == "DBH" and "O9" not in local_map and {a1_name, a2_name} == {"C21", "O17"}:
                            order = 2
                        _add_bond(u_i, v_i, order, arom, inter_res=False)

                    # Neutralize trivalent S+ charge artifact if its bogus chord bond was removed
                    for da in dropped_chord_atoms:
                        if atoms[da].element == "S" and atoms[da].charge == 1:
                            atoms[da].charge = 0
                else:
                    # Fallback: 3D distance bonds within unknown/unindexed residue
                    n_loc = len(r_indices)
                    for ii in range(n_loc):
                        ai = atoms[r_indices[ii]]
                        for jj in range(ii + 1, n_loc):
                            aj = atoms[r_indices[jj]]
                            d = math.dist((ai.x, ai.y, ai.z), (aj.x, aj.y, aj.z))
                            if _is_covalent_pair(ai.element, aj.element, d, strict=False):
                                _add_bond(ai.idx, aj.idx, 1, False, inter_res=False)

        # Track current bond order sum per atom to reject impossible valence artifacts
        # both in sequential polymer fallback (e.g. 1NIL C=[O+]-N) and _struct_conn (e.g. 5TGH).
        val_sum = [0] * len(atoms)
        for bu, bv, order, _ in bonds:
            ov = order if order <= 4 else 1
            val_sum[bu] += ov
            val_sum[bv] += ov

        # Track consecutive residue pairs that already have an explicit _struct_conn 'covale' bond
        # touching r1.C or r2.N (e.g. lactones MVA4.C-DSN5.OG in 7X9F, reduced amides RTY2.C6-PRO3.N
        # in 1B6J/1CPI, thioamides BB9.CB-GLY/SER.N in 2XJI/2XJH) so heuristic sequential C->N linking
        # never draws a spurious 2.4-2.9 A C-N bond on top of or blocking the true annotated link.
        comp_set = set(comp_asims_sorted)
        explicit_covale_pairs: dict[tuple[tuple[str, str], tuple[str, str]], list[tuple[str, str]]] = {}
        for c in intra_small_conns:
            if c["type"] != "covale" or c["a1"] not in comp_set or c["a2"] not in comp_set:
                continue
            for k1, k2 in (
                ((c["a1"], c["s1"]), (c["a2"], c["s2"])),
                ((c["auth_a1"], c["auth_s1"]), (c["auth_a2"], c["auth_s2"])),
            ):
                if k1[0] and k2[0]:
                    explicit_covale_pairs.setdefault((k1, k2), []).append((c["at1"].upper(), c["at2"].upper()))
                    explicit_covale_pairs.setdefault((k2, k1), []).append((c["at2"].upper(), c["at1"].upper()))

        # Sequential polymer bonds inside each polymer/branched subchain
        offset = 0
        for sc in sc_list:
            n_r = len(sc.residues)
            if sc.entity_type == "polymer" and n_r >= 2:
                for k in range(n_r - 1):
                    idx1_list = res_atom_indices[offset + k]
                    idx2_list = res_atom_indices[offset + k + 1]
                    r1 = res_meta_list[offset + k]
                    r2 = res_meta_list[offset + k + 1]
                    # Check if _struct_conn already defines a covalent linkage between r1 and r2
                    exp_links = (
                        explicit_covale_pairs.get(((r1["asym_id"], r1["seq_key"]), (r2["asym_id"], r2["seq_key"])))
                        or explicit_covale_pairs.get(((r1["auth_asym_id"], r1["auth_seq"]), (r2["auth_asym_id"], r2["auth_seq"])))
                    )
                    if exp_links and any(at1 == "C" or at2 == "N" for at1, at2 in exp_links):
                        continue
                    # Check standard C -> N peptide bond first.
                    # Allow 0.85..2.90 A when sequence numbers are strictly consecutive and C-term OXT is absent
                    # (handles short bonds in averaged NMR / tight X-ray like 1NIL/2BR8 H and stretched bonds in 1XQ7/3BO7).
                    c_idx = atom_lookup.get((r1["asym_id"], r1["seq_key"], "C"))
                    n_idx = atom_lookup.get((r2["asym_id"], r2["seq_key"], "N"))
                    has_oxt = (r1["asym_id"], r1["seq_key"], "OXT") in atom_lookup
                    is_consec = (r2["seq_num"] == r1["seq_num"] + 1)
                    max_cn = 2.90 if (is_consec and not has_oxt) else 2.00
                    min_cn = 0.85 if (is_consec and not has_oxt) else 1.05
                    bonded_seq = False
                    if c_idx is not None and n_idx is not None:
                        ac, an = atoms[c_idx], atoms[n_idx]
                        d_cn = math.dist((ac.x, ac.y, ac.z), (an.x, an.y, an.z))
                        if exp_links and d_cn > 1.75:
                            continue
                        if min_cn <= d_cn <= max_cn:
                            if (min(c_idx, n_idx), max(c_idx, n_idx)) not in bond_set:
                                _add_bond(c_idx, n_idx, 1, False, inter_res=True)
                                val_sum[c_idx] += 1
                                val_sum[n_idx] += 1
                            bonded_seq = True
                    if not bonded_seq:
                        # Handle depsipeptides (C-O), beta-peptides, non-standard backbone names
                        # with valence checking so carbonyl O (=O, val 2) never bonds to N.
                        best_pair = None
                        best_d = 999.0
                        for u in idx1_list:
                            au = atoms[u]
                            if val_sum[u] + 1 > MAX_VALENCE.get(au.element, 4):
                                continue
                            for v in idx2_list:
                                av = atoms[v]
                                if val_sum[v] + 1 > MAX_VALENCE.get(av.element, 4):
                                    continue
                                d = math.dist((au.x, au.y, au.z), (av.x, av.y, av.z))
                                if d < best_d and _is_covalent_pair(au.element, av.element, d, strict=False):
                                    best_d = d
                                    best_pair = (u, v)
                        if best_pair is not None:
                            if (min(best_pair[0], best_pair[1]), max(best_pair[0], best_pair[1])) not in bond_set:
                                _add_bond(best_pair[0], best_pair[1], 1, False, inter_res=True)
                                val_sum[best_pair[0]] += 1
                                val_sum[best_pair[1]] += 1
            offset += n_r

        # Explicit _struct_conn bonds within component
        has_explicit_disulf = False
        has_explicit_head_to_tail = False
        has_gapped_cyclic_annot = False

        comp_set = set(comp_asims_sorted)
        for sc in sc_list:
            if sc.poly_type == "cyclic-pseudo-peptide":
                has_gapped_cyclic_annot = True

        def _lookup_atom(asym: str, seq: str, atom_name: str, auth_a: str, auth_s: str, comp_id: str = "") -> int | None:
            # For branched carbohydrate / multi-residue non-polymer subchains (e.g. Decaplanin BGC-RAM
            # disaccharide in 1HH3/1HHC/1HHF/1HHA), label_seq_id is empty ("."), so (asym, "", atom_name)
            # collides across distinct monosaccharides. Prefer auth_asym/auth_seq whenever seq is empty.
            if seq:
                idx = atom_lookup.get((asym, seq, atom_name))
                if idx is not None and (not comp_id or atoms[idx].comp_id == comp_id):
                    return idx
            idx = atom_lookup_auth.get((auth_a, auth_s, atom_name))
            if idx is not None and (not comp_id or atoms[idx].comp_id == comp_id):
                return idx
            idx = atom_lookup_asym_atom.get((asym, atom_name))
            if idx is not None and (not comp_id or atoms[idx].comp_id == comp_id):
                return idx
            if not seq:
                idx = atom_lookup.get((asym, seq, atom_name))
                if idx is not None and (not comp_id or atoms[idx].comp_id == comp_id):
                    return idx
            return None

        # Process 'covale' before 'disulf' so true thioacetal C-S bonds (e.g. Echinomycin N2C.CB-NCY.SG)
        # saturate sulfur valence before evaluating any spurious automated 'disulf' S-S records.
        # Then resolve 'disulf' records via maximum-cardinality matching (tie-broken by proximity to
        # ideal disulfide bond length 2.038 A) so each cysteine SG forms at most ONE disulfide bond,
        # eliminating hypervalent S-S tangles in cystine-knot peptides (e.g. 2L1J, 2MSO, 31CW, 5ZNU, 9RV3).
        covale_conns = [c for c in intra_small_conns if c["type"] == "covale"]
        disulf_conns = [c for c in intra_small_conns if c["type"] == "disulf"]

        def _validate_conn(c: dict) -> tuple[bool, int | None, int | None, float]:
            u = _lookup_atom(c["a1"], c["s1"], c["at1"], c["auth_a1"], c["auth_s1"], c.get("c1", ""))
            v = _lookup_atom(c["a2"], c["s2"], c["at2"], c["auth_a2"], c["auth_s2"], c.get("c2", ""))
            if u is None or v is None or u == v:
                return True, u, v, 0.0
            au, av = atoms[u], atoms[v]
            if (c["c1"] and au.comp_id != c["c1"]) or (c["c2"] and av.comp_id != c["c2"]):
                return False, u, v, 0.0
            if (c.get("alt1") and au.altloc and c["alt1"] != au.altloc) or (c.get("alt2") and av.altloc and c["alt2"] != av.altloc):
                return False, u, v, 0.0
            if c["type"] == "covale":
                if au.element == "O" and au.atom_name == "O" and val_sum[u] >= 2 and av.element in ("N", "O"):
                    c_alt = atom_lookup.get((au.asym_id, au.seq_key, "C"))
                    if c_alt is not None and c_alt != v and val_sum[c_alt] + 1 <= 4:
                        ac = atoms[c_alt]
                        if 0.85 <= math.dist((ac.x, ac.y, ac.z), (av.x, av.y, av.z)) <= 2.10:
                            u, au = c_alt, ac
                elif av.element == "O" and av.atom_name == "O" and val_sum[v] >= 2 and au.element in ("N", "O"):
                    c_alt = atom_lookup.get((av.asym_id, av.seq_key, "C"))
                    if c_alt is not None and c_alt != u and val_sum[c_alt] + 1 <= 4:
                        ac = atoms[c_alt]
                        if 0.85 <= math.dist((au.x, au.y, au.z), (ac.x, ac.y, ac.z)) <= 2.10:
                            v, av = c_alt, ac
            d_uv = math.dist((au.x, au.y, au.z), (av.x, av.y, av.z))
            if d_uv < 0.85 or d_uv > 3.20:
                return False, u, v, d_uv
            if c["type"] == "disulf" and (val_sum[u] >= 2 or val_sum[v] >= 2):
                return False, u, v, d_uv
            if c["type"] == "disulf" and _share_coordinated_metal(au, av):
                return False, u, v, d_uv
            if (min(u, v), max(u, v)) not in bond_set:
                if val_sum[u] + 1 > MAX_VALENCE.get(au.element, 4) or val_sum[v] + 1 > MAX_VALENCE.get(av.element, 4):
                    return False, u, v, d_uv
            return True, u, v, d_uv

        accepted_conns: list[tuple[dict, int | None, int | None]] = []

        for c in covale_conns:
            if c["a1"] not in comp_set or c["a2"] not in comp_set:
                continue
            ok, u, v, _ = _validate_conn(c)
            if not ok:
                continue
            accepted_conns.append((c, u, v))
            if u is not None and v is not None and u != v:
                if (min(u, v), max(u, v)) not in bond_set:
                    _add_bond(u, v, 1, False, inter_res=True)
                    val_sum[u] += 1
                    val_sum[v] += 1

        # Collect valid disulfide candidates and select an optimal 1-to-1 matching
        disulf_resolved: list[tuple[dict, int, int, float]] = []
        disulf_unresolved: list[tuple[dict, int | None, int | None]] = []
        for c in disulf_conns:
            if c["a1"] not in comp_set or c["a2"] not in comp_set:
                continue
            ok, u, v, d_uv = _validate_conn(c)
            if not ok:
                continue
            if u is not None and v is not None and u != v:
                disulf_resolved.append((c, u, v, d_uv))
            else:
                disulf_unresolved.append((c, u, v))

        if disulf_resolved:
            dg = nx.Graph()
            edge_map: dict[tuple[int, int], tuple[dict, int, int, float]] = {}
            for c, u, v, d_uv in disulf_resolved:
                key = (min(u, v), max(u, v))
                w = 100.0 - abs(d_uv - 2.038)
                if key not in edge_map or w > (100.0 - abs(edge_map[key][3] - 2.038)):
                    edge_map[key] = (c, u, v, d_uv)
                    dg.add_edge(key[0], key[1], weight=w)
            matched_pairs = nx.max_weight_matching(dg, maxcardinality=True)
            for mu, mv in matched_pairs:
                key = (min(mu, mv), max(mu, mv))
                c, u, v, _ = edge_map[key]
                accepted_conns.append((c, u, v))
                if (min(u, v), max(u, v)) not in bond_set:
                    _add_bond(u, v, 1, False, inter_res=True)
                    val_sum[u] += 1
                    val_sum[v] += 1
        for c, u, v in disulf_unresolved:
            accepted_conns.append((c, u, v))

        for c, u, v in accepted_conns:
            if c["type"] == "disulf":
                has_explicit_disulf = True
            # Detect genuine intra-chain cyclization annotations (excluding skipped-number linear C->N bonds
            # like 7BBP/5CGG/5LVS and bogus CA-CA traces like 2PPS).
            if c["a1"] == c["a2"] and c["s1"] and c["s2"]:
                try:
                    i1, i2 = int(c["s1"]), int(c["s2"])
                    span = abs(i1 - i2)
                    at1, at2 = c["at1"].upper(), c["at2"].upper()
                    if c["type"] == "disulf" and span >= 2:
                        has_gapped_cyclic_annot = True
                    elif c["type"] == "covale" and span >= 3 and not (at1 == "CA" and at2 == "CA"):
                        if {at1, at2} == {"N", "C"}:
                            # True head-to-tail cyclization connects C of HIGHER residue back to N of LOWER residue
                            is_reverse_ht = (at1 == "N" and i1 < i2) or (at2 == "N" and i2 < i1)
                            if is_reverse_ht:
                                has_gapped_cyclic_annot = True
                                has_explicit_head_to_tail = True
                        else:
                            # Side-chain / non-backbone crosslink spanning >= 3 residues
                            has_gapped_cyclic_annot = True
                except ValueError:
                    pass

        # Unannotated 3D covalent crosslink / cyclization fallback across different residues.
        # Guard against steric clashes: never draw unannotated 3D bonds between clashing residue
        # pairs (min atom distance < 1.05 A, e.g. 6R7Q Val6-Met9 at 0.64 A), and skip unannotated
        # 3D fallback entirely in severely collapsed coordinate sets (>=5 overlaps <0.85 A,
        # e.g. legacy NMR 1NIL/2I2J) so only true CCD + sequential + _struct_conn bonds define the 2D graph.
        n_res_total = len(res_atom_indices)
        if n_res_total >= 2:
            coords_all = np.array([(a.x, a.y, a.z) for a in atoms], dtype=np.float32)
            diff = coords_all[:, None, :] - coords_all[None, :, :]
            d2 = np.sum(diff * diff, axis=-1)
            res_of_atom = np.empty(len(atoms), dtype=np.int32)
            for ri, idxs in enumerate(res_atom_indices):
                for idx in idxs:
                    res_of_atom[idx] = ri

            total_severe_clashes = int(np.sum(np.triu(d2 < 0.85 * 0.85, k=1)))
            if total_severe_clashes < 5:
                clashing_res_pairs: set[tuple[int, int]] = set()
                clash_pairs = np.argwhere(np.triu(d2 < 1.05 * 1.05, k=1))
                for cu, cv in clash_pairs:
                    r1_i, r2_i = int(res_of_atom[cu]), int(res_of_atom[cv])
                    if r1_i != r2_i:
                        clashing_res_pairs.add((min(r1_i, r2_i), max(r1_i, r2_i)))

                raw_cand_pairs = np.argwhere(np.triu(d2 <= 2.35 * 2.35, k=1))
                sorted_cands = []
                for cu, cv in raw_cand_pairs:
                    u, v = int(cu), int(cv)
                    au, av = atoms[u], atoms[v]
                    d = math.sqrt(float(d2[u, v]))
                    score = abs(d - 2.038) if (au.element == "S" and av.element == "S") else d
                    sorted_cands.append((score, u, v, d))
                sorted_cands.sort(key=lambda x: x[0])
                for _, u, v, d in sorted_cands:
                    ru, rv = int(res_of_atom[u]), int(res_of_atom[v])
                    if ru == rv:
                        continue
                    if (min(ru, rv), max(ru, rv)) in clashing_res_pairs:
                        continue
                    if (u, v) in bond_set:
                        continue
                    au, av = atoms[u], atoms[v]
                    if not _is_covalent_pair(au.element, av.element, d, strict=True):
                        continue
                    if val_sum[u] + 1 > MAX_VALENCE.get(au.element, 4):
                        continue
                    if val_sum[v] + 1 > MAX_VALENCE.get(av.element, 4):
                        continue
                    if au.element == "S" and av.element == "S" and (val_sum[u] >= 2 or val_sum[v] >= 2):
                        continue
                    if au.element == "S" and av.element == "S" and _share_coordinated_metal(au, av):
                        continue
                    _add_bond(u, v, 1, False, inter_res=True)
                    val_sum[u] += 1
                    val_sum[v] += 1
                    if au.element == "S" and av.element == "S":
                        has_explicit_disulf = True
                    if {au.atom_name, av.atom_name} == {"N", "C"} and abs(au.seq_num - av.seq_num) >= 2:
                        has_explicit_head_to_tail = True

        # Quick graph cycle check before expensive RDKit sanitization
        g_quick = nx.Graph()
        g_quick.add_nodes_from(range(len(atoms)))
        g_quick.add_edges_from((u, v) for u, v, _, _ in bonds)
        mcb_quick = _fast_cycle_basis(g_quick)
        max_ring_quick = max((len(c) for c in mcb_quick), default=0)
        if max_ring_quick < 7 and not has_gapped_cyclic_annot:
            continue

        # Multi-fragment cleanup: when a cyclic peptide component contains extra disconnected
        # fragments that do NOT contain a macrocycle ring (e.g. a detached linear tail across a
        # crystal break, a detached sugar on a disordered sidechain, or a misplaced NH2 cap),
        # drop those non-macrocycle fragments so the intact cyclic peptide is preserved cleanly.
        trimmed_frags = 0
        if nx.number_connected_components(g_quick) > 1 and max_ring_quick >= 9:
            ring_nodes_ge9: set[int] = set()
            for c in mcb_quick:
                if len(c) >= 9:
                    ring_nodes_ge9.update(c)
            if ring_nodes_ge9:
                kept_nodes: set[int] = set()
                n_ccs = 0
                for cc in nx.connected_components(g_quick):
                    n_ccs += 1
                    if cc & ring_nodes_ge9:
                        kept_nodes.update(cc)
                if kept_nodes and len(kept_nodes) < len(atoms):
                    trimmed_frags = n_ccs - sum(1 for cc in nx.connected_components(g_quick) if cc & ring_nodes_ge9)
                    old_to_new: dict[int, int] = {}
                    new_atoms: list[AtomRec] = []
                    kept_res_keys: set[tuple[str, str, int, str]] = set()
                    for old_idx in sorted(kept_nodes):
                        new_idx = len(new_atoms)
                        old_to_new[old_idx] = new_idx
                        a_old = atoms[old_idx]
                        new_atoms.append(
                            AtomRec(
                                idx=new_idx,
                                asym_id=a_old.asym_id,
                                auth_asym_id=a_old.auth_asym_id,
                                seq_key=a_old.seq_key,
                                seq_num=a_old.seq_num,
                                comp_id=a_old.comp_id,
                                atom_name=a_old.atom_name,
                                element=a_old.element,
                                charge=a_old.charge,
                                x=a_old.x,
                                y=a_old.y,
                                z=a_old.z,
                                bfactor=a_old.bfactor,
                                occ=a_old.occ,
                                auth_seq=a_old.auth_seq,
                            )
                        )
                        kept_res_keys.add((a_old.asym_id, a_old.seq_key, a_old.seq_num, a_old.comp_id))
                    new_bonds = [
                        (old_to_new[u], old_to_new[v], order, arom)
                        for u, v, order, arom in bonds
                        if u in old_to_new and v in old_to_new
                    ]
                    new_inter = {old_to_new[i] for i in inter_res_atoms if i in old_to_new}
                    new_sc_list: list[SubchainInfo] = []
                    for sc in sc_list:
                        kept_res = [
                            r for r in sc.residues
                            if (r["asym_id"], r["seq_key"], r["seq_num"], r["comp_id"]) in kept_res_keys
                        ]
                        if kept_res:
                            new_sc_list.append(
                                SubchainInfo(
                                    asym_id=sc.asym_id,
                                    auth_asym_id=sc.auth_asym_id,
                                    entity_id=sc.entity_id,
                                    entity_type=sc.entity_type,
                                    poly_type=sc.poly_type,
                                    entity_desc=sc.entity_desc,
                                    residues=kept_res,
                                    n_heavy=sum(len(r["atoms"]) for r in kept_res),
                                    is_peptide_chain=sc.is_peptide_chain,
                                    is_nucleic_chain=sc.is_nucleic_chain,
                                    has_macro_ccd=sc.has_macro_ccd,
                                    has_unknown_ccd=sc.has_unknown_ccd,
                                    n_peptide_res=sc.n_peptide_res,
                                )
                            )
                    atoms = new_atoms
                    bonds = new_bonds
                    inter_res_atoms = new_inter
                    if new_sc_list:
                        sc_list = new_sc_list

        # Build RDKit 3D Mol & classify
        mol, sanitized = _build_rdkit_mol(atoms, bonds, inter_res_atoms)
        if mol is None:
            continue

        cov_to_rec = any(a in covalent_to_receptor_asims for a in comp_asims_sorted)
        clf = _classify_component(
            mol=mol,
            sanitized=sanitized,
            atoms=atoms,
            bonds=bonds,
            subchains=sc_list,
            ccd_index=ccd_index,
            has_explicit_disulf=has_explicit_disulf,
            has_explicit_head_to_tail=has_explicit_head_to_tail,
            has_gapped_cyclic_annot=has_gapped_cyclic_annot,
            covalent_to_receptor=cov_to_rec,
        )
        if clf is None:
            continue

        if meta is None:
            meta = _extract_pdb_metadata(block, pdb_id)

        # Check per-copy 3D heavy-atom contacts against non-self Protein, DNA, and RNA polymers:
        #   - Protein: >=50 residues & >256 heavy atoms within 5.0 A (or covalent_to_receptor)
        #   - DNA / RNA: >=2 nucleotides with >=3 heavy-atom pairs <=4.5 A involving >=2 distinct CP atoms
        comp_coords = np.array([(a.x, a.y, a.z) for a in atoms], dtype=np.float32)
        self_asym_set = set(comp_asims_sorted)
        has_protein_receptor = bool(cov_to_rec)
        protein_partner_chains: list[str] = []
        if large_receptor_coords:
            cmin5 = comp_coords.min(axis=0) - 5.0
            cmax5 = comp_coords.max(axis=0) + 5.0
            for r_asym, r_auth, rcoords in large_receptor_coords:
                if r_asym in self_asym_set:
                    continue
                mask = np.all((rcoords >= cmin5) & (rcoords <= cmax5), axis=1)
                if not np.any(mask):
                    continue
                sub_r = rcoords[mask]
                diff_r = comp_coords[:, None, :] - sub_r[None, :, :]
                if float(np.sum(diff_r * diff_r, axis=-1).min()) <= 25.0:
                    has_protein_receptor = True
                    if r_auth not in protein_partner_chains:
                        protein_partner_chains.append(r_auth)

        def _check_nucleic_contacts(pool: list[tuple[str, str, np.ndarray]]) -> tuple[bool, list[str]]:
            if not pool:
                return False, []
            cmin45 = comp_coords.min(axis=0) - 4.5
            cmax45 = comp_coords.max(axis=0) + 4.5
            total_pairs = 0
            cp_atom_hits: set[int] = set()
            hit_chains: list[str] = []
            for r_asym, r_auth, rcoords in pool:
                if r_asym in self_asym_set:
                    continue
                mask = np.all((rcoords >= cmin45) & (rcoords <= cmax45), axis=1)
                if not np.any(mask):
                    continue
                sub_r = rcoords[mask]
                diff_r = comp_coords[:, None, :] - sub_r[None, :, :]
                m45 = np.sum(diff_r * diff_r, axis=-1) <= 20.25
                cnt = int(m45.sum())
                if cnt > 0:
                    total_pairs += cnt
                    cp_atom_hits.update(np.where(m45)[0].tolist())
                    if r_auth not in hit_chains:
                        hit_chains.append(r_auth)
            return (total_pairs >= 3 and len(cp_atom_hits) >= 2), hit_chains

        has_dna_receptor, dna_partner_chains = _check_nucleic_contacts(dna_receptor_coords)
        has_rna_receptor, rna_partner_chains = _check_nucleic_contacts(rna_receptor_coords)
        binding_partners: list[str] = []
        partner_chains: dict[str, list[str]] = {}
        if has_protein_receptor:
            binding_partners.append("protein")
            if protein_partner_chains:
                partner_chains["protein"] = sorted(protein_partner_chains)
        if has_dna_receptor:
            binding_partners.append("dna")
            partner_chains["dna"] = sorted(dna_partner_chains)
        if has_rna_receptor:
            binding_partners.append("rna")
            partner_chains["rna"] = sorted(rna_partner_chains)
        has_receptor = bool(binding_partners)

        mean_bfactor = round(float(np.mean([a.bfactor for a in atoms])), 2)
        mean_occ = round(float(np.mean([a.occ for a in atoms])), 3)
        auth_chains = sorted({a.auth_asym_id for a in atoms})
        entity_descs = list(dict.fromkeys(sc.entity_desc for sc in sc_list if sc.entity_desc))
        atom_labels = [
            f"{a.auth_asym_id}:{a.comp_id}:{a.auth_seq}:{a.atom_name}:{a.occ:.2f}"
            for a in atoms
        ]

        record = {
            **meta,
            "asym_ids": comp_asims_sorted,
            "auth_chains": auth_chains,
            "entity_types": sorted({sc.entity_type for sc in sc_list if sc.entity_type}),
            "poly_types": sorted({sc.poly_type for sc in sc_list if sc.poly_type}),
            "entity_desc": "; ".join(entity_descs),
            "has_protein_receptor": has_protein_receptor,
            "has_dna_receptor": has_dna_receptor,
            "has_rna_receptor": has_rna_receptor,
            "has_receptor": has_receptor,
            "binding_partners": binding_partners,
            "partner_chains": partner_chains,
            "mean_bfactor": mean_bfactor,
            "mean_occupancy": mean_occ,
            "trimmed_non_ring_fragments": trimmed_frags,
            "atom_labels": atom_labels,
            **clf,
        }
        results.append(record)

    return results
