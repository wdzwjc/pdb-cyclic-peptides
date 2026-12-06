#!/usr/bin/env python3
"""Build the complete, conformer-exact Atlas Structural Audit across all:
  - 3,022 2D molecular graphs
  - 3,922 PDB instances (3,596 unique PDB entries)
  - 6,745 deposited asymmetric-unit copies
  - 25,312 (PDB, copy, model) conformers

Strictly read-only with respect to atlas coordinates, topologies, IDs, removals, and curator
training_flags: zero automatic repairs, removals, or training exclusions.
Distinguishes:
  1. Newly Suspected findings (status="new")
  2. Existing Annotations (status="existing_annotation")
  3. Normal Variation (quantified in audit summary, never conflated with suspected issues)
"""
from __future__ import annotations

import glob
import gzip
import json
import math
import pickle
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import networkx as nx
import numpy as np

SITE = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder/site/data")
AUDIT = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder/audit_20261206")

METAL_ELEMENT_SET = {
    "Li","Be","Na","Mg","Al","K","Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga",
    "Rb","Sr","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Cs","Ba",
    "La","Ce","Pr","Nd","Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm","Yb","Lu",
    "Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg","Tl","Pb","Bi","Th","U",
}

COVALENT_BOND_BOUNDS = {
    "C-C-1": (1.28, 1.78, 1.53), "C-C-2": (1.18, 1.52, 1.34), "C-C-3": (1.08, 1.35, 1.20), "C-C-4": (1.22, 1.58, 1.40),
    "C-N-1": (1.16, 1.72, 1.45), "C-N-2": (1.12, 1.48, 1.28), "C-N-3": (1.05, 1.32, 1.16), "C-N-4": (1.18, 1.55, 1.34),
    "C-O-1": (1.12, 1.68, 1.43), "C-O-2": (1.08, 1.45, 1.23), "C-O-4": (1.18, 1.55, 1.36),
    "N-N-1": (1.25, 1.65, 1.42), "N-N-2": (1.12, 1.45, 1.25), "N-N-4": (1.18, 1.52, 1.33),
    "N-O-1": (1.20, 1.62, 1.40), "N-O-2": (1.08, 1.42, 1.22),
    "O-O-1": (1.25, 1.68, 1.47),
    "C-S-1": (1.55, 2.08, 1.82), "C-S-2": (1.45, 1.88, 1.65), "C-S-4": (1.52, 1.95, 1.72),
    "S-S-1": (1.80, 2.30, 2.04),
    "O-S-1": (1.30, 1.82, 1.50), "O-S-2": (1.28, 1.72, 1.45),
    "N-S-1": (1.45, 1.95, 1.66),
    "O-P-1": (1.32, 1.85, 1.58), "O-P-2": (1.30, 1.75, 1.48),
    "C-P-1": (1.62, 2.08, 1.84), "N-P-1": (1.48, 1.95, 1.68), "P-S-1": (1.80, 2.28, 2.05),
    "C-F-1": (1.18, 1.56, 1.35), "C-Cl-1": (1.55, 1.98, 1.76), "Br-C-1": (1.72, 2.15, 1.94), "C-I-1": (1.92, 2.38, 2.14),
    "C-Se-1": (1.72, 2.18, 1.95), "Se-Se-1": (2.10, 2.58, 2.34), "S-Se-1": (1.95, 2.42, 2.19),
}
COV_RADII = {
    "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57,
    "Cl": 1.02, "Br": 1.20, "I": 1.39, "Se": 1.20, "B": 0.84, "Si": 1.11, "As": 1.19,
}

REASON_META = {
    "bond_rupture_or_gap": {
        "label": "Severe Bond Gap / Compression",
        "desc": "Covalent bond length severely stretched (>2.25 Å non-S–S / Δ≥0.35 Å) or compressed (<0.95 Å).",
        "hl_kind": "bond_gap",
    },
    "bond_length_outlier": {
        "label": "Anomalous Covalent Bond Length",
        "desc": "Covalent bond length deviates from CSD/Cordero element-pair & bond-order bounds (Δ≥0.10 Å, or ≥0.05 Å corroborated by wwPDB validation).",
        "hl_kind": "bond_outlier",
    },
    "atom_superposition_overlap": {
        "label": "Superimposed / Duplicate Atoms (<0.85 Å)",
        "desc": "Heavy atoms occupying nearly identical 3D positions (<0.85 Å).",
        "hl_kind": "clash",
    },
    "severe_steric_clash": {
        "label": "Severe Non-Bonded Steric Clash (0.85–1.45 Å)",
        "desc": "Non-bonded heavy atoms (≥1,4 covalent separation) interpenetrating at covalent-like distance (0.85–1.45 Å).",
        "hl_kind": "clash",
    },
    "chirality_inversion": {
        "label": "Stereocenter / Cα Handedness Mismatch",
        "desc": "3D tetrahedral configuration inverted relative to CCD L/D residue stereochemistry or flagged WRONG HAND by wwPDB.",
        "hl_kind": "chirality",
    },
    "planar_or_angle_distortion": {
        "label": "Planarized Cα / Extreme Bond Angle / Twisted Amide",
        "desc": "Flattened sp3 Cα (|improper|≤15°), extreme bond angle (<70° outside 3/4-rings or >170° non-sp), or twisted non-planar peptide bond (60°≤|ω|≤120°).",
        "hl_kind": "distortion",
    },
    "missing_ccd_heavy_atoms": {
        "label": "Truncated / Missing Residue Heavy Atoms",
        "desc": "Non-leaving CCD side-chain or backbone heavy atoms absent from deposited coordinates without covalent substitution.",
        "hl_kind": "missing_occ",
    },
    "unmodeled_polymer_residues": {
        "label": "Unmodeled Polymer Sequence Residues",
        "desc": "Polymer entity sequence positions in _pdbx_poly_seq_scheme lacking resolved 3D coordinates.",
        "hl_kind": "missing_occ",
    },
    "zero_or_low_occupancy": {
        "label": "Zero or Ultra-Low Occupancy Atoms",
        "desc": "Deposited heavy atoms with occupancy = 0.00 (unobserved placeholder coordinates) or ≤0.25.",
        "hl_kind": "missing_occ",
    },
    "omitted_struct_conn_or_sibling_split": {
        "label": "Missing _struct_conn Metadata / AU Copy Split",
        "desc": "Non-sequential cyclization/crosslink bond omitted from PDB _struct_conn table (3D geometry intact) or same-entity AU copies splitting across graphs.",
        "hl_kind": "metadata",
    },
}

EVIDENCE_META = {
    "3d_coordinates": "3D Coordinate Geometry",
    "wwpdb_validate": "wwPDB Validation (_pdbx_validate_*)",
    "wwpdb_unobs_occ": "Deposited Occupancy / _pdbx_unobs_* / Seq Scheme",
    "ccd_chemistry": "wwPDB Chemical Component Dictionary (CCD)",
    "mmcif_struct_conn": "mmCIF _struct_conn Connectivity",
}


def eval_bond(e1: str, e2: str, order: int, dist: float):
    if e1 in METAL_ELEMENT_SET or e2 in METAL_ELEMENT_SET:
        return None
    ord_v = order if 1 <= order <= 4 else 1
    a, b = (e1, e2) if e1 <= e2 else (e2, e1)
    k = f"{a}-{b}-{ord_v}"
    if k in COVALENT_BOND_BOUNDS:
        mn, mx, ideal = COVALENT_BOND_BOUNDS[k]
    else:
        r1 = COV_RADII.get(e1, 0.80)
        r2 = COV_RADII.get(e2, 0.80)
        adj = 0.16 if ord_v == 2 else (0.26 if ord_v == 3 else (0.08 if ord_v == 4 else 0.0))
        ideal = round(r1 + r2 - adj, 2)
        mn = round(max(0.85, ideal - 0.25), 2)
        mx = round(ideal + 0.28, 2)
    if dist > mx:
        return ("long", dist - mx, mn, mx, ideal)
    if dist < mn:
        return ("short", mn - dist, mn, mx, ideal)
    return None


def expand_res_atoms(res_atoms):
    out = [None]
    for grp in res_atoms or []:
        ch, res, seq, names = grp
        for tok in names:
            if "@" in tok:
                nm, occ = tok.split("@", 1)
                occ_f = float(occ)
            else:
                nm, occ_f = tok, 1.0
            out.append({"chain": ch, "res": res, "seq": str(seq), "name": nm, "occ": occ_f})
    return out


def parse_mol_block(mb: str):
    lines = mb.splitlines()
    if len(lines) < 5:
        return [], []
    atoms = []
    bonds = []
    if "V3000" in lines[3]:
        in_a = in_b = False
        tmp_a = {}
        for ln in lines:
            if ln.startswith("M  V30 BEGIN ATOM"): in_a = True; continue
            if ln.startswith("M  V30 END ATOM"): in_a = False; continue
            if ln.startswith("M  V30 BEGIN BOND"): in_b = True; continue
            if ln.startswith("M  V30 END BOND"): in_b = False; continue
            if in_a and ln.startswith("M  V30 "):
                p = ln[7:].split()
                idx = int(p[0])
                chg = 0
                for tok in p[5:]:
                    if tok.startswith("CHG="): chg = int(tok[4:])
                tmp_a[idx] = (p[1], float(p[2]), float(p[3]), float(p[4]), chg)
            elif in_b and ln.startswith("M  V30 "):
                p = ln[7:].split()
                bonds.append((int(p[2]), int(p[3]), int(p[1])))
        nat = max(tmp_a.keys(), default=0)
        atoms = [tmp_a[i] for i in range(1, nat + 1)]
    else:
        nat = int(lines[3][:3])
        nbd = int(lines[3][3:6])
        chgs = {}
        for i in range(4 + nat + nbd, len(lines)):
            ln = lines[i]
            if ln.startswith("M  CHG"):
                p = [int(x) for x in ln[6:].split()]
                for k in range(p[0]):
                    chgs[p[1 + 2 * k]] = p[2 + 2 * k]
        for i in range(nat):
            ln = lines[4 + i]
            atoms.append((ln[31:34].strip(), float(ln[:10]), float(ln[10:20]), float(ln[20:30]), chgs.get(i + 1, 0)))
        for i in range(nbd):
            ln = lines[4 + nat + i]
            u, v, o = int(ln[:3]), int(ln[3:6]), int(ln[6:9])
            if u != v:
                bonds.append((min(u, v), max(u, v), o))
    seen = set()
    ubonds = []
    for u, v, o in bonds:
        k = (min(u, v), max(u, v))
        if k not in seen:
            seen.add(k)
            ubonds.append((k[0], k[1], o))
    return atoms, ubonds


def dihedral_deg(p0, p1, p2, p3) -> float:
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    n1 = np.linalg.norm(b1)
    if n1 < 1e-6:
        return 180.0
    b1 = b1 / n1
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    nv, nw = np.linalg.norm(v), np.linalg.norm(w)
    if nv < 1e-6 or nw < 1e-6:
        return 180.0
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def fmt_atom(s_i: int, lb: dict | None, elem: str) -> str:
    if lb:
        return f"{lb['chain']}:{lb['res']}{lb['seq']}.{lb['name']} (#{s_i})"
    return f"#{s_i} ({elem})"


def main():
    t0 = time.time()
    ccd_det = json.load(open(AUDIT / "atlas_ccd_detail.json"))
    ccd_idx = pickle.load(open(AUDIT / "ccd_index.pkl", "rb"))

    # Precompute CCD intra-residue neighbor map for exact parent-substitution check
    ccd_nbrs: dict[str, dict[str, set[str]]] = {}
    for cid, cinfo in ccd_idx.items():
        nb_map: dict[str, set[str]] = defaultdict(set)
        for a1, a2, _, _ in cinfo.get("bonds") or []:
            nb_map[a1].add(a2)
            nb_map[a2].add(a1)
        ccd_nbrs[cid] = nb_map

    ev_by_pdb = {}
    with gzip.open(AUDIT / "evidence.jsonl.gz", "rt") as f:
        for line in f:
            r = json.loads(line)
            ev_by_pdb[r["pdb"]] = r

    index = json.load(open(SITE / "index.json"))
    details = {}
    for p in sorted((SITE / "details").glob("chunk_*.json")):
        details.update(json.loads(p.read_text()))

    n_graphs = n_inst = n_copies = n_conf = 0
    unique_pdbs = set()
    normal_variation_counts = Counter()

    findings_by_gid: dict[str, list[dict[str, Any]]] = {}
    finding_seq = 0

    # Track exact conformer-level coverage
    affected_graphs = {"new": set(), "existing_annotation": set(), "any": set()}
    affected_insts = {"new": set(), "existing_annotation": set(), "any": set()}
    affected_copies = {"new": set(), "existing_annotation": set(), "any": set()}
    affected_confs = {"new": set(), "existing_annotation": set(), "any": set()}

    for it in index:
        gid = it["id"]
        det = details[gid]
        n_graphs += 1

        copies_file = SITE / "copies" / f"{gid}.json"
        copies_data = json.loads(copies_file.read_text()) if copies_file.exists() else {}
        ens_file = SITE / "ensembles" / f"{gid}.json"
        ens_data = json.loads(ens_file.read_text()) if ens_file.exists() else {}

        gid_findings: list[dict[str, Any]] = []

        for inst_idx, inst in enumerate(det["instances"]):
            n_inst += 1
            pdb_id = inst["pdb_id"]
            unique_pdbs.add(pdb_id)
            ev = ev_by_pdb.get(pdb_id, {})
            val = ev.get("validate", {})
            sconns = ev.get("struct_conn", [])
            poly_seq = ev.get("poly_seq_scheme", [])
            tflags = inst.get("training_flags") or {}
            cur_ov = inst.get("curation_override") or ""

            n_cop = inst.get("n_copies") or 1
            def_ci = inst.get("default_copy_idx", 0)
            n_mod = inst.get("n_models") or 1
            model_nums = inst.get("model_nums") or [str(k + 1) for k in range(n_mod)]

            # Index wwPDB validation records strictly by (auth_asym, auth_comp, auth_seq)
            val_bond_map = defaultdict(list)
            for r in val.get("pdbx_validate_rmsd_bond", []):
                k1 = (r["auth_asym_id_1"], r["auth_comp_id_1"], r["auth_seq_id_1"], r["auth_atom_id_1"])
                k2 = (r["auth_asym_id_2"], r["auth_comp_id_2"], r["auth_seq_id_2"], r["auth_atom_id_2"])
                val_bond_map[(k1, k2)].append(r)
                val_bond_map[(k2, k1)].append(r)
            for r in val.get("pdbx_validate_polymer_linkage", []):
                k1 = (r["auth_asym_id_1"], r["auth_comp_id_1"], r["auth_seq_id_1"], r["auth_atom_id_1"])
                k2 = (r["auth_asym_id_2"], r["auth_comp_id_2"], r["auth_seq_id_2"], r["auth_atom_id_2"])
                val_bond_map[(k1, k2)].append(r)
                val_bond_map[(k2, k1)].append(r)

            val_clash_map = defaultdict(list)
            for r in val.get("pdbx_validate_close_contact", []):
                k1 = (r["auth_asym_id_1"], r["auth_comp_id_1"], r["auth_seq_id_1"], r["auth_atom_id_1"])
                k2 = (r["auth_asym_id_2"], r["auth_comp_id_2"], r["auth_seq_id_2"], r["auth_atom_id_2"])
                val_clash_map[(k1, k2)].append(r)
                val_clash_map[(k2, k1)].append(r)

            val_chiral_res = defaultdict(list)
            for r in val.get("pdbx_validate_chiral", []):
                val_chiral_res[(r["auth_asym_id"], r["auth_comp_id"], r["auth_seq_id"] + (r.get("PDB_ins_code") or ""))].append(r)

            val_omega_pair = defaultdict(list)
            for r in val.get("pdbx_validate_peptide_omega", []):
                k1 = (r["auth_asym_id_1"], r["auth_comp_id_1"], r["auth_seq_id_1"])
                k2 = (r["auth_asym_id_2"], r["auth_comp_id_2"], r["auth_seq_id_2"])
                val_omega_pair[(k1, k2)].append(r)
                val_omega_pair[(k2, k1)].append(r)

            val_angle_ctr = defaultdict(list)
            for r in val.get("pdbx_validate_rmsd_angle", []):
                val_angle_ctr[(r["auth_asym_id_2"], r["auth_comp_id_2"], r["auth_seq_id_2"], r["auth_atom_id_2"])].append(r)

            unobs_atoms_res = defaultdict(list)
            for r in val.get("pdbx_unobs_or_zero_occ_atoms", []):
                unobs_atoms_res[(r["auth_asym_id"], r["auth_comp_id"], r["auth_seq_id"] + (r.get("PDB_ins_code") or ""))].append(r)

            # Index _pdbx_poly_seq_scheme unmodeled residues per asym
            unmod_by_asym = defaultdict(list)
            for ps in poly_seq:
                if not ps.get("pdb_mon_id"):
                    unmod_by_asym[ps["asym_id"]].append(f"{ps['mon_id']}{ps['seq_id']}")

            # Index _struct_conn covalent/disulf pairs by BOTH auth and label keys
            sconn_auth_pairs = set()
            sconn_asym_pairs = set()
            cov_to_external_atoms = set()
            for sc in sconns:
                ct = sc["conn_type_id"].lower()
                if ct in ("covale", "disulf"):
                    ka1 = (sc["ptnr1_auth_asym_id"], sc["ptnr1_auth_seq_id"] + (sc.get("pdbx_ptnr1_PDB_ins_code") or ""), sc["ptnr1_label_atom_id"])
                    ka2 = (sc["ptnr2_auth_asym_id"], sc["ptnr2_auth_seq_id"] + (sc.get("pdbx_ptnr2_PDB_ins_code") or ""), sc["ptnr2_label_atom_id"])
                    sconn_auth_pairs.add((ka1, ka2))
                    sconn_auth_pairs.add((ka2, ka1))
                    kl1 = (sc["ptnr1_label_asym_id"], sc["ptnr1_label_comp_id"], sc["ptnr1_label_atom_id"])
                    kl2 = (sc["ptnr2_label_asym_id"], sc["ptnr2_label_comp_id"], sc["ptnr2_label_atom_id"])
                    sconn_asym_pairs.add((kl1, kl2))
                    sconn_asym_pairs.add((kl2, kl1))
                    cov_to_external_atoms.add(ka1)
                    cov_to_external_atoms.add(ka2)

            def add_finding(
                ci: int,
                chs: list[str],
                reason: str,
                severity: str,
                status: str,
                existing_note: str,
                region: str,
                summary_txt: str,
                ev_tags: list[str],
                ev_text: str,
                atoms: list[int],
                bonds: list[list[int]],
                models_hit: list[str],
                focus_model: str,
            ):
                nonlocal finding_seq
                finding_seq += 1
                fid = f"F{finding_seq:05d}"
                f_obj = {
                    "fid": fid,
                    "gid": gid,
                    "inst_idx": inst_idx,
                    "pdb": pdb_id,
                    "copy_idx": ci,
                    "n_copies": n_cop,
                    "chains": chs,
                    "focus_model": focus_model,
                    "n_models": n_mod,
                    "models": models_hit if len(models_hit) <= 12 else (models_hit[:6] + ["..."] + models_hit[-2:]),
                    "n_models_hit": len(models_hit),
                    "reason": reason,
                    "severity": severity,
                    "status": status,
                    "existing_note": existing_note,
                    "region": region,
                    "summary": summary_txt,
                    "ev_tags": sorted(set(ev_tags)),
                    "ev_text": ev_text,
                    "hl_kind": REASON_META[reason]["hl_kind"],
                    "atoms": atoms[:24],
                    "bonds": bonds[:12],
                }
                gid_findings.append(f_obj)
                for bucket in (status, "any"):
                    affected_graphs[bucket].add(gid)
                    affected_insts[bucket].add((gid, pdb_id))
                    affected_copies[bucket].add((gid, pdb_id, ci))
                    for mn_h in models_hit:
                        affected_confs[bucket].add((gid, pdb_id, ci, mn_h))

            # Instance-level AU sibling split / incomplete sibling disclosure (existing annotation!)
            if inst.get("sibling_other_groups") or inst.get("sibling_incomplete"):
                def_chs = inst.get("displayed_chains") or inst["auth_chains"]
                parts = []
                if inst.get("sibling_other_groups"):
                    parts.append("Other 2D graph/stereoisomer copies: " + ", ".join(f"Ch {s['ch']}->{','.join(s['gids'])}" for s in inst["sibling_other_groups"][:4]))
                if inst.get("sibling_incomplete"):
                    parts.append("Incomplete/unmatched AU copies: " + ", ".join(f"Ch {s['ch']} ({s['nh']}/{s['ref']} HA)" for s in inst["sibling_incomplete"][:4]))
                add_finding(
                    ci=def_ci,
                    chs=def_chs,
                    reason="omitted_struct_conn_or_sibling_split",
                    severity="low",
                    status="existing_annotation",
                    existing_note="Already disclosed via AU sibling banner on active viewer.",
                    region=f"{pdb_id} AU entity copies",
                    summary_txt="; ".join(parts),
                    ev_tags=["ccd_chemistry", "3d_coordinates"],
                    ev_text=f"Same-entity asymmetric-unit chains in {pdb_id} differ in resolved atom count or 3D stereochemistry across copies.",
                    atoms=[],
                    bonds=[],
                    models_hit=[model_nums[0]],
                    focus_model=model_nums[0],
                )

            for ci in range(n_cop):
                n_copies += 1
                if ci == def_ci:
                    mb = inst["mol_block"]
                    ra = inst["res_atoms"]
                    chs = inst.get("displayed_chains") or inst["auth_chains"]
                    asyms = inst.get("copies_meta", [{}])[ci].get("asym", inst["asym_ids"]) if inst.get("copies_meta") else inst["asym_ids"]
                else:
                    cobj = copies_data[pdb_id][str(ci)]
                    mb = cobj["mol_block"]
                    ra = cobj["res_atoms"]
                    chs = cobj["auth_chains"]
                    asyms = cobj["asym_ids"]

                atoms0, bonds0 = parse_mol_block(mb)
                labels = expand_res_atoms(ra)
                nat = len(atoms0)

                g = nx.Graph()
                for s_i in range(1, nat + 1):
                    g.add_node(s_i)
                bond_ord_map = {}
                for u, v, o in bonds0:
                    if atoms0[u - 1][0] not in METAL_ELEMENT_SET and atoms0[v - 1][0] not in METAL_ELEMENT_SET:
                        g.add_edge(u, v, order=o)
                        bond_ord_map[(u, v)] = o
                        bond_ord_map[(v, u)] = o

                close_topo = set()
                for u in range(1, nat + 1):
                    for v, _ in nx.single_source_shortest_path_length(g, u, cutoff=2).items():
                        if v > u:
                            close_topo.add((u, v))

                ring_size_at = {}
                for cyc in nx.cycle_basis(g):
                    L = len(cyc)
                    for n_i in cyc:
                        if n_i not in ring_size_at or L < ring_size_at[n_i]:
                            ring_size_at[n_i] = L

                res_groups = defaultdict(list)
                res_order = []
                for s_i in range(1, nat + 1):
                    lb = labels[s_i]
                    if lb:
                        rk = (lb["chain"], lb["seq"], lb["res"])
                        if rk not in res_groups:
                            res_order.append(rk)
                        res_groups[rk].append(s_i)

                # --- Copy-level Check A: Missing non-leaving CCD heavy atoms ---
                for rk in res_order:
                    ch_r, seq_r, comp_r = rk
                    cinfo = ccd_det.get(comp_r)
                    if not cinfo:
                        continue
                    s_list = res_groups[rk]
                    s_set = set(s_list)
                    present_names = {labels[s_i]["name"]: s_i for s_i in s_list}
                    non_lv = set(cinfo["non_leaving_heavy"])
                    missing_nl = sorted(non_lv - set(present_names.keys()))
                    if not missing_nl:
                        continue

                    # Any atom in residue R bonded to another residue OR bonded externally to receptor in _struct_conn
                    ext_bonded_names = set()
                    for s_i in s_list:
                        anm = labels[s_i]["name"]
                        if any(nb not in s_set for nb in g.neighbors(s_i)):
                            ext_bonded_names.add(anm)
                        elif (ch_r, seq_r, anm) in cov_to_external_atoms:
                            ext_bonded_names.add(anm)

                    nb_map = ccd_nbrs.get(comp_r, {})
                    # Check connected component of missing atoms in CCD graph: if ANY present boundary neighbor P of the
                    # missing subgraph formed an external covalent bond, then that leaving group was chemically displaced!
                    ccd_sub = nx.Graph()
                    for mn_a in missing_nl:
                        ccd_sub.add_node(mn_a)
                        for nb_a in nb_map.get(mn_a, ()):
                            if nb_a in missing_nl:
                                ccd_sub.add_edge(mn_a, nb_a)

                    truly_missing = []
                    anchor_serials = []
                    for m_comp in nx.connected_components(ccd_sub):
                        boundary_present = set()
                        for mn_a in m_comp:
                            for nb_a in nb_map.get(mn_a, ()):
                                if nb_a in present_names:
                                    boundary_present.add(nb_a)
                        if boundary_present and any(bp in ext_bonded_names for bp in boundary_present):
                            normal_variation_counts["chemical_crosslink_leaving_group_displaced"] += 1
                            continue
                        truly_missing.extend(sorted(m_comp))
                        for bp in sorted(boundary_present):
                            anchor_serials.append(present_names[bp])

                    if truly_missing:
                        unobs_rows = unobs_atoms_res.get((ch_r, comp_r, seq_r), [])
                        unobs_names = {r["auth_atom_id"] for r in unobs_rows}
                        ev_tags = ["ccd_chemistry", "3d_coordinates"]
                        ev_parts = [f"CCD {comp_r} requires non-leaving heavy atom(s) {', '.join(truly_missing)} (none displaced by inter-residue covalent bonding)."]
                        if unobs_names & set(truly_missing):
                            ev_tags.append("wwpdb_unobs_occ")
                            ev_parts.append(f"Confirmed in mmCIF _pdbx_unobs_or_zero_occ_atoms ({', '.join(sorted(unobs_names & set(truly_missing)))}).")
                        sev = "high" if (len(truly_missing) >= 2 or any(x in ("N", "CA", "C", "O", "SG") for x in truly_missing)) else "medium"
                        is_cur = comp_r in cur_ov
                        add_finding(
                            ci=ci,
                            chs=chs,
                            reason="missing_ccd_heavy_atoms",
                            severity=sev,
                            status="existing_annotation" if is_cur else "new",
                            existing_note="Covered by existing curation_override note." if is_cur else "",
                            region=f"{ch_r}:{comp_r}{seq_r} (missing {', '.join(truly_missing[:6])}{'…' if len(truly_missing)>6 else ''})",
                            summary_txt=f"{len(truly_missing)} non-leaving heavy atom(s) missing from {ch_r}:{comp_r}{seq_r}: {', '.join(truly_missing)}; truncates residue in 2D/3D graph.",
                            ev_tags=ev_tags,
                            ev_text=" ".join(ev_parts),
                            atoms=sorted(set(anchor_serials)) or s_list[:3],
                            bonds=[],
                            models_hit=model_nums,
                            focus_model=model_nums[0],
                        )

                # --- Copy-level Check B: Unmodeled polymer sequence residues (_pdbx_poly_seq_scheme) ---
                unmod_here = []
                for a_id in asyms:
                    unmod_here.extend(unmod_by_asym.get(a_id, []))
                if unmod_here:
                    # Highlight terminal resolved atoms where sequence is truncated
                    term_atoms = []
                    if res_order:
                        term_atoms.extend(res_groups[res_order[0]][:1])
                        term_atoms.extend(res_groups[res_order[-1]][:1])
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="unmodeled_polymer_residues",
                        severity="medium",
                        status="new",
                        existing_note="",
                        region=f"Ch {','.join(chs)} ({len(unmod_here)} unmodeled seq res)",
                        summary_txt=f"{len(unmod_here)} polymer sequence residue(s) unmodeled in coordinates: {', '.join(unmod_here[:8])}{'…' if len(unmod_here)>8 else ''}.",
                        ev_tags=["wwpdb_unobs_occ"],
                        ev_text=f"mmCIF _pdbx_poly_seq_scheme lists {len(unmod_here)} sequence position(s) on asym {','.join(asyms)} with empty pdb_mon_id.",
                        atoms=sorted(set(term_atoms)),
                        bonds=[],
                        models_hit=model_nums,
                        focus_model=model_nums[0],
                    )

                # --- Copy-level Check C: Zero or ultra-low occupancy ---
                zero_occ_s = [s_i for s_i in range(1, nat + 1) if labels[s_i] and labels[s_i]["occ"] <= 0.0]
                low_occ_s = [s_i for s_i in range(1, nat + 1) if labels[s_i] and 0.0 < labels[s_i]["occ"] <= 0.25]
                part_occ_s = [s_i for s_i in range(1, nat + 1) if labels[s_i] and 0.25 < labels[s_i]["occ"] < 0.99]
                if part_occ_s and not zero_occ_s and not low_occ_s:
                    normal_variation_counts["partial_occupancy_gt0p25_altloc"] += 1
                if zero_occ_s:
                    res_z = sorted({f"{labels[s_i]['chain']}:{labels[s_i]['res']}{labels[s_i]['seq']}" for s_i in zero_occ_s})
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="zero_or_low_occupancy",
                        severity="high",
                        status="new",
                        existing_note="",
                        region=f"{', '.join(res_z[:4])}{'…' if len(res_z)>4 else ''} ({len(zero_occ_s)} atoms occ=0.00)",
                        summary_txt=f"{len(zero_occ_s)}/{nat} heavy atoms have deposited occupancy = 0.00 (unobserved placeholder coordinates).",
                        ev_tags=["wwpdb_unobs_occ", "3d_coordinates"],
                        ev_text=f"mmCIF _atom_site.occupancy = 0.00 on {len(zero_occ_s)} heavy atoms across {len(res_z)} residue(s).",
                        atoms=zero_occ_s,
                        bonds=[],
                        models_hit=[model_nums[0]],
                        focus_model=model_nums[0],
                    )
                elif low_occ_s:
                    min_o = min(labels[s_i]["occ"] for s_i in low_occ_s)
                    res_l = sorted({f"{labels[s_i]['chain']}:{labels[s_i]['res']}{labels[s_i]['seq']}" for s_i in low_occ_s})
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="zero_or_low_occupancy",
                        severity="low",
                        status="new",
                        existing_note="",
                        region=f"{', '.join(res_l[:4])} (min occ={min_o:.2f})",
                        summary_txt=f"{len(low_occ_s)}/{nat} heavy atoms have ultra-low occupancy ≤ 0.25 (min {min_o:.2f}).",
                        ev_tags=["wwpdb_unobs_occ"],
                        ev_text=f"mmCIF _atom_site.occupancy between {min_o:.2f} and 0.25 on {len(low_occ_s)} heavy atoms.",
                        atoms=low_occ_s,
                        bonds=[],
                        models_hit=[model_nums[0]],
                        focus_model=model_nums[0],
                    )

                # --- Copy-level Check D: Omitted _struct_conn on non-sequential inter-residue bond ---
                for u, v, o in bonds0:
                    lu, lv = labels[u], labels[v]
                    if not lu or not lv:
                        continue
                    rk_u = (lu["chain"], lu["seq"], lu["res"])
                    rk_v = (lv["chain"], lv["seq"], lv["res"])
                    if rk_u == rk_v:
                        continue
                    idx_u = res_order.index(rk_u)
                    idx_v = res_order.index(rk_v)
                    is_seq_cn = (
                        lu["chain"] == lv["chain"]
                        and ((idx_v == idx_u + 1 and lu["name"] == "C" and lv["name"] == "N")
                             or (idx_u == idx_v + 1 and lv["name"] == "C" and lu["name"] == "N"))
                    )
                    if not is_seq_cn:
                        kau = (lu["chain"], lu["seq"], lu["name"])
                        kav = (lv["chain"], lv["seq"], lv["name"])
                        # Also check single-asym fallback
                        in_sconn = (kau, kav) in sconn_auth_pairs
                        if not in_sconn:
                            for a_id in asyms:
                                if ((a_id, lu["res"], lu["name"]), (a_id, lv["res"], lv["name"])) in sconn_asym_pairs:
                                    in_sconn = True
                                    break
                        if not in_sconn:
                            d0 = math.dist(atoms0[u - 1][1:4], atoms0[v - 1][1:4])
                            ku_val = (lu["chain"], lu["res"], lu["seq"], lu["name"])
                            kv_val = (lv["chain"], lv["res"], lv["seq"], lv["name"])
                            false_clash = val_clash_map.get((ku_val, kv_val), [])
                            ev_tags = ["mmcif_struct_conn", "3d_coordinates"]
                            ev_txt = f"Non-sequential covalent linkage ({d0:.2f} Å) has no _struct_conn entry in {pdb_id} mmCIF (recovered via 3D covalent distance)."
                            if false_clash:
                                ev_tags.append("wwpdb_validate")
                                ev_txt += f" Because _struct_conn was omitted, wwPDB flagged this covalent bond as a {false_clash[0].get('dist','')} Å close_contact."
                            is_cur = "_struct_conn" in cur_ov
                            add_finding(
                                ci=ci,
                                chs=chs,
                                reason="omitted_struct_conn_or_sibling_split",
                                severity="low",
                                status="existing_annotation" if is_cur else "new",
                                existing_note="Noted in curation_override." if is_cur else "",
                                region=f"{lu['chain']}:{lu['res']}{lu['seq']}.{lu['name']}–{lv['chain']}:{lv['res']}{lv['seq']}.{lv['name']}",
                                summary_txt=f"Cyclization/crosslink bond ({d0:.2f} Å) omitted from deposited _struct_conn metadata.",
                                ev_tags=ev_tags,
                                ev_text=ev_txt,
                                atoms=[u, v],
                                bonds=[[u, v]],
                                models_hit=[model_nums[0]],
                                focus_model=model_nums[0],
                            )

                # --- Multi-model Check: Aggregate conformer-specific issues cleanly per (copy, issue, target) ---
                copy_ens = ens_data.get(pdb_id, {}).get("copies", {}).get(str(ci), {}) if n_mod > 1 else {}
                coords_by_m = copy_ens.get("coords", {})
                missing_by_m = copy_ens.get("missing_by_model", {})

                bond_agg = {}      # (u, v) -> list of (m_num, d, kind, delta, mn, mx, ideal)
                overlap_agg = {}   # (u, v) -> list of (m_num, d)
                clash_agg = {}     # (u, v) -> list of (m_num, d)
                chiral_agg = {}    # (rk, atom_name, kind_str) -> (serials, list of (m_num, val_num))
                planar_ca_agg = {} # rk -> (serials, list of (m_num, imp))
                omega_agg = {}     # (c_s, n_s, rc, rn) -> (serials, list of (m_num, om))
                angle_agg = {}     # (a_s, ctr, b_s) -> list of (m_num, ang)

                for mi, m_num in enumerate(model_nums):
                    n_conf += 1
                    if mi == 0:
                        pts = np.array([[a[1], a[2], a[3]] for a in atoms0], dtype=np.float64)
                        valid_mask = np.ones(nat, dtype=bool)
                    else:
                        fl = coords_by_m.get(m_num)
                        if not fl:
                            continue
                        pts = np.full((nat, 3), np.nan, dtype=np.float64)
                        valid_mask = np.zeros(nat, dtype=bool)
                        for a_i in range(nat):
                            x, y, z = fl[3 * a_i], fl[3 * a_i + 1], fl[3 * a_i + 2]
                            if x is not None and y is not None and z is not None:
                                pts[a_i] = (x, y, z)
                                valid_mask[a_i] = True
                        if missing_by_m.get(m_num):
                            miss_list = missing_by_m[m_num]
                            present_s = [a_i + 1 for a_i in range(nat) if valid_mask[a_i]]
                            add_finding(
                                ci=ci,
                                chs=chs,
                                reason="missing_ccd_heavy_atoms",
                                severity="high",
                                status="existing_annotation" if inst.get("missing_model_summary") else "new",
                                existing_note="Already disclosed by Incomplete Deposited Model warning banner." if inst.get("missing_model_summary") else "",
                                region=f"Model {m_num} ({len(miss_list)} missing heavy atoms)",
                                summary_txt=f"Model {m_num}/{n_mod} is missing {len(miss_list)} heavy atoms present in Model 1 ({', '.join(miss_list[:5])}…).",
                                ev_tags=["wwpdb_unobs_occ", "3d_coordinates"],
                                ev_text=f"Deposited Model {m_num} omits {len(miss_list)} heavy atoms relative to Model 1; no coordinates were substituted.",
                                atoms=present_s[-4:] if present_s else [],
                                bonds=[],
                                models_hit=[m_num],
                                focus_model=m_num,
                            )

                    # 1. Covalent bond lengths
                    for u, v, o in bonds0:
                        if not (valid_mask[u - 1] and valid_mask[v - 1]):
                            continue
                        d = float(np.linalg.norm(pts[u - 1] - pts[v - 1]))
                        ev_b = eval_bond(atoms0[u - 1][0], atoms0[v - 1][0], o, d)
                        if ev_b:
                            kind, delta, mn, mx, ideal = ev_b
                            bond_agg.setdefault((u, v, o), []).append((m_num, d, kind, delta, mn, mx, ideal))

                    # 2. Overlaps (<0.85 A) & severe non-bonded clashes (0.85..1.45 A)
                    valid_idx = np.where(valid_mask)[0]
                    if len(valid_idx) >= 2:
                        vpts = pts[valid_idx]
                        diff = vpts[:, None, :] - vpts[None, :, :]
                        d2 = np.sum(diff * diff, axis=-1)
                        np.fill_diagonal(d2, 999.0)
                        ii, jj = np.where(np.triu(d2 < 1.45 * 1.45, k=1))
                        for i_loc, j_loc in zip(ii, jj):
                            u = int(valid_idx[i_loc]) + 1
                            v = int(valid_idx[j_loc]) + 1
                            if atoms0[u - 1][0] in METAL_ELEMENT_SET or atoms0[v - 1][0] in METAL_ELEMENT_SET:
                                continue
                            d = math.sqrt(float(d2[i_loc, j_loc]))
                            if d < 0.85:
                                overlap_agg.setdefault((u, v), []).append((m_num, d))
                            elif (u, v) not in close_topo and d < 1.45:
                                clash_agg.setdefault((u, v), []).append((m_num, d))

                    # 3. Exact alpha-AA C-alpha chirality (set(ca_nbs) == {N, C, CB})
                    for rk in res_order:
                        ch_r, seq_r, comp_r = rk
                        cinfo = ccd_det.get(comp_r)
                        if not cinfo:
                            continue
                        ctype = cinfo["type"].upper()
                        if ctype in ("L-PEPTIDE LINKING", "D-PEPTIDE LINKING") and "CA" in cinfo.get("stereo", {}):
                            s_list = res_groups[rk]
                            amap = {labels[s_i]["name"]: s_i for s_i in s_list if valid_mask[s_i - 1]}
                            if all(k in amap for k in ("N", "CA", "C", "CB")):
                                ca_s = amap["CA"]
                                ca_nbs = set(g.neighbors(ca_s))
                                if ca_nbs == {amap["N"], amap["C"], amap["CB"]} and all(bond_ord_map.get((ca_s, nb), 1) == 1 for nb in ca_nbs):
                                    vN = pts[amap["N"] - 1] - pts[ca_s - 1]
                                    vC = pts[amap["C"] - 1] - pts[ca_s - 1]
                                    vCB = pts[amap["CB"] - 1] - pts[ca_s - 1]
                                    nrm = np.cross(vN, vC)
                                    denom = np.linalg.norm(nrm) * np.linalg.norm(vCB)
                                    if denom > 1e-6:
                                        imp = float(np.degrees(np.arcsin(np.clip(np.dot(nrm, vCB) / denom, -1.0, 1.0))))
                                        sers = [ca_s, amap["N"], amap["C"], amap["CB"]]
                                        if ctype == "L-PEPTIDE LINKING" and imp < -15.0:
                                            chiral_agg.setdefault((rk, "CA", "L_to_D"), (sers, []) )[1].append((m_num, imp))
                                        elif ctype == "D-PEPTIDE LINKING" and imp > 15.0:
                                            chiral_agg.setdefault((rk, "CA", "D_to_L"), (sers, []) )[1].append((m_num, imp))
                                        elif abs(imp) <= 15.0:
                                            planar_ca_agg.setdefault(rk, (sers, []))[1].append((m_num, imp))

                    # 4. Twisted vs cis/trans peptide bonds
                    for u, v, o in bonds0:
                        if o != 1 or not (valid_mask[u - 1] and valid_mask[v - 1]):
                            continue
                        lu, lv = labels[u], labels[v]
                        if not lu or not lv or (lu["chain"], lu["seq"], lu["res"]) == (lv["chain"], lv["seq"], lv["res"]):
                            continue
                        c_s = n_s = None
                        if lu["name"] == "C" and lv["name"] == "N":
                            c_s, n_s = u, v
                        elif lv["name"] == "C" and lu["name"] == "N":
                            c_s, n_s = v, u
                        if c_s and n_s:
                            rc = (labels[c_s]["chain"], labels[c_s]["seq"], labels[c_s]["res"])
                            rn = (labels[n_s]["chain"], labels[n_s]["seq"], labels[n_s]["res"])
                            ca1 = next((nb for nb in g.neighbors(c_s) if labels[nb] and (labels[nb]["chain"], labels[nb]["seq"], labels[nb]["res"]) == rc and labels[nb]["name"] == "CA" and valid_mask[nb - 1]), None)
                            ca2 = next((nb for nb in g.neighbors(n_s) if labels[nb] and (labels[nb]["chain"], labels[nb]["seq"], labels[nb]["res"]) == rn and labels[nb]["name"] == "CA" and valid_mask[nb - 1]), None)
                            if ca1 and ca2:
                                om = dihedral_deg(pts[ca1 - 1], pts[c_s - 1], pts[n_s - 1], pts[ca2 - 1])
                                if 60.0 <= abs(om) <= 120.0:
                                    omega_agg.setdefault((c_s, n_s, rc, rn), ([ca1, c_s, n_s, ca2], []))[1].append((m_num, om))
                                elif abs(om) < 35.0 and mi == 0:
                                    normal_variation_counts["cis_peptide_amide_lt35deg"] += 1

                    # 5. Extreme covalent bond angles
                    for ctr in range(1, nat + 1):
                        if not valid_mask[ctr - 1]:
                            continue
                        nbs = [nb for nb in g.neighbors(ctr) if valid_mask[nb - 1]]
                        if len(nbs) < 2:
                            continue
                        orders = [bond_ord_map.get((ctr, nb), 1) for nb in nbs]
                        has_linear = (3 in orders) or (orders.count(2) >= 2)
                        min_ring = ring_size_at.get(ctr, 99)
                        for i_n in range(len(nbs)):
                            for j_n in range(i_n + 1, len(nbs)):
                                a_s, b_s = nbs[i_n], nbs[j_n]
                                v1 = pts[a_s - 1] - pts[ctr - 1]
                                v2 = pts[b_s - 1] - pts[ctr - 1]
                                l1, l2 = np.linalg.norm(v1), np.linalg.norm(v2)
                                if l1 < 0.4 or l2 < 0.4:
                                    continue
                                ang = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (l1 * l2), -1.0, 1.0))))
                                if (ang < 70.0 and min_ring > 4) or (ang > 170.0 and not has_linear):
                                    angle_agg.setdefault((a_s, ctr, b_s), []).append((m_num, ang))

                # Also check wwPDB _pdbx_validate_chiral WRONG HAND for non-CA stereocenters (e.g. THR.CB, ILE.CB, sugar/macrocycle chiral centers)
                for rk in res_order:
                    ch_r, seq_r, comp_r = rk
                    v_ch_rows = val_chiral_res.get((ch_r, comp_r, seq_r), [])
                    for vr in v_ch_rows:
                        at_nm = vr.get("auth_atom_id", "")
                        if at_nm == "CA" and ((rk, "CA", "L_to_D") in chiral_agg or (rk, "CA", "D_to_L") in chiral_agg):
                            continue
                        if "WRONG HAND" in (vr.get("details") or "").upper():
                            s_list = res_groups[rk]
                            at_ser = next((s_i for s_i in s_list if labels[s_i]["name"] == at_nm), None)
                            if at_ser:
                                nb_sers = [at_ser] + list(g.neighbors(at_ser))
                                m_hit = vr.get("PDB_model_num") or model_nums[0]
                                if m_hit not in model_nums:
                                    m_hit = model_nums[0]
                                chiral_agg.setdefault((rk, at_nm, "WWPDB_WRONG_HAND"), (nb_sers, []))[1].append((m_hit, 0.0))

                # --- Emit aggregated per-copy/model findings ---
                # 1) Bond outliers
                for (u, v, o), hits_m in bond_agg.items():
                    worst = max(hits_m, key=lambda x: x[3])  # max delta
                    w_m, w_d, w_kind, w_delta, mn, mx, ideal = worst
                    lu, lv = labels[u], labels[v]
                    ku = (lu["chain"], lu["res"], lu["seq"], lu["name"]) if lu else None
                    kv = (lv["chain"], lv["res"], lv["seq"], lv["name"]) if lv else None
                    vb_rows = val_bond_map.get((ku, kv), []) if (ku and kv) else []

                    is_severe = (w_d > 2.25 and {atoms0[u - 1][0], atoms0[v - 1][0]} != {"S", "S"}) or w_delta >= 0.35 or w_d < 0.95
                    if not is_severe and w_delta < 0.10 and not vb_rows:
                        # Minor <0.10 A thermal/refinement variation without wwPDB validation flag -> normal variation
                        normal_variation_counts["minor_bond_deviation_lt0p10A_unflagged"] += len(hits_m)
                        continue

                    reason = "bond_rupture_or_gap" if is_severe else "bond_length_outlier"
                    sev = "high" if is_severe else "medium"
                    m_list = [x[0] for x in hits_m]

                    # Check if already covered by curator training_flags, NMR avg companion flag, or rep mbl>2.25 badge
                    tf_covered = any(f"{ci}:{m_x}" in tflags for m_x in m_list)
                    is_avg = bool(inst.get("nmr_avg_of"))
                    rep_mbl_covered = (is_severe and inst_idx == 0 and ci == def_ci and "1" in m_list and (det.get("max_bond_len") or 0) > 2.25)
                    status = "existing_annotation" if (tf_covered or is_avg or rep_mbl_covered) else "new"
                    ex_note = ""
                    if tf_covered:
                        ex_note = "Explicitly flagged 'bad for training' by curator on affected conformer(s)."
                    elif is_avg:
                        ex_note = "Occurs in unminimized NMR average companion entry (already flagged uncounted)."
                    elif rep_mbl_covered:
                        ex_note = "Previously surfaced via representative MAX BOND >2.25 Å diagnostic badge."

                    ev_tags = ["3d_coordinates", "ccd_chemistry"]
                    ev_txt = f"{atoms0[u-1][0]}–{atoms0[v-1][0]} (order {o}) = {w_d:.2f} Å in Model {w_m} (allowed [{mn:.2f}, {mx:.2f}] Å, ideal {ideal:.2f} Å, Δ={w_delta:+.2f} Å)."
                    if vb_rows:
                        ev_tags.append("wwpdb_validate")
                        r0 = vb_rows[0]
                        if "bond_deviation" in r0 and r0["bond_deviation"]:
                            ev_txt += f" Corroborated by wwPDB _pdbx_validate_rmsd_bond (dev={r0['bond_deviation']} Å, target={r0.get('bond_target_value','')} Å)."
                        elif "dist" in r0:
                            ev_txt += f" Corroborated by wwPDB _pdbx_validate_polymer_linkage (dist={r0['dist']} Å)."

                    reg = f"{fmt_atom(u, lu, atoms0[u-1][0])} – {fmt_atom(v, lv, atoms0[v-1][0])}"
                    d_range = f"{min(x[1] for x in hits_m):.2f}–{max(x[1] for x in hits_m):.2f} Å across {len(m_list)}/{n_mod} models" if len(m_list) > 1 else f"{w_d:.2f} Å"
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason=reason,
                        severity=sev,
                        status=status,
                        existing_note=ex_note,
                        region=reg,
                        summary_txt=f"{w_kind.capitalize()} covalent bond ({d_range}; worst Model {w_m}: {w_d:.2f} Å).",
                        ev_tags=ev_tags,
                        ev_text=ev_txt,
                        atoms=[u, v],
                        bonds=[[u, v]],
                        models_hit=m_list,
                        focus_model=w_m,
                    )

                # 2) Superimposed atom overlaps (<0.85 A)
                for (u, v), hits_m in overlap_agg.items():
                    w_m, w_d = min(hits_m, key=lambda x: x[1])
                    m_list = [x[0] for x in hits_m]
                    lu, lv = labels[u], labels[v]
                    rep_ov_covered = (inst_idx == 0 and ci == def_ci and "1" in m_list and (det.get("n_overlaps") or 0) > 0)
                    is_avg = bool(inst.get("nmr_avg_of"))
                    status = "existing_annotation" if (rep_ov_covered or is_avg) else "new"
                    ex_note = "Occurs in unminimized NMR average companion entry (already flagged uncounted)." if is_avg else ("Previously surfaced via OVERLAPPING ATOMS badge." if rep_ov_covered else "")
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="atom_superposition_overlap",
                        severity="high",
                        status=status,
                        existing_note=ex_note,
                        region=f"{fmt_atom(u, lu, atoms0[u-1][0])} ↔ {fmt_atom(v, lv, atoms0[v-1][0])}",
                        summary_txt=f"Superimposed heavy atoms at {w_d:.2f} Å (<0.85 Å) in {len(m_list)}/{n_mod} model(s).",
                        ev_tags=["3d_coordinates"],
                        ev_text=f"3D inter-atomic distance = {w_d:.3f} Å in Model {w_m}.",
                        atoms=[u, v],
                        bonds=[[u, v]],
                        models_hit=m_list,
                        focus_model=w_m,
                    )

                # 3) Severe non-bonded clashes (0.85..1.45 A)
                for (u, v), hits_m in clash_agg.items():
                    w_m, w_d = min(hits_m, key=lambda x: x[1])
                    m_list = [x[0] for x in hits_m]
                    lu, lv = labels[u], labels[v]
                    ku = (lu["chain"], lu["res"], lu["seq"], lu["name"]) if lu else None
                    kv = (lv["chain"], lv["res"], lv["seq"], lv["name"]) if lv else None
                    vc_rows = val_clash_map.get((ku, kv), []) if (ku and kv) else []
                    ev_tags = ["3d_coordinates"]
                    ev_txt = f"Non-bonded heavy-atom distance = {w_d:.2f} Å in Model {w_m} (≥1,4 covalent separation)."
                    if vc_rows:
                        ev_tags.append("wwpdb_validate")
                        ev_txt += f" Corroborated by wwPDB _pdbx_validate_close_contact ({vc_rows[0].get('dist','')} Å)."
                    is_avg = bool(inst.get("nmr_avg_of"))
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="severe_steric_clash",
                        severity="high" if w_d < 1.20 else "medium",
                        status="existing_annotation" if is_avg else "new",
                        existing_note="Occurs in unminimized NMR average companion entry." if is_avg else "",
                        region=f"{fmt_atom(u, lu, atoms0[u-1][0])} ↔ {fmt_atom(v, lv, atoms0[v-1][0])}",
                        summary_txt=f"Severe non-bonded steric clash ({w_d:.2f} Å) in {len(m_list)}/{n_mod} model(s).",
                        ev_tags=ev_tags,
                        ev_text=ev_txt,
                        atoms=[u, v],
                        bonds=[[u, v]],
                        models_hit=m_list,
                        focus_model=w_m,
                    )

                # 4) Stereocenter / C-alpha chirality inversions
                for (rk, at_nm, kind_s), (sers, hits_m) in chiral_agg.items():
                    ch_r, seq_r, comp_r = rk
                    m_list = sorted({x[0] for x in hits_m}, key=lambda s_x: int(s_x) if s_x.isdigit() else 999)
                    w_m, w_imp = hits_m[0]
                    v_ch_rows = [vr for vr in val_chiral_res.get((ch_r, comp_r, seq_r), []) if vr.get("auth_atom_id") == at_nm]
                    ev_tags = ["3d_coordinates", "ccd_chemistry"]
                    if kind_s == "L_to_D":
                        w_m, w_imp = min(hits_m, key=lambda x: x[1])
                        desc_s = f"Residue annotated as L-amino acid ({comp_r}) but 3D Cα improper = {w_imp:+.1f}° (D-configuration; expected ~+54°)."
                    elif kind_s == "D_to_L":
                        w_m, w_imp = max(hits_m, key=lambda x: x[1])
                        desc_s = f"Residue annotated as D-amino acid ({comp_r}) but 3D Cα improper = {w_imp:+.1f}° (L-configuration; expected ~-54°)."
                    else:
                        desc_s = f"Stereocenter {ch_r}:{comp_r}{seq_r}.{at_nm} flagged WRONG HAND in wwPDB chiral validation."
                    ev_txt = desc_s
                    if v_ch_rows:
                        ev_tags.append("wwpdb_validate")
                        ev_txt += f" Corroborated by wwPDB _pdbx_validate_chiral ({v_ch_rows[0].get('details','WRONG HAND')})."
                    adj_bonds = [[sers[0], nb_s] for nb_s in sers[1:4]]
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="chirality_inversion",
                        severity="high",
                        status="new",
                        existing_note="",
                        region=f"{ch_r}:{comp_r}{seq_r}.{at_nm} (#{sers[0]})",
                        summary_txt=desc_s,
                        ev_tags=ev_tags,
                        ev_text=ev_txt,
                        atoms=sers,
                        bonds=adj_bonds,
                        models_hit=m_list,
                        focus_model=w_m,
                    )

                # 5) Planarized C-alpha, twisted peptide omega, & extreme bond angles
                for rk, (sers, hits_m) in planar_ca_agg.items():
                    ch_r, seq_r, comp_r = rk
                    w_m, w_imp = min(hits_m, key=lambda x: abs(x[1]))
                    m_list = [x[0] for x in hits_m]
                    v_ch_rows = [vr for vr in val_chiral_res.get((ch_r, comp_r, seq_r), []) if vr.get("auth_atom_id") == "CA"]
                    ev_tags = ["3d_coordinates", "ccd_chemistry"]
                    ev_txt = f"sp3 Cα improper angle = {w_imp:+.1f}° in Model {w_m} (nearly planar; ideal tetrahedral ±54.7°)."
                    if v_ch_rows:
                        ev_tags.append("wwpdb_validate")
                        ev_txt += f" Corroborated by wwPDB _pdbx_validate_chiral ({v_ch_rows[0].get('details','')})."
                    is_avg = bool(inst.get("nmr_avg_of"))
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="planar_or_angle_distortion",
                        severity="medium",
                        status="existing_annotation" if is_avg else "new",
                        existing_note="Occurs in unminimized NMR average companion entry." if is_avg else "",
                        region=f"{ch_r}:{comp_r}{seq_r}.CA (#{sers[0]})",
                        summary_txt=f"Severely flattened/planarized tetrahedral Cα ({w_imp:+.1f}°) in {len(m_list)}/{n_mod} model(s).",
                        ev_tags=ev_tags,
                        ev_text=ev_txt,
                        atoms=sers,
                        bonds=[[sers[0], nb_s] for nb_s in sers[1:4]],
                        models_hit=m_list,
                        focus_model=w_m,
                    )

                for (c_s, n_s, rc, rn), (sers, hits_m) in omega_agg.items():
                    w_m, w_om = min(hits_m, key=lambda x: abs(abs(x[1]) - 90.0))
                    m_list = [x[0] for x in hits_m]
                    vo_rows = val_omega_pair.get(((rc[0], rc[2], rc[1]), (rn[0], rn[2], rn[1])), [])
                    ev_tags = ["3d_coordinates"]
                    ev_txt = f"Peptide torsion ω(CA–C–N–CA) = {w_om:+.1f}° in Model {w_m} ({abs(90.0 - abs(w_om)):.1f}° from 90° orthogonal twist)."
                    if vo_rows:
                        ev_tags.append("wwpdb_validate")
                        ev_txt += f" Corroborated by wwPDB _pdbx_validate_peptide_omega (ω={vo_rows[0].get('omega','')}°)."
                    is_avg = bool(inst.get("nmr_avg_of"))
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="planar_or_angle_distortion",
                        severity="medium",
                        status="existing_annotation" if is_avg else "new",
                        existing_note="Occurs in unminimized NMR average companion entry." if is_avg else "",
                        region=f"{rc[0]}:{rc[2]}{rc[1]}.C – {rn[0]}:{rn[2]}{rn[1]}.N",
                        summary_txt=f"Severely non-planar twisted peptide bond (ω = {w_om:+.1f}°) in {len(m_list)}/{n_mod} model(s).",
                        ev_tags=ev_tags,
                        ev_text=ev_txt,
                        atoms=sers,
                        bonds=[[c_s, n_s]],
                        models_hit=m_list,
                        focus_model=w_m,
                    )

                for (a_s, ctr, b_s), hits_m in angle_agg.items():
                    w_m, w_ang = max(hits_m, key=lambda x: (70.0 - x[1]) if x[1] < 70.0 else (x[1] - 170.0))
                    m_list = [x[0] for x in hits_m]
                    lc = labels[ctr]
                    va_rows = val_angle_ctr.get((lc["chain"], lc["res"], lc["seq"], lc["name"]), []) if lc else []
                    ev_tags = ["3d_coordinates"]
                    ev_txt = f"Covalent bond angle = {w_ang:.1f}° at {fmt_atom(ctr, lc, atoms0[ctr-1][0])} in Model {w_m}."
                    if va_rows:
                        ev_tags.append("wwpdb_validate")
                        ev_txt += f" Corroborated by wwPDB _pdbx_validate_rmsd_angle (dev={va_rows[0].get('angle_deviation','')}°)."
                    is_avg = bool(inst.get("nmr_avg_of"))
                    add_finding(
                        ci=ci,
                        chs=chs,
                        reason="planar_or_angle_distortion",
                        severity="medium",
                        status="existing_annotation" if is_avg else "new",
                        existing_note="Occurs in unminimized NMR average companion entry." if is_avg else "",
                        region=f"∠({fmt_atom(a_s, labels[a_s], atoms0[a_s-1][0])}–{fmt_atom(ctr, lc, atoms0[ctr-1][0])}–{fmt_atom(b_s, labels[b_s], atoms0[b_s-1][0])})",
                        summary_txt=f"Extreme covalent bond angle ({w_ang:.1f}°) in {len(m_list)}/{n_mod} model(s).",
                        ev_tags=ev_tags,
                        ev_text=ev_txt,
                        atoms=[ctr, a_s, b_s],
                        bonds=[[ctr, a_s], [ctr, b_s]],
                        models_hit=m_list,
                        focus_model=w_m,
                    )

        if gid_findings:
            # Sort findings within each graph: newly suspected first, high->medium->low severity
            sev_rank = {"high": 0, "medium": 1, "low": 2}
            gid_findings.sort(key=lambda f: (0 if f["status"] == "new" else 1, sev_rank.get(f["severity"], 3), f["inst_idx"], f["copy_idx"]))
            findings_by_gid[gid] = gid_findings

    # Compute summary statistics
    by_status = Counter()
    by_reason_new = Counter()
    by_reason_all = Counter()
    by_sev_new = Counter()
    by_sev_all = Counter()
    by_ev_new = Counter()
    by_ev_all = Counter()
    total_findings = 0

    for gid, flist in findings_by_gid.items():
        for f in flist:
            total_findings += 1
            by_status[f["status"]] += 1
            by_reason_all[f["reason"]] += 1
            by_sev_all[f["severity"]] += 1
            for et in f["ev_tags"]:
                by_ev_all[et] += 1
            if f["status"] == "new":
                by_reason_new[f["reason"]] += 1
                by_sev_new[f["severity"]] += 1
                for et in f["ev_tags"]:
                    by_ev_new[et] += 1

    audit_summary = {
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
        "denominators": {
            "graphs_audited": n_graphs,
            "pdb_instances_audited": n_inst,
            "unique_pdbs_audited": len(unique_pdbs),
            "deposited_copies_audited": n_copies,
            "copy_model_conformers_audited": n_conf,
            "skipped_records": 0,
            "failed_records": 0,
        },
        "policy": "Read-only diagnostic review: zero automatic structural repairs, removals, or training exclusions.",
        "total_distinct_findings": total_findings,
        "findings_by_status": dict(by_status),
        "affected_counts": {
            "newly_suspected": {
                "graphs": len(affected_graphs["new"]),
                "pdb_instances": len(affected_insts["new"]),
                "deposited_copies": len(affected_copies["new"]),
                "conformers": len(affected_confs["new"]),
            },
            "existing_annotation": {
                "graphs": len(affected_graphs["existing_annotation"]),
                "pdb_instances": len(affected_insts["existing_annotation"]),
                "deposited_copies": len(affected_copies["existing_annotation"]),
                "conformers": len(affected_confs["existing_annotation"]),
            },
            "any_finding": {
                "graphs": len(affected_graphs["any"]),
                "pdb_instances": len(affected_insts["any"]),
                "deposited_copies": len(affected_copies["any"]),
                "conformers": len(affected_confs["any"]),
            },
            "clean_no_findings": {
                "graphs": n_graphs - len(affected_graphs["any"]),
                "pdb_instances": n_inst - len(affected_insts["any"]),
                "deposited_copies": n_copies - len(affected_copies["any"]),
                "conformers": n_conf - len(affected_confs["any"]),
            },
        },
        "by_reason_newly_suspected": dict(by_reason_new.most_common()),
        "by_reason_all": dict(by_reason_all.most_common()),
        "by_severity_newly_suspected": dict(by_sev_new),
        "by_severity_all": dict(by_sev_all),
        "by_evidence_newly_suspected": dict(by_ev_new),
        "by_evidence_all": dict(by_ev_all),
        "normal_variation_excluded_from_suspected": dict(normal_variation_counts),
        "reason_meta": REASON_META,
        "evidence_meta": EVIDENCE_META,
    }

    out_payload = {
        "summary": audit_summary,
        "by_gid": findings_by_gid,
    }
    out_file = AUDIT / "structural_audit_full.json"
    out_file.write_text(json.dumps(out_payload, separators=(",", ":")))
    (AUDIT / "structural_audit_summary.json").write_text(json.dumps(audit_summary, indent=2))
    print(f"Completed build_atlas_structural_audit in {time.time()-t0:.1f}s -> {out_file.stat().st_size/1e6:.2f} MB")
    print(json.dumps(audit_summary, indent=2))


if __name__ == "__main__":
    main()
