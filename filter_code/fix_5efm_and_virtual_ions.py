#!/usr/bin/env python3
"""1. Reconstruct 5EFM as its true crystallographic 3-fold (P 43 3 2) 3-chain disulfide-linked
   cyclic peptide trimer (A, A#2, A#3; 390 HA) with its central virtual SO4 ion (A:SO4 201)
   H-bonded symmetrically to ASN161.ND2 of all three chains (2.79-2.81 A).
2. Populate all qualifying free non-covalent CP-bound virtual ions (SO4, CL, FMT, ACT, AZI,
   IOD, etc.) discovered by scan_cp_bound_ions.py across all Atlas structures (details, copies,
   index.json) without altering any covalent coordinates, topologies, or existing metal ions.
"""
from __future__ import annotations

import glob
import gzip
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import gemmi

BASE = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder")
SITE = BASE / "site"
DATA = SITE / "data"
CAND_DIR = DATA / "candidates"
CIF_CACHE = BASE / "cif_cache"
SCAN_JSON = BASE / "audit_20261206" / "cp_bound_ions_scan.json"

sys.path.insert(0, str(SITE / "filter_code"))
from reconstruct_symm_candidates import build_multimer_copy_from_au, flatten_a2d  # noqa: E402
sys.path.insert(0, str(BASE))
from build_candidates_2d3d_site import generate_2d_svg_and_a2d  # noqa: E402

HALIDE_EL = {"CL": "Cl", "BR": "Br", "IOD": "I", "I": "I", "F": "F"}
ION_POLAR_ELS = {"O", "N", "F", "CL", "BR", "I", "S"}
DONOR_ELS = {"N", "O", "S", "SE"}
CENTRAL_PREF = {"S", "P", "C", "B", "AS", "SE", "V", "W", "MO"}


def title_el(el: str) -> str:
    return el[0].upper() + el[1:].lower() if el else el


def load_cif_block_and_structure(pdb: str) -> tuple[gemmi.cif.Block, gemmi.Structure]:
    p = CIF_CACHE / f"{pdb.lower()}.cif.gz"
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        blk = gemmi.cif.read_string(fh.read()).sole_block()
    return blk, gemmi.make_structure_from_block(blk)


def get_covalently_linked_residues(blk: gemmi.cif.Block) -> set[tuple[str, str, str]]:
    out: set[tuple[str, str, str]] = set()
    t = blk.find(
        "_struct_conn.",
        [
            "conn_type_id",
            "ptnr1_auth_asym_id", "ptnr1_auth_comp_id", "ptnr1_auth_seq_id",
            "ptnr2_auth_asym_id", "ptnr2_auth_comp_id", "ptnr2_auth_seq_id",
        ],
    )
    for row in t:
        if row[0].lower() == "covale":
            out.add((str(row[1]), str(row[2]).upper(), str(row[3])))
            out.add((str(row[4]), str(row[5]).upper(), str(row[6])))
    return out


def apply_nearest_img_to_pos(
    cell: gemmi.UnitCell, pos: gemmi.Position, sym_idx: int, pbc_shift: tuple[int, int, int]
) -> gemmi.Position:
    f = cell.fractionalize(pos)
    if sym_idx == 0:
        ft = gemmi.Fractional(f.x + pbc_shift[0], f.y + pbc_shift[1], f.z + pbc_shift[2])
    else:
        fop = cell.images[sym_idx - 1]
        ft = fop.apply(f)
        ft.x += pbc_shift[0]
        ft.y += pbc_shift[1]
        ft.z += pbc_shift[2]
    return cell.orthogonalize(ft)


def parse_mol_atoms(mb: str) -> list[tuple[str, float, float, float]]:
    lines = mb.splitlines()
    if "V3000" in mb:
        out = []
        in_a = False
        for ln in lines:
            s = ln.strip()
            if s.startswith("M  V30 BEGIN ATOM"):
                in_a = True
                continue
            if s.startswith("M  V30 END ATOM"):
                in_a = False
                continue
            if in_a and s.startswith("M  V30 "):
                ps = s.split()
                if len(ps) >= 7:
                    out.append((ps[3].upper(), float(ps[4]), float(ps[5]), float(ps[6])))
        return out
    nat = int(lines[3][0:3])
    out = []
    for i in range(4, 4 + nat):
        ln = lines[i]
        out.append((ln[31:34].strip().upper(), float(ln[0:10]), float(ln[10:20]), float(ln[20:30])))
    return out


def build_virtual_ion_record(
    st: gemmi.Structure,
    cp_atoms: list[tuple[str, float, float, float]],
    ich: str,
    icomp: str,
    iseq: str,
    sym_idx: int,
    pbc_shift: tuple[int, int, int],
) -> dict[str, Any] | None:
    """Build a virtual ion dict (monoatomic anion or polyatomic ion with atoms+bonds+coords)."""
    m0 = st[0]
    cell = st.cell
    has_cell = cell.is_crystal()
    target_res = None
    for ch in m0:
        if ch.name != ich:
            continue
        for res in ch:
            if res.name.upper() == icomp and str(res.seqid) == str(iseq):
                target_res = res
                break
        if target_res is not None:
            break
    if target_res is None:
        return None

    t_atoms: list[dict[str, Any]] = []
    seen_nm: set[str] = set()
    occ_val = 1.0
    for at in target_res:
        el_up = at.element.name.upper()
        if el_up in ("H", "D"):
            continue
        if at.altloc not in ("\0", " ", "A") and at.name in seen_nm:
            continue
        if at.name in seen_nm:
            continue
        seen_nm.add(at.name)
        tp = apply_nearest_img_to_pos(cell, at.pos, sym_idx, pbc_shift) if has_cell else at.pos
        t_atoms.append({
            "name": at.name,
            "el": title_el(el_up),
            "el_up": el_up,
            "x": round(tp.x, 3),
            "y": round(tp.y, 3),
            "z": round(tp.z, 3),
        })
        if len(t_atoms) == 1:
            occ_val = round(float(at.occ), 2)

    if not t_atoms:
        return None

    sym_tag = "" if (sym_idx == 0 and tuple(pbc_shift) == (0, 0, 0)) else f"#{sym_idx + 1}"
    ch_lbl = ich if (occ_val < 0.5 or not sym_tag) else f"{ich}{sym_tag}"
    cut = 3.6 if icomp in HALIDE_EL else 3.4

    # Monoatomic anion (Cl, Br, I, F)
    if len(t_atoms) == 1:
        a0 = t_atoms[0]
        coords = []
        for idx0, (el_cp, px, py, pz) in enumerate(cp_atoms):
            if el_cp not in DONOR_ELS:
                continue
            d = math.sqrt((a0["x"] - px) ** 2 + (a0["y"] - py) ** 2 + (a0["z"] - pz) ** 2)
            if d <= cut:
                coords.append([idx0 + 1, round(d, 2)])
        if not coords:
            return None
        coords.sort(key=lambda x: x[0])
        return {
            "el": HALIDE_EL.get(icomp, a0["el"]),
            "comp": icomp,
            "kind": "anion",
            "chain": ch_lbl,
            "seq": str(iseq),
            "name": a0["name"],
            "x": a0["x"],
            "y": a0["y"],
            "z": a0["z"],
            "occ": occ_val,
            "coords": coords,
        }

    # Polyatomic ion (SO4, PO4, FMT, ACT, AZI, SCN, etc.)
    # Choose central anchor atom for label/center (S/P/C/middle N)
    anchor_idx = 0
    for idx_i, ia in enumerate(t_atoms):
        if ia["el_up"] in CENTRAL_PREF:
            anchor_idx = idx_i
            break
    if icomp == "AZI" and len(t_atoms) == 3:
        # Middle nitrogen of N1-N2-N3
        for idx_i, ia in enumerate(t_atoms):
            if ia["name"] == "N2":
                anchor_idx = idx_i
                break

    # Internal covalent bonds inside polyatomic ion
    bonds = []
    for i in range(len(t_atoms)):
        for j in range(i + 1, len(t_atoms)):
            dx = t_atoms[i]["x"] - t_atoms[j]["x"]
            dy = t_atoms[i]["y"] - t_atoms[j]["y"]
            dz = t_atoms[i]["z"] - t_atoms[j]["z"]
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            if 0.6 <= d <= 1.92:
                bonds.append([i, j])

    # Contacts: keep closest ion atom per CP donor atom (or all <= cut, avoiding duplicate (aSer, ia_idx))
    coords3 = []
    for ia_idx, ia in enumerate(t_atoms):
        if ia["el_up"] not in ION_POLAR_ELS:
            continue
        for idx0, (el_cp, px, py, pz) in enumerate(cp_atoms):
            if el_cp not in DONOR_ELS:
                continue
            d = math.sqrt((ia["x"] - px) ** 2 + (ia["y"] - py) ** 2 + (ia["z"] - pz) ** 2)
            if d <= cut:
                coords3.append([idx0 + 1, round(d, 2), ia_idx])
    if not coords3:
        return None
    coords3.sort(key=lambda x: (x[0], x[1], x[2]))

    clean_atoms = [{"name": a["name"], "el": a["el"], "x": a["x"], "y": a["y"], "z": a["z"]} for a in t_atoms]
    anc = clean_atoms[anchor_idx]
    return {
        "el": icomp,
        "comp": icomp,
        "kind": "polyatomic_ion",
        "chain": ch_lbl,
        "seq": str(iseq),
        "name": icomp,
        "x": anc["x"],
        "y": anc["y"],
        "z": anc["z"],
        "occ": occ_val,
        "atoms": clean_atoms,
        "bonds": bonds,
        "coords": coords3,
    }


def reconstruct_5efm() -> None:
    print("=== [1/2] Reconstructing 5EFM (3-chain P 43 3 2 trimer + central virtual SO4) ===")
    blk, st = load_cif_block_and_structure("5EFM")
    m0 = st[0]
    cell = st.cell
    sg_ops = list(st.find_spacegroup().operations())

    # Exact 3-fold symmetry op from CYS159.SG -> CYS165.SG
    p159 = m0["A"]["159"][0]["SG"][0].pos
    p165 = m0["A"]["165"][0]["SG"][0].pos
    img = cell.find_nearest_image(p159, p165)
    op_a = sg_ops[img.sym_idx]
    pbc = tuple(img.pbc_shift)
    print(f"  5EFM 3-fold op: {op_a.triplet()} + pbc={pbc} (CYS159.SG-CYS165.SG = {img.dist():.4f} A)")

    def make_step_xform(steps: int):
        def xform(pos: gemmi.Position) -> gemmi.Position:
            f = cell.fractionalize(pos)
            x, y, z = f.x, f.y, f.z
            for _ in range(steps):
                x2, y2, z2 = op_a.apply_to_xyz([x, y, z])
                x, y, z = x2 + pbc[0], y2 + pbc[1], z2 + pbc[2]
            return cell.orthogonalize(gemmi.Fractional(x, y, z))
        return xform

    dp = CAND_DIR / "5EFM.json"
    det = json.loads(dp.read_text(encoding="utf-8"))
    base_cp = det["copies"][0]

    # Idempotency guard: if already 3-chain reconstructed, only refresh virtual SO4
    if len(base_cp.get("auth_chains", [])) == 1:
        chain_transforms = [
            ("A", "A", make_step_xform(0)),
            ("A", "A#2", make_step_xform(1)),
            ("A", "A#3", make_step_xform(2)),
        ]
        extra_bonds = [
            (("A", "159", "SG"), ("A#2", "165", "SG")),
            (("A#2", "159", "SG"), ("A#3", "165", "SG")),
            (("A#3", "159", "SG"), ("A", "165", "SG")),
        ]
        res = build_multimer_copy_from_au(base_cp, st, chain_transforms, extra_bonds)
        new_cp = res["copy_obj"]
        det["svg"] = res["svg"]
        det["a2d"] = res["a2d"]
        svg_chunk_path = CAND_DIR / "svg_chunk_000.json"
        svg_chunk = json.loads(svg_chunk_path.read_text(encoding="utf-8"))
        svg_chunk["5EFM"] = res["svg"]
        svg_chunk_path.write_text(json.dumps(svg_chunk, separators=(",", ":")), encoding="utf-8")
        print(f"  Added inter-chain disulfide bonds: {res['added_bond_dists']}")
    else:
        print("  5EFM copy 0 is already 3-chain reconstructed; refreshing virtual SO4...")
        new_cp = base_cp

    # Attach central virtual SO4 (A:SO4 201, sym=identity)
    cp_atoms = parse_mol_atoms(new_cp["mol_block"])
    so4_rec = build_virtual_ion_record(st, cp_atoms, "A", "SO4", "201", 0, (0, 0, 0))
    assert so4_rec is not None and len(so4_rec["coords"]) == 3, f"Expected 3 SO4 contacts, got {so4_rec}"
    base_metals = [m for m in (new_cp.get("metals") or []) if m.get("kind") not in ("anion", "polyatomic_ion")]
    new_cp["metals"] = base_metals + [so4_rec]
    det["copies"] = [new_cp]

    # Update 5EFM.json disclosures & metadata
    max_ring = new_cp["max_ring_size"]
    det["reason"] = (
        f"[Symmetry-reconstructed 3-chain cyclic peptide: {new_cp['n_heavy']} HA (>256 HA), "
        f"{max_ring}-atom ring + central virtual SO4] "
        "C3-symmetric 3-chain cyclic disulfide trimer of Beclin 1 FHD (157-171) reconstructed from AU Chain A "
        "via P 43 3 2 3-fold symmetry (3x CYS159.SG-CYS165.SG = 2.058 A). Central SO4 (A:SO4 201, occ=0.18 on "
        "the 3-fold axis) is rendered as a clickable virtual polyatomic ion H-bonded symmetrically to ASN161.ND2 "
        "of all three chains (2.79-2.81 A; not part of the 2D covalent graph)."
    )
    det["extra_disclosures"] = [
        (
            "Symmetry-Expanded Multi-Chain Cyclic Peptide Reconstruction + Central Virtual SO4 (5EFM): "
            f"Reconstructed Chains A, A#2, A#3 ({new_cp['n_heavy']} HA, {max_ring}-atom macrocycle ring, "
            "1 connected component) from deposited _struct_conn disulf1 (A:CYS159.SG <-> A#2:CYS165.SG = 2.058 A) "
            "using P 43 3 2 crystallographic 3-fold symmetry. Central sulfate ion A:SO4 201 (occ=0.18 on the 3-fold axis) "
            "is included as a clickable virtual polyatomic ion with 3 symmetric H-bonds to A/A#2/A#3:ASN161.ND2 (2.79-2.81 A). "
            "Note: total heavy atoms (390 HA) exceed the 256 HA Atlas cap."
        )
    ]

    dp.write_text(json.dumps(det, separators=(",", ":")), encoding="utf-8")

    # Update corpus_audit.json entry for 5EFM
    ca_path = DATA / "corpus_audit.json"
    ca = json.loads(ca_path.read_text(encoding="utf-8"))
    found = False
    for c in ca["candidates"]:
        if c["pdb_id"].upper() == "5EFM":
            c["chain"] = ",".join(new_cp["auth_chains"])
            c["asym"] = ",".join(new_cp["asym_ids"])
            c["n_heavy"] = new_cp["n_heavy"]
            c["max_ring"] = max_ring
            c["n_frags"] = new_cp["n_frags"]
            c["seq"] = new_cp["sequence"]
            c["reason"] = det["reason"]
            c["metals"] = sorted({m["el"] for m in new_cp["metals"]})
            c["has_symm_links"] = False
            found = True
            break
    assert found, "5EFM not found in corpus_audit.json candidates!"
    rec_list = ca.get("reconciliation", {}).get("reconstructed_symmetry_multimers", [])
    if "5EFM" not in rec_list:
        rec_list.append("5EFM")
        rec_list.sort()
        ca["reconciliation"]["reconstructed_symmetry_multimers"] = rec_list
    ca_path.write_text(json.dumps(ca, separators=(",", ":")), encoding="utf-8")

    print(
        f"  5EFM reconstructed: chains={new_cp['auth_chains']}, n_heavy={new_cp['n_heavy']}, "
        f"max_ring={max_ring}, n_frags={new_cp['n_frags']}, "
        f"virtual SO4 contacts={so4_rec['coords']}, bonds={so4_rec['bonds']}"
    )


def populate_atlas_virtual_ions() -> None:
    print("\n=== [2/2] Populating free non-covalent CP-bound virtual ions across Confirmed Atlas ===")
    scan_doc = json.loads(SCAN_JSON.read_text(encoding="utf-8"))

    def passes(h: dict[str, Any]) -> bool:
        if h["source"] != "atlas":
            return False
        if h["n_rec_contacts"] > h["n_contacts"]:
            return False
        if h["n_cp_residues"] >= 3:
            return True
        if h["n_cp_residues"] == 2 and h["n_rec_contacts"] == 0 and h["octants_6p5"] >= 6 and h["d_cent_over_rg"] <= 0.90:
            return True
        return False

    qualifying = [h for h in scan_doc["hits"] if passes(h)]
    # Group by PDB so we load each CIF once
    by_pdb: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for h in qualifying:
        by_pdb[h["pdb"].upper()].append(h)

    # Index Atlas files
    idx_path = DATA / "index.json"
    idx_list = json.loads(idx_path.read_text(encoding="utf-8"))
    idx_by_gid = {it["id"]: it for it in idx_list}

    chunks_cache: dict[int, dict[str, Any]] = {}
    dirty_chunks: set[int] = set()
    copies_cache: dict[str, dict[str, Any]] = {}
    dirty_copies: set[str] = set()

    def get_det(gid: str) -> dict[str, Any]:
        dc = int(idx_by_gid[gid]["dc"])
        if dc not in chunks_cache:
            chunks_cache[dc] = json.loads((DATA / "details" / f"chunk_{dc:03d}.json").read_text(encoding="utf-8"))
        return chunks_cache[dc][gid]

    def get_copies(gid: str) -> dict[str, Any]:
        if gid not in copies_cache:
            cp = DATA / "copies" / f"{gid}.json"
            copies_cache[gid] = json.loads(cp.read_text(encoding="utf-8")) if cp.exists() else {}
        return copies_cache[gid]

    # Map (gid, pdb, copy_idx) -> list of virtual ion records
    ions_to_add: dict[tuple[str, str, int], list[dict[str, Any]]] = defaultdict(list)
    skipped_covale = 0
    ion_counts = Counter()

    for pdb, hlist in sorted(by_pdb.items()):
        blk, st = load_cif_block_and_structure(pdb)
        cov_res = get_covalently_linked_residues(blk)

        # Group hits by (gid, copy_idx)
        by_copy: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
        for h in hlist:
            if (h["ion_chain"], h["ion_comp"], str(h["ion_seq"])) in cov_res:
                skipped_covale += 1
                continue
            by_copy[(h["gid"], int(h["copy_idx"]))].append(h)

        for (gid, ci), chits in sorted(by_copy.items()):
            det = get_det(gid)
            inst = next(x for x in det["instances"] if x["pdb_id"].upper() == pdb)
            def_ci = int(inst.get("default_copy_idx", 0))
            cobj = inst if ci == def_ci else get_copies(gid).get(pdb, {}).get(str(ci))
            if not cobj or not cobj.get("mol_block"):
                continue
            cp_atoms = parse_mol_atoms(cobj["mol_block"])
            seen_pos = set()
            for h in chits:
                rec = build_virtual_ion_record(
                    st, cp_atoms, h["ion_chain"], h["ion_comp"], str(h["ion_seq"]),
                    int(h["sym_idx"]), tuple(h["pbc_shift"])
                )
                if not rec:
                    continue
                pk = (rec["comp"], round(rec["x"], 1), round(rec["y"], 1), round(rec["z"], 1))
                if pk in seen_pos:
                    continue
                seen_pos.add(pk)
                ions_to_add[(gid, pdb, ci)].append(rec)
                ion_counts[rec["el"]] += 1

    # Apply to all touched graphs (stripping any prior non-metal virtual ions first for 100% idempotency)
    touched_gids = sorted({g for g, _, _ in ions_to_add})
    n_copies_updated = 0
    for gid in touched_gids:
        det = get_det(gid)
        dc = int(idx_by_gid[gid]["dc"])
        cdata = get_copies(gid)
        all_gid_els: set[str] = set()

        for inst in det["instances"]:
            pdb = inst["pdb_id"].upper()
            n_copies = int(inst.get("n_copies", 1))
            def_ci = int(inst.get("default_copy_idx", 0))
            copies_meta = inst.get("copies_meta")

            for ci in range(n_copies):
                is_def = (ci == def_ci)
                cobj = inst if is_def else cdata.get(pdb, {}).get(str(ci))
                if not cobj:
                    continue
                # Keep all pre-existing true metal ions (those without kind in ("anion", "polyatomic_ion"))
                base_metals = [m for m in (cobj.get("metals") or []) if m.get("kind") not in ("anion", "polyatomic_ion")]
                extra_ions = ions_to_add.get((gid, pdb, ci), [])
                extra_ions.sort(key=lambda m: (m["el"], m["z"], m["x"], m["y"]))
                merged = base_metals + extra_ions
                if merged:
                    cobj["metals"] = merged
                else:
                    cobj.pop("metals", None)
                if extra_ions:
                    n_copies_updated += 1
                    if is_def:
                        dirty_chunks.add(dc)
                    else:
                        dirty_copies.add(gid)
                        dirty_chunks.add(dc)

                # Sync copies_meta[ci].met if copies_meta exists
                copy_els = sorted({m["el"] for m in merged})
                all_gid_els.update(copy_els)
                if isinstance(copies_meta, list) and ci < len(copies_meta):
                    if copy_els:
                        copies_meta[ci]["met"] = copy_els
                    else:
                        copies_meta[ci].pop("met", None)
                    dirty_chunks.add(dc)

        # Sync index.json met field for this graph
        if all_gid_els:
            idx_by_gid[gid]["met"] = sorted(all_gid_els)
        else:
            idx_by_gid[gid].pop("met", None)

    # Write modified details chunks, copies files, index.json, and summary.json
    for dc in sorted(dirty_chunks):
        p = DATA / "details" / f"chunk_{dc:03d}.json"
        p.write_text(json.dumps(chunks_cache[dc], separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    for gid in sorted(dirty_copies):
        p = DATA / "copies" / f"{gid}.json"
        p.write_text(json.dumps(copies_cache[gid], separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    idx_path.write_text(json.dumps(idx_list, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")

    # Update summary.json
    sum_path = DATA / "summary.json"
    sdoc = json.loads(sum_path.read_text(encoding="utf-8"))
    sdoc["data_version"] = "20261207-2010-5efm-and-virtual-ions"
    sdoc["virtual_ions_summary"] = {
        "criterion": (
            "Free non-covalent ions (no _struct_conn covale links) with >=3 distinct CP residues contacted "
            "(<=3.4 A for O/N/F, <=3.6 A for Cl/Br/I) and receptor contacts <= CP contacts, OR >=2 distinct CP "
            "residues with 0 receptor contacts, octant enclosure >=6/8 within 6.5 A, and d_centroid/Rg <=0.90."
        ),
        "atlas_graphs_with_nonmetal_ions": len(touched_gids),
        "atlas_pdbs_with_nonmetal_ions": len({p for _, p, _ in ions_to_add}),
        "atlas_copies_with_nonmetal_ions": n_copies_updated,
        "atlas_nonmetal_ions_added": sum(ion_counts.values()),
        "atlas_by_ion": dict(sorted(ion_counts.items())),
        "active_candidates_with_nonmetal_ions": ["5EFM (SO4)"],
        "covalently_linked_moieties_excluded": skipped_covale,
    }
    sum_path.write_text(json.dumps(sdoc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(
        f"  Populated {sum(ion_counts.values())} virtual non-metal ions across "
        f"{len(touched_gids)} Atlas graphs / {len({p for _, p, _ in ions_to_add})} PDBs / {n_copies_updated} copies "
        f"(excluded {skipped_covale} covalently-linked moieties)."
    )
    print("  Counts by ion:", dict(sorted(ion_counts.items())))
    print(f"  Updated {len(dirty_chunks)} detail chunks and {len(dirty_copies)} copies files.")


def main() -> None:
    reconstruct_5efm()
    populate_atlas_virtual_ions()
    print("\nDONE!")


if __name__ == "__main__":
    main()
