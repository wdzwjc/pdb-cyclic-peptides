#!/usr/bin/env python3
"""Scan all Atlas structures and Active Candidates for non-metal ions tightly bound to
(or encapsulated/bridging inside) cyclic peptides, including crystallographic symmetry mates.
"""
from __future__ import annotations

import concurrent.futures
import glob
import gzip
import json
import math
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import gemmi

BASE = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder")
SITE = BASE / "site"
DATA = SITE / "data"
CORPUS_GZ = BASE / "audit_20261206" / "corpus.jsonl.gz"
CIF_CACHE = BASE / "cif_cache"
CIF_CACHE.mkdir(exist_ok=True)
OUT_JSON = BASE / "audit_20261206" / "cp_bound_ions_scan.json"

TARGET_IONS = {
    # Inorganic polyatomic & monoatomic ions
    "SO4", "SO3", "SUL", "HSO", "PO4", "PI", "2PO", "PPI", "POP",
    "NO3", "NO2", "CO3", "BCT", "HCO", "SCN", "AZI", "CN",
    "CLO", "LCP", "BF4", "PF6", "BO3", "BO4", "VO4", "WO4", "MO4", "SE4", "ARS",
    "NH4", "CL", "BR", "IOD", "F", "I", "OXL", "CAC",
    # Small organic counterions (checked separately so we can distinguish!)
    "TFA", "ACT", "FMT",
}
HALIDE_IONS = {"CL", "BR", "IOD", "I"}
DONOR_ELS = {"N", "O", "S", "SE"}
ION_POLAR_ELS = {"O", "N", "F", "CL", "BR", "I", "S"}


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


def flatten_res_atoms(res_atoms: list[Any]) -> list[tuple[str, str, str, str]]:
    out = []
    for entry in res_atoms or []:
        ch, comp, seq, names = str(entry[0]), str(entry[1]).upper(), str(entry[2]), entry[3]
        for tok in names:
            out.append((ch, comp, seq, str(tok).split("@")[0]))
    return out


def fetch_cif_structure(pdb: str) -> gemmi.Structure:
    p = CIF_CACHE / f"{pdb.lower()}.cif.gz"
    if not p.exists():
        url = f"https://files.rcsb.org/download/{pdb.upper()}.cif.gz"
        req = urllib.request.Request(url, headers={"User-Agent": "pdb-cp-atlas-ion-scan/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = resp.read()
        tmp = CIF_CACHE / f".{pdb.lower()}.cif.gz.tmp"
        tmp.write_bytes(data)
        tmp.replace(p)
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        doc = gemmi.cif.read_string(fh.read())
    return gemmi.make_structure_from_block(doc.sole_block())


def apply_nearest_img_to_pos(cell: gemmi.UnitCell, pos: gemmi.Position, sym_idx: int, pbc_shift: tuple[int, int, int]) -> gemmi.Position:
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


def analyze_pdb(pdb: str, copies_info: list[dict[str, Any]], pdb_title: str) -> tuple[str, list[dict[str, Any]], str | None]:
    try:
        st = fetch_cif_structure(pdb)
    except Exception as e:
        return pdb, [], f"{type(e).__name__}: {e}"

    m0 = st[0]
    cell = st.cell
    has_cell = cell.is_crystal()

    # Collect all target ion residues in Model 1 (primary altloc '' or 'A')
    ion_residues = []
    # Also collect non-water polymer/receptor polar atoms for receptor-contact check
    all_chain_polar: dict[str, list[tuple[float, float, float]]] = defaultdict(list)
    for ch in m0:
        for res in ch:
            rn = res.name.upper()
            if rn in TARGET_IONS:
                iatoms = []
                seen_nm = set()
                for at in res:
                    if at.element.name.upper() in ("H", "D"):
                        continue
                    if at.altloc not in ("\0", " ", "A") and at.name in seen_nm:
                        continue
                    if at.name in seen_nm:
                        continue
                    seen_nm.add(at.name)
                    iatoms.append((at.name, at.element.name.upper(), at.pos, float(at.occ)))
                if iatoms:
                    ion_residues.append((ch.name, rn, str(res.seqid), iatoms))
            elif res.het_flag == "A":
                for at in res:
                    if at.element.name.upper() in ("N", "O", "S") and at.altloc in ("\0", " ", "A"):
                        all_chain_polar[ch.name].append((at.pos.x, at.pos.y, at.pos.z))

    if not ion_residues:
        return pdb, [], None

    hits = []
    for cinfo in copies_info:
        atoms = cinfo["atoms"]
        labels = cinfo["labels"]
        n_at = len(atoms)
        if n_at == 0:
            continue
        xs = [a[1] for a in atoms]
        ys = [a[2] for a in atoms]
        zs = [a[3] for a in atoms]
        cx, cy, cz = sum(xs) / n_at, sum(ys) / n_at, sum(zs) / n_at
        rg = math.sqrt(sum((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2 for x, y, z in zip(xs, ys, zs)) / n_at)
        cp_chains_base = {ch.split("#")[0] for ch in cinfo["chains"]}

        # Non-CP receptor polar atoms (for checking whether ion is mostly bound to receptor)
        rec_polar = []
        for rch, pts in all_chain_polar.items():
            if rch not in cp_chains_base:
                rec_polar.extend(pts)

        polar_cp = [
            (i + 1, atoms[i][0], atoms[i][1], atoms[i][2], atoms[i][3], labels[i] if i < len(labels) else ("", "", "", ""))
            for i in range(n_at)
            if atoms[i][0] in DONOR_ELS
        ]

        seen_ion_pos = set()
        for ich, icomp, iseq, iatoms in ion_residues:
            # Skip if this ion residue is ALREADY part of the CP's covalent mol_block!
            if any(lab[0].split("#")[0] == ich and lab[1] == icomp and lab[2] == iseq for lab in labels):
                continue

            cut = 3.6 if icomp in HALIDE_IONS else 3.4
            # Anchor atom of ion (first atom, e.g., S in SO4, P in PO4, CL in CL)
            anchor_pos = iatoms[0][2]

            # Find candidate symmetry images of this ion near any polar atom of the CP
            cand_imgs: set[tuple[int, tuple[int, int, int]]] = set()
            if has_cell:
                for _, _, px, py, pz, _ in polar_cp:
                    gp = gemmi.Position(px, py, pz)
                    ni = cell.find_nearest_image(gp, anchor_pos)
                    if ni.dist() <= cut + 2.5:
                        cand_imgs.add((ni.sym_idx, tuple(ni.pbc_shift)))
            else:
                # Quick distance check without symmetry
                if any(
                    math.sqrt((anchor_pos.x - px) ** 2 + (anchor_pos.y - py) ** 2 + (anchor_pos.z - pz) ** 2) <= cut + 2.5
                    for _, _, px, py, pz, _ in polar_cp
                ):
                    cand_imgs.add((0, (0, 0, 0)))

            for sym_idx, pbc_shift in sorted(cand_imgs):
                t_atoms = []
                for aname, ael, apos, aocc in iatoms:
                    tp = apply_nearest_img_to_pos(cell, apos, sym_idx, pbc_shift) if has_cell else apos
                    t_atoms.append((aname, ael, tp.x, tp.y, tp.z, aocc))

                # Deduplicate identical transformed positions (e.g. ion on C3 axis)
                pos_key = (icomp, round(t_atoms[0][2], 1), round(t_atoms[0][3], 1), round(t_atoms[0][4], 1))
                if pos_key in seen_ion_pos:
                    continue

                contacts = []
                res_hit = set()
                ch_hit = set()
                bb_n_hits = 0
                basic_n_hits = 0
                min_d = 999.0
                for ia_idx, (ianame, iael, ix, iy, iz, _) in enumerate(t_atoms):
                    if iael not in ION_POLAR_ELS:
                        continue
                    for a_ser, pel, px, py, pz, lab in polar_cp:
                        d = math.sqrt((ix - px) ** 2 + (iy - py) ** 2 + (iz - pz) ** 2)
                        if d <= cut:
                            contacts.append((a_ser, round(d, 2), ia_idx, ianame, f"{lab[0]}:{lab[1]}{lab[2]}.{lab[3]}"))
                            res_hit.add((lab[0], lab[1], lab[2]))
                            ch_hit.add(lab[0])
                            if lab[3] == "N":
                                bb_n_hits += 1
                            if lab[1] in ("ARG", "LYS", "HIS", "ORN", "DAB", "DAP", "HRG") and lab[3] in ("NH1", "NH2", "NE", "NZ", "ND1", "NE2"):
                                basic_n_hits += 1
                            if d < min_d:
                                min_d = d

                if len(contacts) < 2:
                    continue

                seen_ion_pos.add(pos_key)
                # Ion centroid & enclosure
                ixc = sum(x[2] for x in t_atoms) / len(t_atoms)
                iyc = sum(x[3] for x in t_atoms) / len(t_atoms)
                izc = sum(x[4] for x in t_atoms) / len(t_atoms)
                d_cent = math.sqrt((ixc - cx) ** 2 + (iyc - cy) ** 2 + (izc - cz) ** 2)
                # Count octants around ion that contain CP atoms within 6.5 A
                octants = set()
                for _, ax, ay, az in atoms:
                    dx, dy, dz = ax - ixc, ay - iyc, az - izc
                    if dx * dx + dy * dy + dz * dz <= 6.5 * 6.5:
                        octants.add((dx >= 0, dy >= 0, dz >= 0))

                # Count receptor polar contacts within same cutoff
                rec_contacts = 0
                if rec_polar:
                    for _, iael, ix, iy, iz, _ in t_atoms:
                        if iael not in ION_POLAR_ELS:
                            continue
                        for rx, ry, rz in rec_polar:
                            if abs(ix - rx) <= cut and abs(iy - ry) <= cut and abs(iz - rz) <= cut:
                                if (ix - rx) ** 2 + (iy - ry) ** 2 + (iz - rz) ** 2 <= cut * cut:
                                    rec_contacts += 1

                hits.append({
                    "source": cinfo["source"],
                    "gid": cinfo["gid"],
                    "pdb": pdb,
                    "copy_idx": cinfo["copy_idx"],
                    "cp_chains": cinfo["chains"],
                    "cp_n_heavy": n_at,
                    "cp_rg": round(rg, 2),
                    "is_unbound": cinfo["is_unbound"],
                    "title": pdb_title[:120],
                    "ion_comp": icomp,
                    "ion_chain": ich,
                    "ion_seq": iseq,
                    "ion_occ": round(t_atoms[0][5], 2),
                    "sym_idx": sym_idx,
                    "pbc_shift": list(pbc_shift),
                    "n_contacts": len(contacts),
                    "n_cp_residues": len(res_hit),
                    "n_cp_chains": len(ch_hit),
                    "n_bb_n": bb_n_hits,
                    "n_basic_n": basic_n_hits,
                    "min_dist": round(min_d, 2),
                    "d_centroid": round(d_cent, 2),
                    "d_cent_over_rg": round(d_cent / max(rg, 0.1), 2),
                    "octants_6p5": len(octants),
                    "n_rec_contacts": rec_contacts,
                    "contacts_sample": contacts[:10],
                })
    return pdb, hits, None


def main() -> None:
    print("Loading Atlas copies and Active Candidates...")
    idx_list = json.loads((DATA / "index.json").read_text())
    idx_by_gid = {it["id"]: it for it in idx_list}

    copies_by_pdb: dict[str, list[dict[str, Any]]] = defaultdict(list)

    # 1. All 3,075 Atlas graphs (all copies!)
    for p in sorted(glob.glob(str(DATA / "details" / "chunk_*.json"))):
        ch = json.loads(Path(p).read_text())
        for gid, det in ch.items():
            it = idx_by_gid[gid]
            is_unbound = (it.get("grp") == "unbound")
            cfile = DATA / "copies" / f"{gid}.json"
            cdata = json.loads(cfile.read_text()) if cfile.exists() else {}
            for inst in det.get("instances", []):
                pdb = inst["pdb_id"].upper()
                n_copies = int(inst.get("n_copies", 1))
                def_ci = int(inst.get("default_copy_idx", 0))
                for ci in range(n_copies):
                    cobj = inst if ci == def_ci else cdata.get(pdb, {}).get(str(ci))
                    if not cobj or not cobj.get("mol_block"):
                        continue
                    chains = cobj.get("displayed_chains") or cobj.get("auth_chains") or inst.get("auth_chains", [])
                    copies_by_pdb[pdb].append({
                        "source": "atlas",
                        "gid": gid,
                        "copy_idx": ci,
                        "chains": chains,
                        "is_unbound": is_unbound,
                        "atoms": parse_mol_atoms(cobj["mol_block"]),
                        "labels": flatten_res_atoms(cobj.get("res_atoms", [])),
                    })

    # 2. All 25 Active Candidates
    ca = json.loads((DATA / "corpus_audit.json").read_text())
    for c in ca["candidates"]:
        pdb = c["pdb_id"].upper()
        det = json.loads((SITE / c["detail_file"]).read_text())
        for ci, cp in enumerate(det.get("copies", [])):
            if not cp.get("mol_block"):
                continue
            copies_by_pdb[pdb].append({
                "source": "candidate",
                "gid": f"CAND:{pdb}",
                "copy_idx": ci,
                "chains": cp.get("auth_chains", []),
                "is_unbound": not bool(c.get("binding_partners")),
                "atoms": parse_mol_atoms(cp["mol_block"]),
                "labels": flatten_res_atoms(cp.get("res_atoms", [])),
            })

    # Filter to PDBs that contain any TARGET_IONS in corpus.jsonl.gz
    target_pdbs: dict[str, str] = {}
    with gzip.open(CORPUS_GZ, "rt") as fh:
        for line in fh:
            rec = json.loads(line)
            pdb = rec["id"].upper()
            if pdb not in copies_by_pdb:
                continue
            comps = {str(c.get("id", "")).upper() for c in rec.get("chem_comp", [])}
            if comps & TARGET_IONS:
                target_pdbs[pdb] = rec.get("title", "")

    print(f"Scanning {len(target_pdbs)} PDBs containing candidate ions (16 threads)...")
    all_hits = []
    errors = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex:
        futs = [
            ex.submit(analyze_pdb, pdb, copies_by_pdb[pdb], title)
            for pdb, title in sorted(target_pdbs.items())
        ]
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            done += 1
            pdb, hits, err = fut.result()
            if err:
                errors.append((pdb, err))
            else:
                all_hits.extend(hits)
            if done % 150 == 0 or done == len(target_pdbs):
                print(f"  Progress: {done}/{len(target_pdbs)} PDBs, {len(all_hits)} raw hits, {len(errors)} errors")

    OUT_JSON.write_text(json.dumps({"total_pdbs_scanned": len(target_pdbs), "errors": errors, "hits": all_hits}, indent=2))
    print(f"\nSaved {len(all_hits)} raw ion-contact hits to {OUT_JSON}")
    print("Raw hits by ion_comp:", Counter(h["ion_comp"] for h in all_hits).most_common(25))

    # Print high-specificity CP-bound / encapsulated / multi-residue ion hits!
    # Criterion preview: n_cp_residues >= 3 OR (n_contacts >= 3 and octants >= 4) OR (d_cent_over_rg <= 0.85 and n_cp_residues >= 2)
    strong = [
        h for h in all_hits
        if (h["n_cp_residues"] >= 3 or h["octants_6p5"] >= 5 or (h["d_cent_over_rg"] <= 0.85 and h["n_cp_residues"] >= 2))
        and h["n_rec_contacts"] <= h["n_contacts"]
    ]
    print(f"\nStrong CP-bound / cavity / multi-residue hits: {len(strong)} (unique PDBs: {len({h['pdb'] for h in strong})})")
    for h in sorted(strong, key=lambda x: (-x["octants_6p5"], -x["n_cp_residues"], x["d_cent_over_rg"]))[:60]:
        print(
            f"  {h['source']:4s} {h['gid']:9s} {h['pdb']} c{h['copy_idx']} ion={h['ion_comp']:3s} "
            f"res={h['n_cp_residues']} ch={h['n_cp_chains']} cont={h['n_contacts']} bbN={h['n_bb_n']} "
            f"rec={h['n_rec_contacts']} oct={h['octants_6p5']}/8 d/Rg={h['d_cent_over_rg']:.2f} "
            f"unb={str(h['is_unbound'])[0]} | {h['title'][:55]}"
        )


if __name__ == "__main__":
    main()
