#!/usr/bin/env python3
"""Atlas audit HPC scanner (read-only on the source mmCIF mirror).

Modes
-----
corpus   : scan every *.cif.gz in /scratch/share/PDB and extract comprehensive
           annotation metadata (titles, descriptors, keywords, entity descriptions,
           common & systematic synonyms, source organisms, BIRD/PRD features,
           external DB refs, chem_comp names/synonyms, modified-residue details,
           site descriptions, citation titles, entity_poly types) plus structural
           cyclization/connectivity hints on small entities (<=80 aa or non-polymer).
           Every file is accounted for (ok vs error); nothing is silently skipped.
evidence : for each of the 3,596 atlas PDBs (from atlas_manifest.json), extract
           authoritative source mmCIF evidence for the atlas chains:
           - all _pdbx_validate_* categories touching atlas chains
           - _pdbx_unobs_or_zero_occ_atoms & _pdbx_unobs_or_zero_occ_residues
           - _pdbx_poly_seq_scheme & _entity_poly_seq (unmodeled residues)
           - _pdbx_struct_mod_residue & _pdbx_entity_instance_feature
           - _struct_conn (covale, disulf, metalc, symmetry mates, dist, details)
           - Model 1 heavy-atom table for atlas asyms (occ, B-factor, altloc, coords)
           - Multi-model heavy-atom counts & zero-occ/altloc summary across models
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import time
import traceback
from multiprocessing import Pool
from pathlib import Path

import gemmi

STD = set(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL "
    "HOH WAT DOD UNK DA DC DG DT DU A C G U I".split()
)
SMALL_POLY_MAX = 80


def s(v) -> str:
    if v is None:
        return ""
    t = gemmi.cif.as_string(v)
    return "" if t in ("?", ".") else t.strip()


def table(blk: gemmi.cif.Block, cat: str, cols: list[str]) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    try:
        t = blk.find_mmcif_category(cat)
    except Exception:
        return out
    if not t:
        return out
    tags = [x[len(cat):] if x.startswith(cat) else x for x in t.tags]
    idx = {c: (tags.index(c) if c in tags else -1) for c in cols}
    for row in t:
        out.append({c: (s(row[i]) if i >= 0 else "") for c, i in idx.items()})
    return out


def _best_resolution(blk: gemmi.cif.Block) -> float | None:
    for cat, col in (
        ("_refine.", "ls_d_res_high"),
        ("_em_3d_reconstruction.", "resolution"),
        ("_reflns.", "d_resolution_high"),
    ):
        for r in table(blk, cat, [col]):
            val = r.get(col, "")
            if val:
                try:
                    f = float(val)
                    if f > 0:
                        return round(f, 2)
                except ValueError:
                    pass
    return None


def _release_date(blk: gemmi.cif.Block) -> str:
    dates = [
        r["revision_date"]
        for r in table(blk, "_pdbx_audit_revision_history.", ["revision_date"])
        if r.get("revision_date")
    ]
    if dates:
        return min(dates)
    for r in table(blk, "_pdbx_database_status.", ["recvd_initial_deposition_date"]):
        if r.get("recvd_initial_deposition_date"):
            return r["recvd_initial_deposition_date"]
    return ""


# ----------------------------------------------------------------------------------------
# corpus mode
# ----------------------------------------------------------------------------------------

def corpus_one(path: str) -> dict:
    pid = os.path.basename(path).split(".")[0].upper()
    try:
        doc = gemmi.cif.read(path)
        blk = doc.sole_block()
    except Exception as e:
        return {"id": pid, "path": path, "error": f"read: {e}"}

    try:
        rec: dict = {"id": pid}
        st = table(blk, "_struct.", ["title", "pdbx_descriptor"])
        rec["title"] = st[0]["title"] if st else ""
        rec["descriptor"] = st[0]["pdbx_descriptor"] if st else ""

        kw = table(blk, "_struct_keywords.", ["pdbx_keywords", "text"])
        rec["kw"] = kw[0]["pdbx_keywords"] if kw else ""
        rec["kw_text"] = kw[0]["text"] if kw else ""

        rec["method"] = sorted({r["method"] for r in table(blk, "_exptl.", ["method"]) if r["method"]})
        rec["res"] = _best_resolution(blk)
        rec["release"] = _release_date(blk)

        ents = table(
            blk,
            "_entity.",
            ["id", "type", "src_method", "pdbx_description", "formula_weight", "pdbx_number_of_molecules", "details"],
        )
        poly = {
            r["entity_id"]: r
            for r in table(
                blk,
                "_entity_poly.",
                [
                    "entity_id",
                    "type",
                    "nstd_linkage",
                    "nstd_monomer",
                    "pdbx_seq_one_letter_code",
                    "pdbx_seq_one_letter_code_can",
                    "pdbx_strand_id",
                ],
            )
        }
        eps = table(blk, "_entity_poly_seq.", ["entity_id", "num", "mon_id", "hetero"])
        ent_len: dict[str, int] = {}
        ent_mons: dict[str, list[str]] = {}
        seen_ep_pos: set[tuple[str, str]] = set()
        for r in eps:
            eid = r["entity_id"]
            pos = r["num"]
            if (eid, pos) not in seen_ep_pos:
                seen_ep_pos.add((eid, pos))
                ent_len[eid] = ent_len.get(eid, 0) + 1
            ent_mons.setdefault(eid, []).append(r["mon_id"])

        names_com: dict[str, list[str]] = {}
        for r in table(blk, "_entity_name_com.", ["entity_id", "name"]):
            if r["name"]:
                names_com.setdefault(r["entity_id"], []).append(r["name"])
        for r in table(blk, "_entity_name_sys.", ["entity_id", "name"]):
            if r["name"]:
                names_com.setdefault(r["entity_id"], []).append(r["name"])

        nonpoly = {
            r["entity_id"]: r
            for r in table(blk, "_pdbx_entity_nonpoly.", ["entity_id", "name", "comp_id"])
        }

        org_by_ent: dict[str, list[str]] = {}
        for cat, col in (
            ("_pdbx_entity_src_syn.", "organism_scientific"),
            ("_entity_src_nat.", "pdbx_organism_scientific"),
            ("_entity_src_gen.", "pdbx_gene_src_scientific_name"),
        ):
            for r in table(blk, cat, ["entity_id", col]):
                if r.get(col):
                    org_by_ent.setdefault(r["entity_id"], []).append(r[col])

        small_eids: set[str] = set()
        e_out = []
        for e in ents:
            eid = e["id"]
            etype = e["type"]
            p = poly.get(eid, {})
            L = ent_len.get(eid, 0)
            is_small = (etype == "polymer" and L <= SMALL_POLY_MAX) or etype in ("non-polymer", "branched")
            if is_small:
                small_eids.add(eid)
            d: dict = {
                "id": eid,
                "type": etype,
                "desc": e["pdbx_description"],
                "src": e["src_method"],
                "nmol": e["pdbx_number_of_molecules"],
                "fw": e["formula_weight"],
            }
            if e["details"]:
                d["details"] = e["details"]
            if names_com.get(eid):
                d["syn"] = names_com[eid]
            if is_small and org_by_ent.get(eid):
                d["org"] = sorted(set(org_by_ent[eid]))
            if p:
                d["ptype"] = p.get("type", "")
                d["len"] = L
                d["nstd_link"] = p.get("nstd_linkage", "")
                d["nstd_mon"] = p.get("nstd_monomer", "")
                if p.get("pdbx_strand_id"):
                    d["strands"] = p["pdbx_strand_id"]
                if L <= SMALL_POLY_MAX:
                    d["mons"] = ent_mons.get(eid, [])[:120]
                    if p.get("pdbx_seq_one_letter_code"):
                        d["seq1"] = p["pdbx_seq_one_letter_code"]
            if eid in nonpoly:
                d["comp"] = nonpoly[eid]["comp_id"]
                d["np_name"] = nonpoly[eid]["name"]
            e_out.append(d)
        rec["entities"] = e_out

        rec["prd"] = table(blk, "_pdbx_molecule_features.", ["prd_id", "name", "type", "class", "details"])
        rec["prd_inst"] = table(blk, "_pdbx_molecule.", ["instance_id", "prd_id", "asym_id"])

        refs = []
        for r in table(blk, "_struct_ref.", ["entity_id", "db_name", "db_code", "pdbx_db_accession"]):
            dbn = r["db_name"].upper()
            if not dbn:
                continue
            if dbn not in ("UNP", "PDB") or r["entity_id"] in small_eids:
                refs.append(r)
        if refs:
            rec["refs"] = refs

        cc = table(blk, "_chem_comp.", ["id", "type", "name", "pdbx_synonyms", "formula_weight"])
        rec["chem_comp"] = [r for r in cc if r["id"] and r["id"] not in STD]

        inst_feat = table(blk, "_pdbx_entity_instance_feature.", ["comp_id", "feature_type", "details", "auth_asym_id"])
        if inst_feat:
            rec["inst_feat"] = inst_feat[:60]

        mod_res = table(blk, "_pdbx_struct_mod_residue.", ["auth_asym_id", "auth_comp_id", "auth_seq_id", "parent_comp_id", "details"])
        if mod_res:
            seen_mr = []
            seen_mr_set = set()
            for mr in mod_res:
                key = (mr["auth_comp_id"], mr["parent_comp_id"], mr["details"])
                if key not in seen_mr_set:
                    seen_mr_set.add(key)
                    seen_mr.append({"comp": mr["auth_comp_id"], "parent": mr["parent_comp_id"], "details": mr["details"], "ch": mr["auth_asym_id"]})
            rec["mod_res"] = seen_mr[:60]

        sites = [r["details"] for r in table(blk, "_struct_site.", ["id", "details"]) if r["details"]]
        if sites:
            rec["sites"] = sites[:30]

        cit = table(blk, "_citation.", ["id", "title", "journal_abbrev", "pdbx_database_id_DOI", "pdbx_database_id_PubMed", "year"])
        rec["citation"] = [c for c in cit if c["id"] == "primary"] or cit[:1]

        # ---- structural cyclization evidence from _struct_conn on small entities ----
        asym_ent = {r["id"]: r["entity_id"] for r in table(blk, "_struct_asym.", ["id", "entity_id"])}
        small_asyms = {a for a, e in asym_ent.items() if e in small_eids}

        conns = table(
            blk,
            "_struct_conn.",
            [
                "conn_type_id",
                "ptnr1_label_asym_id", "ptnr1_auth_asym_id", "ptnr1_label_comp_id", "ptnr1_label_seq_id", "ptnr1_auth_seq_id", "ptnr1_label_atom_id", "ptnr1_symmetry",
                "ptnr2_label_asym_id", "ptnr2_auth_asym_id", "ptnr2_label_comp_id", "ptnr2_label_seq_id", "ptnr2_auth_seq_id", "ptnr2_label_atom_id", "ptnr2_symmetry",
                "pdbx_dist_value", "pdbx_role", "details",
            ],
        )
        sc = []
        n_by_type: dict[str, int] = {}
        conn_roles: set[str] = set()
        for c in conns:
            ct = c["conn_type_id"].lower()
            n_by_type[ct] = n_by_type.get(ct, 0) + 1
            if c["pdbx_role"]:
                conn_roles.add(c["pdbx_role"])
            if c["details"]:
                conn_roles.add(c["details"])
            if ct not in ("covale", "disulf", "covale_base", "covale_phosphate", "covale_sugar"):
                continue
            a1, a2 = c["ptnr1_label_asym_id"], c["ptnr2_label_asym_id"]
            in1, in2 = a1 in small_asyms, a2 in small_asyms
            if not (in1 or in2):
                continue
            sc.append([
                ct,
                a1, c["ptnr1_auth_asym_id"], c["ptnr1_label_comp_id"], c["ptnr1_label_seq_id"] or c["ptnr1_auth_seq_id"], c["ptnr1_label_atom_id"], c["ptnr1_symmetry"],
                a2, c["ptnr2_auth_asym_id"], c["ptnr2_label_comp_id"], c["ptnr2_label_seq_id"] or c["ptnr2_auth_seq_id"], c["ptnr2_label_atom_id"], c["ptnr2_symmetry"],
                c["pdbx_dist_value"], c["pdbx_role"] or c["details"],
                int(in1), int(in2), asym_ent.get(a1, ""), asym_ent.get(a2, ""),
            ])
        if n_by_type:
            rec["conn_counts"] = n_by_type
        if conn_roles:
            rec["conn_roles"] = sorted(conn_roles)[:30]
        if sc:
            rec["small_conns"] = sc[:350]
            rec["n_small_conns"] = len(sc)
        if small_asyms:
            rec["asym_ent"] = {a: asym_ent[a] for a in sorted(small_asyms)}

        # Fast Model 1 heavy-atom count and auth_asym mapping for small_asyms
        if small_asyms:
            try:
                t = blk.find("_atom_site.", ["label_asym_id", "auth_asym_id", "type_symbol", "pdbx_PDB_model_num"])
                first_model = None
                counts: dict[str, int] = {}
                asym_auth: dict[str, str] = {}
                for row in t:
                    m = row[3]
                    if first_model is None:
                        first_model = m
                    elif m != first_model:
                        break
                    a = s(row[0])
                    if a in small_asyms:
                        if a not in asym_auth:
                            asym_auth[a] = s(row[1])
                        el = s(row[2]).upper()
                        if el not in ("H", "D"):
                            counts[a] = counts.get(a, 0) + 1
                rec["small_heavy"] = counts
                rec["asym_auth"] = asym_auth
            except Exception as e:
                rec["small_heavy_err"] = str(e)

        return rec
    except Exception as e:
        return {"id": pid, "path": path, "error": f"parse: {e}", "tb": traceback.format_exc()[-800:]}


def run_corpus(a):
    root = Path(a.root)
    files = []
    for sub in sorted(os.listdir(root)):
        p = root / sub
        if not p.is_dir():
            continue
        for fn in os.listdir(p):
            if fn.endswith(".cif.gz"):
                files.append(str(p / fn))
    files.sort()
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "file_list.txt").write_text("\n".join(files) + "\n")
    t0 = time.time()
    n_ok = n_err = 0
    with gzip.open(out_dir / "corpus.jsonl.gz", "wt") as fo, open(out_dir / "corpus_errors.jsonl", "w") as fe:
        with Pool(a.workers) as pool:
            for i, rec in enumerate(pool.imap_unordered(corpus_one, files, chunksize=24), 1):
                if "error" in rec:
                    n_err += 1
                    fe.write(json.dumps(rec) + "\n")
                else:
                    n_ok += 1
                fo.write(json.dumps(rec, separators=(",", ":")) + "\n")
                if i % 25000 == 0 or i == len(files):
                    print(f"[corpus] {i}/{len(files)} ok={n_ok} err={n_err} elapsed={time.time()-t0:.1f}s", flush=True)
    stats = {
        "root": str(root),
        "n_files": len(files),
        "n_ok": n_ok,
        "n_err": n_err,
        "elapsed_s": round(time.time() - t0, 1),
        "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (out_dir / "corpus_stats.json").write_text(json.dumps(stats, indent=2))
    print(json.dumps(stats))


# ----------------------------------------------------------------------------------------
# evidence mode (3,596 atlas PDBs)
# ----------------------------------------------------------------------------------------

VALIDATE = {
    "_pdbx_validate_close_contact.": [
        "id", "PDB_model_num",
        "auth_asym_id_1", "auth_comp_id_1", "auth_seq_id_1", "auth_atom_id_1", "label_alt_id_1", "PDB_ins_code_1",
        "auth_asym_id_2", "auth_comp_id_2", "auth_seq_id_2", "auth_atom_id_2", "label_alt_id_2", "PDB_ins_code_2",
        "dist",
    ],
    "_pdbx_validate_symm_contact.": [
        "id", "PDB_model_num",
        "auth_asym_id_1", "auth_comp_id_1", "auth_seq_id_1", "auth_atom_id_1",
        "auth_asym_id_2", "auth_comp_id_2", "auth_seq_id_2", "auth_atom_id_2",
        "site_symmetry_2", "dist",
    ],
    "_pdbx_validate_rmsd_bond.": [
        "id", "PDB_model_num",
        "auth_asym_id_1", "auth_comp_id_1", "auth_seq_id_1", "auth_atom_id_1",
        "auth_asym_id_2", "auth_comp_id_2", "auth_seq_id_2", "auth_atom_id_2",
        "bond_value", "bond_target_value", "bond_deviation", "bond_standard_deviation", "linker_flag",
    ],
    "_pdbx_validate_rmsd_angle.": [
        "id", "PDB_model_num",
        "auth_asym_id_1", "auth_comp_id_1", "auth_seq_id_1", "auth_atom_id_1",
        "auth_asym_id_2", "auth_comp_id_2", "auth_seq_id_2", "auth_atom_id_2",
        "auth_asym_id_3", "auth_comp_id_3", "auth_seq_id_3", "auth_atom_id_3",
        "angle_value", "angle_target_value", "angle_deviation", "angle_standard_deviation", "linker_flag",
    ],
    "_pdbx_validate_chiral.": [
        "id", "PDB_model_num", "auth_asym_id", "auth_comp_id", "auth_seq_id", "auth_atom_id",
        "label_alt_id", "omega", "details", "PDB_ins_code",
    ],
    "_pdbx_validate_planes.": [
        "id", "PDB_model_num", "auth_asym_id", "auth_comp_id", "auth_seq_id", "rmsd", "type",
    ],
    "_pdbx_validate_torsion.": [
        "id", "PDB_model_num", "auth_asym_id", "auth_comp_id", "auth_seq_id", "phi", "psi",
    ],
    "_pdbx_validate_peptide_omega.": [
        "id", "PDB_model_num",
        "auth_asym_id_1", "auth_comp_id_1", "auth_seq_id_1",
        "auth_asym_id_2", "auth_comp_id_2", "auth_seq_id_2", "omega",
    ],
    "_pdbx_validate_polymer_linkage.": [
        "id", "PDB_model_num",
        "auth_asym_id_1", "auth_comp_id_1", "auth_seq_id_1", "auth_atom_id_1",
        "auth_asym_id_2", "auth_comp_id_2", "auth_seq_id_2", "auth_atom_id_2", "dist",
    ],
    "_pdbx_validate_main_chain_plane.": [
        "id", "PDB_model_num", "auth_asym_id", "auth_comp_id", "auth_seq_id", "improper_torsion_angle",
    ],
    "_pdbx_unobs_or_zero_occ_atoms.": [
        "id", "PDB_model_num", "polymer_flag", "occupancy_flag",
        "auth_asym_id", "auth_comp_id", "auth_seq_id", "auth_atom_id", "label_alt_id", "PDB_ins_code",
    ],
    "_pdbx_unobs_or_zero_occ_residues.": [
        "id", "PDB_model_num", "polymer_flag", "occupancy_flag",
        "auth_asym_id", "auth_comp_id", "auth_seq_id", "PDB_ins_code",
    ],
}

EV_ROOT = "/scratch/share/PDB"


def ev_one(item):
    pid, entries = item
    p = pid.lower()
    path = f"{EV_ROOT}/{p[1:3]}/{p}.cif.gz"
    out: dict = {"pdb": pid}
    if not os.path.exists(path):
        out["error"] = "cif_not_found"
        return out
    try:
        doc = gemmi.cif.read(path)
        blk = doc.sole_block()
        auth_ch: set[str] = set()
        asyms: set[str] = set()
        for e in entries:
            for c in e["copies"]:
                auth_ch.update(c["ch"])
                asyms.update(c["asym"])
        out["auth_chains"] = sorted(auth_ch)
        out["asyms"] = sorted(asyms)

        val = {}
        for cat, cols in VALIDATE.items():
            rows = table(blk, cat, cols)
            keep = []
            for r in rows:
                chs = {r.get(k, "") for k in ("auth_asym_id", "auth_asym_id_1", "auth_asym_id_2", "auth_asym_id_3")}
                if chs & auth_ch:
                    keep.append(r)
            if keep:
                val[cat.strip("._")] = keep
        out["validate"] = val

        conns = table(
            blk,
            "_struct_conn.",
            [
                "id", "conn_type_id", "pdbx_leaving_atom_flag", "pdbx_role", "details",
                "pdbx_dist_value", "pdbx_value_order",
                "ptnr1_label_asym_id", "ptnr1_auth_asym_id", "ptnr1_label_comp_id", "ptnr1_label_seq_id", "ptnr1_auth_seq_id", "ptnr1_label_atom_id", "pdbx_ptnr1_label_alt_id", "pdbx_ptnr1_PDB_ins_code", "ptnr1_symmetry",
                "ptnr2_label_asym_id", "ptnr2_auth_asym_id", "ptnr2_label_comp_id", "ptnr2_label_seq_id", "ptnr2_auth_seq_id", "ptnr2_label_atom_id", "pdbx_ptnr2_label_alt_id", "pdbx_ptnr2_PDB_ins_code", "ptnr2_symmetry",
            ],
        )
        out["struct_conn"] = [
            c for c in conns
            if c["conn_type_id"].lower() != "hydrog"
            and (
                c["ptnr1_label_asym_id"] in asyms or c["ptnr2_label_asym_id"] in asyms
                or c["ptnr1_auth_asym_id"] in auth_ch or c["ptnr2_auth_asym_id"] in auth_ch
            )
        ]

        out["poly_seq_scheme"] = [
            r for r in table(
                blk,
                "_pdbx_poly_seq_scheme.",
                ["asym_id", "entity_id", "seq_id", "mon_id", "pdb_seq_num", "auth_seq_num", "pdb_mon_id", "pdb_strand_id", "pdb_ins_code", "hetero"],
            )
            if r["asym_id"] in asyms
        ]

        out["mod_res"] = [
            r for r in table(
                blk,
                "_pdbx_struct_mod_residue.",
                ["id", "auth_asym_id", "auth_comp_id", "auth_seq_id", "PDB_ins_code", "parent_comp_id", "details"],
            )
            if r["auth_asym_id"] in auth_ch
        ]

        out["refine"] = table(blk, "_refine.", ["ls_d_res_high", "ls_R_factor_R_free", "ls_R_factor_R_work"])[:1]

        st = gemmi.make_structure_from_block(blk)
        out["n_models"] = len(st)
        atoms = []
        microhet = []
        if len(st):
            m = st[0]
            for ch in m:
                by_lseq: dict[tuple[str, int], set[str]] = {}
                for res in ch:
                    if res.subchain not in asyms:
                        continue
                    ic = res.seqid.icode if res.seqid.icode not in ("\x00", " ") else ""
                    if res.label_seq is not None:
                        by_lseq.setdefault((res.subchain, int(res.label_seq)), set()).add(res.name.strip())
                    for at in res:
                        if at.element.is_hydrogen:
                            continue
                        alt = at.altloc if at.altloc not in ("\x00", " ") else ""
                        atoms.append([
                            ch.name, res.subchain, res.name.strip(), str(res.seqid.num) + ic,
                            at.name.strip(), alt, round(float(at.occ), 2), round(float(at.b_iso), 1),
                            round(float(at.pos.x), 3), round(float(at.pos.y), 3), round(float(at.pos.z), 3),
                        ])
                for (subc, lseq), comps in sorted(by_lseq.items()):
                    if len(comps) > 1:
                        microhet.append({"ch": ch.name, "asym": subc, "label_seq": lseq, "comps": sorted(comps)})
        out["atoms_m1"] = atoms
        if microhet:
            out["microhet"] = microhet

        # Also check multi-model zero-occupancy / low-occupancy atoms if n_models > 1
        if len(st) > 1:
            mm_zero = []
            for mi, m in enumerate(st):
                m_name = str(m.name).strip() if getattr(m, "name", "") else str(mi + 1)
                for ch in m:
                    for res in ch:
                        if res.subchain not in asyms:
                            continue
                        ic = res.seqid.icode if res.seqid.icode not in ("\x00", " ") else ""
                        for at in res:
                            if at.element.is_hydrogen:
                                continue
                            if float(at.occ) <= 0.0:
                                mm_zero.append([m_name, ch.name, res.name.strip(), str(res.seqid.num) + ic, at.name.strip()])
            if mm_zero:
                out["multi_model_zero_occ"] = mm_zero[:200]

        return out
    except Exception as e:
        out["error"] = f"{e}"
        out["tb"] = traceback.format_exc()[-800:]
        return out


def run_evidence(a):
    global EV_ROOT
    EV_ROOT = a.root
    man = json.load(open(a.manifest))
    items = sorted(man.items())
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    n_ok = n_err = 0
    with gzip.open(out_dir / "evidence.jsonl.gz", "wt") as fo:
        with Pool(a.workers) as pool:
            for i, rec in enumerate(pool.imap_unordered(ev_one, items, chunksize=8), 1):
                if "error" in rec:
                    n_err += 1
                else:
                    n_ok += 1
                fo.write(json.dumps(rec, separators=(",", ":")) + "\n")
                if i % 500 == 0 or i == len(items):
                    print(f"[evidence] {i}/{len(items)} ok={n_ok} err={n_err} elapsed={time.time()-t0:.1f}s", flush=True)
    stats = {
        "n_pdbs": len(items),
        "n_ok": n_ok,
        "n_err": n_err,
        "elapsed_s": round(time.time() - t0, 1),
        "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (out_dir / "evidence_stats.json").write_text(json.dumps(stats, indent=2))
    print(json.dumps(stats))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["corpus", "evidence", "test"])
    ap.add_argument("--root", default="/scratch/share/PDB")
    ap.add_argument("--out-dir", default="/tmp")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--manifest")
    ap.add_argument("--files", nargs="*")
    a = ap.parse_args()
    if a.mode == "corpus":
        run_corpus(a)
    elif a.mode == "evidence":
        run_evidence(a)
    else:
        for f in (a.files or []):
            r = corpus_one(f)
            print(json.dumps(r, indent=2)[:2500])
