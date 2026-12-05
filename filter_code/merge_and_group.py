#!/usr/bin/env python3
"""Merge sharded PDB scan outputs, group CPs by 2D molecular graph, pre-render 2D SVGs,
and export chunked static JSON bundles for the web explorer.
"""

from __future__ import annotations

import argparse
import gzip
import json
import multiprocessing as mp
import re
import signal
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")


class _CoordGenTimeout(Exception):
    pass


def _alarm_handler(signum, frame):
    raise _CoordGenTimeout()


def _minify_svg(svg: str, gid: str) -> str:
    """Compact RDKit SVG while scoping CSS classes to gid so inline SVGs never collide."""
    svg = re.sub(r"<\?xml[^>]*\?>", "", svg)
    svg = re.sub(r"<!--.*?-->", "", svg, flags=re.S)
    svg = re.sub(r"\s+xmlns:rdkit='[^']*'", "", svg)
    svg = re.sub(r"\s+xmlns:xlink='[^']*'", "", svg)
    svg = re.sub(r"\s+xml:space='[^']*'", "", svg)
    svg = re.sub(r"\s+baseProfile='[^']*'", "", svg)
    svg = re.sub(r"\s+version='[^']*'", "", svg)
    svg = re.sub(r"\s+width='360px'\s+height='260px'", "", svg)
    svg = re.sub(r" class='[^']*'", "", svg)

    styles: dict[str, str] = {}

    def _repl(m: re.Match) -> str:
        st = m.group(1)
        if st not in styles:
            styles[st] = f"s{len(styles)}"
        return f" class='{styles[st]}'"

    svg = re.sub(r" style='([^']*)'", _repl, svg)
    svg = re.sub(r"(\d+\.\d)\d+", r"\1", svg)
    svg = re.sub(r"\s+", " ", svg).replace("> <", "><").strip()
    if styles:
        scope = f"g{gid}"
        css = "".join(f".{scope} .{cls}{{{st}}}" for st, cls in styles.items())
        svg = svg.replace("<svg ", f"<svg class='{scope}' ", 1)
        svg = svg.replace(">", f"><style>{css}</style>", 1)
    return svg


def _render_2d_svg(args: tuple[str, str]) -> tuple[str, str]:
    """Generate a clean compact 2D SVG (native SVG text + CoordGen with 2s timeout fallback)."""
    gid, smi = args
    try:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            mol = Chem.MolFromSmiles(smi, sanitize=False)
        if mol is None:
            return gid, ""
        ring_info = mol.GetRingInfo()
        atom_rings = ring_info.AtomRings()
        n_macro = sum(1 for r in atom_rings if len(r) >= 12)
        used_cg = False
        if mol.GetNumHeavyAtoms() <= 110 and n_macro == 1:
            try:
                signal.signal(signal.SIGALRM, _alarm_handler)
                signal.alarm(2)
                rdCoordGen.AddCoords(mol)
                signal.alarm(0)
                used_cg = True
            except Exception:
                signal.alarm(0)
        if not used_cg:
            AllChem.Compute2DCoords(mol)

        # noFreetype=True emits crisp native SVG <text> instead of bulky glyph <path> curves
        drawer = rdMolDraw2D.MolDraw2DSVG(360, 260, -1, -1, True)
        opts = drawer.drawOptions()
        opts.clearBackground = False
        opts.bondLineWidth = 1.6
        opts.padding = 0.08
        opts.minFontSize = 9
        opts.maxFontSize = 14
        opts.addStereoAnnotation = False
        opts.fixedBondLength = 22
        highlight_atoms = []
        highlight_bonds = []
        if atom_rings:
            largest = max(atom_rings, key=len)
            if len(largest) >= 9:
                highlight_atoms = list(largest)
                lset = set(largest)
                for b in mol.GetBonds():
                    if b.GetBeginAtomIdx() in lset and b.GetEndAtomIdx() in lset and b.IsInRing():
                        highlight_bonds.append(b.GetIdx())
        if highlight_atoms:
            acols = {a: (0.22, 0.56, 0.96, 0.18) for a in highlight_atoms}
            bcols = {b: (0.22, 0.56, 0.96, 0.35) for b in highlight_bonds}
            drawer.DrawMolecule(
                mol,
                highlightAtoms=highlight_atoms,
                highlightAtomColors=acols,
                highlightBonds=highlight_bonds,
                highlightBondColors=bcols,
            )
        else:
            drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        svg = _minify_svg(drawer.GetDrawingText(), gid)
        return gid, svg
    except Exception:
        return gid, ""


CONF_RANK = {"high": 0, "low": 1, "review": 2}


def _instance_sort_key(inst: dict[str, Any]) -> tuple:
    # Prefer high confidence > low > review, sanitized, highest occupancy, lower resolution, lower B-factor
    conf_rank = CONF_RANK.get(inst["confidence"], 2)
    san_rank = 0 if inst.get("sanitized", True) else 1
    occ_val = -round(float(inst.get("mean_occupancy", 1.0)), 2)
    res = inst.get("resolution")
    res_val = float(res) if res is not None else 99.0
    bf = inst.get("mean_bfactor")
    bf_val = float(bf) if bf is not None else 999.0
    return (conf_rank, san_rank, occ_val, res_val, bf_val, inst["pdb_id"])


def main() -> None:
    parser = argparse.ArgumentParser(description="Merge shard outputs and build website data bundle.")
    parser.add_argument("--shards-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True, help="Output data directory for website")
    parser.add_argument("--workers", type=int, default=32)
    parser.add_argument("--svg-chunk-size", type=int, default=200)
    parser.add_argument("--detail-chunk-size", type=int, default=50)
    parser.add_argument("--max-3d-per-group", type=int, default=40)
    args = parser.parse_args()

    t0 = time.time()
    shard_files = sorted(args.shards_dir.glob("shard_*.jsonl.gz"))
    stat_files = sorted(args.shards_dir.glob("shard_*_stats.json"))
    print(f"Found {len(shard_files)} shard files and {len(stat_files)} stat files", flush=True)

    total_files_scanned = 0
    total_errors = 0
    for sf in stat_files:
        with open(sf, "r", encoding="utf-8") as f:
            st = json.load(f)
            total_files_scanned += st.get("files_scanned", 0)
            total_errors += st.get("errors", 0)

    # Step 1: Read all shard hits and deduplicate identical (smiles, pdb_id) chains
    # Key: (canonical_isomeric_smiles, pdb_id) -> merged instance
    by_smi_pdb: dict[tuple[str, str], dict[str, Any]] = {}
    raw_hits = 0
    for sf in shard_files:
        with gzip.open(sf, "rt", encoding="utf-8") as f:
            for line in f:
                if not line.strip():
                    continue
                rec = json.loads(line)
                raw_hits += 1
                smi = rec["canonical_isomeric_smiles"]
                pid = rec["pdb_id"]
                key = (smi, pid)
                if key not in by_smi_pdb:
                    rec["all_auth_chains"] = list(rec.get("auth_chains", []))
                    rec["all_asym_ids"] = list(rec.get("asym_ids", []))
                    rec["n_copies_in_pdb"] = 1
                    by_smi_pdb[key] = rec
                else:
                    prev = by_smi_pdb[key]
                    prev["n_copies_in_pdb"] += 1
                    prev["all_auth_chains"] = sorted(
                        set(prev["all_auth_chains"]) | set(rec.get("auth_chains", []))
                    )
                    prev["all_asym_ids"] = sorted(
                        set(prev["all_asym_ids"]) | set(rec.get("asym_ids", []))
                    )
                    if rec.get("has_protein_receptor"):
                        prev["has_protein_receptor"] = True
                    # Replace representative coordinates if new chain is better
                    if _instance_sort_key(rec) < _instance_sort_key(prev):
                        rec["all_auth_chains"] = prev["all_auth_chains"]
                        rec["all_asym_ids"] = prev["all_asym_ids"]
                        rec["n_copies_in_pdb"] = prev["n_copies_in_pdb"]
                        rec["has_protein_receptor"] = prev["has_protein_receptor"]
                        by_smi_pdb[key] = rec

    print(
        f"Loaded {raw_hits} raw hits -> {len(by_smi_pdb)} unique (2D-graph, PDB) entries "
        f"in {time.time() - t0:.1f}s",
        flush=True,
    )

    # Step 2: Group by 2D molecular graph (canonical_isomeric_smiles)
    groups_map: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for (smi, _), inst in by_smi_pdb.items():
        groups_map[smi].append(inst)

    # Build group records
    group_records = []
    for smi, insts in groups_map.items():
        insts.sort(key=_instance_sort_key)
        rep = insts[0]

        if any(i["confidence"] == "high" for i in insts):
            conf = "high"
        elif any(i["confidence"] == "low" for i in insts):
            conf = "low"
        else:
            conf = "review"
        reasons = sorted({i["reason"] for i in insts})
        cyc_types = sorted({t for i in insts for t in i.get("cyclization_types", [])})
        methods = sorted({m.strip() for i in insts for m in i.get("method", "").split(";") if m.strip()})
        resolutions = [i["resolution"] for i in insts if i.get("resolution") is not None]
        best_res = min(resolutions) if resolutions else None
        dates = [i["release_date"] for i in insts if i.get("release_date")]
        earliest_date = min(dates) if dates else ""
        latest_date = max(dates) if dates else ""
        pdb_ids = [i["pdb_id"] for i in insts]
        has_bound = any(i.get("has_protein_receptor") for i in insts)
        has_unbound = any(not i.get("has_protein_receptor") for i in insts)
        cov_rec = any(i.get("covalent_to_receptor") for i in insts)
        vilya_rip = any(i.get("vilya_riptides_like") for i in insts)

        # Pick descriptive name from entity_desc or PDB title
        desc_candidates = [i["entity_desc"] for i in insts if i.get("entity_desc")]
        name = desc_candidates[0] if desc_candidates else (rep.get("title") or rep.get("sequence") or smi[:30])
        if len(name) > 120:
            name = name[:117] + "..."

        group_records.append(
            {
                "smiles": smi,
                "conn_smiles": rep["canonical_connectivity_smiles"],
                "inchikey": rep.get("inchikey", ""),
                "inchikey_14": rep.get("inchikey_14", ""),
                "confidence": conf,
                "reasons": reasons,
                "primary_reason": rep["reason"],
                "cyclization_types": cyc_types,
                "is_canonical": bool(rep.get("is_canonical", False)),
                "vilya_riptides_like": vilya_rip,
                "n_heavy": int(rep["n_heavy"]),
                "mol_weight": float(rep["mol_weight"]),
                "n_residues": int(rep["n_residues"]),
                "n_peptide_residues": int(rep["n_peptide_residues"]),
                "sequence": rep.get("sequence", ""),
                "max_ring_size": int(rep["max_ring_size"]),
                "n_macro_rings": int(rep["n_macro_rings"]),
                "vilya_bb_atoms": int(rep.get("vilya_bb_atoms", 0)),
                "n_amides_in_ring": int(rep["n_amides_in_ring"]),
                "n_amides_total": int(rep["n_amides_total"]),
                "n_esters_in_ring": int(rep["n_esters_in_ring"]),
                "n_disulfides_in_ring": int(rep["n_disulfides_in_ring"]),
                "n_thioethers_in_ring": int(rep["n_thioethers_in_ring"]),
                "n_aa_motifs_in_ring": int(rep["n_aa_motifs_in_ring"]),
                "n_pdbs": len(insts),
                "pdb_ids": pdb_ids,
                "best_resolution": best_res,
                "earliest_date": earliest_date,
                "latest_date": latest_date,
                "methods": methods,
                "has_bound": has_bound,
                "has_unbound": has_unbound,
                "covalent_to_receptor": cov_rec,
                "name": name,
                "_instances": insts,
            }
        )

    # Sort groups: High > Low > Review, then by n_pdbs descending, then n_heavy ascending
    group_records.sort(
        key=lambda g: (CONF_RANK.get(g["confidence"], 2), -g["n_pdbs"], g["n_heavy"], g["smiles"])
    )

    # Assign stable group IDs and link stereoisomers sharing connectivity
    conn_to_gids: dict[str, list[str]] = defaultdict(list)
    for idx, g in enumerate(group_records):
        gid = f"CP{idx + 1:05d}"
        g["id"] = gid
        g["svg_chunk"] = idx // args.svg_chunk_size
        g["detail_chunk"] = idx // args.detail_chunk_size
        conn_to_gids[g["conn_smiles"]].append(gid)

    for g in group_records:
        peers = [pid for pid in conn_to_gids[g["conn_smiles"]] if pid != g["id"]]
        g["stereoisomers"] = peers

    # Pre-render 2D SVGs in parallel
    t_svg = time.time()
    print(f"Rendering {len(group_records)} 2D SVGs with {args.workers} workers ...", flush=True)
    svg_tasks = [(g["id"], g["smiles"]) for g in group_records]
    svg_map: dict[str, str] = {}
    ctx = mp.get_context("fork")
    with ctx.Pool(processes=args.workers) as pool:
        for gid, svg in pool.imap_unordered(_render_2d_svg, svg_tasks, chunksize=32):
            svg_map[gid] = svg
    print(f"Rendered {len(svg_map)} SVGs in {time.time() - t_svg:.1f}s", flush=True)

    # Write output structure
    out_dir = args.out_dir
    (out_dir / "svgs").mkdir(parents=True, exist_ok=True)
    (out_dir / "details").mkdir(parents=True, exist_ok=True)

    # 1. Write lightweight index.json (for instant client-side filtering & search)
    index_rows = []
    for g in group_records:
        index_rows.append(
            {
                "id": g["id"],
                "n": g["name"],
                "c": g["confidence"],
                "r": g["primary_reason"],
                "ct": g["cyclization_types"],
                "can": 1 if g["is_canonical"] else 0,
                "vr": 1 if g["vilya_riptides_like"] else 0,
                "ha": g["n_heavy"],
                "mw": g["mol_weight"],
                "nr": g["n_residues"],
                "mr": g["max_ring_size"],
                "nmr": g["n_macro_rings"],
                "ar": g["n_amides_in_ring"],
                "er": g["n_esters_in_ring"],
                "dr": g["n_disulfides_in_ring"],
                "tr": g["n_thioethers_in_ring"],
                "np": g["n_pdbs"],
                "pdbs": g["pdb_ids"][:12],  # preview for search; full list in details + full search index
                "all_pdbs": g["pdb_ids"],
                "res": g["best_resolution"],
                "dt": g["latest_date"],
                "m": g["methods"],
                "b": 1 if g["has_bound"] else 0,
                "u": 1 if g["has_unbound"] else 0,
                "cov": 1 if g["covalent_to_receptor"] else 0,
                "seq": g["sequence"][:120],
                "smi": g["smiles"],
                "ik": g["inchikey"],
                "sc": g["svg_chunk"],
                "dc": g["detail_chunk"],
                "iso": len(g["stereoisomers"]),
            }
        )

    with open(out_dir / "index.json", "w", encoding="utf-8") as f:
        json.dump(index_rows, f, separators=(",", ":"), ensure_ascii=False)

    # 2. Write SVG chunks
    svg_chunks: dict[int, dict[str, str]] = defaultdict(dict)
    for g in group_records:
        svg_chunks[g["svg_chunk"]][g["id"]] = svg_map.get(g["id"], "")
    for cid, payload in svg_chunks.items():
        with open(out_dir / "svgs" / f"chunk_{cid:03d}.json", "w", encoding="utf-8") as f:
            json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)

    # 3. Write detail + 3D SDF chunks
    detail_chunks: dict[int, dict[str, Any]] = defaultdict(dict)
    for g in group_records:
        insts_out = []
        for idx_i, inst in enumerate(g["_instances"]):
            insts_out.append(
                {
                    "pdb_id": inst["pdb_id"],
                    "auth_chains": inst["all_auth_chains"],
                    "asym_ids": inst["all_asym_ids"],
                    "n_copies": inst["n_copies_in_pdb"],
                    "resolution": inst.get("resolution"),
                    "method": inst.get("method", ""),
                    "release_date": inst.get("release_date", ""),
                    "confidence": inst["confidence"],
                    "reason": inst["reason"],
                    "has_receptor": bool(inst.get("has_protein_receptor")),
                    "covalent_to_receptor": bool(inst.get("covalent_to_receptor")),
                    "mean_bfactor": inst.get("mean_bfactor"),
                    "title": inst.get("title", ""),
                    "entity_desc": inst.get("entity_desc", ""),
                    "sequence": inst.get("sequence", ""),
                    "mol_block": inst.get("mol_block", "") if idx_i < args.max_3d_per_group else "",
                }
            )
        detail_chunks[g["detail_chunk"]][g["id"]] = {
            "id": g["id"],
            "name": g["name"],
            "smiles": g["smiles"],
            "conn_smiles": g["conn_smiles"],
            "inchikey": g["inchikey"],
            "inchikey_14": g["inchikey_14"],
            "confidence": g["confidence"],
            "reasons": g["reasons"],
            "cyclization_types": g["cyclization_types"],
            "is_canonical": g["is_canonical"],
            "vilya_riptides_like": g["vilya_riptides_like"],
            "n_heavy": g["n_heavy"],
            "mol_weight": g["mol_weight"],
            "n_residues": g["n_residues"],
            "n_peptide_residues": g["n_peptide_residues"],
            "sequence": g["sequence"],
            "max_ring_size": g["max_ring_size"],
            "n_macro_rings": g["n_macro_rings"],
            "vilya_bb_atoms": g["vilya_bb_atoms"],
            "n_amides_in_ring": g["n_amides_in_ring"],
            "n_amides_total": g["n_amides_total"],
            "n_esters_in_ring": g["n_esters_in_ring"],
            "n_disulfides_in_ring": g["n_disulfides_in_ring"],
            "n_thioethers_in_ring": g["n_thioethers_in_ring"],
            "n_aa_motifs_in_ring": g["n_aa_motifs_in_ring"],
            "stereoisomers": g["stereoisomers"],
            "n_pdbs": g["n_pdbs"],
            "instances": insts_out,
        }
    for cid, payload in detail_chunks.items():
        with open(out_dir / "details" / f"chunk_{cid:03d}.json", "w", encoding="utf-8") as f:
            json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)

    # 4. Write summary.json
    n_high_groups = sum(1 for g in group_records if g["confidence"] == "high")
    n_low_groups = sum(1 for g in group_records if g["confidence"] == "low")
    n_review_groups = sum(1 for g in group_records if g["confidence"] == "review")
    unique_pdbs = {pid for (_, pid) in by_smi_pdb}
    reason_counts = Counter(g["primary_reason"] for g in group_records)
    cyc_counts = Counter(t for g in group_records for t in g["cyclization_types"])

    summary = {
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
        "total_pdb_files_scanned": total_files_scanned,
        "scan_errors": total_errors,
        "raw_cp_chains": raw_hits,
        "unique_cp_pdb_pairs": len(by_smi_pdb),
        "unique_pdb_entries": len(unique_pdbs),
        "unique_2d_graphs": len(group_records),
        "high_confidence_graphs": n_high_groups,
        "low_confidence_graphs": n_low_groups,
        "review_graphs": n_review_groups,
        "vilya_riptides_like_graphs": sum(1 for g in group_records if g["vilya_riptides_like"]),
        "canonical_graphs": sum(1 for g in group_records if g["is_canonical"]),
        "non_canonical_graphs": sum(1 for g in group_records if not g["is_canonical"]),
        "reason_counts": dict(reason_counts.most_common()),
        "cyclization_counts": dict(cyc_counts.most_common()),
        "max_heavy_atoms": 256,
        "svg_chunk_size": args.svg_chunk_size,
        "detail_chunk_size": args.detail_chunk_size,
        "num_svg_chunks": len(svg_chunks),
        "num_detail_chunks": len(detail_chunks),
    }
    with open(out_dir / "summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("SUMMARY:", json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
