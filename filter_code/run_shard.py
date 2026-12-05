#!/usr/bin/env python3
"""Parallel sharded runner for scanning /scratch/share/PDB with cp_filter.py."""

from __future__ import annotations

import argparse
import gzip
import json
import multiprocessing as mp
import os
import pickle
import sys
import time
from pathlib import Path
from typing import Any

from cp_filter import scan_mmcif_file

# Shared read-only CCD index inherited by forked workers via copy-on-write
_GLOBAL_CCD_INDEX: dict[str, dict] = {}


def _worker_scan(cif_path_str: str) -> tuple[str, list[dict[str, Any]], str | None]:
    try:
        hits = scan_mmcif_file(Path(cif_path_str), _GLOBAL_CCD_INDEX)
        return cif_path_str, hits, None
    except Exception as exc:
        return cif_path_str, [], f"{type(exc).__name__}: {exc}"


def collect_pdb_files(pdb_root: Path, file_list: Path | None) -> list[str]:
    if file_list is not None and file_list.exists():
        with open(file_list, "r") as f:
            return [line.strip() for line in f if line.strip()]
    files = sorted(str(p) for p in pdb_root.glob("*/*.cif.gz"))
    return files


def main() -> None:
    parser = argparse.ArgumentParser(description="Run sharded parallel PDB cyclic peptide scan.")
    parser.add_argument("--pdb-root", type=Path, default=Path("/scratch/share/PDB"))
    parser.add_argument("--file-list", type=Path, default=None, help="Pre-generated sorted list of .cif.gz paths")
    parser.add_argument("--ccd-index", type=Path, required=True, help="Path to ccd_index.pkl")
    parser.add_argument("--out-dir", type=Path, required=True, help="Output directory")
    parser.add_argument("--shard-id", type=int, default=0)
    parser.add_argument("--num-shards", type=int, default=1)
    parser.add_argument("--workers", type=int, default=64)
    parser.add_argument("--chunksize", type=int, default=32)
    parser.add_argument("--pdb-ids", type=str, default="", help="Optional comma-separated PDB IDs for targeted test")
    args = parser.parse_args()

    global _GLOBAL_CCD_INDEX
    t0 = time.time()
    print(f"[shard {args.shard_id}/{args.num_shards}] Loading CCD index {args.ccd_index} ...", flush=True)
    with open(args.ccd_index, "rb") as f:
        _GLOBAL_CCD_INDEX = pickle.load(f)
    print(f"Loaded {len(_GLOBAL_CCD_INDEX)} CCD entries in {time.time() - t0:.1f}s", flush=True)

    if args.pdb_ids:
        ids = [x.strip().lower() for x in args.pdb_ids.split(",") if x.strip()]
        shard_files = []
        for pid in ids:
            p = args.pdb_root / pid[1:3] / f"{pid}.cif.gz"
            if p.exists():
                shard_files.append(str(p))
            else:
                print(f"WARNING: {p} not found", file=sys.stderr)
    else:
        all_files = collect_pdb_files(args.pdb_root, args.file_list)
        # Interleaved striding balances load evenly across shards
        shard_files = all_files[args.shard_id :: args.num_shards]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_jsonl = args.out_dir / f"shard_{args.shard_id:02d}.jsonl.gz"
    out_err = args.out_dir / f"shard_{args.shard_id:02d}_errors.log"
    out_stats = args.out_dir / f"shard_{args.shard_id:02d}_stats.json"

    n_total = len(shard_files)
    print(
        f"[shard {args.shard_id}/{args.num_shards}] Scanning {n_total} mmCIF files "
        f"with {args.workers} workers ...",
        flush=True,
    )

    t_scan = time.time()
    n_done = 0
    n_hits = 0
    n_high = 0
    n_low = 0
    n_review = 0
    n_errors = 0
    pdbs_with_hits = 0

    ctx = mp.get_context("fork")
    with gzip.open(out_jsonl, "wt", encoding="utf-8", compresslevel=5) as fout, open(
        out_err, "w", encoding="utf-8"
    ) as ferr:
        with ctx.Pool(processes=args.workers) as pool:
            for path_str, hits, err in pool.imap_unordered(
                _worker_scan, shard_files, chunksize=args.chunksize
            ):
                n_done += 1
                if err is not None:
                    n_errors += 1
                    ferr.write(f"{path_str}\t{err}\n")
                elif hits:
                    pdbs_with_hits += 1
                    for rec in hits:
                        fout.write(json.dumps(rec, ensure_ascii=False) + "\n")
                        n_hits += 1
                        if rec["confidence"] == "high":
                            n_high += 1
                        elif rec["confidence"] == "low":
                            n_low += 1
                        else:
                            n_review += 1
                if n_done % 2500 == 0 or n_done == n_total:
                    dt = time.time() - t_scan
                    rate = n_done / max(dt, 1e-3)
                    print(
                        f"[shard {args.shard_id}] {n_done}/{n_total} ({100.0*n_done/max(n_total,1):.1f}%) "
                        f"| {rate:.1f} files/s | hits={n_hits} (high={n_high}, low={n_low}, review={n_review}) | err={n_errors}",
                        flush=True,
                    )

    elapsed = time.time() - t_scan
    stats = {
        "shard_id": args.shard_id,
        "num_shards": args.num_shards,
        "files_scanned": n_done,
        "pdbs_with_hits": pdbs_with_hits,
        "total_hits": n_hits,
        "high_confidence_hits": n_high,
        "low_confidence_hits": n_low,
        "review_hits": n_review,
        "errors": n_errors,
        "elapsed_sec": round(elapsed, 2),
        "files_per_sec": round(n_done / max(elapsed, 1e-3), 2),
    }
    with open(out_stats, "w", encoding="utf-8") as f:
        json.dump(stats, f, indent=2)
    print(f"[shard {args.shard_id}] DONE in {elapsed:.1f}s: {json.dumps(stats)}", flush=True)


if __name__ == "__main__":
    main()
