#!/usr/bin/env python3
"""Remove the exact 2D molecular graph entries marked verdict=='remove' in the user's
exported manual review JSON, matching by exact canonical SMILES so no wrong entry is ever touched.
"""

from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

SITE_DATA = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder/site/data")


def main(review_json_path: Path) -> None:
    reviews = json.loads(review_json_path.read_text(encoding="utf-8"))
    remove_rows = [r for r in reviews if (r.get("verdict") or "").lower() == "remove"]
    remove_smis = {r["smiles"] for r in remove_rows if r.get("smiles")}

    index = json.loads((SITE_DATA / "index.json").read_text(encoding="utf-8"))
    summary = json.loads((SITE_DATA / "summary.json").read_text(encoding="utf-8"))

    # Load all SVGs and details
    all_svgs: dict[str, str] = {}
    for p in sorted((SITE_DATA / "svgs").glob("chunk_*.json")):
        all_svgs.update(json.loads(p.read_text(encoding="utf-8")))

    all_details: dict[str, dict] = {}
    for p in sorted((SITE_DATA / "details").glob("chunk_*.json")):
        all_details.update(json.loads(p.read_text(encoding="utf-8")))

    kept_items = []
    removed_matched = []
    matched_smis = set()

    for it in index:
        if it["smi"] in remove_smis:
            removed_matched.append(it)
            matched_smis.add(it["smi"])
        else:
            kept_items.append(it)

    unmatched = [r for r in remove_rows if r["smiles"] not in matched_smis]
    print(f"Review file remove entries: {len(remove_rows)}")
    print(f"Exact SMILES matches removed: {len(removed_matched)}")
    if unmatched:
        print(f"WARNING - Unmatched entries: {len(unmatched)}")
        for u in unmatched:
            print("  UNMATCHED:", u["group_id"], u["pdb_ids"], u["name"][:50])

    # Preserve existing group IDs so user's remaining localStorage verdicts (for any other items) stay 100% aligned!
    svg_chunk_size = int(summary.get("svg_chunk_size", 100))
    detail_chunk_size = int(summary.get("detail_chunk_size", 50))

    svg_chunks: dict[int, dict[str, str]] = defaultdict(dict)
    det_chunks: dict[int, dict] = defaultdict(dict)

    kept_ids = {it["id"] for it in kept_items}
    for idx_pos, it in enumerate(kept_items):
        gid = it["id"]
        it["sc"] = idx_pos // svg_chunk_size
        it["dc"] = idx_pos // detail_chunk_size
        svg_chunks[it["sc"]][gid] = all_svgs.get(gid, "")
        det = all_details[gid]
        # Prune any removed stereoisomer references
        if det.get("stereoisomers"):
            det["stereoisomers"] = [s for s in det["stereoisomers"] if s in kept_ids]
            it["iso"] = len(det["stereoisomers"])
        det_chunks[it["dc"]][gid] = det

    # Rewrite chunks cleanly
    for p in (SITE_DATA / "svgs").glob("chunk_*.json"):
        p.unlink()
    for p in (SITE_DATA / "details").glob("chunk_*.json"):
        p.unlink()

    with open(SITE_DATA / "index.json", "w", encoding="utf-8") as f:
        json.dump(kept_items, f, separators=(",", ":"), ensure_ascii=False)

    for cid, payload in svg_chunks.items():
        with open(SITE_DATA / "svgs" / f"chunk_{cid:03d}.json", "w", encoding="utf-8") as f:
            json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)
    for cid, payload in det_chunks.items():
        with open(SITE_DATA / "details" / f"chunk_{cid:03d}.json", "w", encoding="utf-8") as f:
            json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)

    all_pdbs = {p for it in kept_items for p in it["all_pdbs"]}
    reason_counts = Counter(it["r"] for it in kept_items)
    summary.update(
        {
            "unique_pdb_entries": len(all_pdbs),
            "unique_2d_graphs": len(kept_items),
            "high_confidence_graphs": sum(1 for it in kept_items if it["c"] == "high"),
            "low_confidence_graphs": sum(1 for it in kept_items if it["c"] == "low"),
            "review_graphs": sum(1 for it in kept_items if it["c"] == "review"),
            "proposed_removal_graphs": sum(1 for it in kept_items if it["c"] == "removed"),
            "manually_removed_count": len(removed_matched),
            "reason_counts": dict(reason_counts.most_common()),
            "num_svg_chunks": len(svg_chunks),
            "num_detail_chunks": len(det_chunks),
        }
    )
    with open(SITE_DATA / "summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("UPDATED SUMMARY:", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
