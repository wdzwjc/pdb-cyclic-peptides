#!/usr/bin/env python3
"""Build compact lazy-loaded 2D SVG chunks for Candidate Review Grid display.

Reads the 213 existing candidate detail JSONs (205 active + 8 quarantined),
deduplicates repeated inline SVG styles into a scoped <style> block (same
technique used for the 3,022 confirmed atlas SVG chunks), fixes any duplicate
viewBox attribute, and writes chunked JSON files under site/data/candidates/.
Also records each candidate's chunk index (`sc`) in site/data/corpus_audit.json.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

SITE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = SITE_DIR / "data"
CAND_DIR = DATA_DIR / "candidates"
CHUNK_SIZE = 48
MAX_CHUNK_BYTES = 1_800_000

STYLE_RE = re.compile(r"style='([^']*)'")
CLASS_RE = re.compile(r"class='([^']*)'")
SVG_OPEN_RE = re.compile(r"<svg\b[^>]*>", re.DOTALL)
VIEWBOX_RE = re.compile(r"viewBox='([^']*)'")
WHITE_RECT_RE = re.compile(r"<rect[^>]*fill:#FFFFFF[^>]*/>\s*", re.IGNORECASE)


def compact_svg(raw_svg: str, pid: str) -> str:
    """Deduplicate inline styles into scoped CSS classes and clean header."""
    m_open = SVG_OPEN_RE.search(raw_svg)
    if not m_open:
        return raw_svg
    open_tag = m_open.group(0)
    vb_m = VIEWBOX_RE.search(open_tag)
    vb = vb_m.group(1) if vb_m else "0 0 560 400"
    body = raw_svg[m_open.end():]
    body = WHITE_RECT_RE.sub("", body)

    scope = f"gc{pid}"
    style_to_cls: dict[str, str] = {}
    css_rules: list[str] = []

    def repl_tag(match: re.Match[str]) -> str:
        tag = match.group(0)
        sm = STYLE_RE.search(tag)
        if not sm:
            return tag
        st = sm.group(1).strip()
        if not st:
            return STYLE_RE.sub("", tag)
        cls = style_to_cls.get(st)
        if cls is None:
            cls = f"s{len(style_to_cls)}"
            style_to_cls[st] = cls
            css_rules.append(f".{scope} .{cls}{{{st}}}")
        # Remove inline style and append/add class
        tag_no_style = STYLE_RE.sub("", tag, count=1)
        cm = CLASS_RE.search(tag_no_style)
        if cm:
            new_cls = f"{cm.group(1)} {cls}".strip()
            return CLASS_RE.sub(f"class='{new_cls}'", tag_no_style, count=1)
        return tag_no_style.replace(" ", f" class='{cls}' ", 1)

    body_opt = re.sub(r"<(?:path|ellipse|circle|rect|polygon|line)\b[^>]*>", repl_tag, body)
    body_opt = re.sub(r"\s{2,}", " ", body_opt)
    style_blk = f"<style>{''.join(css_rules)}</style>" if css_rules else ""
    return f"<svg class='{scope}' xmlns='http://www.w3.org/2000/svg' viewBox='{vb}'>{style_blk}{body_opt}"


def main() -> None:
    ca_path = DATA_DIR / "corpus_audit.json"
    ca = json.load(open(ca_path))

    # Clean old svg_chunk_*.json files
    for old in CAND_DIR.glob("svg_chunk_*.json"):
        old.unlink()

    all_entries = (
        list(ca.get("candidates", []))
        + list(ca.get("quarantined_ambiguous", []))
        + [e for e in ca.get("excluded_historical_matches", []) if e.get("detail_file")]
    )
    chunks: dict[int, dict[str, str]] = {}
    total_raw = 0
    total_opt = 0
    cur_sc = 0
    cur_bytes = 0

    for entry in all_entries:
        pid = entry["pdb_id"]
        det_path = SITE_DIR / entry["detail_file"]
        det = json.load(open(det_path))
        raw_svg = det["svg"]
        opt_svg = compact_svg(raw_svg, pid)
        total_raw += len(raw_svg)
        total_opt += len(opt_svg)
        if chunks.get(cur_sc) and (len(chunks[cur_sc]) >= CHUNK_SIZE or cur_bytes + len(opt_svg) > MAX_CHUNK_BYTES):
            cur_sc += 1
            cur_bytes = 0
        entry["sc"] = cur_sc
        chunks.setdefault(cur_sc, {})[pid] = opt_svg
        cur_bytes += len(opt_svg)

    for sc, cmap in sorted(chunks.items()):
        out_path = CAND_DIR / f"svg_chunk_{sc:03d}.json"
        with open(out_path, "w") as f:
            json.dump(cmap, f, separators=(",", ":"))
        sz_kb = out_path.stat().st_size / 1024
        print(f"Wrote {out_path.name}: {len(cmap)} SVGs ({sz_kb:.1f} KB)")

    with open(ca_path, "w") as f:
        json.dump(ca, f, separators=(",", ":"))

    print(
        f"Total: {len(all_entries)} candidates across {len(chunks)} chunks | "
        f"raw={total_raw/1024/1024:.2f} MB -> compact={total_opt/1024/1024:.2f} MB "
        f"({100*(1 - total_opt/total_raw):.1f}% smaller)"
    )


if __name__ == "__main__":
    main()
