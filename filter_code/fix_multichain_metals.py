#!/usr/bin/env python3
"""Audit and populate all symmetry-expanded coordinating metal ions (from deposited mmCIF
coordinates + crystallographic symmetry operators) for all reconstructed multi-chain
cyclic peptides (6UGB, 6UF4, 6UF7, 6UDR, 6UF8, 6UF9, 1VWF, 6S0Y), and sync metal
element badges into corpus_audit.json.
"""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path
from typing import Any

import gemmi
from rdkit import Chem

SITE_DIR = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder/site")
DATA_DIR = SITE_DIR / "data"
CAND_DIR = DATA_DIR / "candidates"

METAL_ELEMENTS = {
    "LI", "BE", "NA", "MG", "AL", "K", "CA", "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "GA",
    "RB", "SR", "Y", "ZR", "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN", "CS", "BA", "LA", "CE",
    "PR", "ND", "PM", "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB", "LU", "HF", "TA", "W", "RE", "OS",
    "IR", "PT", "AU", "HG", "TL", "PB", "BI",
}
DONOR_ELEMENTS = {"N", "O", "S", "SE"}
MULTICHAIN_CP_PDBS = ["6UGB", "6UF4", "6UF7", "6UDR", "6UF8", "6UF9", "1VWF", "6S0Y"]


def title_el(el: str) -> str:
    return el[0].upper() + el[1:].lower() if el else el


def find_symmetry_metals_for_copy(
    st: gemmi.Structure,
    mol_block: str,
    cutoff: float = 2.85,
) -> list[dict[str, Any]]:
    """Discover all metal ions (including crystallographic symmetry mates) coordinating any
    N/O/S/Se donor atom of the reconstructed multi-chain copy within `cutoff` Å.
    """
    m0 = st[0]
    au_metals = []
    for ch in m0:
        for res in ch:
            for at in res:
                el_up = at.element.name.upper()
                if el_up in METAL_ELEMENTS:
                    au_metals.append((ch.name, res.name, str(res.seqid), at.name, el_up, at.pos, float(at.occ)))
    if not au_metals:
        return []

    mol = Chem.MolFromMolBlock(mol_block, sanitize=False, removeHs=False)
    conf = mol.GetConformer()

    by_pos_key: dict[tuple[str, float, float, float], dict[str, Any]] = {}
    for mch, mres, mseq, mname, mel_up, mpos, mocc in au_metals:
        for ai in range(mol.GetNumAtoms()):
            if mol.GetAtomWithIdx(ai).GetSymbol().upper() not in DONOR_ELEMENTS:
                continue
            p = conf.GetAtomPosition(ai)
            gp = gemmi.Position(p.x, p.y, p.z)
            ni = st.cell.find_nearest_image(gp, mpos)
            dist = float(ni.dist())
            if dist <= cutoff:
                f = st.cell.fractionalize(mpos)
                if ni.sym_idx == 0:
                    ft = gemmi.Fractional(f.x + ni.pbc_shift[0], f.y + ni.pbc_shift[1], f.z + ni.pbc_shift[2])
                else:
                    fop = st.cell.images[ni.sym_idx - 1]
                    ft = fop.apply(f)
                    ft.x += ni.pbc_shift[0]
                    ft.y += ni.pbc_shift[1]
                    ft.z += ni.pbc_shift[2]
                mp = st.cell.orthogonalize(ft)
                key = (mel_up, round(mp.x, 1), round(mp.y, 1), round(mp.z, 1))
                # Label symmetry-mate chain cleanly if moved off identity (and not on special position)
                sym_tag = "" if (ni.sym_idx == 0 and tuple(ni.pbc_shift) == (0, 0, 0)) else f"#{ni.sym_idx + 1}"
                # For special-position ions (occ < 0.5, e.g. Na on C3 axis), keep original AU chain label
                ch_lbl = mch if (mocc < 0.5 or not sym_tag) else f"{mch}{sym_tag}"
                ent = by_pos_key.setdefault(
                    key,
                    {
                        "el": title_el(mel_up),
                        "comp": mres,
                        "chain": ch_lbl,
                        "seq": mseq,
                        "name": mname,
                        "x": round(mp.x, 3),
                        "y": round(mp.y, 3),
                        "z": round(mp.z, 3),
                        "occ": round(mocc, 2),
                        "coords": [],
                    },
                )
                a_ser = ai + 1
                if not any(c[0] == a_ser for c in ent["coords"]):
                    ent["coords"].append([a_ser, round(dist, 2)])

    # Sort donors by atom serial, and sort metals deterministically (Zn/transition metals first, then Na, then z/x)
    out = list(by_pos_key.values())
    for m in out:
        m["coords"].sort(key=lambda x: x[0])
    out.sort(key=lambda m: (0 if m["el"] != "Na" else 1, m["el"], m["z"], m["x"], m["y"]))
    return out


def main() -> None:
    for pid in MULTICHAIN_CP_PDBS:
        url = f"https://files.rcsb.org/download/{pid}.cif"
        txt = urllib.request.urlopen(url, timeout=25).read().decode("utf-8", "replace")
        blk = gemmi.cif.read_string(txt).sole_block()
        st = gemmi.make_structure_from_block(blk)

        dp = CAND_DIR / f"{pid}.json"
        det = json.load(open(dp))
        changed = False
        for ci, cp in enumerate(det["copies"]):
            metals = find_symmetry_metals_for_copy(st, cp["mol_block"], cutoff=2.85)
            if metals != (cp.get("metals") or []):
                cp["metals"] = metals
                changed = True
            print(f"{pid} copy {ci} ({cp['auth_chains']}): {len(metals)} coordinating metals -> {[(m['el'], m['chain']+':'+m['comp']+m['seq'], len(m['coords'])) for m in metals]}")

        if changed:
            if pid == "6UGB":
                ex_disc = [d for d in (det.get("extra_disclosures") or []) if "Symmetry-Expanded Metal Coordination" not in d]
                ex_disc.append(
                    "Symmetry-Expanded Metal Coordination (6UGB): Each C3-symmetric 3-chain ring coordinates 5 virtual metal ions "
                    "from deposited _struct_conn metalc records: 3 equatorial Zn2+ ions (B:ZN101 + C3 symmetry mates, ASP3.OD2 at 1.98-1.99 Å) "
                    "and 2 axial Na+ ions on the 3-fold axis (Copy 1: A:NA101 to 3×ASP3.O at 2.37 Å & A:NA102 to 3×ASP3.OD2 at 2.43 Å; "
                    "Copy 2: A:NA102 to 3×ASP3.OD2 at 2.44 Å & B:NA104 to 3×ASP3.O at 2.40 Å; occ=0.33 on C3 axis)."
                )
                det["extra_disclosures"] = ex_disc
            with open(dp, "w") as f:
                json.dump(det, f, separators=(",", ":"))

    # Sync metal element summary onto ALL active candidates in corpus_audit.json
    ca_path = DATA_DIR / "corpus_audit.json"
    ca = json.load(open(ca_path))
    for c in ca["candidates"]:
        det = json.load(open(SITE_DIR / c["detail_file"]))
        els = sorted({m["el"] for cp in det["copies"] for m in (cp.get("metals") or [])})
        if els:
            c["metals"] = els
        else:
            c.pop("metals", None)
    with open(ca_path, "w") as f:
        json.dump(ca, f, separators=(",", ":"))

    # Bump summary.json data_version
    sp = DATA_DIR / "summary.json"
    sd = json.load(open(sp))
    sd["data_version"] = "20261207-1616-multichain-metals"
    with open(sp, "w") as f:
        json.dump(sd, f, indent=2)

    print("\nDONE syncing symmetry-expanded metals across multi-chain CPs and corpus_audit.json.")


if __name__ == "__main__":
    main()
