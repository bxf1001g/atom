"""Measure whether predicted PmRab7 contacts the two VP28 outer patches."""
from __future__ import annotations

import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np

ZIP = Path(r"C:\Users\Axonyx\Downloads\fold_vp28_trimer_pmrab7.zip")
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
PATCHES = {
    "patch_A_loop127": {127: "N", 129: "S", 131: "K", 135: "T"},
    "patch_B_DEDE": {164: "D", 166: "D", 167: "E", 170: "T"},
}


def parse(text: str):
    rows = []
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        parts = line.split()
        if parts[2] == "H":
            continue
        rows.append(
            (
                parts[6],
                int(parts[8]),
                parts[3],
                parts[5],
                np.array([float(parts[10]), float(parts[11]), float(parts[12])]),
                float(parts[14]),
            )
        )
    return rows


def mind(a: np.ndarray, b: np.ndarray) -> float:
    dist = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)
    return float(dist.min())


def main() -> None:
    archive = zipfile.ZipFile(ZIP)
    for model_index in range(5):
        rows = parse(archive.read(f"fold_vp28_trimer_pmrab7_model_{model_index}.cif").decode())
        by = defaultdict(lambda: defaultdict(list))
        for chain, seq, atom, res, xyz, bfactor in rows:
            by[chain][seq].append((atom, res, xyz, bfactor))
        rab = np.vstack([xyz for seq in by["D"] for _, _, xyz, _ in by["D"][seq]])
        print(f"=== model {model_index} ===")
        ca = {}
        for chain in "ABC":
            ca[chain] = np.vstack(
                [next(xyz for atom, _, xyz, _ in by[chain][seq] if atom == "CA") for seq in range(1, 171)]
            )
        for left, right in (("A", "B"), ("A", "C"), ("B", "C")):
            dist = np.linalg.norm(ca[left][:, None, :] - ca[right][None, :, :], axis=-1)
            print(f"  CA<8 {left}-{right}: {int((dist < 8).sum())}")
        for chain in "ABC":
            xyz = np.vstack([xyz for seq in by[chain] for _, _, xyz, _ in by[chain][seq]])
            print(f"  min heavy Rab7-{chain}: {mind(rab, xyz):.2f} A")
        for name, spec in PATCHES.items():
            best = 1e9
            best_where = None
            close = []
            for chain in "ABC":
                for canonical, expected in spec.items():
                    atoms = by[chain][canonical - 31]
                    got = AA3[atoms[0][1]]
                    if got != expected:
                        raise RuntimeError(f"{chain} {canonical} is {got}, expected {expected}")
                    xyz = np.vstack([item[2] for item in atoms])
                    dist = mind(rab, xyz)
                    label = f"{got}{canonical}"
                    if dist < best:
                        best = dist
                        best_where = (chain, label)
                    close.append((dist, chain, label))
            close.sort()
            shown = ", ".join(f"{chain}:{label}:{dist:.2f}" for dist, chain, label in close[:3])
            print(f"  {name}: closest {best_where[1]} on chain {best_where[0]} at {best:.2f} A; nearest {shown}")
        hits = []
        for chain in "ABC":
            for seq, atoms in by[chain].items():
                xyz = np.vstack([item[2] for item in atoms])
                dist = mind(rab, xyz)
                if dist <= 8.0:
                    hits.append((dist, chain, AA3[atoms[0][1]], seq + 31, float(np.mean([item[3] for item in atoms]))))
        hits.sort()
        print(f"  VP28 residues within 8 A of Rab7: {len(hits)}")
        for dist, chain, aa, canonical, plddt in hits[:15]:
            print(f"    {chain} {aa}{canonical} {dist:.2f} A  pLDDT {plddt:.0f}")
        vp_all = np.vstack([xyz for chain in "ABC" for seq in by[chain] for _, _, xyz, _ in by[chain][seq]])
        rab_hits = []
        for seq, atoms in by["D"].items():
            xyz = np.vstack([item[2] for item in atoms])
            dist = mind(vp_all, xyz)
            if dist <= 5.0:
                rab_hits.append((dist, AA3[atoms[0][1]], seq, float(np.mean([item[3] for item in atoms]))))
        rab_hits.sort()
        shown = ", ".join(f"{aa}{seq}:{dist:.1f}" for dist, aa, seq, _plddt in rab_hits[:18]) or "none"
        print(f"  Rab7 residues within 5 A of VP28: {shown}")


if __name__ == "__main__":
    main()
