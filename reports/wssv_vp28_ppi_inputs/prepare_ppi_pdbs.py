"""Write rigid-docking PDB inputs. Does not modify data/ or existing reports."""
from __future__ import annotations

import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC_PDB = ROOT / "data" / "custom_targets" / "wssv_vp28" / "2ED6.pdb"
ZIP = Path(r"C:\Users\Axonyx\Downloads\fold_vp28_trimer_pmrab7.zip")
OUT = Path(__file__).resolve().parent
AA3 = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "L", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}
AA1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
MUST_KEEP = {37: "Y", 41: "I", 69: "R", 70: "F"}


def atom_field(name: str, element: str) -> str:
    name = name.strip()
    if len(element) == 1:
        return f" {name:<3s}"[:4]
    return f"{name:<4s}"[:4]


def pdb_line(serial: int, name: str, resname: str, chain: str, resseq: int, xyz, occ: float, b: float, element: str) -> str:
    x, y, z = (float(v) for v in xyz)
    return (
        f"ATOM  {serial:5d} {atom_field(name, element)} {resname:>3s} {chain}"
        f"{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{b:6.2f}          {element:>2s}"
    )


def write_pdb(path: Path, chains: list[tuple[str, list[dict]]]) -> None:
    lines = []
    serial = 1
    for chain_id, atoms in chains:
        for atom in atoms:
            lines.append(
                pdb_line(
                    serial, atom["name"], atom["resname"], chain_id, atom["resseq"],
                    atom["xyz"], atom["occ"], atom["b"], atom["element"],
                )
            )
            serial += 1
        lines.append(f"TER   {serial:5d}      {atoms[-1]['resname']:>3s} {chain_id}{atoms[-1]['resseq']:4d}")
        serial += 1
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def load_trimer() -> list[tuple[str, list[dict]]]:
    grouped: dict[str, list[dict]] = {c: [] for c in "ABC"}
    seen = set()
    for line in SRC_PDB.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        chain = line[21]
        if chain not in grouped:
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        resname = line[17:20].strip()
        if resname not in AA1:
            continue
        element = line[76:78].strip().upper() or line[12:16].strip()[:1]
        if element == "H":
            continue
        name = line[12:16].strip()
        resseq = int(line[22:26])
        key = (chain, resseq, name, alt)
        if key in seen:
            continue
        seen.add(key)
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
        grouped[chain].append({
            "name": name,
            "resname": resname,
            "resseq": resseq,
            "xyz": xyz,
            "occ": float(line[54:60]),
            "b": float(line[60:66]),
            "element": element,
        })
    return [(c, grouped[c]) for c in "ABC"]


def load_rab7() -> list[dict]:
    text = zipfile.ZipFile(ZIP).read("fold_vp28_trimer_pmrab7_model_0.cif").decode()
    atoms = []
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        parts = line.split()
        # ATOM id type name alt res chain entity seq ins x y z occ b ...
        if parts[6] != "D" or parts[2] == "H":
            continue
        atoms.append({
            "name": parts[3],
            "resname": parts[5],
            "resseq": int(parts[8]),
            "xyz": np.array([float(parts[10]), float(parts[11]), float(parts[12])], dtype=np.float64),
            "occ": float(parts[13]),
            "b": float(parts[14]),
            "element": parts[2],
            "aa": AA1[parts[5]],
        })
    return atoms


def residue_table(atoms: list[dict]) -> list[tuple[int, str, float]]:
    order = []
    buckets: dict[int, list[dict]] = {}
    for atom in atoms:
        if atom["resseq"] not in buckets:
            order.append(atom["resseq"])
            buckets[atom["resseq"]] = []
        buckets[atom["resseq"]].append(atom)
    return [
        (resseq, buckets[resseq][0]["aa"], float(np.mean([a["b"] for a in buckets[resseq]])))
        for resseq in order
    ]


def trim_tails(rows: list[tuple[int, str, float]], cutoff: float = 70.0) -> tuple[int, int]:
    start = 0
    end = len(rows) - 1
    while start < end and rows[start][2] < cutoff:
        start += 1
    while end > start and rows[end][2] < cutoff:
        end -= 1
    return rows[start][0], rows[end][0]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    trimer = load_trimer()
    write_pdb(OUT / "vp28_trimer_ABC_clean.pdb", trimer)

    rab = load_rab7()
    rows = residue_table(rab)
    lo, hi = trim_tails(rows)
    print("PmRab7 per-residue mean pLDDT, tails below 70 marked:")
    for resseq, aa, plddt in rows:
        mark = " TRIM" if resseq < lo or resseq > hi else ""
        if resseq <= rows[0][0] + 25 or resseq >= rows[-1][0] - 25 or resseq in MUST_KEEP or mark:
            print(f"  {aa}{resseq:3d}  {plddt:5.1f}{mark}")
    print(f"Kept core: {rows[[r[0] for r in rows].index(lo)][1]}{lo} .. {rows[[r[0] for r in rows].index(hi)][1]}{hi}")
    for resseq, expected in MUST_KEEP.items():
        got = next(aa for r, aa, _p in rows if r == resseq)
        inside = lo <= resseq <= hi
        print(f"  check {expected}{resseq}: sequence={got} inside_core={inside}")
        if got != expected or not inside:
            raise SystemExit("Switch residue missing from the trimmed core")
    write_pdb(OUT / "pmrab7_full_clean.pdb", [("R", rab)])
    core = [a for a in rab if lo <= a["resseq"] <= hi]
    write_pdb(OUT / "pmrab7_core_clean.pdb", [("R", core)])
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
