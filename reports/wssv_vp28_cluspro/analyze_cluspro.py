"""Contact analysis of ClusPro job 1487233. Does not modify other report folders."""
from __future__ import annotations

import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = Path(r"C:\Users\Axonyx\Downloads\cluspro.1487233.tar.bz2")
PLDDT_PDB = ROOT / "reports" / "wssv_vp28_ppi_inputs" / "pmrab7_gtp_core_clean.pdb"
OUT = Path(__file__).resolve().parent
LOOP = {127: "N", 129: "S", 131: "K", 135: "T"}
DEDE = {164: "D", 166: "D", 167: "E", 170: "T"}
OUTER = {164: "D", 131: "K", 129: "S", 166: "D", 113: "G", 167: "E", 170: "T", 127: "N"}
SWITCH1 = range(35, 43)
SWITCH2 = range(69, 73)
SOFT = {68, 69, 71, 72, 73}
CUT = 4.5
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
MODES = {"000": "balanced", "002": "electrostatic", "004": "hydrophobic", "006": "vdw_elec"}


def load_plddt() -> dict[int, float]:
    buckets: dict[int, list[float]] = defaultdict(list)
    for line in PLDDT_PDB.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM"):
            buckets[int(line[22:26])].append(float(line[60:66]))
    return {res: float(np.mean(vals)) for res, vals in buckets.items()}


def parse_pdb(text: str):
    atoms = []
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        resname = line[17:20].strip()
        if resname not in AA3:
            continue
        element = line[76:78].strip().upper()
        if not element:
            letters = "".join(c for c in line[12:16] if c.isalpha())
            element = letters[:1]
        if element == "H":
            continue
        atoms.append({
            "chain": line[21],
            "resseq": int(line[22:26]),
            "aa": AA3[resname],
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
        })
    return atoms


def group(atoms, chains):
    out = {c: defaultdict(list) for c in chains}
    for atom in atoms:
        if atom["chain"] in out:
            out[atom["chain"]][atom["resseq"]].append(atom)
    return out


def mind(a, b) -> float:
    return float(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1).min())


def contact_pairs(res_xyz, lig_xyz) -> int:
    dist = np.linalg.norm(res_xyz[:, None, :] - lig_xyz[None, :, :], axis=-1)
    return int((dist <= CUT).sum())


def patch_report(rec, lig_xyz, spec):
    best = 1e9
    best_where = ""
    touched = []
    for chain, residues in rec.items():
        for resseq, expected in spec.items():
            atoms = residues.get(resseq)
            if not atoms:
                raise RuntimeError(f"Missing {expected}{resseq} on chain {chain}")
            if atoms[0]["aa"] != expected:
                raise RuntimeError(f"Chain {chain} {resseq} is {atoms[0]['aa']}, expected {expected}")
            xyz = np.vstack([a["xyz"] for a in atoms])
            dist = mind(xyz, lig_xyz)
            label = f"{expected}{resseq}{chain}"
            if dist < best:
                best = dist
                best_where = label
            if dist <= CUT:
                touched.append(f"{label}:{dist:.2f}")
    return best, best_where, ",".join(touched)


def analyze(name: str, text: str, plddt: dict[int, float]) -> dict:
    mode_code, rank = name.split(".")[-3:-1]
    atoms = parse_pdb(text)
    rec = group(atoms, ("A", "B", "C"))
    lig_atoms = [a for a in atoms if a["chain"] == "R"]
    lig_xyz = np.vstack([a["xyz"] for a in lig_atoms])
    loop_min, loop_where, loop_touch = patch_report(rec, lig_xyz, LOOP)
    dede_min, dede_where, dede_touch = patch_report(rec, lig_xyz, DEDE)
    outer_ids = set()
    for resseq, expected in OUTER.items():
        for residues in rec.values():
            xyz = np.vstack([a["xyz"] for a in residues[resseq]])
            if mind(xyz, lig_xyz) <= CUT:
                outer_ids.add(f"{expected}{resseq}")
    extra = {}
    for resseq, aa in ((113, "G"), (114, "Q"), (180, "P")):
        best = 1e9
        for residues in rec.values():
            xyz = np.vstack([a["xyz"] for a in residues[resseq]])
            best = min(best, mind(xyz, lig_xyz))
        extra[f"{aa}{resseq}"] = best
    hits = []
    for chain, residues in rec.items():
        for resseq, res_atoms in residues.items():
            xyz = np.vstack([a["xyz"] for a in res_atoms])
            pairs = contact_pairs(xyz, lig_xyz)
            if pairs:
                hits.append((pairs, mind(xyz, lig_xyz), f"{res_atoms[0]['aa']}{resseq}{chain}"))
    hits.sort(key=lambda item: (-item[0], item[1]))
    lig_by = defaultdict(list)
    for atom in lig_atoms:
        lig_by[atom["resseq"]].append(atom)
    rec_xyz = np.vstack([a["xyz"] for a in atoms if a["chain"] in "ABC"])
    rab_touch = []
    for resseq, res_atoms in lig_by.items():
        xyz = np.vstack([a["xyz"] for a in res_atoms])
        dist = mind(xyz, rec_xyz)
        if dist <= CUT:
            rab_touch.append((dist, res_atoms[0]["aa"], resseq, plddt.get(resseq, float("nan"))))
    rab_touch.sort()
    sw1 = [f"{aa}{resseq}" for _d, aa, resseq, _p in rab_touch if resseq in SWITCH1]
    sw2 = [f"{aa}{resseq}" for _d, aa, resseq, _p in rab_touch if resseq in SWITCH2]
    soft = [f"{aa}{resseq}" for _d, aa, resseq, _p in rab_touch if resseq in SOFT]
    mean_p = float(np.mean([p for *_r, p in rab_touch])) if rab_touch else float("nan")
    return {
        "file": f"model.{mode_code}.{rank}.pdb",
        "mode": MODES[mode_code],
        "cluster_rank": int(rank),
        "loop127_min_A": round(loop_min, 2),
        "loop127_closest": loop_where,
        "loop127_touched_4.5A": loop_touch,
        "dede_min_A": round(dede_min, 2),
        "dede_closest": dede_where,
        "dede_touched_4.5A": dede_touch,
        "n_outer8": len(outer_ids),
        "outer8_touched": ",".join(sorted(outer_ids, key=lambda s: int(s[1:]))),
        "G113_min_A": round(extra["G113"], 2),
        "Q114_min_A": round(extra["Q114"], 2),
        "P180_min_A": round(extra["P180"], 2),
        "top5_vp28_contacts": ",".join(f"{label}({pairs})" for pairs, _d, label in hits[:5]),
        "n_rab7_contacts": len(rab_touch),
        "switch_I": ",".join(sw1),
        "switch_II": ",".join(sw2),
        "soft_switchII": ",".join(soft),
        "mean_plddt_rab7_contacts": round(mean_p, 1),
    }


def main() -> None:
    plddt = load_plddt()
    wanted = [f"cluspro.1487233/model.000.{i:02d}.pdb" for i in range(10)]
    wanted += [f"cluspro.1487233/model.{code}.00.pdb" for code in ("002", "004", "006")]
    rows = []
    with tarfile.open(ARCHIVE) as archive:
        for name in wanted:
            text = archive.extractfile(name).read().decode("utf-8", "replace")
            row = analyze(name, text, plddt)
            rows.append(row)
            print(
                f"{row['mode']:14s} rank {row['cluster_rank']:02d}  "
                f"loop {row['loop127_min_A']:6.2f} ({row['loop127_touched_4.5A'] or 'none'})  "
                f"DEDE {row['dede_min_A']:6.2f} ({row['dede_touched_4.5A'] or 'none'})  "
                f"G113 {row['G113_min_A']:5.2f}  Q114 {row['Q114_min_A']:5.2f}  "
                f"outer {row['n_outer8']}/8  pLDDT {row['mean_plddt_rab7_contacts']}"
            )
            print(f"               top5 {row['top5_vp28_contacts']}")
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "cluspro_contacts.csv", index=False)
    write_report(OUT / "CLUSPRO_CONTACT_REPORT.md", frame)
    print("Wrote", OUT / "cluspro_contacts.csv")


def write_report(path: Path, frame: pd.DataFrame) -> None:
    lines = [
        "# ClusPro 1487233 — VP28 trimer + GTP-locked PmRab7",
        "",
        "Same input files as the HDOCK run. `model.000` is the balanced score, `.002` electrostatic, `.004` hydrophobic, `.006` van der Waals plus electrostatics. Rank 00 is the largest cluster in that mode. This download does not include cluster member counts.",
        "A touch is a heavy-atom distance of 4.5 Å or less. ClusPro hydrogens were ignored. Rab7 pLDDT is taken from `pmrab7_gtp_core_clean.pdb`.",
        "",
        "| mode | rank | loop127 min | loop touched | DEDE min | DEDE touched | G113 | Q114 | outer 8 | Switch I | Switch II | contact pLDDT |",
        "|:-----|-----:|------------:|:-------------|---------:|:-------------|-----:|-----:|--------:|:---------|:----------|-------------:|",
    ]
    for row in frame.to_dict(orient="records"):
        lines.append(
            f"| {row['mode']} | {row['cluster_rank']} | {row['loop127_min_A']:.2f} | {row['loop127_touched_4.5A'] or '—'} | {row['dede_min_A']:.2f} | {row['dede_touched_4.5A'] or '—'} | {row['G113_min_A']:.2f} | {row['Q114_min_A']:.2f} | {row['n_outer8']}/8 | {row['switch_I'] or '—'} | {row['switch_II'] or '—'} | {row['mean_plddt_rab7_contacts']:.1f} |"
        )
    lines += ["", "## Densest VP28 contacts", ""]
    for row in frame.to_dict(orient="records"):
        lines.append(
            f"- {row['mode']} rank {row['cluster_rank']}: {row['top5_vp28_contacts']}. Soft Switch II: {row['soft_switchII'] or 'none'}."
        )
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
