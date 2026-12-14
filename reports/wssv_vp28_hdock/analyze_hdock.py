"""Contact analysis of the HDOCK VP28 trimer + GTP-locked PmRab7 top 10."""
from __future__ import annotations

import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = Path(__file__).resolve().parent / "raw" / "6b140a9eddc40"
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


def confidence(score: float) -> float:
    """HDOCK empirical confidence from the docking score."""
    return 1.0 / (1.0 + math.exp(0.02 * (score + 150.0)))


def load_plddt() -> dict[int, float]:
    buckets: dict[int, list[float]] = defaultdict(list)
    for line in PLDDT_PDB.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM"):
            buckets[int(line[22:26])].append(float(line[60:66]))
    return {res: float(np.mean(vals)) for res, vals in buckets.items()}


def parse_model(path: Path):
    score = None
    rmsd = None
    atoms = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("REMARK Score:"):
            score = float(line.split()[-1])
        elif line.startswith("REMARK RMSD:"):
            rmsd = float(line.split()[-1])
        elif line.startswith("ATOM"):
            resname = line[17:20].strip()
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            if not element:
                element = "".join(c for c in line[12:16] if c.isalpha())[:1]
            if element == "H" or resname not in AA3:
                continue
            atoms.append({
                "chain": line[21],
                "resseq": int(line[22:26]),
                "resname": resname,
                "aa": AA3[resname],
                "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
            })
    return score, rmsd, atoms


def group(atoms, chains):
    out = {c: defaultdict(list) for c in chains}
    for atom in atoms:
        if atom["chain"] in out:
            out[atom["chain"]][atom["resseq"]].append(atom)
    return out


def mind(a, b) -> float:
    dist = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)
    return float(dist.min())


def contact_pairs(res_xyz, lig_xyz) -> int:
    dist = np.linalg.norm(res_xyz[:, None, :] - lig_xyz[None, :, :], axis=-1)
    return int((dist <= CUT).sum())


def patch_report(rec, lig_xyz, spec):
    best = 1e9
    best_where = ""
    touched = []
    for chain, residues in rec.items():
        for resseq, expected in spec.items():
            atoms = residues[resseq]
            got = atoms[0]["aa"]
            if got != expected:
                raise RuntimeError(f"Chain {chain} {resseq} is {got}, expected {expected}")
            xyz = np.vstack([a["xyz"] for a in atoms])
            dist = mind(xyz, lig_xyz)
            label = f"{got}{resseq}{chain}"
            if dist < best:
                best = dist
                best_where = label
            if dist <= CUT:
                touched.append(f"{label}:{dist:.2f}")
    return best, best_where, ",".join(touched)


def main() -> None:
    plddt = load_plddt()
    rows = []
    details = []
    for rank in range(1, 11):
        score, rmsd, atoms = parse_model(RAW / f"model_{rank}.pdb")
        chains = sorted({a["chain"] for a in atoms})
        rec = group(atoms, ("A", "B", "C"))
        lig_atoms = [a for a in atoms if a["chain"] == "R"]
        if not lig_atoms:
            others = [c for c in chains if c not in "ABC"]
            if len(others) != 1:
                raise RuntimeError(f"model {rank} chains {chains}")
            lig_atoms = [a for a in atoms if a["chain"] == others[0]]
        lig_xyz = np.vstack([a["xyz"] for a in lig_atoms])
        lig_chain = lig_atoms[0]["chain"]
        loop_min, loop_where, loop_touch = patch_report(rec, lig_xyz, LOOP)
        dede_min, dede_where, dede_touch = patch_report(rec, lig_xyz, DEDE)
        outer_hit = []
        for resseq, expected in OUTER.items():
            for chain, residues in rec.items():
                xyz = np.vstack([a["xyz"] for a in residues[resseq]])
                dist = mind(xyz, lig_xyz)
                if dist <= CUT:
                    outer_hit.append(f"{expected}{resseq}{chain}:{dist:.2f}")
        # unique outer residue types touched on any chain
        outer_types = {item.split(":")[0][:-1] for item in outer_hit}  # drop chain letter
        # residue number+aa without chain: D164 from D164A
        outer_ids = sorted({item.split(":")[0][0] + item.split(":")[0][1:-1] for item in outer_hit})

        hits = []
        for chain, residues in rec.items():
            for resseq, res_atoms in residues.items():
                xyz = np.vstack([a["xyz"] for a in res_atoms])
                pairs = contact_pairs(xyz, lig_xyz)
                if pairs:
                    hits.append((pairs, mind(xyz, lig_xyz), f"{res_atoms[0]['aa']}{resseq}{chain}"))
        hits.sort(key=lambda item: (-item[0], item[1]))
        top5 = ",".join(f"{label}({pairs})" for pairs, _d, label in hits[:5])

        lig_by = defaultdict(list)
        for atom in lig_atoms:
            lig_by[atom["resseq"]].append(atom)
        rec_xyz = np.vstack([a["xyz"] for a in atoms if a["chain"] in "ABC"])
        rab_touch = []
        for resseq, res_atoms in lig_by.items():
            xyz = np.vstack([a["xyz"] for a in res_atoms])
            dist = mind(xyz, rec_xyz)
            if dist <= CUT:
                rab_touch.append((dist, res_atoms[0]["aa"], resseq, plddt[resseq]))
        rab_touch.sort()
        rab_labels = [f"{aa}{resseq}" for _d, aa, resseq, _p in rab_touch]
        sw1 = [f"{aa}{resseq}" for _d, aa, resseq, _p in rab_touch if resseq in SWITCH1]
        sw2 = [f"{aa}{resseq}" for _d, aa, resseq, _p in rab_touch if resseq in SWITCH2]
        soft = [f"{aa}{resseq}" for _d, aa, resseq, _p in rab_touch if resseq in SOFT]
        mean_p = float(np.mean([p for *_rest, p in rab_touch])) if rab_touch else float("nan")
        conf = confidence(score)
        row = {
            "model": rank,
            "docking_score": score,
            "confidence": round(conf, 3),
            "rmsd_from_start": rmsd,
            "ligand_chain": lig_chain,
            "loop127_min_A": round(loop_min, 2),
            "loop127_closest": loop_where,
            "loop127_touched_4.5A": loop_touch,
            "dede_min_A": round(dede_min, 2),
            "dede_closest": dede_where,
            "dede_touched_4.5A": dede_touch,
            "n_outer8_residue_types": len(outer_ids),
            "outer8_touched": ",".join(outer_ids),
            "top5_vp28_contacts": top5,
            "n_rab7_contacts": len(rab_touch),
            "switch_I_at_interface": bool(sw1),
            "switch_I_residues": ",".join(sw1),
            "switch_II_at_interface": bool(sw2),
            "switch_II_residues": ",".join(sw2),
            "soft_switchII_residues": ",".join(soft),
            "mean_plddt_rab7_contacts": round(mean_p, 1),
            "rab7_contacts": ",".join(rab_labels),
        }
        rows.append(row)
        details.append(row)
        print(
            f"model {rank:2d}  score {score:7.2f}  conf {conf:.3f}  "
            f"loop {loop_min:5.2f} ({loop_touch or 'none'})  "
            f"DEDE {dede_min:5.2f} ({dede_touch or 'none'})  "
            f"outer {len(outer_ids)}/8  "
            f"SwI {bool(sw1)} SwII {bool(sw2)}  "
            f"contact pLDDT {mean_p:.1f}  soft {','.join(soft) or 'none'}"
        )
        print(f"         top5 {top5}")

    frame = pd.DataFrame(rows)
    csv_path = OUT / "hdock_top10_contacts.csv"
    frame.to_csv(csv_path, index=False)
    write_report(OUT / "hdock_top10_contacts.md", frame)
    print(f"Wrote {csv_path}")


def write_report(path: Path, frame: pd.DataFrame) -> None:
    lines = [
        "# HDOCK top 10 — VP28 trimer + GTP-locked PmRab7",
        "",
        "Receptor: 2ED6 chains A, B, C, residues 32–201. Ligand: GTP-locked PmRab7 chain R, residues 7–178.",
        "A touch is a heavy-atom distance of 4.5 Å or less. Confidence is the HDOCK formula `1 / (1 + exp(0.02 * (score + 150)))` applied to the REMARK docking score. The archive stores the score, not a separate confidence field.",
        "The REMARK RMSD is the ligand move from the starting position, not an error against a known complex.",
        "",
        "| model | score | confidence | loop127 min Å | loop touched | DEDE min Å | DEDE touched | outer 8 | Switch I | Switch II | contact pLDDT |",
        "|-----:|------:|-----------:|--------------:|:-------------|-----------:|:-------------|--------:|:---------|:----------|-------------:|",
    ]
    for row in frame.to_dict(orient="records"):
        lines.append(
            f"| {row['model']} | {row['docking_score']:.2f} | {row['confidence']:.3f} | {row['loop127_min_A']:.2f} | {row['loop127_touched_4.5A'] or '—'} | {row['dede_min_A']:.2f} | {row['dede_touched_4.5A'] or '—'} | {row['n_outer8_residue_types']}/8 | {row['switch_I_residues'] or '—'} | {row['switch_II_residues'] or '—'} | {row['mean_plddt_rab7_contacts']:.1f} |"
        )
    lines += ["", "## Contact strips", ""]
    for row in frame.to_dict(orient="records"):
        lines.append(f"- Model {row['model']}: {row['top5_vp28_contacts']}. Soft Switch II residues in contact: {row['soft_switchII_residues'] or 'none'}.")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
