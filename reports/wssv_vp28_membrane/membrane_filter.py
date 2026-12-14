"""Membrane-direction filter for existing HDOCK and ClusPro poses.

VP28 residue 32 is the stalk that enters the viral envelope.
PmRab7 residue 178 points toward the prenylated tail in the host membrane.
A pose passes only when those two anchors point to opposite sides and neither
anchor is buried in the partner.
"""
from __future__ import annotations

import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
HDOCK = ROOT / "reports" / "wssv_vp28_hdock" / "raw" / "6b140a9eddc40"
CLUSPRO = Path(r"C:\Users\Axonyx\Downloads\cluspro.1487233.tar.bz2")
OUT = Path(__file__).resolve().parent
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
LOOP = (127, 129, 131, 135)
DEDE = (164, 166, 167, 170)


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
            element = "".join(ch for ch in line[12:16] if ch.isalpha())[:1]
        if element == "H":
            continue
        atoms.append({
            "chain": line[21],
            "resseq": int(line[22:26]),
            "name": line[12:16].strip(),
            "aa": AA3[resname],
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64),
        })
    return atoms


def ca_of(atoms, chain, resseq):
    for atom in atoms:
        if atom["chain"] == chain and atom["resseq"] == resseq and atom["name"] == "CA":
            return atom["xyz"]
    raise RuntimeError(f"Missing CA {chain}{resseq}")


def xyz_of(atoms, chains, resseqs=None):
    picked = []
    for atom in atoms:
        if atom["chain"] not in chains:
            continue
        if resseqs is not None and atom["resseq"] not in resseqs:
            continue
        picked.append(atom["xyz"])
    return np.vstack(picked)


def min_dist(a, b) -> float:
    return float(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1).min())


def unit(v):
    n = np.linalg.norm(v)
    if n < 1e-8:
        raise RuntimeError("Zero-length membrane axis")
    return v / n


def site_label(atoms) -> str:
    rec = [a for a in atoms if a["chain"] in "ABC"]
    lig = np.vstack([a["xyz"] for a in atoms if a["chain"] == "R"])

    def res_min(resseqs):
        best = 1e9
        for chain in "ABC":
            for resseq in resseqs:
                xyz = xyz_of(atoms, chain, {resseq})
                best = min(best, min_dist(xyz, lig))
        return best

    loop = res_min(LOOP)
    dede = res_min(DEDE)
    g113 = res_min((113,))
    q114 = res_min((114,))
    stalk = res_min((32,))
    on_loop = loop <= 4.5
    on_dede = dede <= 4.5
    on_strip = min(g113, q114) <= 4.5
    on_stalk = stalk <= 4.5
    if on_strip and not on_loop and not on_dede:
        return "G113_Q114"
    if on_loop and on_dede:
        return "loop_and_DEDE"
    if on_loop:
        return "loop_only"
    if on_dede:
        return "DEDE_only"
    if on_stalk:
        return "cut_stalk"
    return "other"


def assess(atoms) -> dict:
    vp_ca = np.vstack([a["xyz"] for a in atoms if a["chain"] in "ABC" and a["name"] == "CA"])
    rab_ca = np.vstack([a["xyz"] for a in atoms if a["chain"] == "R" and a["name"] == "CA"])
    nterm = np.vstack([ca_of(atoms, chain, 32) for chain in "ABC"]).mean(axis=0)
    viral_axis = unit(nterm - vp_ca.mean(axis=0))
    cterm = ca_of(atoms, "R", 178)
    host_axis = unit(cterm - rab_ca.mean(axis=0))
    cosine = float(np.clip(np.dot(viral_axis, host_axis), -1, 1))
    angle = float(np.degrees(np.arccos(cosine)))
    stalk_free = min_dist(xyz_of(atoms, "ABC", {32}), xyz_of(atoms, "R"))
    tail_res = set(range(174, 179))
    tail_free = min_dist(xyz_of(atoms, "R", tail_res), xyz_of(atoms, "ABC"))
    anchors_free = stalk_free > 4.5 and tail_free > 4.5
    if angle >= 120 and anchors_free:
        verdict = "PASS"
    elif angle >= 90 and anchors_free:
        verdict = "WARN"
    else:
        verdict = "FAIL"
    return {
        "site": site_label(atoms),
        "anchor_angle_deg": round(angle, 1),
        "stalk32_to_rab7_A": round(stalk_free, 2),
        "rab7_tail_to_vp28_A": round(tail_free, 2),
        "membrane_verdict": verdict,
    }


def main() -> None:
    rows = []
    for rank in range(1, 11):
        text = (HDOCK / f"model_{rank}.pdb").read_text(encoding="utf-8", errors="replace")
        row = assess(parse_pdb(text))
        row.update({"server": "HDOCK", "model": f"model_{rank}"})
        rows.append(row)
        print(f"HDOCK {rank:2d}  {row['membrane_verdict']:4s}  {row['anchor_angle_deg']:6.1f}°  site {row['site']:14s}  stalk {row['stalk32_to_rab7_A']:6.2f}  tail {row['rab7_tail_to_vp28_A']:6.2f}")
    names = [f"cluspro.1487233/model.000.{i:02d}.pdb" for i in range(10)]
    names += [f"cluspro.1487233/model.{code}.00.pdb" for code in ("002", "004", "006")]
    modes = {"000": "balanced", "002": "electrostatic", "004": "hydrophobic", "006": "vdw"}
    with tarfile.open(CLUSPRO) as archive:
        for name in names:
            text = archive.extractfile(name).read().decode("utf-8", "replace")
            code, rank = name.split(".")[-3:-1]
            row = assess(parse_pdb(text))
            label = f"{modes[code]}_{int(rank):02d}"
            row.update({"server": "ClusPro", "model": label})
            rows.append(row)
            print(f"ClusPro {label:18s}  {row['membrane_verdict']:4s}  {row['anchor_angle_deg']:6.1f}°  site {row['site']:14s}  stalk {row['stalk32_to_rab7_A']:6.2f}  tail {row['rab7_tail_to_vp28_A']:6.2f}")
    frame = pd.DataFrame(rows)[["server", "model", "site", "anchor_angle_deg", "stalk32_to_rab7_A", "rab7_tail_to_vp28_A", "membrane_verdict"]]
    frame.to_csv(OUT / "membrane_filter.csv", index=False)
    counts = frame.groupby(["site", "membrane_verdict"]).size().reset_index(name="n")
    print("\n", counts.to_string(index=False))
    print("Wrote", OUT / "membrane_filter.csv")


if __name__ == "__main__":
    main()
