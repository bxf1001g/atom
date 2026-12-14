"""Certify whether the axial void opens to solvent. Reads the crystal only."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

PDB = Path(__file__).resolve().parents[2] / "reports" / "wssv_vp28_ppi_inputs" / "vp28_trimer_ABC_clean.pdb"
HOT = Path(__file__).resolve().parents[2] / "reports" / "wssv_vp28_v2" / "vp28_residue_hotspots.csv"
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
BACKBONE = {"N", "CA", "C", "O"}


def main() -> None:
    atoms = []
    for line in PDB.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM"):
            continue
        resname = line[17:20].strip()
        if resname not in AA3:
            continue
        element = (line[76:78].strip().upper() if len(line) >= 78 else "") or line[12:16].strip()[:1]
        if element == "H":
            continue
        atoms.append((
            line[21], int(line[22:26]), line[12:16].strip(), AA3[resname],
            element if element in VDW else "C",
            np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
        ))
    xyz = np.vstack([atom[5] for atom in atoms])
    vdw = np.array([VDW[atom[4]] for atom in atoms])
    tree = cKDTree(xyz)
    cas = np.vstack([atom[5] for atom in atoms if atom[2] == "CA"])
    center = cas.mean(axis=0)
    thr = np.vstack([atom[5] for atom in atoms if atom[2] == "CA" and atom[1] == 32]).mean(axis=0)
    distal = -(thr - center)
    distal = distal / np.linalg.norm(distal)

    def axial(points):
        return (np.atleast_2d(points) - center) @ distal

    def radial(points):
        rel = np.atleast_2d(points) - center
        return np.linalg.norm(rel - (rel @ distal)[:, None] * distal, axis=1)

    def clearance(points):
        dist, index = tree.query(np.atleast_2d(points), k=6, workers=-1)
        return (dist - vdw[index]).min(axis=1)

    pieces = []
    for chain in "ABC":
        for res in (139, 154, 156):
            pts = np.vstack([
                atom[5] for atom in atoms
                if atom[0] == chain and atom[1] == res and atom[2] not in BACKBONE
            ])
            pieces.append(pts.mean(axis=0))
    seed = np.mean(np.vstack(pieces), axis=0)
    s_atom = axial(xyz)
    r_atom = radial(xyz)
    s_min, s_max = float(s_atom.min()), float(s_atom.max())
    r_max = float(r_atom.max())
    print(f"seed clearance {float(clearance(seed)[0]):.2f} axial {float(axial(seed)[0]):.2f}")

    # Off-axis mouths. Disk radius 22 A, so a gutter away from the axis is visible.
    helper = np.array([1.0, 0.0, 0.0]) if abs(distal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(distal, helper)
    u = u / np.linalg.norm(u)
    v = np.cross(distal, u)
    radii = np.arange(0.0, 22.0 + 1e-6, 0.6)
    angles = np.linspace(0, 2 * np.pi, 24, endpoint=False)

    def disk_max(s):
        origin = center + s * distal
        pts = [origin]
        for radius in radii[1:]:
            for angle in angles:
                pts.append(origin + radius * (np.cos(angle) * u + np.sin(angle) * v))
        return float(clearance(np.vstack(pts)).max())

    s0 = float(axial(seed)[0])
    for name, heights in (
        ("distal", np.arange(s0, s_max + 2.0, 0.6)),
        ("proximal", np.arange(s0, s_min - 2.0, -0.6)),
    ):
        profile = [(float(s), disk_max(float(s))) for s in heights]
        neck = min(profile, key=lambda item: item[1])
        print(name, "neck", round(neck[1], 2), "at axial", round(neck[0], 2), "n", len(profile))

    spacing = 0.35
    low = xyz.min(axis=0) - 2.5
    high = xyz.max(axis=0) + 2.5
    axes = [np.arange(low[i], high[i] + spacing * 0.5, spacing) for i in range(3)]
    shape = tuple(len(axis) for axis in axes)
    print("fine grid", shape, "n", int(np.prod(shape)))
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    clear = clearance(grid)
    s_grid = axial(grid)
    r_grid = radial(grid)
    bulk = (s_grid > s_max + 1.0) | (s_grid < s_min - 1.0) | (r_grid > r_max + 1.0)
    seed_index = int(np.linalg.norm(grid - seed, axis=1).argmin())
    print("seed voxel", round(float(clear[seed_index]), 2), "shift", round(float(np.linalg.norm(grid[seed_index] - seed)), 2))

    from collections import deque
    steps = []
    nx, ny, nz = shape
    for di, dj, dk in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
        steps.append(di * ny * nz + dj * nz + dk)

    def connects(threshold: float) -> str:
        if clear[seed_index] < threshold:
            return "seed_blocked"
        seen = np.zeros(grid.shape[0], dtype=bool)
        seen[seed_index] = True
        queue = deque([seed_index])
        while queue:
            index = queue.popleft()
            if bulk[index] and index != seed_index:
                if s_grid[index] > s_max + 1.0:
                    kind = "distal"
                elif s_grid[index] < s_min - 1.0:
                    kind = "proximal"
                else:
                    kind = "lateral"
                return f"open_{kind}"
            ijk = index
            for offset in steps:
                nxt = ijk + offset
                if nxt < 0 or nxt >= grid.shape[0] or seen[nxt] or clear[nxt] < threshold:
                    continue
                # Reject wraparound at the flattened edges.
                if abs((nxt % nz) - (ijk % nz)) + abs(((nxt // nz) % ny) - ((ijk // nz) % ny)) + abs((nxt // (ny * nz)) - (ijk // (ny * nz))) != 1:
                    continue
                seen[nxt] = True
                queue.append(nxt)
        return "sealed"

    def connects_to(threshold: float, allowed) -> str:
        if clear[seed_index] < threshold:
            return "seed_blocked"
        seen = np.zeros(grid.shape[0], dtype=bool)
        seen[seed_index] = True
        queue = deque([seed_index])
        while queue:
            index = queue.popleft()
            if allowed[index] and index != seed_index:
                return "open"
            for offset in steps:
                nxt = index + offset
                if nxt < 0 or nxt >= grid.shape[0] or seen[nxt] or clear[nxt] < threshold:
                    continue
                if abs((nxt % nz) - (index % nz)) + abs(((nxt // nz) % ny) - ((index // nz) % ny)) + abs((nxt // (ny * nz)) - (index // (ny * nz))) != 1:
                    continue
                seen[nxt] = True
                queue.append(nxt)
        return "sealed"

    distal_bulk = s_grid > s_max + 1.0
    for threshold in (2.2, 2.0, 1.75, 1.4, 1.0, 0.6):
        print(
            f"probe {threshold:.2f}: any {connects_to(threshold, bulk)} "
            f"distal {connects_to(threshold, distal_bulk)}"
        )

    hot = pd.read_csv(HOT)
    for pos in (138, 139, 154, 156):
        row = hot.loc[hot["pos"] == pos].iloc[0]
        print(
            f"Q/scan {row.wt_aa}{pos} asm {row.rsa_assembly:.3f} mono {row.rsa_monomer:.3f} "
            f"z_esm {row.z_esm:.3f} label {row.mechanism_label}"
        )


if __name__ == "__main__":
    main()
