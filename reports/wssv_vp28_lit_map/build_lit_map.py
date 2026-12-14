"""Map published VP28 landmarks onto the existing v2 scanner and stored poses.

Does not dock and does not write outside this folder.
"""
from __future__ import annotations

import csv
import json
import tarfile
from collections import deque
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
PDB = ROOT / "reports" / "wssv_vp28_ppi_inputs" / "vp28_trimer_ABC_clean.pdb"
HOT = ROOT / "reports" / "wssv_vp28_v2" / "vp28_residue_hotspots.csv"
HDOCK = ROOT / "reports" / "wssv_vp28_hdock" / "raw" / "6b140a9eddc40"
CLUSPRO = Path(r"C:\Users\Axonyx\Downloads\cluspro.1487233.tar.bz2")
OUT = Path(__file__).resolve().parent

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
BACKBONE = {"N", "CA", "C", "O"}
POCKET = {139: "M", 154: "N", 156: "S"}
LOOP = {127: "N", 129: "S", 131: "K", 135: "T"}
DEDE = {164: "D", 166: "D", 167: "E", 170: "T"}
STRIP = {113: "G", 114: "Q"}
EPITOPE = {98: "L", 99: "V", 100: "I", 101: "T", 102: "P", 103: "V", 104: "E", 105: "G"}
WATER = 1.40
FLAVONOID = 2.20  # half of a ~4.4 A aromatic thickness


def parse_pdb_text(text: str):
    atoms = []
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        resname = line[17:20].strip()
        if resname not in AA3:
            continue
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not element:
            element = "".join(ch for ch in line[12:16] if ch.isalpha())[:1]
        if element == "H":
            continue
        atoms.append({
            "chain": line[21],
            "resseq": int(line[22:26]),
            "resname": resname,
            "aa": AA3[resname],
            "atom": line[12:16].strip(),
            "element": element if element in VDW else "C",
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
        })
    return atoms


def xyz_of(atoms, chains, residues):
    picked = [
        atom["xyz"] for atom in atoms
        if atom["chain"] in chains and atom["resseq"] in residues
    ]
    if not picked:
        raise RuntimeError(f"no atoms for chains {chains} residues {sorted(residues)}")
    return np.vstack(picked)


def mind(a, b):
    dist = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)
    index = np.unravel_index(int(dist.argmin()), dist.shape)
    return float(dist[index]), index


def clearance_at(points, tree, vdw):
    points = np.atleast_2d(points)
    dist, index = tree.query(points, k=6, workers=-1)
    return (dist - vdw[index]).min(axis=1)


def main() -> None:
    atoms = parse_pdb_text(PDB.read_text(encoding="utf-8"))
    hot = pd.read_csv(HOT)
    for pos, aa in {**POCKET, **EPITOPE, **LOOP, **DEDE, **STRIP}.items():
        row = hot.loc[hot["pos"] == pos].iloc[0]
        if row.wt_aa != aa:
            raise RuntimeError(f"scanner {pos} is {row.wt_aa}, expected {aa}")
        seen = {atom["aa"] for atom in atoms if atom["resseq"] == pos}
        if seen != {aa}:
            raise RuntimeError(f"crystal {pos} is {seen}, expected {aa}")

    xyz = np.vstack([atom["xyz"] for atom in atoms])
    vdw = np.array([VDW[atom["element"]] for atom in atoms])
    tree = cKDTree(xyz)
    cas = [atom for atom in atoms if atom["atom"] == "CA"]
    ca_xyz = np.vstack([atom["xyz"] for atom in cas])
    center = ca_xyz.mean(axis=0)
    thr = np.vstack([atom["xyz"] for atom in cas if atom["resseq"] == 32])
    proximal = thr.mean(axis=0) - center
    proximal = proximal / np.linalg.norm(proximal)
    distal = -proximal

    def axial(points):
        return (np.atleast_2d(points) - center) @ distal

    def radial(points):
        rel = np.atleast_2d(points) - center
        along = (rel @ distal)[:, None] * distal
        return np.linalg.norm(rel - along, axis=1)

    s_atom = axial(xyz)
    r_atom = radial(xyz)
    s_min = float(s_atom.min())
    s_max = float(s_atom.max())

    def side_centroid(chain, resseq):
        picked = [
            atom["xyz"] for atom in atoms
            if atom["chain"] == chain and atom["resseq"] == resseq and atom["atom"] not in BACKBONE
        ]
        return np.mean(np.vstack(picked), axis=0)

    triad_specs = [("A", 154), ("B", 156), ("C", 139)]
    triad = np.mean(np.vstack([side_centroid(chain, res) for chain, res in triad_specs]), axis=0)
    nine = np.mean(np.vstack([
        side_centroid(chain, res)
        for chain in "ABC" for res in POCKET
    ]), axis=0)

    def pocket_report(name, seed):
        seed_clear = float(clearance_at(seed, tree, vdw)[0])
        local = xyz[np.linalg.norm(xyz - seed, axis=1) <= 4.0]
        local_clear = clearance_at(local, tree, vdw) if len(local) else np.array([seed_clear])
        # Best open point near the seed, including the seed itself.
        candidates = np.vstack([seed, local])
        cand_clear = np.concatenate([[seed_clear], local_clear])
        best_i = int(cand_clear.argmax())
        best = candidates[best_i]
        best_clear = float(cand_clear[best_i])
        near = xyz[np.linalg.norm(xyz - seed, axis=1) <= 6.0]
        perp = (near - seed) - ((near - seed) @ distal)[:, None] * distal
        ang = np.arctan2(perp @ np.cross(distal, np.array([1.0, 0.0, 0.0]) if abs(distal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])), perp @ distal)
        # Stable perpendicular basis.
        helper = np.array([1.0, 0.0, 0.0]) if abs(distal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u = np.cross(distal, helper)
        u = u / np.linalg.norm(u)
        v = np.cross(distal, u)
        ang = np.arctan2(perp @ v, perp @ u)
        order = np.sort(ang)
        gaps = np.diff(np.concatenate([order, order[:1] + 2 * np.pi]))
        largest_gap = float(np.degrees(gaps.max())) if len(gaps) else 360.0
        return {
            "name": name,
            "axial_fraction": float((axial(seed)[0] - s_min) / (s_max - s_min)),
            "axial_A": float(axial(seed)[0]),
            "radial_A": float(radial(seed)[0]),
            "clearance_A": seed_clear,
            "best_nearby_clearance_A": best_clear,
            "best_nearby_shift_A": float(np.linalg.norm(best - seed)),
            "largest_gap_deg": largest_gap,
            "n_heavy_within_6A": int(len(near)),
            "seed": best,
            "seed_clearance": best_clear,
        }

    triad_info = pocket_report("triad_A154_B156_C139", triad)
    nine_info = pocket_report("nine_M139_N154_S156", nine)

    # Axial disk profile through the nine-residue center. At each height the
    # pore radius is the best clearance inside a 10 A disk around the axis.
    def disk_bottleneck(s0, s1):
        step = 0.5 if s1 >= s0 else -0.5
        heights = np.arange(s0, s1 + step, step)
        radii = np.arange(0.0, 10.0 + 1e-6, 0.5)
        angles = np.linspace(0, 2 * np.pi, 16, endpoint=False)
        helper = np.array([1.0, 0.0, 0.0]) if abs(distal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u = np.cross(distal, helper)
        u = u / np.linalg.norm(u)
        v = np.cross(distal, u)
        profile = []
        for s in heights:
            origin = center + float(s) * distal
            pts = [origin]
            for radius in radii[1:]:
                for angle in angles:
                    pts.append(origin + radius * (np.cos(angle) * u + np.sin(angle) * v))
            profile.append((float(s), float(clearance_at(np.vstack(pts), tree, vdw).max())))
        bottleneck = min(item[1] for item in profile)
        where = min(profile, key=lambda item: item[1])
        return bottleneck, where, profile[0][1], profile[-1][1]

    s_nine = float(axial(nine)[0])
    distal_neck, distal_where, distal_start, distal_end = disk_bottleneck(s_nine, s_max + 2.0)
    proximal_neck, proximal_where, proximal_start, proximal_end = disk_bottleneck(s_nine, s_min - 2.0)

    # Curved escape: one maximin search on a 0.7 A grid.
    spacing = 0.7
    pad = 3.0
    low = xyz.min(axis=0) - pad
    high = xyz.max(axis=0) + pad
    axes = [np.arange(low[i], high[i] + spacing * 0.5, spacing) for i in range(3)]
    shape = tuple(len(axis) for axis in axes)
    print(f"grid {shape} n={np.prod(shape)}")
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    clear = clearance_at(grid, tree, vdw)
    s_grid = axial(grid)
    r_grid = radial(grid)
    bulk = (s_grid > s_max + 1.0) | (s_grid < s_min - 1.0) | (r_grid > r_atom.max() + 1.0)

    def maximin(seed_point):
        seed_index = int(np.linalg.norm(grid - seed_point, axis=1).argmin())
        best = np.full(grid.shape[0], -1.0, dtype=np.float32)
        best[seed_index] = clear[seed_index]
        heap = [(-float(clear[seed_index]), seed_index)]
        import heapq
        neigh = []
        for dz in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dx in (-1, 0, 1):
                    if dx == dy == dz == 0:
                        continue
                    if abs(dx) + abs(dy) + abs(dz) != 1:
                        continue
                    neigh.append(dx + shape[2] * (dy + shape[1] * dz))
        pops = 0
        while heap:
            cap, index = heapq.heappop(heap)
            cap = -cap
            if cap < best[index] - 1e-6:
                continue
            pops += 1
            if bulk[index] and index != seed_index:
                point = grid[index]
                if s_grid[index] > s_max + 1.0:
                    kind = "distal"
                elif s_grid[index] < s_min - 1.0:
                    kind = "proximal"
                else:
                    kind = "lateral"
                return {
                    "probe_A": float(cap),
                    "exit": kind,
                    "exit_axial_A": float(s_grid[index]),
                    "exit_radial_A": float(r_grid[index]),
                    "pops": pops,
                }
            base = index
            for offset in neigh:
                nxt = base + offset
                # 6-connected offsets can leave the flattened box only at edges;
                # reject those by converting back through unravel.
                if nxt < 0 or nxt >= grid.shape[0]:
                    continue
                coord = np.unravel_index(index, shape)
                step = np.unravel_index(offset % np.prod(shape), shape) if False else None
                nxt_coord = np.array(np.unravel_index(nxt, shape))
                here = np.array(coord)
                if np.abs(nxt_coord - here).sum() != 1:
                    continue
                cap_n = min(cap, float(clear[nxt]))
                if cap_n > best[nxt]:
                    best[nxt] = cap_n
                    heapq.heappush(heap, (-cap_n, nxt))
        return {"probe_A": 0.0, "exit": "sealed", "exit_axial_A": None, "exit_radial_A": None, "pops": pops}

    # The neighbor test above is clumsy at box edges. Use index arithmetic that
    # cannot wrap: store coordinates and check bounds.
    def maximin_safe(seed_point):
        import heapq
        seed_index = int(np.linalg.norm(grid - seed_point, axis=1).argmin())
        coords = np.vstack(np.unravel_index(np.arange(grid.shape[0]), shape)).T
        best = np.full(grid.shape[0], -1.0, dtype=np.float32)
        best[seed_index] = clear[seed_index]
        heap = [(-float(clear[seed_index]), seed_index)]
        pops = 0
        steps = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
        while heap:
            cap, index = heapq.heappop(heap)
            cap = -cap
            if cap < float(best[index]) - 1e-5:
                continue
            pops += 1
            if bulk[index] and index != seed_index:
                if s_grid[index] > s_max + 1.0:
                    kind = "distal"
                elif s_grid[index] < s_min - 1.0:
                    kind = "proximal"
                else:
                    kind = "lateral"
                return {
                    "probe_A": round(float(cap), 2),
                    "exit": kind,
                    "exit_axial_A": round(float(s_grid[index]), 2),
                    "exit_radial_A": round(float(r_grid[index]), 2),
                    "path_nodes": pops,
                    "seed_voxel_clearance_A": round(float(clear[seed_index]), 2),
                    "seed_voxel_shift_A": round(float(np.linalg.norm(grid[seed_index] - seed_point)), 2),
                }
            i, j, k = (int(v) for v in coords[index])
            for di, dj, dk in steps:
                ii, jj, kk = i + di, j + dj, k + dk
                if not (0 <= ii < shape[0] and 0 <= jj < shape[1] and 0 <= kk < shape[2]):
                    continue
                nxt = ii * shape[1] * shape[2] + jj * shape[2] + kk
                cap_n = min(cap, float(clear[nxt]))
                if cap_n > best[nxt]:
                    best[nxt] = np.float32(cap_n)
                    heapq.heappush(heap, (-cap_n, nxt))
        return {
            "probe_A": 0.0,
            "exit": "sealed",
            "exit_axial_A": None,
            "exit_radial_A": None,
            "path_nodes": pops,
            "seed_voxel_clearance_A": round(float(clear[seed_index]), 2),
            "seed_voxel_shift_A": round(float(np.linalg.norm(grid[seed_index] - seed_point)), 2),
        }

    print("path from nine-residue center")
    path_nine = maximin_safe(nine_info["seed"])
    print(path_nine)
    print("path from named triad")
    path_triad = maximin_safe(triad_info["seed"])
    print(path_triad)

    # Patch distances from the full 9-residue pocket and from the named triad.
    pocket_xyz = xyz_of(atoms, "ABC", POCKET)
    triad_xyz = np.vstack([
        atom["xyz"] for atom in atoms
        if (atom["chain"], atom["resseq"]) in {("A", 154), ("B", 156), ("C", 139)}
    ])
    distances = []
    for label, spec in (("loop127", LOOP), ("DEDE", DEDE), ("G113_Q114", STRIP)):
        target = xyz_of(atoms, "ABC", spec)
        for source_name, source in (("nine", pocket_xyz), ("triad", triad_xyz)):
            dist, (i, j) = mind(source, target)
            src_atom = [atom for atom in atoms if atom["chain"] in "ABC" and atom["resseq"] in (POCKET if source_name == "nine" else {154, 156, 139})]
            # Recompute with identity using the same arrays' parent lists.
            distances.append((source_name, label, dist))
            print(f"dist {source_name} -> {label}: {dist:.2f} A")

    # Identity of the closest pair for the nine-residue set.
    pair_rows = []
    indexed = {
        "nine": [atom for atom in atoms if atom["chain"] in "ABC" and atom["resseq"] in POCKET],
        "triad": [atom for atom in atoms if (atom["chain"], atom["resseq"]) in {("A", 154), ("B", 156), ("C", 139)}],
    }
    for label, spec in (("loop127", LOOP), ("DEDE", DEDE), ("G113_Q114", STRIP)):
        target_atoms = [atom for atom in atoms if atom["chain"] in "ABC" and atom["resseq"] in spec]
        target = np.vstack([atom["xyz"] for atom in target_atoms])
        for source_name, source_atoms in indexed.items():
            source = np.vstack([atom["xyz"] for atom in source_atoms])
            dist, (i, j) = mind(source, target)
            a = source_atoms[i]
            b = target_atoms[j]
            pair_rows.append({
                "source": source_name,
                "target": label,
                "distance_A": round(dist, 2),
                "from": f"{a['chain']}:{a['aa']}{a['resseq']}:{a['atom']}",
                "to": f"{b['chain']}:{b['aa']}{b['resseq']}:{b['atom']}",
            })
            print(pair_rows[-1])

    # Triangle size of the named triad and its two symmetry copies.
    triangles = []
    for spec in (
        (("A", 154), ("B", 156), ("C", 139)),
        (("B", 154), ("C", 156), ("A", 139)),
        (("C", 154), ("A", 156), ("B", 139)),
    ):
        pts = [side_centroid(chain, res) for chain, res in spec]
        edges = [float(np.linalg.norm(pts[i] - pts[(i + 1) % 3])) for i in range(3)]
        triangles.append({"residues": [f"{c}{r}" for c, r in spec], "sidechain_edges_A": [round(e, 2) for e in edges]})
        print("triangle", triangles[-1])

    # Docking audit. Existing poses only.
    epitope_res = set(EPITOPE)

    def pose_min(pose_atoms):
        epi = [atom for atom in pose_atoms if atom["chain"] in "ABC" and atom["resseq"] in epitope_res]
        lig = [atom for atom in pose_atoms if atom["chain"] not in "ABC"]
        if not epi or not lig:
            return None
        dist, (i, j) = mind(np.vstack([a["xyz"] for a in lig]), np.vstack([a["xyz"] for a in epi]))
        hit = epi[j]
        return dist, f"{hit['chain']}:{hit['aa']}{hit['resseq']}"

    dock_rows = []
    for path in sorted(HDOCK.glob("model_*.pdb"), key=lambda p: int(p.stem.split("_")[1])):
        result = pose_min(parse_pdb_text(path.read_text(encoding="utf-8", errors="replace")))
        if result is None:
            continue
        dist, where = result
        dock_rows.append({"server": "HDOCK", "model": path.stem.replace("model_", ""), "min_A": round(dist, 2), "closest": where, "within_4.5": dist <= 4.5})
    cluspro_names = [f"cluspro.1487233/model.000.{i:02d}.pdb" for i in range(10)]
    cluspro_names += [f"cluspro.1487233/model.{code}.00.pdb" for code in ("002", "004", "006")]
    with tarfile.open(CLUSPRO) as archive:
        have = set(archive.getnames())
        for name in cluspro_names:
            if name not in have:
                raise RuntimeError(f"missing {name}")
            text = archive.extractfile(name).read().decode("utf-8", "replace")
            result = pose_min(parse_pdb_text(text))
            dist, where = result
            dock_rows.append({
                "server": "ClusPro",
                "model": name.rsplit("/", 1)[-1],
                "min_A": round(dist, 2),
                "closest": where,
                "within_4.5": dist <= 4.5,
            })
    hits = [row for row in dock_rows if row["within_4.5"]]
    closest = min(dock_rows, key=lambda row: row["min_A"])
    print(f"poses {len(dock_rows)} hits {len(hits)} closest {closest}")

    # Scanner slices.
    want_pos = sorted(set(POCKET) | set(EPITOPE) | set(range(35, 96)))
    scan_rows = []
    for pos in want_pos:
        row = hot.loc[hot["pos"] == pos].iloc[0]
        exposed = bool(row.rsa_assembly >= 0.25)
        conserved = bool(row.z_esm <= -0.75)
        scan_rows.append({
            "pos": int(pos),
            "wt_aa": row.wt_aa,
            "rsa_monomer": round(float(row.rsa_monomer), 3),
            "rsa_assembly": round(float(row.rsa_assembly), 3),
            "delta_rsa": round(float(row.delta_rsa), 3),
            "partner_cn8": int(row.partner_cn8),
            "z_esm": round(float(row.z_esm), 3),
            "z_mpnn": round(float(row.z_mpnn), 3),
            "delta_mpnn": round(float(row.delta_mpnn), 3),
            "mechanism_label": row.mechanism_label,
            "exposed_and_conserved": exposed and conserved,
        })

    window = [row for row in scan_rows if 35 <= row["pos"] <= 95]
    both = [row for row in window if row["exposed_and_conserved"]]
    print("window", len(window), "both", [(r["wt_aa"], r["pos"], r["mechanism_label"]) for r in both])
    print("pocket", [row for row in scan_rows if row["pos"] in POCKET])
    print("epitope", [row for row in scan_rows if row["pos"] in EPITOPE])
    print("distal neck", round(distal_neck, 2), "at", [round(x, 2) for x in distal_where], "start", round(distal_start, 2), "end", round(distal_end, 2))
    print("proximal neck", round(proximal_neck, 2), "at", [round(x, 2) for x in proximal_where], "start", round(proximal_start, 2), "end", round(proximal_end, 2))
    print("triad", {k: v for k, v in triad_info.items() if k != "seed"})
    print("nine", {k: v for k, v in nine_info.items() if k != "seed"})
    print("centers", float(np.linalg.norm(triad - nine)), "radial triad", triad_info["radial_A"], "radial nine", nine_info["radial_A"])

    payload = {
        "triad": {k: v for k, v in triad_info.items() if k != "seed"},
        "nine": {k: v for k, v in nine_info.items() if k != "seed"},
        "center_separation_A": round(float(np.linalg.norm(triad - nine)), 2),
        "distal_bottleneck_A": round(distal_neck, 2),
        "distal_bottleneck_axial_A": round(distal_where[0], 2),
        "distal_disk_at_center_A": round(distal_start, 2),
        "distal_disk_at_exit_A": round(distal_end, 2),
        "proximal_bottleneck_A": round(proximal_neck, 2),
        "proximal_bottleneck_axial_A": round(proximal_where[0], 2),
        "proximal_disk_at_center_A": round(proximal_start, 2),
        "proximal_disk_at_exit_A": round(proximal_end, 2),
        "path_nine": path_nine,
        "path_triad": path_triad,
        "axis_span_A": [round(s_min, 2), round(s_max, 2)],
        "triangles": triangles,
        "pairs": pair_rows,
        "dock_n": len(dock_rows),
        "dock_hits": hits,
        "dock_closest": closest,
        "window_n": len(window),
        "window_both": both,
        "labels_in_window": {lab: sum(r["mechanism_label"] == lab for r in window) for lab in sorted({r["mechanism_label"] for r in window})},
    }
    (OUT / "lit_map_measurements.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")

    with (OUT / "VP28_LITERATURE_MAP.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "table", "landmark", "pos", "wt_aa", "rsa_monomer", "rsa_assembly", "delta_rsa",
            "partner_cn8", "z_esm", "z_mpnn", "delta_mpnn", "mechanism_label",
            "exposed_and_conserved", "metric", "value", "detail",
        ])
        writer.writeheader()
        for row in scan_rows:
            if row["pos"] in POCKET:
                landmark = "A_central_pocket"
            elif row["pos"] in EPITOPE:
                landmark = "B_mab_c33"
            else:
                landmark = "C_region_35_95"
            writer.writerow({
                "table": "scanner",
                "landmark": landmark,
                **row,
                "metric": "",
                "value": "",
                "detail": "",
            })
        for key, value in (
            ("triad_radial_A", triad_info["radial_A"]),
            ("triad_axial_fraction", triad_info["axial_fraction"]),
            ("triad_clearance_A", triad_info["clearance_A"]),
            ("triad_best_clearance_A", triad_info["best_nearby_clearance_A"]),
            ("triad_largest_gap_deg", triad_info["largest_gap_deg"]),
            ("nine_radial_A", nine_info["radial_A"]),
            ("nine_axial_fraction", nine_info["axial_fraction"]),
            ("nine_clearance_A", nine_info["clearance_A"]),
            ("nine_best_clearance_A", nine_info["best_nearby_clearance_A"]),
            ("nine_largest_gap_deg", nine_info["largest_gap_deg"]),
            ("center_separation_A", payload["center_separation_A"]),
            ("distal_bottleneck_A", payload["distal_bottleneck_A"]),
            ("proximal_bottleneck_A", payload["proximal_bottleneck_A"]),
            ("curved_probe_nine_A", path_nine["probe_A"]),
            ("curved_exit_nine", path_nine["exit"]),
            ("curved_probe_triad_A", path_triad["probe_A"]),
            ("curved_exit_triad", path_triad["exit"]),
        ):
            writer.writerow({
                "table": "geometry", "landmark": "A_central_pocket", "metric": key, "value": value,
                "pos": "", "wt_aa": "", "rsa_monomer": "", "rsa_assembly": "", "delta_rsa": "",
                "partner_cn8": "", "z_esm": "", "z_mpnn": "", "delta_mpnn": "", "mechanism_label": "",
                "exposed_and_conserved": "", "detail": "",
            })
        for pair in pair_rows:
            writer.writerow({
                "table": "patch_distance", "landmark": "A_central_pocket",
                "metric": f"{pair['source']}_to_{pair['target']}", "value": pair["distance_A"],
                "detail": f"{pair['from']} -> {pair['to']}",
                "pos": "", "wt_aa": "", "rsa_monomer": "", "rsa_assembly": "", "delta_rsa": "",
                "partner_cn8": "", "z_esm": "", "z_mpnn": "", "delta_mpnn": "", "mechanism_label": "",
                "exposed_and_conserved": "",
            })
        for row in dock_rows:
            writer.writerow({
                "table": "docking_pose", "landmark": "B_mab_c33",
                "metric": row["server"], "value": row["min_A"],
                "detail": f"{row['model']} closest {row['closest']} within_4.5={row['within_4.5']}",
                "pos": "", "wt_aa": "", "rsa_monomer": "", "rsa_assembly": "", "delta_rsa": "",
                "partner_cn8": "", "z_esm": "", "z_mpnn": "", "delta_mpnn": "", "mechanism_label": "",
                "exposed_and_conserved": "",
            })
    print("wrote", OUT / "VP28_LITERATURE_MAP.csv")


if __name__ == "__main__":
    main()
