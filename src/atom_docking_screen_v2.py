"""
Hardened VP28 blocker screen.

Keeps the v1 docking script and reports/wssv_vp28_docking untouched.
Adds an on-target gate and 12 size-matched background decoys.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src import atom_docking_screen as dock  # noqa: E402

OUT_DIR = ROOT / "reports" / "wssv_vp28_docking_v2"
DECOY_CSV = ROOT / "data" / "custom_targets" / "wssv_vp28" / "ligand_library_v2.csv"
V1_POSES = ROOT / "reports" / "wssv_vp28_docking" / "poses"

# PubChem isomeric SMILES, re-canonicalized by RDKit before use.
DECOYS = [
    ("sucrose", "Decoy", "Sucrose", 5988, "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O"),
    ("trehalose", "Decoy", "Trehalose", 7427, "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@@H]2[C@@H]([C@H]([C@@H]([C@H](O2)CO)O)O)O)O)O)O)O"),
    ("glucose", "Decoy", "D-Glucose", 5793, "C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O"),
    ("mannitol", "Decoy", "Mannitol", 6251, "C([C@H]([C@H]([C@@H]([C@@H](CO)O)O)O)O)O"),
    ("citric_acid", "Decoy", "Citric acid", 311, "C(C(=O)O)C(CC(=O)O)(C(=O)O)O"),
    ("ascorbic_acid", "Decoy", "L-Ascorbic acid", 54670067, "C([C@@H]([C@@H]1C(=C(C(=O)O1)O)O)O)O"),
    ("alanine", "Decoy", "L-Alanine", 5950, "C[C@@H](C(=O)O)N"),
    ("tryptophan", "Decoy", "L-Tryptophan", 6305, "C1=CC=C2C(=C1)C(=CN2)C[C@@H](C(=O)O)N"),
    ("benzoic_acid", "Decoy", "Benzoic acid", 243, "C1=CC=C(C=C1)C(=O)O"),
    ("salicylic_acid", "Decoy", "Salicylic acid", 338, "C1=CC=C(C(=C1)C(=O)O)O"),
    ("cholesterol", "Decoy", "Cholesterol", 5997, "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"),
    ("squalene", "Decoy", "Squalene", 638072, "CC(=CCC/C(=C/CC/C(=C/CC/C=C(/CC/C=C(/CCC=C(C)C)\\C)\\C)/C)/C)C"),
]


def prepare_library(dest_dir: Path) -> pd.DataFrame:
    """Write candidate and decoy PDBQT files without touching starter_ligands.csv."""
    saved_ligands = dock.LIGANDS
    saved_csv = dock.LIGAND_CSV
    try:
        dock.LIGANDS = list(saved_ligands) + DECOYS
        dock.LIGAND_CSV = DECOY_CSV
        frame = dock.prepare_ligands(dest_dir)
    finally:
        dock.LIGANDS = saved_ligands
        dock.LIGAND_CSV = saved_csv
    frame.insert(1, "role", ["candidate"] * len(saved_ligands) + ["decoy"] * len(DECOYS))
    return frame


def add_decoy_scores(results: pd.DataFrame) -> pd.DataFrame:
    out = results.copy()
    out["on_target"] = out["n_target_residues_touched_4A"] >= 1
    out["z_vs_decoys"] = np.nan
    out["delta_vs_best_decoy"] = np.nan
    out["decoy_mean_kcal"] = np.nan
    out["decoy_sd_kcal"] = np.nan
    out["decoy_best_kcal"] = np.nan
    out["n_on_target_decoys"] = 0
    for patch, group in out.groupby("patch"):
        decoys = group[(group["role"] == "decoy") & group["on_target"]]
        if len(decoys) == 0:
            print(f"WARNING: {patch} has no on-target decoys; z-scores left blank")
            continue
        mean = float(decoys["affinity_kcal_mol"].mean())
        sd = float(decoys["affinity_kcal_mol"].std(ddof=0))
        best = float(decoys["affinity_kcal_mol"].min())
        mask = out["patch"] == patch
        out.loc[mask, "decoy_mean_kcal"] = mean
        out.loc[mask, "decoy_sd_kcal"] = sd
        out.loc[mask, "decoy_best_kcal"] = best
        out.loc[mask, "n_on_target_decoys"] = len(decoys)
        out.loc[mask, "delta_vs_best_decoy"] = out.loc[mask, "affinity_kcal_mol"] - best
        if sd > 0:
            out.loc[mask, "z_vs_decoys"] = (out.loc[mask, "affinity_kcal_mol"] - mean) / sd
    return out


def make_plot(results: pd.DataFrame, dest: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    hits = results[(results["role"] == "candidate") & results["on_target"]].copy()
    colors = {"patch_B_DEDE": "#E4572E", "patch_A_loop127": "#1F4E79"}
    fig, axes = plt.subplots(1, 2, figsize=(14.8, 8.4), dpi=200)

    ax = axes[0]
    y = 0
    yticks, ylabels = [], []
    for patch in ("patch_B_DEDE", "patch_A_loop127"):
        top = hits[hits["patch"] == patch].nsmallest(8, "affinity_kcal_mol")
        top = top.sort_values("affinity_kcal_mol", ascending=False)
        for row in top.itertuples(index=False):
            ax.barh(y, -row.affinity_kcal_mol, color=colors[patch], height=0.72)
            z = "na" if not np.isfinite(row.z_vs_decoys) else f"{row.z_vs_decoys:.1f}"
            ax.text(-row.affinity_kcal_mol + 0.05, y, f"{row.affinity_kcal_mol:.2f}  z={z}", va="center", fontsize=7)
            yticks.append(y)
            short = "B" if patch.endswith("DEDE") else "A"
            ylabels.append(f"{row.ligand} [{short}]")
            y += 1
        y += 0.6
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=8)
    ax.set_xlabel("Predicted tightness (−kcal/mol)")
    ax.set_title("On-target hits only")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    for patch, color in colors.items():
        sub = hits[hits["patch"] == patch]
        ax.scatter(sub["z_vs_decoys"], sub["affinity_kcal_mol"], s=46, c=color, label=patch, linewidths=0)
        decoy_mean = results.loc[results["patch"] == patch, "decoy_mean_kcal"].iloc[0]
        ax.axhline(decoy_mean, color=color, lw=0.7, ls="--", alpha=0.7)
    labeled = hits.nsmallest(6, "z_vs_decoys")
    offsets = [(6, 6), (6, -10), (-70, 8), (-78, -8), (8, 12), (-60, 14)]
    for i, row in enumerate(labeled.itertuples(index=False)):
        ax.annotate(
            row.ligand,
            (row.z_vs_decoys, row.affinity_kcal_mol),
            textcoords="offset points",
            xytext=offsets[i % len(offsets)],
            fontsize=8,
            arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.6},
        )
    ax.axvline(0, color="#bbbbbb", lw=0.6)
    ax.set_xlabel("z vs on-target decoys (negative = tighter)")
    ax.set_ylabel("Affinity (kcal/mol)")
    ax.set_title("Enrichment against 12 background controls")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(dest, dpi=200)
    plt.close(fig)


def write_report(path: Path, boxes: dict, results: pd.DataFrame, elapsed: float) -> None:
    hits = results[(results["role"] == "candidate") & results["on_target"]]
    rejected = results[(results["role"] == "candidate") & ~results["on_target"]]
    lines = [
        "# WSSV VP28 docking screen v2",
        "",
        "Same two 22 Å boxes on the intact trimer. Poses that do not touch a mapped hotspot heavy atom within 4 Å are removed from the leaderboard.",
        "",
        f"- Wall time this run: **{elapsed / 60:.1f} min**",
        "- Exhaustiveness 16, 9 modes, seed 42",
        "- `on_target = n_target_residues_touched_4A >= 1`",
        "- Decoy baseline uses on-target decoys only. `z_vs_decoys = (affinity - decoy_mean) / decoy_sd`. A negative z is tighter than the background cloud.",
        "- `delta_vs_best_decoy = affinity - best on-target decoy` (negative means tighter than the best decoy).",
        "",
        "## Grid boxes",
        "",
        "| patch | residues | center (Å) | size (Å) |",
        "|:------|:---------|:-----------|:---------|",
    ]
    for name, box in boxes.items():
        c, s = box["center"], box["size"]
        lines.append(
            f"| {name} | {', '.join(box['labels'])} | ({c[0]:.3f}, {c[1]:.3f}, {c[2]:.3f}) | {s[0]:.1f} × {s[1]:.1f} × {s[2]:.1f} |"
        )
    lines += ["", "## Decoy baseline (on-target controls only)", ""]
    for patch in ("patch_B_DEDE", "patch_A_loop127"):
        row = results[results["patch"] == patch].iloc[0]
        lines.append(
            f"- {patch}: n={int(row.n_on_target_decoys)}, mean={row.decoy_mean_kcal:.2f}, sd={row.decoy_sd_kcal:.2f}, best={row.decoy_best_kcal:.2f} kcal/mol"
        )
    for patch, title in (
        ("patch_B_DEDE", "On-target leaderboard — D164/D166/E167/T170"),
        ("patch_A_loop127", "On-target leaderboard — N127/S129/K131/T135"),
    ):
        lines += [
            "",
            f"## {title}",
            "",
            "| rank | ligand | kcal/mol | z vs decoys | Δ vs best decoy | residues ≤4 Å | polar | min Å |",
            "|-----:|:-------|---------:|------------:|----------------:|:--------------|------:|------:|",
        ]
        top = hits[hits["patch"] == patch].nsmallest(10, "affinity_kcal_mol")
        for i, row in enumerate(top.itertuples(index=False), 1):
            lines.append(
                f"| {i} | {row.ligand} | {row.affinity_kcal_mol:.2f} | {row.z_vs_decoys:.2f} | {row.delta_vs_best_decoy:.2f} | {row.touched_residues or '—'} | {int(row.polar_contacts_3p5A)} | {row.min_dist_to_patch_A:.2f} |"
            )
    lines += [
        "",
        "## Rejected (Off-Target)",
        "",
        "These candidate poses scored inside the box but did not contact the mapped residues within 4 Å. They are excluded from the ranked leaderboard.",
        "",
        "| patch | ligand | kcal/mol | min dist (Å) |",
        "|:------|:-------|---------:|-------------:|",
    ]
    if len(rejected) == 0:
        lines.append("| — | none | | |")
    for row in rejected.sort_values(["patch", "affinity_kcal_mol"]).itertuples(index=False):
        lines.append(f"| {row.patch} | {row.ligand} | {row.affinity_kcal_mol:.2f} | {row.min_dist_to_patch_A:.2f} |")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def main():
    t0 = time.perf_counter()
    vina = dock.ensure_vina()
    canonical = dock.read_fasta(dock.FASTA_PATH)
    atoms = dock.load_trimer_atoms(dock.PDB_PATH)
    dock.chain_a_sequence_ok(atoms, canonical)
    receptor = OUT_DIR / "receptor" / "vp28_trimer_ABC.pdbqt"
    dock.write_receptor_pdbqt(atoms, receptor)
    boxes = dock.patch_boxes(atoms)

    library = prepare_library(OUT_DIR / "ligands_pdbqt")
    pose_dir = OUT_DIR / "poses"
    pose_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    jobs = list(library.itertuples(index=False))
    n_jobs = len(jobs) * len(boxes)
    done = 0
    for lig in jobs:
        for patch, box in boxes.items():
            done += 1
            out_path = pose_dir / f"{patch}_{lig.ligand_id}_out.pdbqt"
            cached = V1_POSES / out_path.name
            if lig.role == "candidate" and cached.exists() and not out_path.exists():
                out_path.write_bytes(cached.read_bytes())
            print(f"[{done}/{n_jobs}] {patch} {lig.ligand_id}", flush=True)
            dock.run_vina(vina, receptor, OUT_DIR / "ligands_pdbqt" / f"{lig.ligand_id}.pdbqt", box, out_path)
            affinity, pose = dock.parse_pose_heavy(out_path)
            metrics = dock.contact_metrics(
                pose,
                dock.target_atoms(atoms, box["residues"]),
                box["labels"],
                box["residues"],
            )
            rows.append({
                "patch": patch,
                "ligand": lig.ligand_id,
                "role": lig.role,
                "affinity_kcal_mol": affinity,
                "LE": -affinity / lig.heavy_atoms,
                **metrics,
                "mw": lig.mw,
                "logp": lig.logp,
                "hbd": lig.hbd,
                "hba": lig.hba,
                "tpsa": lig.tpsa,
                "rot_bonds": lig.rot_bonds,
                "heavy_atoms": lig.heavy_atoms,
                "lipinski_violations": lig.lipinski_violations,
            })
    results = add_decoy_scores(pd.DataFrame(rows))
    expected = (len(dock.LIGANDS) + len(DECOYS)) * 2
    if len(results) != expected:
        raise RuntimeError(f"Expected {expected} rows, got {len(results)}")
    results = results.sort_values(["patch", "role", "affinity_kcal_mol", "ligand"]).reset_index(drop=True)
    results_path = OUT_DIR / "docking_results_v2.csv"
    results.to_csv(results_path, index=False)
    make_plot(results, OUT_DIR / "docking_leaderboard_v2.png")
    elapsed = time.perf_counter() - t0
    write_report(OUT_DIR / "WSSV_DOCKING_V2_REPORT.md", boxes, results, elapsed)

    hits = results[(results["role"] == "candidate") & results["on_target"]]
    for patch in ("patch_B_DEDE", "patch_A_loop127"):
        base = results[results["patch"] == patch].iloc[0]
        print(
            f"\n{patch} decoys n={int(base.n_on_target_decoys)} "
            f"mean={base.decoy_mean_kcal:.2f} sd={base.decoy_sd_kcal:.2f} best={base.decoy_best_kcal:.2f}"
        )
        print(f"Top 5 on-target {patch}")
        top = hits[hits["patch"] == patch].nsmallest(5, "affinity_kcal_mol")
        for i, row in enumerate(top.itertuples(index=False), 1):
            print(
                f"  {i}. {row.ligand:18s} {row.affinity_kcal_mol:7.2f}  "
                f"z={row.z_vs_decoys:6.2f}  dBest={row.delta_vs_best_decoy:6.2f}  "
                f"touched={row.touched_residues}"
            )
    rejected = results[(results["role"] == "candidate") & ~results["on_target"]]
    print("\nRejected off-target candidates:")
    for row in rejected.itertuples(index=False):
        print(f"  {row.patch} {row.ligand} {row.affinity_kcal_mol:.2f} min={row.min_dist_to_patch_A:.2f}")
    print(f"\nWrote {results_path}")
    print(f"Wall time {elapsed:.0f} s")


if __name__ == "__main__":
    main()
