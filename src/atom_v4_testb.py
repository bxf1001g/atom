"""atom v4 Test B: PeSTo plus a zero-parameter viral patch, scored by cohort.

Cohort 1 is the temporal set locked in reports/benchmark_v4_testb/temporal_manifest_v4.json.
This script does not edit the frozen scanner, the earlier benchmark scripts, or their outputs.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from scipy.stats import fisher_exact
from sklearn.metrics import roc_auc_score

from atom_universal_scanner import _zscore
from atom_v4_pesto import predict_i_pp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "benchmark_v4_testb"
MANIFEST = OUT / "temporal_manifest_v4.json"
RADIUS = 10.0
PESTO_CUTOFF = 0.50

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

HELD = (
    {
        "key": "vsv_5i2s", "name": "VSV G", "pdb_id": "5I2S", "cohort": "heldout",
        "apo": ROOT / "data" / "benchmark_heldout_v3" / "apo" / "5I2S_trimer.pdb",
        "residues": ROOT / "reports" / "benchmark_heldout_v3" / "vsv_5i2s_residues.csv",
    },
    {
        "key": "hev_2x9m", "name": "Hendra G", "pdb_id": "2X9M", "cohort": "heldout",
        "apo": ROOT / "data" / "benchmark_heldout_v3" / "apo" / "2X9M_dimer.pdb",
        "residues": ROOT / "reports" / "benchmark_heldout_v3" / "hev_2x9m_residues.csv",
    },
    {
        "key": "t1l_4xc5", "name": "MRV-1 Lang", "pdb_id": "4XC5", "cohort": "heldout",
        "apo": ROOT / "data" / "benchmark_heldout_v3" / "apo" / "4XC5_trimer.pdb",
        "residues": ROOT / "reports" / "benchmark_heldout_v3" / "t1l_4xc5_residues.csv",
    },
)
DEV = (
    {
        "key": "cav2_2j2j", "name": "CAV-2 fiber", "pdb_id": "2J2J", "cohort": "dev",
        "apo": ROOT / "data" / "benchmark_known_interfaces" / "apo" / "2J2J_trimer.pdb",
        "residues": ROOT / "reports" / "benchmark_known_interfaces" / "cav2_2j2j_residues.csv",
    },
    {
        "key": "reovirus_1kke", "name": "MRV-3 T3D", "pdb_id": "1KKE", "cohort": "dev",
        "apo": ROOT / "data" / "benchmark_known_interfaces" / "apo" / "1KKE_trimer.pdb",
        "residues": ROOT / "reports" / "benchmark_known_interfaces" / "reovirus_1kke_residues.csv",
    },
    {
        "key": "mnov_3lq6", "name": "MNoV P", "pdb_id": "3LQ6", "cohort": "dev",
        "apo": ROOT / "data" / "benchmark_known_interfaces" / "apo" / "3LQ6_dimer.pdb",
        "residues": ROOT / "reports" / "benchmark_known_interfaces" / "mnov_3lq6_residues.csv",
    },
)
VP28 = {
    "key": "wssv_vp28", "name": "WSSV VP28", "pdb_id": "2ED6", "cohort": "vp28",
    "apo": ROOT / "reports" / "wssv_vp28_ppi_inputs" / "vp28_trimer_ABC_clean.pdb",
    "residues": ROOT / "reports" / "wssv_vp28_v2" / "vp28_residue_hotspots.csv",
}
LANDMARKS = {
    "G113-Q114": (113, 114),
    "patch_A_loop127": (127, 129, 131),
    "patch_B_DEDE": (164, 166, 167),
}


def as_bool(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series
    return series.astype(str).str.lower().isin(["1", "true", "t"])


def load_manifest() -> dict:
    if not MANIFEST.exists():
        raise RuntimeError("temporal_manifest_v4.json is missing; refusing to score")
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    if manifest.get("scores") is not None:
        raise RuntimeError("manifest scores must stay null; the lock file is not a results file")
    if manifest.get("cohort_2_heldout") != ["5I2S", "2X9M", "4XC5"]:
        raise RuntimeError("held-out cohort in the manifest does not match the frozen ids")
    if manifest.get("cohort_3_dev") != ["2J2J", "1KKE", "3LQ6"]:
        raise RuntimeError("dev cohort in the manifest does not match the frozen ids")
    if manifest.get("cohort_1_temporal") != []:
        raise RuntimeError("temporal pairs were added after this runner was written; score them only after a new lock")
    return manifest


def read_table(path: Path, require_mapped: bool) -> pd.DataFrame:
    frame = pd.read_csv(path)
    frame["pos"] = frame["pos"].astype(int)
    frame["wt_aa"] = frame["wt_aa"].astype(str).str.strip().str.upper()
    frame["has_3d"] = as_bool(frame["has_3d"])
    if require_mapped:
        frame["mapped"] = as_bool(frame["mapped"])
        for col in ("gt_receptor_4p5A", "gt_receptor_8p0A"):
            frame[col] = as_bool(frame[col])
    else:
        frame["mapped"] = True
    if "z_mpnn_assembly" not in frame.columns or not frame["z_mpnn_assembly"].notna().any():
        covered = frame["has_3d"].to_numpy() & np.isfinite(frame["mean_mpnn_assembly_llr"].to_numpy(np.float64))
        z = np.full(len(frame), np.nan)
        if int(covered.sum()) >= 2:
            z[covered] = _zscore(frame.loc[covered, "mean_mpnn_assembly_llr"].to_numpy(np.float64))
        frame["z_mpnn_assembly"] = z
    return frame.sort_values("pos").reset_index(drop=True)


def parse_chain(path: Path, chain: str = "A") -> list[dict]:
    groups: dict[tuple[int, str], dict] = {}
    order: list[tuple[int, str]] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM") or len(line) < 54 or line[21] != chain:
            continue
        if line[16] not in (" ", "A"):
            continue
        resname = line[17:20].strip()
        if resname not in AA3:
            raise RuntimeError(f"{path.name} chain {chain} has a nonstandard residue {resname}")
        key = (int(line[22:26]), line[26])
        if key not in groups:
            groups[key] = {"resseq": key[0], "icode": key[1], "resname": resname, "aa": AA3[resname], "ca": None}
            order.append(key)
        if line[12:16].strip() == "CA" and groups[key]["ca"] is None:
            groups[key]["ca"] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    rows = [groups[key] for key in order]
    if any(row["icode"] != " " for row in rows):
        raise RuntimeError(f"{path.name} chain {chain} has insertion codes")
    if not rows:
        raise RuntimeError(f"{path.name} has no chain {chain} atoms")
    return rows


def map_positions(residues: list[dict], frame: pd.DataFrame, label: str) -> dict[int, int]:
    fasta = "".join(frame["wt_aa"].tolist())
    seq = "".join(row["aa"] for row in residues)
    start = fasta.find(seq)
    second = fasta.find(seq, start + 1) if start >= 0 else -1
    if start < 0 or second >= 0:
        raise RuntimeError(f"{label} chain A sequence is not a unique substring of the residue table")
    positions = frame["pos"].to_numpy()
    mapped = {}
    for offset, row in enumerate(residues):
        pos = int(positions[start + offset])
        if frame.loc[frame["pos"] == pos, "wt_aa"].iloc[0] != row["aa"]:
            raise RuntimeError(f"{label} sequence map mismatch at {pos}")
        mapped[row["resseq"]] = pos
    return mapped


def extract_chain(src: Path, dest: Path, chain: str = "A") -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    kept = [
        line for line in src.read_text(encoding="utf-8", errors="ignore").splitlines()
        if line.startswith("ATOM") and len(line) > 21 and line[21] == chain
    ]
    text = "\n".join([
        f"HEADER    CHAIN {chain} EXTRACT",
        f"REMARK   1 Chain {chain} of {src.name} for PeSTo monomer mode.",
        *kept,
        "END",
        "",
    ])
    dest.write_text(text, encoding="utf-8")


def run_pesto(pdb: Path) -> list[dict]:
    cache = OUT / "pesto" / f"{pdb.stem}.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    cache.parent.mkdir(parents=True, exist_ok=True)
    print(f"PeSTo {pdb.name}", flush=True)
    try:
        rows = predict_i_pp(pdb)
    except RuntimeError as exc:
        if "out of memory" not in str(exc).lower():
            raise
        print(f"CUDA OOM on {pdb.name}; retrying on CPU", flush=True)
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        import atom_v4_pesto as pesto

        pesto._MODEL = None
        pesto._DEVICE = None
        rows = predict_i_pp(pdb, device="cpu")
    finite = np.array([row["p_pp"] for row in rows], dtype=np.float64)
    if len(finite) == 0 or finite.min() < -1e-5 or finite.max() > 1 + 1e-5:
        raise RuntimeError(f"PeSTo probabilities for {pdb.name} are outside [0, 1]")
    cache.write_text(json.dumps(rows), encoding="utf-8")
    return rows


def pesto_chain(rows: list[dict], chain: str = "A") -> dict[int, float]:
    out = {}
    for row in rows:
        if str(row["chain"]).strip() != chain:
            continue
        out[int(row["resid"])] = float(row["p_pp"])
    return out


def geometric_outer(frame: pd.DataFrame) -> pd.Series:
    has = frame["has_3d"].to_numpy()
    rsa = frame["rsa_assembly"].to_numpy(np.float64)
    delta = frame["delta_rsa"].to_numpy(np.float64)
    cn = frame["partner_cn8"].to_numpy(np.float64)
    mask = has & np.isfinite(rsa) & (rsa >= 0.25) & np.isfinite(delta) & (delta < 0.15) & np.isfinite(cn) & (cn < 3)
    return pd.Series(mask, index=frame.index)


def glue_geometry(frame: pd.DataFrame) -> pd.Series:
    has = frame["has_3d"].to_numpy()
    rsa = frame["rsa_monomer"].to_numpy(np.float64)
    delta = frame["delta_rsa"].to_numpy(np.float64)
    cn = frame["partner_cn8"].to_numpy(np.float64)
    exposed = has & np.isfinite(rsa) & (rsa >= 0.25)
    seam = (np.isfinite(delta) & (delta >= 0.15)) | (np.isfinite(cn) & (cn >= 3))
    return pd.Series(exposed & seam, index=frame.index)


def add_scores(frame: pd.DataFrame, ca_by_pos: dict[int, tuple[float, float, float]]) -> pd.DataFrame:
    frame = frame.copy()
    z_esm = frame["z_esm"].to_numpy(np.float64)
    z_asm = frame["z_mpnn_assembly"].to_numpy(np.float64)
    viral = np.full(len(frame), np.nan)
    ok = np.isfinite(z_esm) & np.isfinite(z_asm)
    viral[ok] = z_esm[ok] + z_asm[ok]
    frame["s_viral"] = viral
    frame["geometric_outer"] = geometric_outer(frame)
    frame["testb_outer"] = frame["geometric_outer"] & frame["mapped"]
    frame["glue_geometry"] = glue_geometry(frame)
    patch = np.full(len(frame), np.nan)
    outer_pos = frame.loc[frame["testb_outer"], "pos"].astype(int).tolist()
    coords = []
    used = []
    for pos in outer_pos:
        if pos in ca_by_pos:
            coords.append(ca_by_pos[pos])
            used.append(pos)
    if coords:
        xyz = np.asarray(coords, dtype=np.float64)
        dist = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
        viral_by_pos = dict(zip(frame["pos"].astype(int), frame["s_viral"].to_numpy(np.float64)))
        values = np.array([viral_by_pos[pos] for pos in used], dtype=np.float64)
        patch_by_pos = {}
        for i, pos in enumerate(used):
            neigh = values[dist[i] <= RADIUS]
            neigh = neigh[np.isfinite(neigh)]
            if len(neigh):
                patch_by_pos[pos] = float(neigh.mean())
        patch_series = frame["pos"].astype(int).map(patch_by_pos)
        patch = patch_series.to_numpy(np.float64)
    frame["s_viral_patch"] = patch
    return frame


def top_mask(outer: pd.DataFrame, column: str, k: int = 10) -> np.ndarray:
    mask = np.zeros(len(outer), dtype=bool)
    values = outer[column].to_numpy(np.float64)
    finite = np.isfinite(values)
    order = outer.loc[finite].sort_values([column, "pos"], ascending=[False, True])
    keep = order.head(k).index.to_numpy()
    positions = {int(i) for i in keep}
    for i in range(len(outer)):
        if i in positions:
            mask[i] = True
    return mask


def fisher_row(called: np.ndarray, truth: np.ndarray) -> dict:
    called = np.asarray(called, dtype=bool)
    truth = np.asarray(truth, dtype=bool)
    tp = int((called & truth).sum())
    fp = int((called & ~truth).sum())
    fn = int((~called & truth).sum())
    tn = int((~called & ~truth).sum())
    precision = tp / (tp + fp) if tp + fp else float("nan")
    recall = tp / (tp + fn) if tp + fn else float("nan")
    prevalence = (tp + fn) / max(tp + fp + fn + tn, 1)
    enrichment = precision / prevalence if prevalence > 0 and np.isfinite(precision) else float("nan")
    if (tp + fp) == 0 or (tp + fn) == 0 or (fp + tn) == 0:
        p_value = float("nan")
    else:
        p_value = float(fisher_exact([[tp, fp], [fn, tn]], alternative="greater")[1])
    return {
        "tp": tp, "fp": fp, "fn": fn, "tn": tn,
        "precision": precision, "recall": recall, "prevalence": prevalence,
        "enrichment": enrichment, "p": p_value, "n": int(len(called)),
        "contacts": int(truth.sum()), "called": int(called.sum()),
    }


def safe_auroc(score: np.ndarray, truth: np.ndarray) -> float:
    ok = np.isfinite(score)
    score = np.asarray(score, dtype=np.float64)[ok]
    truth = np.asarray(truth)[ok]
    if len(truth) < 2 or int(truth.sum()) == 0 or int(truth.sum()) == len(truth):
        return float("nan")
    return float(roc_auc_score(truth.astype(int), score))


def call_status(row8: dict, row4: dict) -> str:
    enriched_8 = np.isfinite(row8["enrichment"]) and row8["enrichment"] > 1.0 and np.isfinite(row8["recall"]) and row8["recall"] > 0
    if not enriched_8:
        return "FAIL"
    enriched_4 = np.isfinite(row4["enrichment"]) and row4["enrichment"] > 1.0
    significant = np.isfinite(row8["p"]) and row8["p"] < 0.05
    if enriched_4 and significant:
        return "PASS"
    return "MIXED"


def verdict_of(blocks: list[dict]) -> str:
    statuses = [call_status(block["8.0"], block["4.5"]) for block in blocks]
    if "PASS" in statuses:
        return "PASS"
    if "MIXED" in statuses:
        return "MIXED"
    return "FAIL"


def jsonable(value):
    if isinstance(value, dict):
        return {key: jsonable(item) for key, item in value.items()}
    if isinstance(value, list):
        return [jsonable(item) for item in value]
    if isinstance(value, (np.floating, float)):
        number = float(value)
        return number if np.isfinite(number) else None
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def fmt(value, digits=2) -> str:
    if value is None or not np.isfinite(value):
        return "NA"
    return f"{value:.{digits}f}"


def pr(row: dict) -> str:
    return f"{fmt(row['precision'])} / {fmt(row['recall'])}"


def prepare(spec: dict, require_mapped: bool) -> dict:
    frame = read_table(spec["residues"], require_mapped=require_mapped)
    residues = parse_chain(spec["apo"])
    resseq_to_pos = map_positions(residues, frame, spec["key"])
    ca_by_pos = {}
    for row in residues:
        pos = resseq_to_pos[row["resseq"]]
        if row["ca"] is not None:
            ca_by_pos[pos] = row["ca"]
    monomer = OUT / "monomers" / f"{spec['key']}_chainA.pdb"
    extract_chain(spec["apo"], monomer)
    return {
        "spec": spec,
        "frame": frame,
        "resseq_to_pos": resseq_to_pos,
        "ca_by_pos": ca_by_pos,
        "monomer": monomer,
        "n_chain": len(residues),
        "pos_span": (min(resseq_to_pos.values()), max(resseq_to_pos.values())),
    }


def attach_pesto(item: dict) -> pd.DataFrame:
    assembly = pesto_chain(run_pesto(item["spec"]["apo"]))
    monomer = pesto_chain(run_pesto(item["monomer"]))
    frame = item["frame"]
    p_asm = np.full(len(frame), np.nan)
    p_mono = np.full(len(frame), np.nan)
    pos_to_i = {int(pos): i for i, pos in enumerate(frame["pos"].tolist())}
    matched_asm = matched_mono = 0
    for resseq, pos in item["resseq_to_pos"].items():
        idx = pos_to_i[pos]
        if resseq in assembly:
            p_asm[idx] = assembly[resseq]
            matched_asm += 1
        if resseq in monomer:
            p_mono[idx] = monomer[resseq]
            matched_mono += 1
    if matched_asm != item["n_chain"] or matched_mono != item["n_chain"]:
        raise RuntimeError(
            f"{item['spec']['key']} PeSTo join assembly {matched_asm}/{item['n_chain']} "
            f"monomer {matched_mono}/{item['n_chain']}"
        )
    frame = frame.copy()
    frame["p_pesto_assembly"] = p_asm
    frame["p_pesto_monomer"] = p_mono
    frame = add_scores(frame, item["ca_by_pos"])
    item["frame"] = frame
    return frame


def seam_stats(frame: pd.DataFrame) -> dict:
    glue = frame["glue_geometry"].to_numpy()
    geom = frame["geometric_outer"].to_numpy()
    p_mono = frame["p_pesto_monomer"].to_numpy(np.float64)
    p_asm = frame["p_pesto_assembly"].to_numpy(np.float64)
    mono_hit = np.isfinite(p_mono) & (p_mono >= PESTO_CUTOFF)
    asm_hit = np.isfinite(p_asm) & (p_asm >= PESTO_CUTOFF)
    seam_fp = glue & mono_hit
    return {
        "glue_n": int(glue.sum()),
        "monomer_ge_glue": int((seam_fp).sum()),
        "assembly_ge_glue": int((glue & asm_hit).sum()),
        "geometric_outer_n": int(geom.sum()),
        "monomer_ge_outer": int((geom & mono_hit).sum()),
        "assembly_ge_outer": int((geom & asm_hit).sum()),
        "seam_fp_removed": int((seam_fp & ~geom).sum()),
    }


def score_frame(frame: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    outer = frame.loc[frame["testb_outer"]].copy().reset_index(drop=True)
    p_asm = outer["p_pesto_assembly"].to_numpy(np.float64)
    outer["pesto_discrete"] = np.isfinite(p_asm) & (p_asm >= PESTO_CUTOFF)
    outer["pesto_top10"] = top_mask(outer, "p_pesto_assembly")
    outer["patch_top10"] = top_mask(outer, "s_viral_patch")
    methods = {}
    for name, column in (
        ("v4_atom_pesto_discrete", "pesto_discrete"),
        ("v4_atom_pesto_top10", "pesto_top10"),
        ("v4_atom_viral_patch_top10", "patch_top10"),
    ):
        methods[name] = {
            "4.5": fisher_row(outer[column].to_numpy(), outer["gt_receptor_4p5A"].to_numpy()),
            "8.0": fisher_row(outer[column].to_numpy(), outer["gt_receptor_8p0A"].to_numpy()),
        }
    auroc = {}
    for name, column in (
        ("p_pesto_assembly", "p_pesto_assembly"),
        ("p_pesto_monomer", "p_pesto_monomer"),
        ("s_viral", "s_viral"),
        ("s_viral_patch", "s_viral_patch"),
    ):
        score = outer[column].to_numpy(np.float64)
        auroc[name] = {
            "4.5": safe_auroc(score, outer["gt_receptor_4p5A"].to_numpy()),
            "8.0": safe_auroc(score, outer["gt_receptor_8p0A"].to_numpy()),
        }
    stats = {
        "outer_n": int(len(outer)),
        "methods": methods,
        "auroc": auroc,
        "status": {name: call_status(block["8.0"], block["4.5"]) for name, block in methods.items()},
    }
    return outer, stats


def pool_outers(outers: list[pd.DataFrame]) -> dict:
    pooled = pd.concat(outers, ignore_index=True) if outers else pd.DataFrame()
    methods = {}
    auroc = {}
    if pooled.empty:
        return {"outer_n": 0, "methods": methods, "auroc": auroc, "status": {}}
    for name, column in (
        ("v4_atom_pesto_discrete", "pesto_discrete"),
        ("v4_atom_pesto_top10", "pesto_top10"),
        ("v4_atom_viral_patch_top10", "patch_top10"),
    ):
        methods[name] = {
            "4.5": fisher_row(pooled[column].to_numpy(), pooled["gt_receptor_4p5A"].to_numpy()),
            "8.0": fisher_row(pooled[column].to_numpy(), pooled["gt_receptor_8p0A"].to_numpy()),
        }
    for name in ("p_pesto_assembly", "p_pesto_monomer", "s_viral", "s_viral_patch"):
        auroc[name] = {
            "4.5": safe_auroc(pooled[name].to_numpy(np.float64), pooled["gt_receptor_4p5A"].to_numpy()),
            "8.0": safe_auroc(pooled[name].to_numpy(np.float64), pooled["gt_receptor_8p0A"].to_numpy()),
        }
    return {
        "outer_n": int(len(pooled)),
        "methods": methods,
        "auroc": auroc,
        "status": {name: call_status(block["8.0"], block["4.5"]) for name, block in methods.items()},
    }


def method_cells(block: dict) -> str:
    a, b = block["4.5"], block["8.0"]
    return (
        f"{a['called']} | {pr(a)} | {fmt(a['enrichment'])} | {fmt(a['p'], 3)} | "
        f"{pr(b)} | {fmt(b['enrichment'])} | {fmt(b['p'], 3)}"
    )


def landmark_distances(pos: int, ca_by_pos: dict[int, tuple[float, float, float]]) -> dict:
    origin = np.asarray(ca_by_pos.get(pos), dtype=np.float64) if pos in ca_by_pos else None
    out = {}
    for name, members in LANDMARKS.items():
        dists = []
        for member in members:
            if origin is not None and member in ca_by_pos:
                dists.append(float(np.linalg.norm(origin - np.asarray(ca_by_pos[member]))))
        out[name] = min(dists) if dists else float("nan")
        out[name + "_member"] = pos in members
    return out


def vp28_table(frame: pd.DataFrame, ca_by_pos: dict[int, tuple[float, float, float]]) -> pd.DataFrame:
    outer = frame.loc[frame["testb_outer"]].copy().reset_index(drop=True)
    rows = []
    for method, column in (("v4_atom_pesto", "p_pesto_assembly"), ("v4_atom_viral_patch", "s_viral_patch")):
        chosen = top_mask(outer, column)
        ranked = outer.loc[np.isfinite(outer[column].to_numpy(np.float64))].sort_values(
            [column, "pos"], ascending=[False, True]
        )
        rank_of = {int(pos): rank for rank, pos in enumerate(ranked["pos"].astype(int), start=1)}
        picks = outer.loc[chosen].sort_values([column, "pos"], ascending=[False, True])
        for rank, row in enumerate(picks.itertuples(index=False), start=1):
            pos = int(row.pos)
            distances = landmark_distances(pos, ca_by_pos)
            rows.append({
                "method": method,
                "rank": rank,
                "pos": pos,
                "aa": row.wt_aa,
                "score": float(getattr(row, column)),
                "mechanism_label": getattr(row, "mechanism_label", ""),
                "rsa_assembly": float(row.rsa_assembly),
                "dist_G113_Q114": distances["G113-Q114"],
                "dist_loop127": distances["patch_A_loop127"],
                "dist_DEDE": distances["patch_B_DEDE"],
                "is_G113_Q114": distances["G113-Q114_member"],
                "is_loop127": distances["patch_A_loop127_member"],
                "is_DEDE": distances["patch_B_DEDE_member"],
            })
        for name, members in LANDMARKS.items():
            for member in members:
                hit = outer.loc[outer["pos"] == member]
                if hit.empty:
                    continue
                rows.append({
                    "method": method + "_landmark_rank",
                    "rank": rank_of.get(member),
                    "pos": member,
                    "aa": hit.iloc[0]["wt_aa"],
                    "score": float(hit.iloc[0][column]) if np.isfinite(hit.iloc[0][column]) else None,
                    "mechanism_label": hit.iloc[0].get("mechanism_label", ""),
                    "rsa_assembly": float(hit.iloc[0]["rsa_assembly"]),
                    "dist_G113_Q114": 0.0 if name == "G113-Q114" else None,
                    "dist_loop127": 0.0 if name == "patch_A_loop127" else None,
                    "dist_DEDE": 0.0 if name == "patch_B_DEDE" else None,
                    "is_G113_Q114": name == "G113-Q114",
                    "is_loop127": name == "patch_A_loop127",
                    "is_DEDE": name == "patch_B_DEDE",
                })
    return pd.DataFrame(rows)


def write_outputs(bundle: dict, vp28_rows: pd.DataFrame, vp28_seam: dict) -> None:
    lines = [
        "# atom v4 Test B",
        "",
        "Rules, the empty temporal cohort, and the rejection list were locked in `temporal_manifest_v4.json` before PeSTo was run on the held-out set, the dev set, or WSSV VP28. ESM-2 and ProteinMPNN tables for those earlier targets were loaded, not recomputed. Co-crystal distances were not recomputed.",
        "",
        "Cohort 1 is empty: no post-2022 unbound viral homo-oligomer of 120-900 residues passed identity, coverage, resolution, and host-protein-receptor filters together. An empty cohort has no enrichment, recall, or Fisher p, so Test B on that cohort is **INCONCLUSIVE**. The PASS / MIXED / FAIL bar is unchanged for a populated cohort. Cohorts 2 and 3 are reported separately and do not change the verdict.",
        "",
        "`s_viral = z_esm + z_mpnn_assembly`. `s_viral_patch` is the mean of `s_viral` over structural outer neighbors within 10.0 A. PeSTo uses output channel 0 (`i_pp`) and a fixed 0.50 call.",
        "",
        "## Test A + PeSTo seam leakage",
        "",
        "Glue geometry is `rsa_monomer >= 0.25` and (`delta_rsa >= 0.15` or `partner_cn8 >= 3`). A monomer seam call is glue geometry with chain-A-only `p_pesto >= 0.50`. Removed means that residue is outside the geometric outer mask.",
        "",
        "| target | cohort | glue | monomer p>=0.50 on glue | assembly p>=0.50 on glue | geometric outer | monomer p>=0.50 on outer | assembly p>=0.50 on outer | seam FPs removed |",
        "|:-------|:-------|-----:|------------------------:|-------------------------:|----------------:|-------------------------:|--------------------------:|-----------------:|",
    ]
    for row in bundle["seams"] + [vp28_seam]:
        lines.append(
            f"| {row['name']} | {row['cohort']} | {row['glue_n']} | {row['monomer_ge_glue']} | "
            f"{row['assembly_ge_glue']} | {row['geometric_outer_n']} | {row['monomer_ge_outer']} | "
            f"{row['assembly_ge_outer']} | {row['seam_fp_removed']} |"
        )
    lines += [
        "",
        "## Test B scorecard",
        "",
        "Denominator: structural outer residues that map to the co-crystal. Enrichment is precision divided by the contact rate in that set. Status on Cohort 2 and Cohort 3 is descriptive. The verdict uses Cohort 1 only.",
        "",
        "| cohort | target | outer n | method | calls | P/R 4.5 | enr 4.5 | p 4.5 | P/R 8.0 | enr 8.0 | p 8.0 | status |",
        "|:-------|:-------|--------:|:-------|------:|:--------|--------:|------:|:--------|--------:|------:|:-------|",
        "| temporal | pooled | 0 | v4_atom_pesto_discrete | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |",
        "| temporal | pooled | 0 | v4_atom_pesto_top10 | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |",
        "| temporal | pooled | 0 | v4_atom_viral_patch_top10 | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |",
    ]
    for cohort_name, block in (("heldout", bundle["heldout"]), ("dev", bundle["dev"])):
        for row in block["targets"] + [{"name": "pooled", "outer_n": block["pooled"]["outer_n"], "methods": block["pooled"]["methods"], "status": block["pooled"]["status"]}]:
            for method in ("v4_atom_pesto_discrete", "v4_atom_pesto_top10", "v4_atom_viral_patch_top10"):
                lines.append(
                    f"| {cohort_name} | {row['name']} | {row['outer_n']} | {method} | {method_cells(row['methods'][method])} | {row['status'][method]} |"
                )
    lines += [
        "",
        "## Outer-surface AUROC",
        "",
        "Higher score is the positive class. `p_pesto_monomer` and unsmoothed `s_viral` are diagnostics. The pre-registered continuous scores are `p_pesto_assembly` and `s_viral_patch`.",
        "",
        "| cohort | target | pesto asm 4.5 | pesto asm 8.0 | pesto mono 4.5 | pesto mono 8.0 | s_viral 4.5 | s_viral 8.0 | s_viral_patch 4.5 | s_viral_patch 8.0 |",
        "|:-------|:-------|-------------:|-------------:|---------------:|---------------:|------------:|------------:|------------------:|------------------:|",
    ]
    for cohort_name, block in (("heldout", bundle["heldout"]), ("dev", bundle["dev"])):
        auc_rows = block["targets"] + [{"name": "pooled", "auroc": block["pooled"]["auroc"]}]
        for row in auc_rows:
            auc = row["auroc"]
            lines.append(
                f"| {cohort_name} | {row['name']} | "
                f"{fmt(auc['p_pesto_assembly']['4.5'], 3)} | {fmt(auc['p_pesto_assembly']['8.0'], 3)} | "
                f"{fmt(auc['p_pesto_monomer']['4.5'], 3)} | {fmt(auc['p_pesto_monomer']['8.0'], 3)} | "
                f"{fmt(auc['s_viral']['4.5'], 3)} | {fmt(auc['s_viral']['8.0'], 3)} | "
                f"{fmt(auc['s_viral_patch']['4.5'], 3)} | {fmt(auc['s_viral_patch']['8.0'], 3)} |"
            )
    lines += [
        "",
        f"Cohort 1 Test B verdict: **{bundle['verdict']}**",
        "",
        bundle["verdict_reason"],
        "",
    ]
    (OUT / "V4_TESTB_REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (OUT / "v4_scores.json").write_text(json.dumps(jsonable(bundle), indent=2) + "\n", encoding="utf-8")
    vp28_rows.to_csv(OUT / "vp28_v4_top10.csv", index=False)
    write_figure(bundle)


def write_figure(bundle: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.4))
    ax = axes[0]
    seams = [row for row in bundle["seams"]]
    x = np.arange(len(seams))
    ax.bar(x - 0.18, [row["monomer_ge_glue"] for row in seams], 0.36, color="#C44536", label="Monomer p>=0.50 on glue")
    ax.bar(x + 0.18, [row["seam_fp_removed"] for row in seams], 0.36, color="#1B4F72", label="Removed by outer mask")
    ax.set_xticks(x, [row["pdb_id"] for row in seams], rotation=45, ha="right")
    ax.set_ylabel("Residues")
    ax.set_title("PeSTo seam calls removed")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    labels = []
    values = []
    colors = []
    palette = {
        "v4_atom_pesto_discrete": "#1B4F72",
        "v4_atom_pesto_top10": "#148F77",
        "v4_atom_viral_patch_top10": "#B9770E",
    }
    for cohort_name, block in (("held-out", bundle["heldout"]), ("dev", bundle["dev"])):
        for method, color in palette.items():
            labels.append(f"{cohort_name}\n{method.replace('v4_atom_', '')}")
            values.append(block["pooled"]["methods"][method]["8.0"]["enrichment"])
            colors.append(color)
    xpos = np.arange(len(labels))
    plot_vals = [0.0 if not np.isfinite(value) else value for value in values]
    ax.bar(xpos, plot_vals, color=colors)
    ax.axhline(1.0, color="#333333", lw=0.8, ls="--")
    ax.set_xticks(xpos, labels, fontsize=7)
    ax.set_ylabel("Pooled enrichment at 8.0 A")
    ax.set_title("Test B, cohorts kept separate")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "v4_testb_summary.png", dpi=200)
    plt.close(fig)


def score_cohort(specs: tuple[dict, ...]) -> dict:
    prepared = []
    for spec in specs:
        item = prepare(spec, require_mapped=True)
        print(
            f"mapped {spec['key']} chain {item['n_chain']} canonical {item['pos_span'][0]}-{item['pos_span'][1]}",
            flush=True,
        )
        prepared.append(item)
    targets = []
    outers = []
    seams = []
    for item in prepared:
        frame = attach_pesto(item)
        dest = OUT / f"{item['spec']['key']}_v4_residues.csv"
        frame.to_csv(dest, index=False)
        outer, stats = score_frame(frame)
        outer.to_csv(OUT / f"{item['spec']['key']}_v4_outer.csv", index=False)
        seam = seam_stats(frame)
        seam["name"] = item["spec"]["name"]
        seam["pdb_id"] = item["spec"]["pdb_id"]
        seam["cohort"] = item["spec"]["cohort"]
        stats["name"] = item["spec"]["name"]
        stats["pdb_id"] = item["spec"]["pdb_id"]
        targets.append(stats)
        outers.append(outer)
        seams.append(seam)
        print(
            f"{item['spec']['key']} outer {stats['outer_n']} "
            f"seam removed {seam['seam_fp_removed']} / monomer glue calls {seam['monomer_ge_glue']}",
            flush=True,
        )
    return {"targets": targets, "pooled": pool_outers(outers), "seams": seams}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = load_manifest()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"PeSTo device {device}", flush=True)
    heldout = score_cohort(HELD)
    dev = score_cohort(DEV)
    vp28_item = prepare(VP28, require_mapped=False)
    vp28_frame = attach_pesto(vp28_item)
    vp28_frame.to_csv(OUT / "wssv_vp28_v4_residues.csv", index=False)
    vp28_seam = seam_stats(vp28_frame)
    vp28_seam["name"] = VP28["name"]
    vp28_seam["pdb_id"] = VP28["pdb_id"]
    vp28_seam["cohort"] = "vp28"
    vp28_rows = vp28_table(vp28_frame, vp28_item["ca_by_pos"])
    reason = (
        "Cohort 1 has zero viruses, so enrichment, recall, and Fisher p are undefined. "
        "Test B is INCONCLUSIVE. The populated-cohort PASS bar was not relaxed, and cohorts 2 and 3 "
        "remain descriptive rescores of structures that predate the temporal split."
    )
    bundle = {
        "manifest_outcome": manifest["cohort_1_outcome"],
        "verdict": "INCONCLUSIVE",
        "verdict_reason": reason,
        "heldout": {"targets": heldout["targets"], "pooled": heldout["pooled"]},
        "dev": {"targets": dev["targets"], "pooled": dev["pooled"]},
        "seams": heldout["seams"] + dev["seams"],
        "vp28_seam": vp28_seam,
    }
    write_outputs(bundle, vp28_rows, vp28_seam)
    print("WROTE", OUT / "V4_TESTB_REPORT.md", flush=True)


def cohort1_label(n_viruses: int, blocks: list[dict] | None = None) -> str:
    """Empty cohorts are unscored. A populated cohort still uses the locked PASS bar."""
    if n_viruses <= 0:
        return "INCONCLUSIVE"
    if not blocks:
        return "INCONCLUSIVE"
    return verdict_of(blocks)


def _top10_blocks(score: np.ndarray, block: int = 120, k: int = 10) -> np.ndarray:
    called = np.zeros(len(score), dtype=bool)
    for start in range(0, len(score), block):
        sl = np.asarray(score[start:start + block], dtype=np.float64)
        order = np.argsort(-sl, kind="mergesort")
        called[start + order[: min(k, len(sl))]] = True
    return called


def _nested_labels(rng: np.random.Generator, n: int, p80: float = 0.20, p45_given_80: float = 0.55):
    truth80 = rng.random(n) < p80
    truth45 = truth80 & (rng.random(n) < p45_given_80)
    return truth45, truth80


def _case_row(name: str, called: np.ndarray, truth45: np.ndarray, truth80: np.ndarray) -> dict:
    if len(called) == 0:
        return {
            "case": name,
            "status": "INCONCLUSIVE",
            "n": 0,
            "called": 0,
            "enrichment_4.5": None,
            "enrichment_8.0": None,
            "p_8.0": None,
            "note": "No residues. Enrichment and Fisher p are undefined.",
        }
    row4 = fisher_row(called, truth45)
    row8 = fisher_row(called, truth80)
    return {
        "case": name,
        "status": call_status(row8, row4),
        "n": int(len(called)),
        "called": int(np.asarray(called).sum()),
        "enrichment_4.5": row4["enrichment"],
        "enrichment_8.0": row8["enrichment"],
        "recall_8.0": row8["recall"],
        "p_4.5": row4["p"],
        "p_8.0": row8["p"],
        "auroc_8.0": None,
    }


def synthetic_framework(seed: int = 20261214, reps: int = 500) -> dict:
    """Numeric checks of the locked bar. No sequences, structures, or residue identities."""
    rng = np.random.default_rng(seed)
    n = 360
    cases = [_case_row("empty_cohort", np.array([], dtype=bool), np.array([], dtype=bool), np.array([], dtype=bool))]

    truth45, truth80 = _nested_labels(rng, n)
    noise = rng.normal(size=n)
    cases.append(_case_row("null_top10", _top10_blocks(noise), truth45, truth80))
    cases.append(_case_row("null_discrete_0.50", 1 / (1 + np.exp(-noise)) >= 0.50, truth45, truth80))

    anti = -truth80.astype(np.float64) + 0.05 * rng.normal(size=n)
    cases.append(_case_row("anti_aligned_top10", _top10_blocks(anti), truth45, truth80))

    strong = truth80.astype(np.float64) * 3.0 + 0.15 * rng.normal(size=n)
    strong_case = _case_row("planted_signal_top10", _top10_blocks(strong), truth45, truth80)
    strong_case["auroc_8.0"] = safe_auroc(strong, truth80)
    cases.append(strong_case)
    discrete_signal = _case_row("planted_signal_discrete", strong >= 1.5, truth45, truth80)
    discrete_signal["auroc_8.0"] = strong_case["auroc_8.0"]
    cases.append(discrete_signal)

    broad_only = (truth80 & ~truth45).astype(np.float64) * 3.0 + 0.15 * rng.normal(size=n)
    cases.append(_case_row("eight_angstrom_only_top10", _top10_blocks(broad_only), truth45, truth80))

    family_pass = 0
    residue_only_sig = 0
    for _ in range(reps):
        t45, t80 = _nested_labels(rng, n)
        any_pass = False
        for _method in range(3):
            called = _top10_blocks(rng.normal(size=n))
            if call_status(fisher_row(called, t80), fisher_row(called, t45)) == "PASS":
                any_pass = True
        family_pass += int(any_pass)

        n_clusters, size = 40, 6
        cluster_label = rng.random(n_clusters) < 0.25
        cluster_score = rng.normal(size=n_clusters)
        residue_truth = np.repeat(cluster_label, size)
        residue_score = np.repeat(cluster_score, size)
        residue_called = _top10_blocks(residue_score, block=n_clusters * size, k=60)
        cluster_called = np.zeros(n_clusters, dtype=bool)
        cluster_called[np.argsort(-cluster_score, kind="mergesort")[:10]] = True
        p_res = fisher_row(residue_called, residue_truth)["p"]
        p_clu = fisher_row(cluster_called, cluster_label)["p"]
        if np.isfinite(p_res) and np.isfinite(p_clu) and p_res < 0.05 <= p_clu:
            residue_only_sig += 1

    return {
        "seed": seed,
        "replicates": reps,
        "cases": cases,
        "null_family_wise_pass_rate": family_pass / reps,
        "clustered_residue_only_significant_rate": residue_only_sig / reps,
        "interpretation": {
            "empty_cohort": "INCONCLUSIVE. The bar is not applied to zero viruses.",
            "null_and_anti": "Independent noise and an anti-aligned score must not be labeled PASS.",
            "planted_signal": "A score that tracks the planted label must be able to reach PASS. This checks the arithmetic, not a biological model.",
            "eight_angstrom_only": "Enrichment at the wide label without the close label is MIXED, not PASS.",
            "family_wise": "Three null top-10 tests, any one of which can PASS, exceed a 0.05 false-pass rate.",
            "clustering": "Residues that share a label inside a patch make a residue-level Fisher p anti-conservative relative to one test per patch.",
        },
    }


def manifest_sha256() -> str:
    import hashlib
    return hashlib.sha256(MANIFEST.read_bytes()).hexdigest()


def write_preregistration_lock() -> dict:
    lock_path = OUT / "preregistration_lock_v4.json"
    digest = manifest_sha256()
    if lock_path.exists():
        lock = json.loads(lock_path.read_text(encoding="utf-8"))
        if lock.get("manifest_sha256") != digest:
            raise RuntimeError("temporal_manifest_v4.json no longer matches the preregistration lock")
        return lock
    lock = {
        "manifest": "temporal_manifest_v4.json",
        "manifest_sha256": digest,
        "manifest_bytes": MANIFEST.stat().st_size,
        "locked_rules_unchanged": [
            "p_pesto_assembly >= 0.50",
            "top 10 outer residues per virus",
            "s_viral = z_esm + z_mpnn_assembly",
            "10.0 A outer-neighbor mean",
            "PASS requires enrichment > 1 at 4.5 A and 8.0 A, recall > 0, and Fisher p < 0.05 at 8.0 A on Cohort 1",
        ],
        "amendment": "verdict_amendment_v4.json",
        "note": "The manifest file is the preregistration. This lock records its bytes. Scoring must refuse to continue if the hash changes.",
    }
    lock_path.write_text(json.dumps(lock, indent=2) + "\n", encoding="utf-8")
    return lock


def write_integrity(result: dict, lock: dict) -> None:
    amendment = {
        "date": "2026-12-14",
        "corrects": "Empty Cohort 1 was labeled FAIL in the first report.",
        "corrected_label": "INCONCLUSIVE",
        "reason": "Zero viruses produce no enrichment, no recall, and no Fisher p. That is absence of a test, not a demonstrated miss.",
        "unchanged": [
            "temporal_manifest_v4.json bytes",
            "0.50 probability cut",
            "top-10 rule",
            "s_viral formula",
            "10.0 A radius",
            "PASS / MIXED / FAIL definitions for a non-empty Cohort 1",
            "Cohorts 2 and 3 cannot change the Cohort 1 verdict",
        ],
        "manifest_sha256": lock["manifest_sha256"],
        "synthetic_seed": result["seed"],
    }
    (OUT / "verdict_amendment_v4.json").write_text(json.dumps(amendment, indent=2) + "\n", encoding="utf-8")
    (OUT / "synthetic_framework_v4.json").write_text(json.dumps(jsonable(result), indent=2) + "\n", encoding="utf-8")

    scores_path = OUT / "v4_scores.json"
    if scores_path.exists():
        scores = json.loads(scores_path.read_text(encoding="utf-8"))
        scores["verdict"] = "INCONCLUSIVE"
        scores["verdict_reason"] = (
            "Cohort 1 has zero viruses, so enrichment, recall, and Fisher p are undefined. "
            "Test B is INCONCLUSIVE. Held-out and dev numbers in this file are unchanged descriptive rescores."
        )
        scores["verdict_amendment"] = "verdict_amendment_v4.json"
        scores_path.write_text(json.dumps(scores, indent=2) + "\n", encoding="utf-8")

    report = OUT / "V4_TESTB_REPORT.md"
    if report.exists():
        text = report.read_text(encoding="utf-8")
        text = text.replace(
            "Test B on that cohort is **FAIL** under the pre-registered otherwise rule.",
            "An empty cohort has no enrichment, recall, or Fisher p, so Test B on that cohort is **INCONCLUSIVE**. The PASS / MIXED / FAIL bar is unchanged for a populated cohort.",
        )
        text = text.replace(
            "| temporal | pooled | 0 | v4_atom_pesto_discrete | 0 | NA | NA | NA | NA | NA | NA | FAIL |",
            "| temporal | pooled | 0 | v4_atom_pesto_discrete | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |",
        )
        text = text.replace(
            "| temporal | pooled | 0 | v4_atom_pesto_top10 | 0 | NA | NA | NA | NA | NA | NA | FAIL |",
            "| temporal | pooled | 0 | v4_atom_pesto_top10 | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |",
        )
        text = text.replace(
            "| temporal | pooled | 0 | v4_atom_viral_patch_top10 | 0 | NA | NA | NA | NA | NA | NA | FAIL |",
            "| temporal | pooled | 0 | v4_atom_viral_patch_top10 | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |",
        )
        text = text.replace("Cohort 1 Test B verdict: **FAIL**", "Cohort 1 Test B verdict: **INCONCLUSIVE**")
        old_reason = (
            "No locked 2023-2026 pair was scored. None of the three pre-registered methods produced "
            "enrichment above 1 at both 4.5 A and 8.0 A with recall above 0 and Fisher p below 0.05 at 8.0 A "
            "on Cohort 1, because that cohort has zero viruses."
        )
        new_reason = (
            "Cohort 1 has zero viruses, so enrichment, recall, and Fisher p are undefined. "
            "This is not evidence that the methods miss receptor sites. "
            "The populated-cohort bar was not relaxed. "
            "Held-out and dev passes are descriptive rescores of pre-2022 structures, including the set that motivated the sign of `s_viral`."
        )
        text = text.replace(old_reason, new_reason)
        report.write_text(text, encoding="utf-8")

    lines = [
        "# Test B integrity audit",
        "",
        "Cohort 1 remains empty. Its label is **INCONCLUSIVE**. The PASS bar was not lowered, and no biological score was refit.",
        "",
        f"Preregistered manifest SHA-256: `{lock['manifest_sha256']}`.",
        "",
        "## What the numbers can and cannot say",
        "",
        "- Cohort 1 has no residues, so precision, recall, enrichment, and Fisher p are undefined. Labeling that state FAIL treats a missing experiment as a negative result.",
        "- Cohorts 2 and 3 are the earlier dev and held-out viruses. Their PDB entries predate the PeSTo checkpoint `i_v4_1_2021-09-07`. A high score there is not a post-2022 temporal test.",
        "- `s_viral = z_esm + z_mpnn_assembly` reverses the conserved tail. That direction was chosen after the held-out v3 diagnostic showed the conserved tail pointing away from the receptor. Cohort 2 is therefore not an independent confirmation of the viral patch.",
        "- The bar accepts a PASS if any one of three methods clears it. Under a null score, that family of tests false-passes more often than 0.05.",
        "- Receptor contacts form patches. A Fisher exact test on residues treats those contacts as independent, so the reported p-values are anti-conservative when neighboring residues share a label.",
        "",
        "## Synthetic framework, non-biological",
        "",
        f"Seed `{result['seed']}`, `{result['replicates']}` null replicates. Labels and scores are numeric arrays. No protein sequence or structure is used.",
        "",
        "| case | status | calls | enrichment 4.5 | enrichment 8.0 | p 8.0 |",
        "|:-----|:-------|------:|---------------:|---------------:|------:|",
    ]
    for case in result["cases"]:
        lines.append(
            f"| {case['case']} | {case['status']} | {case['called']} | "
            f"{fmt(case.get('enrichment_4.5'))} | {fmt(case.get('enrichment_8.0'))} | {fmt(case.get('p_8.0'), 3)} |"
        )
    lines += [
        "",
        f"Null family-wise PASS rate across 3 top-10 tests: **{result['null_family_wise_pass_rate']:.3f}**.",
        f"Draws where a residue-level Fisher p falls below 0.05 while the matching cluster-level p does not: **{result['clustered_residue_only_significant_rate']:.3f}**.",
        "",
        "A planted signal is able to reach PASS, and an anti-aligned score does not. The evaluator can detect a real separation. It has not been shown that separation on a new virus.",
        "",
    ]
    (OUT / "INTEGRITY_AUDIT_v4.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def integrity_main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    if not MANIFEST.exists():
        raise RuntimeError("missing temporal manifest")
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    if manifest.get("scores") is not None:
        raise RuntimeError("manifest scores must stay null")
    if manifest.get("cohort_1_temporal") != []:
        raise RuntimeError("integrity mode refuses to relabel a populated cohort")
    lock = write_preregistration_lock()
    if cohort1_label(0) != "INCONCLUSIVE":
        raise RuntimeError("empty-cohort label drifted")
    result = synthetic_framework()
    write_integrity(result, lock)
    print("verdict INCONCLUSIVE", flush=True)
    print("manifest", lock["manifest_sha256"], flush=True)
    for case in result["cases"]:
        print(f"{case['case']} {case['status']}", flush=True)
    print(
        f"family_wise {result['null_family_wise_pass_rate']:.3f} "
        f"cluster_leak {result['clustered_residue_only_significant_rate']:.3f}",
        flush=True,
    )
    print("WROTE", OUT / "INTEGRITY_AUDIT_v4.md", flush=True)


if __name__ == "__main__":
    import sys
    if "--integrity" in sys.argv:
        integrity_main()
    else:
        main()
