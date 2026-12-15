"""
Phase 3 Gate A re-run (post QC + evaluation fixes).

Fixes vs phase3_run_pilot.py:
- Exact-1022 window slice; strict cache_path(acc, sha)
- ResidualPhenotypeNet over M1 LLR (zero-init residual)
- Within-assay Spearman aggregation (no multi-head pooling)
- Inverse-dataset loss weights; drop random emb0..7
- M1 profile features: esm_llr, wt_lp, mut_lp, site_entropy, alt_rank + physchem
- M1 locked; M2 optional strict has_m2 only
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from transformers import EsmForMaskedLM, EsmTokenizer

ROOT = Path(__file__).resolve().parents[2]
LAYER = ROOT / "data" / "clinmave" / "layer_f_pilot.csv"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
CACHE_DIR = ROOT / "data" / "cache" / "esm650m_v1.2"
REPORTS = ROOT / "reports"
MODEL_ID = "facebook/esm2_t33_650M_UR50D"
WINDOW = 1022
AA20 = list("ACDEFGHIKLMNPQRSTVWY")
AA_INDEX = {a: i for i, a in enumerate(AA20)}
PHENOS = ["abundance", "activity", "binding", "growth", "other"]
SEED = 42
MIN_GENE_N = 50
N_FOLDS = 5
BOOT_B = 2000

HYDRO = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
         "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
         "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
VOLUME = {"A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5, "Q": 143.8, "E": 138.4,
          "G": 60.1, "H": 153.2, "I": 166.7, "L": 166.7, "K": 168.6, "M": 162.9, "F": 189.9,
          "P": 112.7, "S": 89.0, "T": 116.1, "W": 227.8, "Y": 193.6, "V": 140.0}
CHARGE = {"R": 1, "K": 1, "H": 0.5, "D": -1, "E": -1}


def set_seed(s=SEED):
    np.random.seed(s)
    torch.manual_seed(s)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(s)


def seq_sha256(seq: str) -> str:
    return hashlib.sha256(seq.encode()).hexdigest()


def cache_path(acc: str, sha: str) -> Path:
    return CACHE_DIR / f"{acc}_{sha[:12]}.npz"


def window_bounds(L: int, p: int):
    if L <= WINDOW:
        return 1, L + 1, p
    start = max(1, min(p - 511, L - WINDOW + 1))
    return start, start + WINDOW, p - start + 1


def make_tiles(L: int):
    if L <= WINDOW:
        return [(1, L + 1, 1, L)]
    tiles, covered, start = [], 0, 1
    while True:
        end_excl = start + WINDOW
        if end_excl - 1 > L:
            start = max(1, L - WINDOW + 1)
            end_excl = start + WINDOW
        center_lo = start + (WINDOW - 512) // 2
        center_hi = center_lo + 511
        if start == 1:
            keep_lo, keep_hi = 1, min(L, center_hi)
        elif end_excl - 1 >= L:
            keep_lo, keep_hi = max(1, center_lo), L
        else:
            keep_lo, keep_hi = center_lo, center_hi
        keep_lo = max(keep_lo, covered + 1)
        if keep_lo <= keep_hi:
            tiles.append((start, end_excl, keep_lo, min(keep_hi, L)))
            covered = min(keep_hi, L)
        if end_excl - 1 >= L:
            break
        start += 512
    if covered < L:
        start = max(1, L - WINDOW + 1)
        tiles.append((start, start + WINDOW, covered + 1, L))
    return tiles


@torch.inference_mode()
def compute_m1_cache(seq: str, acc: str, sha: str, tokenizer, model, device) -> Path:
    path = cache_path(acc, sha)
    if path.exists():
        z = np.load(path, allow_pickle=True)
        if "wt_aa_logprobs" in z.files and z["wt_aa_logprobs"].shape[0] == len(seq):
            return path
    L = len(seq)
    aa_ids = torch.tensor([tokenizer.convert_tokens_to_ids(aa) for aa in AA20], device=device)
    logprobs = np.full((L, 20), np.nan, dtype=np.float16)
    embed = np.full((L, 1280), np.nan, dtype=np.float16)
    for start, end_excl, keep_lo, keep_hi in make_tiles(L):
        sl = seq[start - 1 : end_excl - 1]  # exact ≤1022
        assert len(sl) <= WINDOW, (len(sl), start, end_excl)
        toks = tokenizer(sl, return_tensors="pt", add_special_tokens=True)
        toks = {k: v.to(device) for k, v in toks.items()}
        out = model(**toks, output_hidden_states=True)
        logits = out.logits[0, 1:-1, :].float()
        h = out.hidden_states[-1][0, 1:-1, :].float()
        lo_loc, hi_loc = keep_lo - start, keep_hi - start + 1
        lp_slice = torch.log_softmax(logits[lo_loc:hi_loc], dim=-1)[:, aa_ids]
        logprobs[keep_lo - 1 : keep_hi] = lp_slice.half().cpu().numpy()
        embed[keep_lo - 1 : keep_hi] = h[lo_loc:hi_loc].half().cpu().numpy()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        path,
        wt_aa_logprobs=logprobs,
        wt_embed=embed,
        cache_meta=np.asarray(
            json.dumps({"model_id": MODEL_ID, "precision": "fp16", "window_len": WINDOW, "seq_sha256": sha})
        ),
    )
    return path


class ResidualPhenotypeNet(nn.Module):
    def __init__(self, n_in: int, n_pheno: int = 5, hidden: int = 32, dropout: float = 0.35):
        super().__init__()
        self.trunk = nn.Sequential(
            nn.Linear(n_in, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
            nn.Dropout(dropout),
        )
        self.res_heads = nn.ModuleList([nn.Linear(hidden, 1) for _ in range(n_pheno)])
        self.llr_log_alpha = nn.Parameter(torch.zeros(n_pheno))
        self.llr_beta = nn.Parameter(torch.zeros(n_pheno))
        self.aux = nn.Linear(hidden, 3)
        for h in self.res_heads:
            nn.init.zeros_(h.weight)
            nn.init.zeros_(h.bias)

    def forward(self, x, llr_raw: torch.Tensor, pheno_idx: torch.Tensor):
        z = self.trunk(x)
        res_all = torch.cat([h(z) for h in self.res_heads], dim=1)
        res = res_all.gather(1, pheno_idx.view(-1, 1)).squeeze(1)
        alpha = torch.nn.functional.softplus(self.llr_log_alpha[pheno_idx])
        beta = self.llr_beta[pheno_idx]
        pred = alpha * llr_raw + beta + res
        return pred, self.aux(z), z


def spearman_safe(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10:
        return np.nan
    if np.unique(a[m]).size < 2 or np.unique(b[m]).size < 2:
        return np.nan
    return float(spearmanr(a[m], b[m]).correlation)


def evaluate_within_assay_and_gene(data: pd.DataFrame):
    assay_rows = []
    for (gene, did, pheno), g in data.groupby(["gene", "dataset_id", "assay_phenotype"]):
        if len(g) < 30:
            continue
        rf = spearman_safe(g["pred_df"], g["delta_f"])
        rz = spearman_safe(g["esm_zs_score"], g["delta_f"])
        assay_rows.append(
            {
                "gene": gene,
                "dataset_id": did,
                "assay_phenotype": pheno,
                "homology_cluster_id": g["homology_cluster_id"].iloc[0],
                "n": len(g),
                "rho_func": rf,
                "rho_esm_zs": rz,
                "delta_rho": (rf - rz) if np.isfinite(rf) and np.isfinite(rz) else np.nan,
            }
        )
    assay_df = pd.DataFrame(assay_rows)
    if len(assay_df) == 0:
        return assay_df, pd.DataFrame()
    gene_df = (
        assay_df.groupby(["gene", "homology_cluster_id"], as_index=False)
        .agg(
            n_assays=("dataset_id", "count"),
            n_total=("n", "sum"),
            rho_func=("rho_func", "mean"),
            rho_esm_zs=("rho_esm_zs", "mean"),
            delta_rho=("delta_rho", "mean"),
        )
    )
    return assay_df, gene_df


def gate_a_bootstrap(gene_df: pd.DataFrame, B=BOOT_B, seed=SEED):
    gene_deltas = {}
    gene_clusters = {}
    for _, r in gene_df.iterrows():
        if np.isfinite(r["delta_rho"]):
            gene_deltas[r["gene"]] = float(r["delta_rho"])
            gene_clusters[r["gene"]] = str(r["homology_cluster_id"])
    clust_genes = defaultdict(list)
    for g, c in gene_clusters.items():
        clust_genes[c].append(g)
    clusters = list(clust_genes.keys())
    if not clusters:
        return np.nan, (np.nan, np.nan), np.nan
    rng = np.random.default_rng(seed)
    means = []
    for _ in range(B):
        sample = rng.choice(clusters, size=len(clusters), replace=True)
        vals = [gene_deltas[g] for c in sample for g in clust_genes[c]]
        means.append(np.mean(vals))
    means = np.asarray(means)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return float(np.mean(means)), (float(lo), float(hi)), float((means > 0).mean())


def active_pheno_mask(train_df: pd.DataFrame) -> dict[str, bool]:
    out = {}
    for p in PHENOS:
        n_clust = train_df.loc[train_df["assay_phenotype"] == p, "homology_cluster_id"].nunique()
        out[p] = n_clust >= 3
    out["other"] = True
    return out


def remap_pheno(pheno: str, active: dict[str, bool]) -> str:
    return pheno if active.get(pheno, False) else "other"


def attach_m1_features(df: pd.DataFrame, gene_map: dict) -> pd.DataFrame:
    out = df.copy()
    caches = {}
    for gene in out["gene"].unique():
        seq = gene_map[gene]["seq"]
        acc = gene_map[gene]["acc"]
        sha = seq_sha256(seq)
        path = cache_path(acc, sha)
        if not path.exists():
            raise FileNotFoundError(path)
        caches[gene] = np.load(path, allow_pickle=True)

    n = len(out)
    esm_llr = np.full(n, np.nan, np.float32)
    wt_lp = np.full(n, np.nan, np.float32)
    mut_lp = np.full(n, np.nan, np.float32)
    entropy = np.full(n, np.nan, np.float32)
    alt_rank = np.full(n, np.nan, np.float32)
    d_hydro = np.full(n, np.nan, np.float32)
    d_vol = np.full(n, np.nan, np.float32)
    d_charge = np.full(n, np.nan, np.float32)
    glypro = np.zeros(n, np.float32)
    cys = np.zeros(n, np.float32)

    genes = out["gene"].to_numpy()
    pos = out["pos"].astype(int).to_numpy()
    ref = out["ref"].astype(str).to_numpy()
    alt = out["alt"].astype(str).to_numpy()

    for i in range(n):
        z = caches[genes[i]]
        p = int(pos[i])
        wt, a = ref[i], alt[i]
        if wt not in AA_INDEX or a not in AA_INDEX:
            continue
        lp = z["wt_aa_logprobs"][p - 1].astype(np.float32)
        if not np.isfinite(lp).all():
            continue
        wi, ai = AA_INDEX[wt], AA_INDEX[a]
        wt_lp[i] = lp[wi]
        mut_lp[i] = lp[ai]
        esm_llr[i] = lp[ai] - lp[wi]
        # Shannon entropy of AA dist
        p_aa = np.exp(lp - lp.max())
        p_aa = p_aa / p_aa.sum()
        entropy[i] = float(-(p_aa * np.log(p_aa + 1e-12)).sum())
        # rank of alt among 20 (1=best)
        order = np.argsort(-lp)
        alt_rank[i] = float(np.where(order == ai)[0][0] + 1)
        d_hydro[i] = HYDRO.get(a, 0) - HYDRO.get(wt, 0)
        d_vol[i] = VOLUME.get(a, 0) - VOLUME.get(wt, 0)
        d_charge[i] = CHARGE.get(a, 0) - CHARGE.get(wt, 0)
        glypro[i] = float(("G" in (wt, a)) or ("P" in (wt, a)))
        cys[i] = float(("C" in (wt, a)))

    out["esm_llr"] = esm_llr
    out["wt_lp"] = wt_lp
    out["mut_lp"] = mut_lp
    out["site_entropy"] = entropy
    out["alt_rank"] = alt_rank
    out["d_hydro"] = d_hydro
    out["d_vol"] = d_vol
    out["d_charge"] = d_charge
    out["glypro"] = glypro
    out["cys"] = cys
    out["esm_zs_score"] = esm_llr
    return out


FEAT_COLS = [
    "wt_lp", "mut_lp", "site_entropy", "alt_rank",
    "d_hydro", "d_vol", "d_charge", "glypro", "cys",
]


def pairwise_rank_loss(pred, target, dataset_ids, weights, margin=0.1, max_pairs=1024, rng=None):
    if rng is None:
        rng = np.random.default_rng(SEED)
    loss = pred.new_zeros(())
    n_pairs = 0
    ds = dataset_ids.detach().cpu().numpy()
    for d in np.unique(ds):
        idx = np.where(ds == d)[0]
        if len(idx) < 2:
            continue
        n = min(len(idx) * 2, max_pairs // 8 + 8)
        i1 = rng.choice(idx, size=n, replace=True)
        i2 = rng.choice(idx, size=n, replace=True)
        t1, t2 = target[i1], target[i2]
        p1, p2 = pred[i1], pred[i2]
        w = 0.5 * (weights[i1] + weights[i2])
        mask = t1 != t2
        if mask.sum() == 0:
            continue
        s = torch.sign(t1 - t2)
        hinge = torch.relu(margin - s * (p1 - p2))
        loss = loss + (hinge[mask] * w[mask]).sum() / (w[mask].sum() + 1e-8)
        n_pairs += 1
    if n_pairs == 0:
        return pred.new_zeros(())
    return loss / n_pairs


def train_fold(model, opt, X, llr, y, pheno, ds_ids, cls, row_w, epochs=40, batch=512, seed=SEED):
    device = next(model.parameters()).device
    n = len(y)
    ds_uniq = {d: i for i, d in enumerate(sorted(set(ds_ids.tolist())))}
    ds_int = np.array([ds_uniq[d] for d in ds_ids], dtype=np.int64)
    cls_map = {"lof": 0, "gof": 1, "normal": 2}
    y_cls = np.array([cls_map.get(c, -1) for c in cls], dtype=np.int64)
    rng = np.random.default_rng(seed)

    model.train()
    for ep in range(epochs):
        perm = rng.permutation(n)
        for start in range(0, n, batch):
            ix = perm[start : start + batch]
            xb = torch.tensor(X[ix], dtype=torch.float32, device=device)
            lb = torch.tensor(llr[ix], dtype=torch.float32, device=device)
            yb = torch.tensor(y[ix], dtype=torch.float32, device=device)
            pb = torch.tensor(pheno[ix], dtype=torch.long, device=device)
            db = torch.tensor(ds_int[ix], dtype=torch.long, device=device)
            cb = torch.tensor(y_cls[ix], dtype=torch.long, device=device)
            wb = torch.tensor(row_w[ix], dtype=torch.float32, device=device)
            opt.zero_grad()
            pred, aux, _ = model(xb, lb, pb)
            huber = torch.nn.functional.huber_loss(pred, yb, delta=1.0, reduction="none")
            huber = (huber * wb).sum() / (wb.sum() + 1e-8)
            rank = pairwise_rank_loss(pred, yb, db, wb, rng=rng)
            mask = cb >= 0
            ce = (
                torch.nn.functional.cross_entropy(aux[mask], cb[mask], reduction="mean")
                if mask.any()
                else pred.new_zeros(())
            )
            loss = huber + 0.25 * rank + 0.15 * ce
            loss.backward()
            opt.step()
    return model


@torch.inference_mode()
def predict(model, X, llr, pheno, batch=1024):
    device = next(model.parameters()).device
    model.eval()
    outs = []
    for start in range(0, len(X), batch):
        xb = torch.tensor(X[start : start + batch], dtype=torch.float32, device=device)
        lb = torch.tensor(llr[start : start + batch], dtype=torch.float32, device=device)
        pb = torch.tensor(pheno[start : start + batch], dtype=torch.long, device=device)
        pred, _, _ = model(xb, lb, pb)
        outs.append(pred.cpu().numpy())
    return np.concatenate(outs)


def run_cv(df: pd.DataFrame, tag: str):
    data = df[
        (df["qc_pass"] == True)  # noqa: E712
        & df["delta_f"].notna()
        & df["esm_llr"].notna()
        & (df["alt"].astype(str) != "*")
    ].copy()
    vc = data["gene"].value_counts()
    data = data[data["gene"].isin(set(vc[vc >= MIN_GENE_N].index))].copy()
    print(f"[{tag}] rows={len(data)} genes={data['gene'].nunique()} clusters={data['homology_cluster_id'].nunique()}")

    # Cluster-level fold assignment
    clusters = data[["homology_cluster_id"]].drop_duplicates().reset_index(drop=True)
    # pad if few clusters
    n_splits = min(N_FOLDS, max(2, clusters["homology_cluster_id"].nunique()))
    gkf = GroupKFold(n_splits=n_splits)
    # dummy X/y for GroupKFold on cluster table
    clust_ids = clusters["homology_cluster_id"].astype(str).to_numpy()
    fold_of = {}
    for fi, (_, te) in enumerate(gkf.split(clusters, groups=clust_ids)):
        for c in clusters.iloc[te]["homology_cluster_id"].astype(str):
            fold_of[c] = fi

    data["_fold"] = data["homology_cluster_id"].astype(str).map(fold_of)
    oof = np.full(len(data), np.nan, dtype=np.float64)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    for fi in range(n_splits):
        tr = np.where(data["_fold"].to_numpy() != fi)[0]
        te = np.where(data["_fold"].to_numpy() == fi)[0]
        if len(tr) < 100 or len(te) < 30:
            print(f"  fold {fi}: skip (tr={len(tr)} te={len(te)})")
            continue
        train_df = data.iloc[tr]
        active = active_pheno_mask(train_df)
        pheno_tr = np.array([PHENOS.index(remap_pheno(p, active)) for p in train_df["assay_phenotype"]], dtype=np.int64)
        pheno_te = np.array([PHENOS.index(remap_pheno(p, active)) for p in data.iloc[te]["assay_phenotype"]], dtype=np.int64)

        Xtr = train_df[FEAT_COLS].to_numpy(np.float32)
        Xte = data.iloc[te][FEAT_COLS].to_numpy(np.float32)
        ytr = train_df["delta_f"].to_numpy(np.float32)
        yte = data.iloc[te]["delta_f"].to_numpy(np.float32)
        llr_tr = train_df["esm_llr"].to_numpy(np.float32)
        llr_te = data.iloc[te]["esm_llr"].to_numpy(np.float32)
        mtr = np.isfinite(Xtr).all(1) & np.isfinite(ytr) & np.isfinite(llr_tr)
        mte = np.isfinite(Xte).all(1) & np.isfinite(yte) & np.isfinite(llr_te)

        scaler = StandardScaler()
        Xtr_s = scaler.fit_transform(Xtr[mtr])
        Xte_s = scaler.transform(Xte[mte])
        # standardize LLR with train stats (residual path)
        llr_mu, llr_sd = float(llr_tr[mtr].mean()), float(llr_tr[mtr].std() + 1e-6)
        llr_tr_s = (llr_tr[mtr] - llr_mu) / llr_sd
        llr_te_s = (llr_te[mte] - llr_mu) / llr_sd

        # inverse dataset size weights
        ds = train_df["dataset_id"].to_numpy()[mtr]
        counts = pd.Series(ds).value_counts().to_dict()
        row_w = np.array([1.0 / counts[d] for d in ds], dtype=np.float32)
        row_w = row_w * (len(row_w) / row_w.sum())

        model = ResidualPhenotypeNet(n_in=Xtr_s.shape[1]).to(device)
        opt = torch.optim.AdamW(model.parameters(), lr=8e-4, weight_decay=1e-2)
        train_fold(
            model, opt, Xtr_s, llr_tr_s, ytr[mtr], pheno_tr[mtr],
            ds, train_df["func_class"].to_numpy()[mtr], row_w,
            epochs=40, seed=SEED + fi,
        )
        pred = predict(model, Xte_s, llr_te_s, pheno_te[mte])
        te_arr = te[mte]
        oof[te_arr] = pred
        print(f"  fold {fi}: train={mtr.sum()} test={mte.sum()} rho={spearman_safe(pred, yte[mte]):.3f}")

    data = data.copy()
    data["pred_df"] = oof
    assay_df, gene_df = evaluate_within_assay_and_gene(data)
    mean_delta = float(np.nanmean(gene_df["delta_rho"])) if len(gene_df) else float("nan")
    frac_win = float(np.nanmean(gene_df["delta_rho"] > 0)) if len(gene_df) else float("nan")
    boot_mean, (lo, hi), p_pos = gate_a_bootstrap(gene_df)
    gate = {
        "tag": tag,
        "n_genes": int(gene_df["gene"].nunique()) if len(gene_df) else 0,
        "n_clusters": int(data["homology_cluster_id"].nunique()),
        "n_rows": int(len(data)),
        "n_assays": int(len(assay_df)),
        "mean_delta_rho": mean_delta,
        "frac_func_gt_zs": frac_win,
        "boot_mean_delta_rho": boot_mean,
        "boot_ci_lo": lo,
        "boot_ci_hi": hi,
        "boot_p_delta_gt_0": p_pos,
        "gate_a_1_mean_ge_0.03": bool(mean_delta >= 0.03) if np.isfinite(mean_delta) else False,
        "gate_a_2_frac_ge_0.60": bool(frac_win >= 0.60) if np.isfinite(frac_win) else False,
        "gate_a_3_ci_lo_gt_0": bool(lo > 0.0) if np.isfinite(lo) else False,
    }
    gate["gate_a_pass"] = all(
        [gate["gate_a_1_mean_ge_0.03"], gate["gate_a_2_frac_ge_0.60"], gate["gate_a_3_ci_lo_gt_0"]]
    )
    print(
        f"[{tag}] Gate A: meanΔρ={mean_delta:.4f} frac={frac_win:.3f} "
        f"CI=[{lo:.4f},{hi:.4f}] PASS={gate['gate_a_pass']}"
    )
    return data, assay_df, gene_df, gate


def ensure_uniprot(genes: list[str], gene_map: dict) -> dict:
    """Fetch missing UniProt sequences for expand genes."""
    import requests

    missing = [g for g in genes if g not in gene_map]
    if not missing:
        return gene_map
    print(f"Fetching UniProt for {missing}")
    # try gene search
    for g in missing:
        try:
            url = (
                "https://rest.uniprot.org/uniprotkb/search"
                f"?query=gene_exact:{g}+AND+organism_id:9606+AND+reviewed:true&format=json&size=1"
            )
            r = requests.get(url, timeout=60)
            r.raise_for_status()
            results = r.json().get("results", [])
            if not results:
                url = (
                    "https://rest.uniprot.org/uniprotkb/search"
                    f"?query=gene:{g}+AND+organism_id:9606+AND+reviewed:true&format=json&size=1"
                )
                r = requests.get(url, timeout=60)
                r.raise_for_status()
                results = r.json().get("results", [])
            if not results:
                print(f"  no UniProt for {g}")
                continue
            acc = results[0]["primaryAccession"]
            fr = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=60)
            fr.raise_for_status()
            seq = "".join(l.strip() for l in fr.text.splitlines() if not l.startswith(">"))
            gene_map[g] = {"acc": acc, "seq": seq}
            print(f"  {g}: {acc} L={len(seq)}")
            time.sleep(0.1)
        except Exception as e:
            print(f"  {g}: fail {e}")
    GENE_MAP.write_text(json.dumps(gene_map), encoding="utf-8")
    return gene_map


def main():
    set_seed()
    REPORTS.mkdir(parents=True, exist_ok=True)
    print("=== Phase 3v2 Gate A (clean QC + residual M1) ===")
    layer = pd.read_csv(LAYER)
    layer["qc_pass"] = layer["qc_pass"].astype(str).str.lower().isin(["true", "1", "yes"])
    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    genes = sorted(layer["gene"].unique())
    gene_map = ensure_uniprot(genes, gene_map)
    layer = layer[layer["gene"].isin(gene_map.keys())].copy()
    layer["seq_sha256"] = layer["gene"].map(lambda g: seq_sha256(gene_map[g]["seq"]))
    layer["L"] = layer["gene"].map(lambda g: len(gene_map[g]["seq"]))
    layer["uniprot"] = layer["gene"].map(lambda g: gene_map[g]["acc"])

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}")
    print("M1 caches...")
    tokenizer = EsmTokenizer.from_pretrained(MODEL_ID)
    model = EsmForMaskedLM.from_pretrained(MODEL_ID, torch_dtype=torch.float16)
    model.eval().to(device)
    for gene in sorted(layer["gene"].unique()):
        seq = gene_map[gene]["seq"]
        acc = gene_map[gene]["acc"]
        sha = seq_sha256(seq)
        t0 = time.perf_counter()
        path = compute_m1_cache(seq, acc, sha, tokenizer, model, device)
        print(f"  {gene}: {path.name} ({time.perf_counter()-t0:.1f}s)")

    print("Attach M1 features...")
    df = attach_m1_features(layer, gene_map)
    data, assay_df, gene_df, gate = run_cv(df, tag="M1_residual_v2")
    assay_df.to_csv(REPORTS / "phase3v2_assay_spearman.csv", index=False)
    gene_df.to_csv(REPORTS / "phase3v2_gene_spearman.csv", index=False)
    pd.DataFrame([gate]).to_csv(REPORTS / "phase3v2_gate_a.csv", index=False)

    lines = [
        "# Phase 3v2 Summary — Clean QC + Residual M1 Gate A",
        "",
        f"**Gate A PASS:** **{gate['gate_a_pass']}**",
        f"- N_genes={gate['n_genes']}, N_clusters={gate['n_clusters']}, N_assays={gate['n_assays']}",
        f"- Mean Δρ={gate['mean_delta_rho']:.4f} (need ≥0.030)",
        f"- Frac func>ZS={gate['frac_func_gt_zs']:.3f} (need ≥0.60)",
        f"- Boot CI=[{gate['boot_ci_lo']:.4f}, {gate['boot_ci_hi']:.4f}]",
        "",
        "## Per-gene (within-assay mean Spearman)",
        "",
        "| gene | n_assays | n | ρ_func | ρ_ZS | Δρ |",
        "|------|---------:|--:|-------:|-----:|---:|",
    ]
    for _, r in gene_df.sort_values("delta_rho", ascending=False).iterrows():
        lines.append(
            f"| {r['gene']} | {r['n_assays']} | {r['n_total']} | {r['rho_func']:.3f} | {r['rho_esm_zs']:.3f} | {r['delta_rho']:.3f} |"
        )
    (REPORTS / "PHASE3V2_SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {REPORTS / 'PHASE3V2_SUMMARY.md'}")
    print("=== Phase 3v2 complete ===")


if __name__ == "__main__":
    main()
