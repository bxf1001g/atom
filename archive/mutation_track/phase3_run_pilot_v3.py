"""
Phase 3v3 — AFDB 3D geometry + burial×physchem interactions + Gate A.

Same clean Layer F + homology folds as v2.
Models (same folds):
  A) ResidualPhenotypeNet (MLP residual over M1 LLR)
  B) Ridge residual (delta_f ~ LLR + features)
Primary Gate A = all genes n≥50.
Secondary: positive-ZS slice; n≥1000 slice.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from transformers import EsmForMaskedLM, EsmTokenizer

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.fetch_afdb_features import (  # noqa: E402
    afdb_cache_path,
    build_afdb_cache_for_protein,
    load_afdb_arrays,
    seq_sha256,
)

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

SEQ_FEATS = [
    "wt_lp", "mut_lp", "site_entropy", "alt_rank",
    "d_hydro", "d_vol", "d_charge", "glypro", "cys",
]
AF_FEATS = ["plddt", "plddt_win11", "rsa", "cn8", "cn12", "lr_cn12", "has_af"]
IX_FEATS = [
    "burial_x_d_hydro",
    "burial_x_abs_d_vol",
    "burial_x_abs_d_charge",
    "plddt_x_glypro",
]
FEAT_COLS = SEQ_FEATS + AF_FEATS + IX_FEATS


def set_seed(s=SEED):
    np.random.seed(s)
    torch.manual_seed(s)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(s)


def cache_path(acc: str, sha: str) -> Path:
    return CACHE_DIR / f"{acc}_{sha[:12]}.npz"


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
def compute_m1_cache(seq, acc, sha, tokenizer, model, device) -> Path:
    path = cache_path(acc, sha)
    if path.exists():
        z = np.load(path, allow_pickle=True)
        if "wt_aa_logprobs" in z.files and z["wt_aa_logprobs"].shape[0] == len(seq):
            return path
    L = len(seq)
    aa_ids = torch.tensor([tokenizer.convert_tokens_to_ids(aa) for aa in AA20], device=device)
    logprobs = np.full((L, 20), np.nan, np.float16)
    embed = np.full((L, 1280), np.nan, np.float16)
    for start, end_excl, keep_lo, keep_hi in make_tiles(L):
        sl = seq[start - 1 : end_excl - 1]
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
    np.savez_compressed(path, wt_aa_logprobs=logprobs, wt_embed=embed)
    return path


class ResidualPhenotypeNet(nn.Module):
    def __init__(self, n_in: int, n_pheno: int = 5, hidden: int = 48, dropout: float = 0.35):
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

    def forward(self, x, llr_raw, pheno_idx):
        z = self.trunk(x)
        res = torch.cat([h(z) for h in self.res_heads], dim=1).gather(1, pheno_idx.view(-1, 1)).squeeze(1)
        alpha = torch.nn.functional.softplus(self.llr_log_alpha[pheno_idx])
        beta = self.llr_beta[pheno_idx]
        return alpha * llr_raw + beta + res, self.aux(z), z


def spearman_safe(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10 or np.unique(a[m]).size < 2 or np.unique(b[m]).size < 2:
        return np.nan
    return float(spearmanr(a[m], b[m]).correlation)


def evaluate_within_assay_and_gene(data: pd.DataFrame):
    rows = []
    for (gene, did, pheno), g in data.groupby(["gene", "dataset_id", "assay_phenotype"]):
        if len(g) < 30:
            continue
        rf = spearman_safe(g["pred_df"], g["delta_f"])
        rz = spearman_safe(g["esm_zs_score"], g["delta_f"])
        rows.append(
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
    assay_df = pd.DataFrame(rows)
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


def gate_metrics(gene_df: pd.DataFrame, tag: str, B=BOOT_B, seed=SEED):
    if len(gene_df) == 0:
        return {"tag": tag, "n_genes": 0, "gate_a_pass": False}
    mean_delta = float(np.nanmean(gene_df["delta_rho"]))
    frac = float(np.nanmean(gene_df["delta_rho"] > 0))
    gene_deltas = {r.gene: float(r.delta_rho) for r in gene_df.itertuples() if np.isfinite(r.delta_rho)}
    gene_clusters = {r.gene: str(r.homology_cluster_id) for r in gene_df.itertuples() if np.isfinite(r.delta_rho)}
    clust_genes = defaultdict(list)
    for g, c in gene_clusters.items():
        clust_genes[c].append(g)
    clusters = list(clust_genes.keys())
    rng = np.random.default_rng(seed)
    means = []
    for _ in range(B):
        sample = rng.choice(clusters, size=len(clusters), replace=True)
        vals = [gene_deltas[g] for c in sample for g in clust_genes[c]]
        means.append(np.mean(vals))
    means = np.asarray(means)
    lo, hi = np.percentile(means, [2.5, 97.5])
    gate = {
        "tag": tag,
        "n_genes": int(gene_df["gene"].nunique()),
        "n_clusters": int(gene_df["homology_cluster_id"].nunique()),
        "mean_delta_rho": mean_delta,
        "frac_func_gt_zs": frac,
        "boot_ci_lo": float(lo),
        "boot_ci_hi": float(hi),
        "gate_a_1": mean_delta >= 0.03,
        "gate_a_2": frac >= 0.60,
        "gate_a_3": lo > 0.0,
    }
    gate["gate_a_pass"] = bool(gate["gate_a_1"] and gate["gate_a_2"] and gate["gate_a_3"])
    return gate


def active_pheno_mask(train_df):
    out = {p: train_df.loc[train_df["assay_phenotype"] == p, "homology_cluster_id"].nunique() >= 3 for p in PHENOS}
    out["other"] = True
    return out


def remap_pheno(p, active):
    return p if active.get(p, False) else "other"


def attach_features(df: pd.DataFrame, gene_map: dict) -> pd.DataFrame:
    out = df.copy()
    esm_caches, af_caches = {}, {}
    for gene in out["gene"].unique():
        seq = gene_map[gene]["seq"]
        acc = gene_map[gene]["acc"]
        sha = seq_sha256(seq)
        esm_caches[gene] = np.load(cache_path(acc, sha), allow_pickle=True)
        af = load_afdb_arrays(acc, sha)
        if af is None:
            build_afdb_cache_for_protein(acc, seq)
            af = load_afdb_arrays(acc, sha)
        af_caches[gene] = af

    n = len(out)
    cols = {c: np.full(n, np.nan, np.float32) for c in SEQ_FEATS + AF_FEATS + IX_FEATS + ["burial", "esm_llr"]}
    genes = out["gene"].to_numpy()
    pos = out["pos"].astype(int).to_numpy()
    ref = out["ref"].astype(str).to_numpy()
    alt = out["alt"].astype(str).to_numpy()

    for i in range(n):
        g = genes[i]
        p = int(pos[i])
        wt, a = ref[i], alt[i]
        if wt not in AA_INDEX or a not in AA_INDEX:
            continue
        lp = esm_caches[g]["wt_aa_logprobs"][p - 1].astype(np.float32)
        if not np.isfinite(lp).all():
            continue
        wi, ai = AA_INDEX[wt], AA_INDEX[a]
        cols["wt_lp"][i] = lp[wi]
        cols["mut_lp"][i] = lp[ai]
        cols["esm_llr"][i] = lp[ai] - lp[wi]
        paa = np.exp(lp - lp.max())
        paa = paa / paa.sum()
        cols["site_entropy"][i] = float(-(paa * np.log(paa + 1e-12)).sum())
        order = np.argsort(-lp)
        cols["alt_rank"][i] = float(np.where(order == ai)[0][0] + 1)
        d_h = HYDRO.get(a, 0) - HYDRO.get(wt, 0)
        d_v = VOLUME.get(a, 0) - VOLUME.get(wt, 0)
        d_c = CHARGE.get(a, 0) - CHARGE.get(wt, 0)
        gp = float(("G" in (wt, a)) or ("P" in (wt, a)))
        cols["d_hydro"][i] = d_h
        cols["d_vol"][i] = d_v
        cols["d_charge"][i] = d_c
        cols["glypro"][i] = gp
        cols["cys"][i] = float("C" in (wt, a))

        af = af_caches[g]
        has = False
        burial = np.nan
        if af is not None and 0 <= p - 1 < len(af["plddt"]):
            for k in ("plddt", "plddt_win11", "rsa", "cn8", "cn12", "lr_cn12"):
                cols[k][i] = float(af[k][p - 1]) if np.isfinite(af[k][p - 1]) else np.nan
            burial = float(af["burial"][p - 1]) if np.isfinite(af["burial"][p - 1]) else np.nan
            has = bool(np.isfinite(cols["plddt"][i]))
        cols["has_af"][i] = 1.0 if has else 0.0
        cols["burial"][i] = burial
        if np.isfinite(burial):
            cols["burial_x_d_hydro"][i] = burial * d_h
            cols["burial_x_abs_d_vol"][i] = burial * abs(d_v)
            cols["burial_x_abs_d_charge"][i] = burial * abs(d_c)
        if np.isfinite(cols["plddt"][i]):
            cols["plddt_x_glypro"][i] = cols["plddt"][i] * gp

    for k, v in cols.items():
        out[k] = v
    out["esm_zs_score"] = out["esm_llr"]
    return out


def pairwise_rank_loss(pred, target, dataset_ids, weights, margin=0.1, max_pairs=1024, rng=None):
    rng = rng or np.random.default_rng(SEED)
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
    return loss / max(n_pairs, 1)


def train_mlp(model, opt, X, llr, y, pheno, ds_ids, cls, row_w, epochs=40, batch=512, seed=SEED):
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
            ce = torch.nn.functional.cross_entropy(aux[mask], cb[mask]) if mask.any() else pred.new_zeros(())
            (huber + 0.25 * rank + 0.15 * ce).backward()
            opt.step()


@torch.inference_mode()
def predict_mlp(model, X, llr, pheno, batch=1024):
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


def impute_train_median(Xtr, Xte):
    med = np.nanmedian(Xtr, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    Xtr2 = Xtr.copy()
    Xte2 = Xte.copy()
    inds = np.where(~np.isfinite(Xtr2))
    Xtr2[inds] = np.take(med, inds[1])
    inds = np.where(~np.isfinite(Xte2))
    Xte2[inds] = np.take(med, inds[1])
    return Xtr2, Xte2, med


def run_cv(df: pd.DataFrame, model_kind: str):
    data = df[
        (df["qc_pass"] == True)  # noqa: E712
        & df["delta_f"].notna()
        & df["esm_llr"].notna()
        & (df["alt"].astype(str) != "*")
    ].copy()
    vc = data["gene"].value_counts()
    data = data[data["gene"].isin(set(vc[vc >= MIN_GENE_N].index))].copy()
    print(f"[{model_kind}] rows={len(data)} genes={data.gene.nunique()} clusters={data.homology_cluster_id.nunique()}")

    clusters = data[["homology_cluster_id"]].drop_duplicates().reset_index(drop=True)
    n_splits = min(N_FOLDS, max(2, clusters["homology_cluster_id"].nunique()))
    gkf = GroupKFold(n_splits=n_splits)
    clust_ids = clusters["homology_cluster_id"].astype(str).to_numpy()
    fold_of = {}
    for fi, (_, te) in enumerate(gkf.split(clusters, groups=clust_ids)):
        for c in clusters.iloc[te]["homology_cluster_id"].astype(str):
            fold_of[c] = fi
    data["_fold"] = data["homology_cluster_id"].astype(str).map(fold_of)
    oof = np.full(len(data), np.nan)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    ridge_coefs = []

    for fi in range(n_splits):
        tr = np.where(data["_fold"].to_numpy() != fi)[0]
        te = np.where(data["_fold"].to_numpy() == fi)[0]
        if len(tr) < 100 or len(te) < 30:
            continue
        train_df = data.iloc[tr]
        active = active_pheno_mask(train_df)
        pheno_tr = np.array([PHENOS.index(remap_pheno(p, active)) for p in train_df["assay_phenotype"]], np.int64)
        pheno_te = np.array([PHENOS.index(remap_pheno(p, active)) for p in data.iloc[te]["assay_phenotype"]], np.int64)

        Xtr = train_df[FEAT_COLS].to_numpy(np.float32)
        Xte = data.iloc[te][FEAT_COLS].to_numpy(np.float32)
        ytr = train_df["delta_f"].to_numpy(np.float32)
        yte = data.iloc[te]["delta_f"].to_numpy(np.float32)
        llr_tr = train_df["esm_llr"].to_numpy(np.float32)
        llr_te = data.iloc[te]["esm_llr"].to_numpy(np.float32)
        mtr = np.isfinite(llr_tr) & np.isfinite(ytr)
        mte = np.isfinite(llr_te) & np.isfinite(yte)
        Xtr, Xte, _ = impute_train_median(Xtr[mtr], Xte[mte])
        ytr, yte = ytr[mtr], yte[mte]
        llr_tr, llr_te = llr_tr[mtr], llr_te[mte]
        pheno_tr, pheno_te = pheno_tr[mtr], pheno_te[mte]

        scaler = StandardScaler()
        Xtr_s = scaler.fit_transform(Xtr)
        Xte_s = scaler.transform(Xte)
        llr_mu, llr_sd = float(llr_tr.mean()), float(llr_tr.std() + 1e-6)
        llr_tr_s = (llr_tr - llr_mu) / llr_sd
        llr_te_s = (llr_te - llr_mu) / llr_sd

        ds = train_df["dataset_id"].to_numpy()[mtr]
        counts = pd.Series(ds).value_counts().to_dict()
        # inverse cluster weight
        cl = train_df["homology_cluster_id"].to_numpy()[mtr]
        cl_counts = pd.Series(cl).value_counts().to_dict()
        row_w = np.array([1.0 / cl_counts[c] for c in cl], np.float32)
        row_w = row_w * (len(row_w) / row_w.sum())

        if model_kind == "mlp":
            model = ResidualPhenotypeNet(n_in=Xtr_s.shape[1]).to(device)
            opt = torch.optim.AdamW(model.parameters(), lr=8e-4, weight_decay=1e-2)
            train_mlp(
                model, opt, Xtr_s, llr_tr_s, ytr, pheno_tr, ds,
                train_df["func_class"].to_numpy()[mtr], row_w, epochs=40, seed=SEED + fi,
            )
            pred = predict_mlp(model, Xte_s, llr_te_s, pheno_te)
        else:
            # Ridge residual: predict delta_f from [llr_s, feats]; strong L2
            Xr = np.concatenate([llr_tr_s.reshape(-1, 1), Xtr_s], axis=1)
            Xe = np.concatenate([llr_te_s.reshape(-1, 1), Xte_s], axis=1)
            ridge = Ridge(alpha=10.0, random_state=SEED)
            ridge.fit(Xr, ytr, sample_weight=row_w)
            pred = ridge.predict(Xe)
            ridge_coefs.append(ridge.coef_)

        te_arr = te[mte]
        oof[te_arr] = pred
        print(f"  fold {fi}: train={len(ytr)} test={len(yte)} rho={spearman_safe(pred, yte):.3f}")

    data = data.copy()
    data["pred_df"] = oof
    assay_df, gene_df = evaluate_within_assay_and_gene(data)
    primary = gate_metrics(gene_df, f"{model_kind}_all")
    pos = gene_df[gene_df["rho_esm_zs"] > 0]
    big = gene_df[gene_df["n_total"] >= 1000]
    gates = [
        primary,
        gate_metrics(pos, f"{model_kind}_posZS"),
        gate_metrics(big, f"{model_kind}_n1000"),
    ]
    print(
        f"[{model_kind}] GateA all: meanΔρ={primary['mean_delta_rho']:.4f} "
        f"frac={primary['frac_func_gt_zs']:.3f} PASS={primary['gate_a_pass']}"
    )
    feat_imp = None
    if model_kind == "ridge" and ridge_coefs:
        coef = np.mean(np.stack(ridge_coefs, 0), 0)
        names = ["llr_std"] + FEAT_COLS
        feat_imp = pd.DataFrame({"feature": names, "coef_mean": coef, "abs_coef": np.abs(coef)})
        feat_imp = feat_imp.sort_values("abs_coef", ascending=False)
    return data, assay_df, gene_df, gates, feat_imp


def main():
    set_seed()
    REPORTS.mkdir(parents=True, exist_ok=True)
    print("=== Phase 3v3 AFDB + Gate A ===")
    layer = pd.read_csv(LAYER)
    layer["qc_pass"] = layer["qc_pass"].astype(str).str.lower().isin(["true", "1", "yes"])
    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    layer = layer[layer["gene"].isin(gene_map.keys())].copy()
    layer["seq_sha256"] = layer["gene"].map(lambda g: seq_sha256(gene_map[g]["seq"]))
    layer["L"] = layer["gene"].map(lambda g: len(gene_map[g]["seq"]))
    layer["uniprot"] = layer["gene"].map(lambda g: gene_map[g]["acc"])

    print("Ensure AFDB caches...")
    for gene in sorted(layer["gene"].unique()):
        build_afdb_cache_for_protein(gene_map[gene]["acc"], gene_map[gene]["seq"])

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}")
    print("Ensure ESM M1 caches...")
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

    print("Attach features (M1 + AFDB + interactions)...")
    df = attach_features(layer, gene_map)
    af_cov = df.groupby("gene")["has_af"].mean()
    print(f"AF coverage by gene: min={af_cov.min():.2%} median={af_cov.median():.2%}")

    all_gates = []
    summaries = {}
    for kind in ("mlp", "ridge"):
        print(f"\n--- Model {kind} ---")
        data, assay_df, gene_df, gates, feat_imp = run_cv(df, kind)
        assay_df.to_csv(REPORTS / f"phase3v3_assay_spearman_{kind}.csv", index=False)
        gene_df.to_csv(REPORTS / f"phase3v3_gene_spearman_{kind}.csv", index=False)
        all_gates.extend(gates)
        summaries[kind] = gene_df
        if feat_imp is not None:
            feat_imp.to_csv(REPORTS / "phase3v3_ridge_feature_importance.csv", index=False)
            print("Top Ridge features:")
            print(feat_imp.head(12).to_string(index=False))

    pd.DataFrame(all_gates).to_csv(REPORTS / "phase3v3_gate_a.csv", index=False)
    write_summary(all_gates, summaries)
    print("=== Phase 3v3 complete ===")


def write_summary(gates, summaries):
    lines = [
        "# Phase 3v3 Summary — AFDB Geometry + Gate A",
        "",
        "**Features:** M1 profile + physchem + AFDB (`plddt`, `plddt_win11`, `rsa`, `cn8/12`, `lr_cn12`) + burial×physchem interactions.",
        "**Primary Gate A:** all genes with n≥50 (unchanged threshold).",
        "",
        "## Gate A table",
        "",
        "| tag | N_genes | N_clusters | mean Δρ | frac>ZS | CI lo | CI hi | PASS |",
        "|-----|--------:|-----------:|--------:|--------:|------:|------:|:----:|",
    ]
    for g in gates:
        lines.append(
            f"| {g['tag']} | {g.get('n_genes',0)} | {g.get('n_clusters',0)} | "
            f"{g.get('mean_delta_rho', float('nan')):.4f} | {g.get('frac_func_gt_zs', float('nan')):.3f} | "
            f"{g.get('boot_ci_lo', float('nan')):.4f} | {g.get('boot_ci_hi', float('nan')):.4f} | "
            f"**{g.get('gate_a_pass', False)}** |"
        )
    for kind, gene_df in summaries.items():
        lines += [
            "",
            f"## Per-gene ({kind})",
            "",
            "| gene | n | ρ_func | ρ_ZS | Δρ |",
            "|------|--:|-------:|-----:|---:|",
        ]
        for _, r in gene_df.sort_values("delta_rho", ascending=False).iterrows():
            lines.append(
                f"| {r['gene']} | {r['n_total']} | {r['rho_func']:.3f} | {r['rho_esm_zs']:.3f} | {r['delta_rho']:.3f} |"
            )
    imp_path = REPORTS / "phase3v3_ridge_feature_importance.csv"
    if imp_path.exists():
        imp = pd.read_csv(imp_path).head(15)
        lines += ["", "## Top Ridge |coef| features", "", "| feature | coef |", "|---------|-----:|"]
        for _, r in imp.iterrows():
            lines.append(f"| {r['feature']} | {r['coef_mean']:.4f} |")
    (REPORTS / "PHASE3V3_SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {REPORTS / 'PHASE3V3_SUMMARY.md'}")


if __name__ == "__main__":
    main()
