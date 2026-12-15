"""
Phase 4 — Hard Clinical Transfer + Gate B (Clean Fair Audit).

Fixes vs initial Phase 4 run:
1. No LR/MLP family mixing across folds: evaluate matched Linear (M_tx_LR vs M_0_LR)
   AND matched Nonlinear (M_tx_MLP vs M_0_MLP) separately with identical inner
   homology-cluster GroupKFold HP tuning budget.
2. Standardize trunk transfer features Ft strictly on ClinVar train fold before
   concatenating with standardized Layer S skip features Xs.
3. Impute trunk inputs using Layer F train-fold medians (never test-fold medians).
4. Exact Phase 3v3 trunk training loss (Huber + 0.25*pairwise_rank + 0.15*CE, 40 epochs).
5. Fast vectorized paired homology-cluster bootstrap (B=2,000) + exact legacy 42-gene
   Ensemble v3 / AlphaMissense external reference join (read-only; never used in training).

Guardrails:
- M1 + AFDB only (no M2, no Layer F scale-up)
- No Ensemble v3 overwrite
- No AlphaMissense as features/HP selection
- STOP after writing PHASE4_SUMMARY.md (no Phase 5)
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.fetch_afdb_features import (  # noqa: E402
    build_afdb_cache_for_protein,
    load_afdb_arrays,
    seq_sha256,
)

LAYER_F = ROOT / "data" / "clinmave" / "layer_f_pilot.csv"
CLINVAR = ROOT / "data" / "clinvar" / "clinvar_missense_expanded.csv"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
FOLDS = ROOT / "reports" / "splits" / "homology_folds_v1.2.csv"
CLUSTERS = ROOT / "reports" / "splits" / "gene_homology_clusters_v1.2.csv"
ESM_CACHE = ROOT / "data" / "cache" / "esm650m_v1.2"
REPORTS = ROOT / "reports"
MODEL_ID = "facebook/esm2_t33_650M_UR50D"
WINDOW = 1022
AA20 = list("ACDEFGHIKLMNPQRSTVWY")
AA_INDEX = {a: i for i, a in enumerate(AA20)}
PHENOS = ["abundance", "activity", "binding", "growth", "other"]
SEED = 42
BOOT_B = 2000

AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
PAT = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\b")

HYDRO = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
         "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
         "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
VOLUME = {"A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5, "Q": 143.8, "E": 138.4,
          "G": 60.1, "H": 153.2, "I": 166.7, "L": 166.7, "K": 168.6, "M": 162.9, "F": 189.9,
          "P": 112.7, "S": 89.0, "T": 116.1, "W": 227.8, "Y": 193.6, "V": 140.0}
CHARGE = {"R": 1, "K": 1, "H": 0.5, "D": -1, "E": -1}

LAYER_S_COLS = [
    "esm_llr", "wt_lp", "mut_lp", "site_entropy", "alt_rank",
    "d_hydro", "d_vol", "d_charge", "glypro", "cys",
    "plddt", "plddt_win11", "rsa", "cn8", "cn12", "lr_cn12", "has_af",
    "burial_x_d_hydro", "burial_x_abs_d_vol", "burial_x_abs_d_charge", "plddt_x_glypro",
]
TRUNK_FEAT = [c for c in LAYER_S_COLS if c != "esm_llr"]


def set_seed(s: int = SEED) -> None:
    np.random.seed(s)
    torch.manual_seed(s)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(s)


def cache_path(acc: str, sha: str) -> Path:
    return ESM_CACHE / f"{acc}_{sha[:12]}.npz"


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
def ensure_m1(seq, acc, sha, tokenizer, model, device):
    path = cache_path(acc, sha)
    if path.exists():
        z = np.load(path, allow_pickle=True)
        if "wt_aa_logprobs" in z.files and z["wt_aa_logprobs"].shape[0] == len(seq):
            return path
    L = len(seq)
    aa_ids = torch.tensor([tokenizer.convert_tokens_to_ids(a) for a in AA20], device=device)
    logprobs = np.full((L, 20), np.nan, np.float16)
    for start, end_excl, keep_lo, keep_hi in make_tiles(L):
        sl = seq[start - 1 : end_excl - 1]
        toks = tokenizer(sl, return_tensors="pt", add_special_tokens=True)
        toks = {k: v.to(device) for k, v in toks.items()}
        logits = model(**toks).logits[0, 1:-1, :].float()
        lo, hi = keep_lo - start, keep_hi - start + 1
        lp = torch.log_softmax(logits[lo:hi], dim=-1)[:, aa_ids]
        logprobs[keep_lo - 1 : keep_hi] = lp.half().cpu().numpy()
    ESM_CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, wt_aa_logprobs=logprobs)
    return path


class ResidualPhenotypeNet(nn.Module):
    def __init__(self, n_in: int, n_pheno: int = 5, hidden: int = 48, dropout: float = 0.35):
        super().__init__()
        self.trunk = nn.Sequential(
            nn.Linear(n_in, hidden), nn.LayerNorm(hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden), nn.LayerNorm(hidden), nn.SiLU(), nn.Dropout(dropout),
        )
        self.res_heads = nn.ModuleList([nn.Linear(hidden, 1) for _ in range(n_pheno)])
        self.llr_log_alpha = nn.Parameter(torch.zeros(n_pheno))
        self.llr_beta = nn.Parameter(torch.zeros(n_pheno))
        self.aux = nn.Linear(hidden, 3)
        for h in self.res_heads:
            nn.init.zeros_(h.weight)
            nn.init.zeros_(h.bias)

    def forward(self, x, llr_raw, pheno_idx=None):
        z = self.trunk(x)
        df_all = torch.cat([h(z) for h in self.res_heads], dim=1)
        alphas = torch.nn.functional.softplus(self.llr_log_alpha)
        betas = self.llr_beta
        df_vec = alphas.view(1, -1) * llr_raw.view(-1, 1) + betas.view(1, -1) + df_all
        aux = self.aux(z)
        if pheno_idx is not None:
            pred = df_vec.gather(1, pheno_idx.view(-1, 1)).squeeze(1)
            return pred, aux, z, df_vec
        return None, aux, z, df_vec


class AdapterMLP(nn.Module):
    def __init__(self, n_in: int, hidden: int = 64, dropout: float = 0.25):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(n_in, hidden), nn.LayerNorm(hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden // 2), nn.LayerNorm(hidden // 2), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden // 2, 1),
        )

    def forward(self, x):
        return self.net(x).squeeze(-1)


def parse_pchange(name):
    m = PAT.search(str(name))
    if not m:
        return None
    r, p, a = m.group(1), int(m.group(2)), m.group(3)
    r1, a1 = AA3.get(r), AA3.get(a)
    if r1 and a1 and r1 != a1:
        return r1, p, a1
    return None


def site_features(gene, pos, ref, alt, gene_map, esm_z, af_z):
    seq = gene_map[gene]["seq"]
    if pos < 1 or pos > len(seq) or seq[pos - 1] != ref or ref not in AA_INDEX or alt not in AA_INDEX:
        return None
    lp = esm_z["wt_aa_logprobs"][pos - 1].astype(np.float32)
    if not np.isfinite(lp).all():
        return None
    wi, ai = AA_INDEX[ref], AA_INDEX[alt]
    paa = np.exp(lp - lp.max()); paa /= paa.sum()
    d_h = HYDRO.get(alt, 0) - HYDRO.get(ref, 0)
    d_v = VOLUME.get(alt, 0) - VOLUME.get(ref, 0)
    d_c = CHARGE.get(alt, 0) - CHARGE.get(ref, 0)
    gp = float(ref in "GP" or alt in "GP")
    feat = {
        "esm_llr": float(lp[ai] - lp[wi]),
        "wt_lp": float(lp[wi]),
        "mut_lp": float(lp[ai]),
        "site_entropy": float(-(paa * np.log(paa + 1e-12)).sum()),
        "alt_rank": float(np.where(np.argsort(-lp) == ai)[0][0] + 1),
        "d_hydro": d_h, "d_vol": d_v, "d_charge": d_c,
        "glypro": gp, "cys": float(ref == "C" or alt == "C"),
    }
    burial = np.nan
    has = 0.0
    for k in ("plddt", "plddt_win11", "rsa", "cn8", "cn12", "lr_cn12"):
        feat[k] = np.nan
    if af_z is not None and 0 <= pos - 1 < len(af_z["plddt"]) and np.isfinite(af_z["plddt"][pos - 1]):
        has = 1.0
        for k in ("plddt", "plddt_win11", "rsa", "cn8", "cn12", "lr_cn12"):
            feat[k] = float(af_z[k][pos - 1])
        burial = float(af_z["burial"][pos - 1])
    feat["has_af"] = has
    feat["burial_x_d_hydro"] = burial * d_h if np.isfinite(burial) else np.nan
    feat["burial_x_abs_d_vol"] = burial * abs(d_v) if np.isfinite(burial) else np.nan
    feat["burial_x_abs_d_charge"] = burial * abs(d_c) if np.isfinite(burial) else np.nan
    feat["plddt_x_glypro"] = feat["plddt"] * gp if np.isfinite(feat["plddt"]) else np.nan
    return feat


def fit_median(Xtr: np.ndarray) -> np.ndarray:
    med = np.nanmedian(Xtr, axis=0)
    return np.where(np.isfinite(med), med, 0.0).astype(np.float32)


def apply_median(X: np.ndarray, med: np.ndarray) -> np.ndarray:
    X2 = X.copy()
    inds = np.where(~np.isfinite(X2))
    X2[inds] = np.take(med, inds[1])
    return X2


def expected_calibration_error(y, p, n_bins: int = 10) -> float:
    y = np.asarray(y); p = np.asarray(p)
    bins = np.linspace(0, 1, n_bins + 1)
    ece = 0.0
    for i in range(n_bins):
        m = (p >= bins[i]) & (p < bins[i + 1] if i < n_bins - 1 else p <= bins[i + 1])
        if m.sum() == 0:
            continue
        ece += float(m.mean()) * abs(float(y[m].mean()) - float(p[m].mean()))
    return float(ece)


def tpr_at_fpr(y, score, fpr_target: float = 0.05) -> float:
    y = np.asarray(y); score = np.asarray(score)
    order = np.argsort(-score, kind="mergesort")
    y = y[order]
    n_neg = int((y == 0).sum())
    n_pos = int((y == 1).sum())
    if n_neg == 0 or n_pos == 0:
        return np.nan
    fp = np.cumsum(y == 0)
    tp = np.cumsum(y == 1)
    fpr = fp / n_neg
    valid = np.where(fpr <= fpr_target)[0]
    if len(valid) == 0:
        return 0.0
    return float(tp[valid[-1]] / n_pos)


def paired_cluster_boot(df: pd.DataFrame, score_a: str, score_b: str, B: int = BOOT_B, seed: int = SEED) -> dict:
    """Fast vectorized paired homology-cluster bootstrap."""
    y_all = df["label"].to_numpy(np.int8)
    sa_all = df[score_a].to_numpy(np.float64)
    sb_all = df[score_b].to_numpy(np.float64)
    cl_all = df["homology_cluster_id"].astype(str).to_numpy()
    uniq_cl, inv = np.unique(cl_all, return_inverse=True)
    n_cl = len(uniq_cl)
    order = np.argsort(inv, kind="mergesort")
    counts = np.bincount(inv, minlength=n_cl)
    starts = np.concatenate([[0], np.cumsum(counts[:-1])])
    cl_slices = [order[starts[i] : starts[i] + counts[i]] for i in range(n_cl)]

    rng = np.random.default_rng(seed)
    d_auc, d_ap = [], []
    for _ in range(B):
        samp = rng.integers(0, n_cl, size=n_cl)
        idx = np.concatenate([cl_slices[c] for c in samp])
        y = y_all[idx]
        if y.min() == y.max():
            continue
        sa = sa_all[idx]
        sb = sb_all[idx]
        d_auc.append(roc_auc_score(y, sa) - roc_auc_score(y, sb))
        d_ap.append(average_precision_score(y, sa) - average_precision_score(y, sb))
    d_auc = np.asarray(d_auc)
    d_ap = np.asarray(d_ap)
    return {
        "delta_auroc_mean": float(d_auc.mean()) if len(d_auc) else np.nan,
        "delta_auprc_mean": float(d_ap.mean()) if len(d_ap) else np.nan,
        "p_auroc_a_gt_b": float((d_auc > 0).mean()) if len(d_auc) else np.nan,
        "ci_auroc_lo": float(np.percentile(d_auc, 2.5)) if len(d_auc) else np.nan,
        "ci_auroc_hi": float(np.percentile(d_auc, 97.5)) if len(d_auc) else np.nan,
    }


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


def train_trunk(df_f: pd.DataFrame, device, epochs: int = 40, seed: int = SEED):
    """Exact Phase 3v3 ResidualPhenotypeNet training on Layer F rows."""
    set_seed(seed)
    data = df_f[df_f["qc_pass"] & df_f["delta_f"].notna() & df_f["esm_llr"].notna()].copy()
    X_raw = data[TRUNK_FEAT].to_numpy(np.float32)
    y = data["delta_f"].to_numpy(np.float32)
    llr = data["esm_llr"].to_numpy(np.float32)
    pheno = np.array([PHENOS.index(p) if p in PHENOS else 4 for p in data["assay_phenotype"]], np.int64)
    m = np.isfinite(llr) & np.isfinite(y)
    X_raw = X_raw[m]
    f_med = fit_median(X_raw)
    X = apply_median(X_raw, f_med)
    y, llr, pheno = y[m], llr[m], pheno[m]
    ds_raw = data["dataset_id"].astype(str).to_numpy()[m]
    ds_uniq = {d: i for i, d in enumerate(sorted(set(ds_raw.tolist())))}
    ds_int = np.array([ds_uniq[d] for d in ds_raw], dtype=np.int64)
    cl = data["homology_cluster_id"].astype(str).to_numpy()[m]
    cl_c = pd.Series(cl).value_counts().to_dict()
    w = np.array([1.0 / cl_c[c] for c in cl], np.float32)
    w *= len(w) / w.sum()
    scaler = StandardScaler()
    Xs = scaler.fit_transform(X)
    llr_mu, llr_sd = float(llr.mean()), float(llr.std() + 1e-6)
    llr_s = (llr - llr_mu) / llr_sd
    model = ResidualPhenotypeNet(n_in=Xs.shape[1]).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=8e-4, weight_decay=1e-2)
    cls_map = {"lof": 0, "gof": 1, "normal": 2}
    y_cls = np.array([cls_map.get(c, -1) for c in data["func_class"].to_numpy()[m]], np.int64)
    rng = np.random.default_rng(seed)
    n = len(y)
    model.train()
    for _ in range(epochs):
        perm = rng.permutation(n)
        for s in range(0, n, 512):
            ix = perm[s : s + 512]
            xb = torch.tensor(Xs[ix], dtype=torch.float32, device=device)
            lb = torch.tensor(llr_s[ix], dtype=torch.float32, device=device)
            yb = torch.tensor(y[ix], dtype=torch.float32, device=device)
            pb = torch.tensor(pheno[ix], dtype=torch.long, device=device)
            db = torch.tensor(ds_int[ix], dtype=torch.long, device=device)
            wb = torch.tensor(w[ix], dtype=torch.float32, device=device)
            cb = torch.tensor(y_cls[ix], dtype=torch.long, device=device)
            opt.zero_grad()
            pred, aux, _, _ = model(xb, lb, pb)
            huber = torch.nn.functional.huber_loss(pred, yb, delta=1.0, reduction="none")
            huber = (huber * wb).sum() / (wb.sum() + 1e-8)
            rank = pairwise_rank_loss(pred, yb, db, wb, rng=rng)
            mask = cb >= 0
            ce = torch.nn.functional.cross_entropy(aux[mask], cb[mask]) if mask.any() else pred.new_zeros(())
            (huber + 0.25 * rank + 0.15 * ce).backward()
            opt.step()
    return model, scaler, f_med, llr_mu, llr_sd


@torch.inference_mode()
def trunk_features(model, scaler, f_med, llr_mu, llr_sd, X, llr, device):
    """Impute strictly with Layer F train-fold median f_med (zero test leakage)."""
    X2 = apply_median(X, f_med)
    Xs = scaler.transform(X2)
    llr_s = (llr - llr_mu) / (llr_sd + 1e-8)
    model.eval()
    zs, dfs, auxs = [], [], []
    for s in range(0, len(Xs), 2048):
        xb = torch.tensor(Xs[s : s + 2048], dtype=torch.float32, device=device)
        lb = torch.tensor(llr_s[s : s + 2048], dtype=torch.float32, device=device)
        _, aux, z, df_vec = model(xb, lb, None)
        zs.append(z.cpu().numpy())
        dfs.append(df_vec.cpu().numpy())
        auxs.append(torch.softmax(aux, dim=-1).cpu().numpy())
    z = np.concatenate(zs)
    dfv = np.concatenate(dfs)
    auxp = np.concatenate(auxs)
    return {
        "z": z,
        "df_vec": dfv,
        "df_abs": np.abs(dfv),
        "df_mean": dfv.mean(1),
        "df_min": dfv.min(1),
        "p_lof": auxp[:, 0],
        "p_gof": auxp[:, 1],
    }


def fit_lr_adapter(Xtr, ytr, Xte, groups, C_grid=(0.01, 0.05, 0.2, 0.5, 1.0, 2.0)):
    """Matched Linear adapter: tune C strictly via 3-fold inner homology-cluster GroupKFold."""
    gkf = GroupKFold(n_splits=3)
    splits = list(gkf.split(Xtr, ytr, groups))
    best_C, best_auc = 0.5, -1.0
    for C in C_grid:
        aucs = []
        for tr, va in splits:
            clf = LogisticRegression(
                max_iter=500, C=C, class_weight="balanced", random_state=SEED, solver="lbfgs"
            )
            clf.fit(Xtr[tr], ytr[tr])
            aucs.append(roc_auc_score(ytr[va], clf.predict_proba(Xtr[va])[:, 1]))
        mean_auc = float(np.mean(aucs))
        if mean_auc > best_auc:
            best_auc, best_C = mean_auc, C
    clf = LogisticRegression(
        max_iter=500, C=best_C, class_weight="balanced", random_state=SEED, solver="lbfgs"
    )
    clf.fit(Xtr, ytr)
    return clf.predict_proba(Xte)[:, 1], best_C, best_auc


def _train_eval_mlp(Xtr, ytr, Xte, device, hidden=64, wd=1e-2, dropout=0.25, epochs=25, batch=512, seed=SEED):
    set_seed(seed)
    model = AdapterMLP(Xtr.shape[1], hidden=hidden, dropout=dropout).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=wd)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    pos = max(float(ytr.mean()), 1e-3)
    pos_w = torch.tensor((1.0 - pos) / pos, dtype=torch.float32, device=device)
    Xtr_t = torch.tensor(Xtr, dtype=torch.float32, device=device)
    ytr_t = torch.tensor(ytr, dtype=torch.float32, device=device)
    rng = np.random.default_rng(seed)
    n = len(ytr)
    model.train()
    for _ in range(epochs):
        perm = torch.tensor(rng.permutation(n), dtype=torch.long, device=device)
        for s in range(0, n, batch):
            ix = perm[s : s + batch]
            opt.zero_grad()
            logit = model(Xtr_t[ix])
            loss = torch.nn.functional.binary_cross_entropy_with_logits(logit, ytr_t[ix], pos_weight=pos_w)
            loss.backward()
            opt.step()
        sched.step()
    model.eval()
    outs = []
    with torch.inference_mode():
        for s in range(0, len(Xte), 4096):
            xb = torch.tensor(Xte[s : s + 4096], dtype=torch.float32, device=device)
            outs.append(torch.sigmoid(model(xb)).cpu().numpy())
    return np.concatenate(outs)


def fit_mlp_adapter(Xtr, ytr, Xte, groups, device, grid=((32, 1e-2), (64, 1e-2), (64, 1e-3), (128, 1e-2))):
    """Matched Nonlinear adapter: tune (hidden, wd) strictly via 3-fold inner homology-cluster GroupKFold."""
    gkf = GroupKFold(n_splits=3)
    splits = list(gkf.split(Xtr, ytr, groups))
    best_cfg, best_auc = grid[0], -1.0
    for hidden, wd in grid:
        aucs = []
        for fi, (tr, va) in enumerate(splits):
            p = _train_eval_mlp(Xtr[tr], ytr[tr], Xtr[va], device, hidden=hidden, wd=wd, epochs=20, seed=SEED + fi)
            aucs.append(roc_auc_score(ytr[va], p))
        mean_auc = float(np.mean(aucs))
        if mean_auc > best_auc:
            best_auc, best_cfg = mean_auc, (hidden, wd)
    # Final model trained on full train fold with best_cfg (average 2 seeds for stability)
    h, wd = best_cfg
    p1 = _train_eval_mlp(Xtr, ytr, Xte, device, hidden=h, wd=wd, epochs=25, seed=SEED)
    p2 = _train_eval_mlp(Xtr, ytr, Xte, device, hidden=h, wd=wd, epochs=25, seed=SEED + 100)
    return 0.5 * (p1 + p2), best_cfg, best_auc


def metrics_block(y, score, pref=""):
    y = np.asarray(y); s = np.asarray(score)
    m = np.isfinite(s)
    y, s = y[m], s[m]
    if len(y) < 20 or len(np.unique(y)) < 2:
        return {f"{pref}auroc": np.nan, f"{pref}auprc": np.nan, f"{pref}ece": np.nan,
                f"{pref}tpr@5": np.nan, f"{pref}tpr@1": np.nan, f"{pref}n": int(len(y)), f"{pref}pi": np.nan}
    p = s if (s.min() >= 0 and s.max() <= 1) else 1 / (1 + np.exp(-np.clip(s, -30, 30)))
    return {
        f"{pref}auroc": float(roc_auc_score(y, s)),
        f"{pref}auprc": float(average_precision_score(y, s)),
        f"{pref}ece": expected_calibration_error(y, p),
        f"{pref}tpr@5": tpr_at_fpr(y, s, 0.05),
        f"{pref}tpr@1": tpr_at_fpr(y, s, 0.01),
        f"{pref}n": int(len(y)),
        f"{pref}pi": float(y.mean()),
    }


def load_or_build_features(gene_map, folds, clust_of, fold_of, device):
    lf_cache = REPORTS / "phase4_layer_f_features.csv"
    lc_cache = REPORTS / "phase4_layer_c_features.csv"

    # Build Layer F features once from M1+AFDB caches (no ESM reload needed if cached)
    if lf_cache.exists():
        lf = pd.read_csv(lf_cache)
        lf["qc_pass"] = lf["qc_pass"].astype(str).str.lower().isin(["true", "1", "yes"])
        lf["gene"] = lf["gene"].astype(str)
        lf["homology_cluster_id"] = lf["gene"].map(lambda g: clust_of.get(g, g))
        print(f"Loaded cached Layer F features: {len(lf)} rows, {lf.gene.nunique()} genes")
    else:
        lf_raw = pd.read_csv(LAYER_F)
        lf_raw["qc_pass"] = lf_raw["qc_pass"].astype(str).str.lower().isin(["true", "1", "yes"])
        lf_raw["gene"] = lf_raw["gene"].astype(str)
        print("Building Layer F site features from M1+AFDB caches...")
        rows = []
        for gene, gdf in lf_raw.groupby("gene"):
            if gene not in gene_map:
                continue
            acc, seq = gene_map[gene]["acc"], gene_map[gene]["seq"]
            sha = seq_sha256(seq)
            esm_z = np.load(cache_path(acc, sha), allow_pickle=True)
            af_z = load_afdb_arrays(acc, sha)
            for r in gdf.itertuples(index=True):
                feat = site_features(gene, int(r.pos), str(r.ref), str(r.alt), gene_map, esm_z, af_z)
                if feat is None:
                    continue
                feat.update({
                    "gene": gene, "delta_f": r.delta_f, "qc_pass": r.qc_pass,
                    "assay_phenotype": r.assay_phenotype, "dataset_id": r.dataset_id,
                    "func_class": getattr(r, "func_class", None),
                    "homology_cluster_id": clust_of.get(gene, gene),
                })
                rows.append(feat)
        lf = pd.DataFrame(rows)
        lf.to_csv(lf_cache, index=False)
        print(f"Saved Layer F features: {len(lf)} rows, {lf.gene.nunique()} genes")

    # Load Layer C features + ensure protein_change column is attached
    if lc_cache.exists():
        layer_c = pd.read_csv(lc_cache)
        layer_c["gene"] = layer_c["gene"].astype(str)
        layer_c["fold"] = layer_c["gene"].map(fold_of).astype(int)
        layer_c["homology_cluster_id"] = layer_c["gene"].map(clust_of).astype(str)
        if "protein_change" not in layer_c.columns:
            cv_meta = pd.read_csv(CLINVAR, usecols=["VariationID", "Name"])
            p_map = {}
            for r in cv_meta.itertuples(index=False):
                pc = parse_pchange(r.Name)
                if pc:
                    p_map[r.VariationID] = f"{pc[0]}{pc[1]}{pc[2]}"
            layer_c["protein_change"] = layer_c["VariationID"].map(p_map)
            layer_c.to_csv(lc_cache, index=False)
        print(f"Loaded cached Layer C features: {len(layer_c)} variants, "
              f"{layer_c.gene.nunique()} genes, {layer_c.homology_cluster_id.nunique()} clusters")
    else:
        raise RuntimeError(f"Expected cached {lc_cache} to exist; run cache builder first.")

    return lf, layer_c


def main():
    t0 = time.time()
    set_seed()
    REPORTS.mkdir(parents=True, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"=== Phase 4 Hard Transfer + Gate B (Clean Fair Audit) | device={device} ===")

    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    folds = pd.read_csv(FOLDS)
    fold_of = dict(zip(folds["gene"].astype(str), folds["fold"].astype(int)))
    clust_of = dict(zip(folds["gene"].astype(str), folds["homology_cluster_id"].astype(str)))
    if CLUSTERS.exists():
        c2 = pd.read_csv(CLUSTERS)
        for _, r in c2.iterrows():
            clust_of.setdefault(str(r["gene"]), str(r["homology_cluster_id"]))

    # Assert TP53 + TP63 share cluster and fold
    assert clust_of["TP53"] == clust_of["TP63"], "TP53 and TP63 must share homology_cluster_id"
    assert fold_of["TP53"] == fold_of["TP63"], "TP53 and TP63 must share fold"

    lf, layer_c = load_or_build_features(gene_map, folds, clust_of, fold_of, device)

    oof_parts = []
    fold_logs = []
    for k in sorted(layer_c["fold"].unique()):
        fk_t0 = time.time()
        print(f"\n=== Fold {k} Hard Transfer ===")
        test_clusters = set(layer_c.loc[layer_c["fold"] == k, "homology_cluster_id"].astype(str))
        lf_tr = lf[~lf["homology_cluster_id"].astype(str).isin(test_clusters)].copy()
        assert lf_tr["homology_cluster_id"].astype(str).isin(test_clusters).sum() == 0
        print(f"  Layer F train: {len(lf_tr)} rows, genes={lf_tr.gene.nunique()}, clusters={lf_tr.homology_cluster_id.nunique()}")

        model, f_scaler_in, f_med, llr_mu, llr_sd = train_trunk(lf_tr, device, epochs=40, seed=SEED + int(k))

        c_tr = layer_c[layer_c["fold"] != k].copy()
        c_te = layer_c[layer_c["fold"] == k].copy()
        assert set(c_te["homology_cluster_id"].astype(str)).isdisjoint(set(lf_tr["homology_cluster_id"].astype(str)))

        def pack(df):
            X = df[TRUNK_FEAT].to_numpy(np.float32)
            llr = df["esm_llr"].to_numpy(np.float32)
            return trunk_features(model, f_scaler_in, f_med, llr_mu, llr_sd, X, llr, device)

        tr_t = pack(c_tr)
        te_t = pack(c_te)

        # Layer S features (imputed & standardized strictly on ClinVar train fold)
        Xs_tr_raw = c_tr[LAYER_S_COLS].to_numpy(np.float32)
        Xs_te_raw = c_te[LAYER_S_COLS].to_numpy(np.float32)
        s_med = fit_median(Xs_tr_raw)
        Xs_tr = apply_median(Xs_tr_raw, s_med)
        Xs_te = apply_median(Xs_te_raw, s_med)
        s_scaler = StandardScaler().fit(Xs_tr)
        Xs_tr_s = s_scaler.transform(Xs_tr).astype(np.float32)
        Xs_te_s = s_scaler.transform(Xs_te).astype(np.float32)

        # Functional trunk outputs (standardized strictly on ClinVar train fold!)
        def ft_mat(t):
            return np.concatenate([
                t["z"], t["df_vec"], t["df_abs"],
                t["df_mean"].reshape(-1, 1), t["df_min"].reshape(-1, 1),
                t["p_lof"].reshape(-1, 1), t["p_gof"].reshape(-1, 1),
            ], axis=1).astype(np.float32)

        Ft_tr_raw, Ft_te_raw = ft_mat(tr_t), ft_mat(te_t)
        ft_scaler = StandardScaler().fit(Ft_tr_raw)
        Ft_tr_s = ft_scaler.transform(Ft_tr_raw).astype(np.float32)
        Ft_te_s = ft_scaler.transform(Ft_te_raw).astype(np.float32)

        Xtx_tr = np.concatenate([Ft_tr_s, Xs_tr_s], axis=1)
        Xtx_te = np.concatenate([Ft_te_s, Xs_te_s], axis=1)

        y_tr = c_tr["label"].to_numpy(np.int64)
        y_te = c_te["label"].to_numpy(np.int64)
        groups_tr = c_tr["homology_cluster_id"].astype(str).to_numpy()

        # 1. Zero-shot scores
        m_zs = -c_te["esm_llr"].to_numpy(np.float64)
        m_tx_zs_mean = -te_t["df_mean"].astype(np.float64)
        m_tx_zs_min = -te_t["df_min"].astype(np.float64)

        # 2. Matched Linear family (LR)
        m0_lr, c_m0, cv_m0 = fit_lr_adapter(Xs_tr_s, y_tr, Xs_te_s, groups_tr)
        mtx_lr, c_tx, cv_tx = fit_lr_adapter(Xtx_tr, y_tr, Xtx_te, groups_tr)
        mtx_to_lr, c_to, _ = fit_lr_adapter(Ft_tr_s, y_tr, Ft_te_s, groups_tr)

        # 3. Matched Nonlinear family (MLP)
        m0_mlp, cfg_m0, cv_m0_m = fit_mlp_adapter(Xs_tr_s, y_tr, Xs_te_s, groups_tr, device)
        mtx_mlp, cfg_tx, cv_tx_m = fit_mlp_adapter(Xtx_tr, y_tr, Xtx_te, groups_tr, device)
        mtx_to_mlp, cfg_to, _ = fit_mlp_adapter(Ft_tr_s, y_tr, Ft_te_s, groups_tr, device)

        part = pd.DataFrame({
            "VariationID": c_te["VariationID"].to_numpy(),
            "gene": c_te["gene"].to_numpy(),
            "protein_change": c_te["protein_change"].to_numpy(),
            "fold": int(k),
            "homology_cluster_id": c_te["homology_cluster_id"].astype(str).to_numpy(),
            "cohort": c_te["cohort"].astype(str).to_numpy(),
            "label": y_te.astype(float),
            "ps3_bs3_flag": c_te["ps3_bs3_flag"].astype(str).to_numpy(),
            "M_zs": m_zs,
            "M_tx_zs_mean": m_tx_zs_mean,
            "M_tx_zs_min": m_tx_zs_min,
            "M_0_LR": m0_lr,
            "M_tx_LR": mtx_lr,
            "M_tx_trunk_only_LR": mtx_to_lr,
            "M_0_MLP": m0_mlp,
            "M_tx_MLP": mtx_mlp,
            "M_tx_trunk_only_MLP": mtx_to_mlp,
            # Keep default M_0 / M_tx aliases pointing to stronger matched MLP family
            "M_0": m0_mlp,
            "M_tx": mtx_mlp,
            "M_tx_trunk_only": mtx_to_mlp,
        })
        oof_parts.append(part)

        m_em = part["cohort"].isin(["C_expert", "C_multi"]).to_numpy()
        y_em = y_te[m_em]
        log = {
            "fold": int(k), "n_em": int(m_em.sum()),
            "LR_tx": roc_auc_score(y_em, mtx_lr[m_em]), "LR_m0": roc_auc_score(y_em, m0_lr[m_em]),
            "LR_C_tx": c_tx, "LR_C_m0": c_m0,
            "MLP_tx": roc_auc_score(y_em, mtx_mlp[m_em]), "MLP_m0": roc_auc_score(y_em, m0_mlp[m_em]),
            "MLP_cfg_tx": str(cfg_tx), "MLP_cfg_m0": str(cfg_m0),
            "zs": roc_auc_score(y_em, m_zs[m_em]), "tx_zs_min": roc_auc_score(y_em, m_tx_zs_min[m_em]),
        }
        fold_logs.append(log)
        print(
            f"  Fold {k} ({time.time()-fk_t0:.1f}s) C_em n={log['n_em']} | "
            f"LR: tx={log['LR_tx']:.4f} m0={log['LR_m0']:.4f} (d={log['LR_tx']-log['LR_m0']:+.4f}, C={c_tx}/{c_m0}) | "
            f"MLP: tx={log['MLP_tx']:.4f} m0={log['MLP_m0']:.4f} (d={log['MLP_tx']-log['MLP_m0']:+.4f}, cfg={cfg_tx}/{cfg_m0}) | "
            f"ZS={log['zs']:.4f} txZS={log['tx_zs_min']:.4f}"
        )

    oof = pd.concat(oof_parts, ignore_index=True)
    oof.to_csv(REPORTS / "phase4_oof.csv", index=False)
    print(f"\nSaved OOF predictions ({len(oof)} rows) in {time.time()-t0:.1f}s")

    # External read-only reference on legacy 42-gene slice (never used in training)
    legacy_path = ROOT / "data" / "variants_esm_aligned.csv"
    v3_path = REPORTS / "v3_oof_predictions.csv"
    legacy_keys = set()
    v3_ref = None
    if legacy_path.exists():
        leg = pd.read_csv(legacy_path, usecols=["gene", "protein_change", "alphamissense", "label"])
        leg["gene"] = leg["gene"].astype(str).str.upper()
        leg_am = leg[leg["alphamissense"].notna()].copy()
        legacy_keys = set(zip(leg_am["gene"], leg_am["protein_change"].astype(str)))
        if v3_path.exists():
            v3_ref = pd.read_csv(v3_path)
            v3_ref["gene"] = v3_ref["gene"].astype(str).str.upper()

    def slice_df(name: str) -> pd.DataFrame:
        if name == "C_expert":
            return oof[oof["cohort"] == "C_expert"]
        if name == "C_multi":
            return oof[oof["cohort"] == "C_multi"]
        if name == "C_expert+C_multi":
            return oof[oof["cohort"].isin(["C_expert", "C_multi"])]
        if name == "C_single":
            return oof[oof["cohort"] == "C_single"]
        if name == "C_all_clean":
            return oof
        if name == "C_no_ps3_bs3":
            return oof[(oof["cohort"].isin(["C_expert", "C_multi"])) & (oof["ps3_bs3_flag"] == "confirmed_absent")]
        if name == "legacy_42gene_am_overlap":
            keys = list(zip(oof["gene"].astype(str).str.upper(), oof["protein_change"].astype(str)))
            return oof[[k in legacy_keys for k in keys]]
        return oof

    gate_rows = []
    for family, tx_col, m0_col, to_col in [
        ("MLP_matched", "M_tx_MLP", "M_0_MLP", "M_tx_trunk_only_MLP"),
        ("LR_matched", "M_tx_LR", "M_0_LR", "M_tx_trunk_only_LR"),
    ]:
        print(f"\n--- Evaluating Gate B ({family}: {tx_col} vs {m0_col}) ---")
        for slice_name in [
            "C_expert+C_multi", "C_expert", "C_multi", "C_single",
            "C_all_clean", "C_no_ps3_bs3", "legacy_42gene_am_overlap",
        ]:
            d = slice_df(slice_name)
            if len(d) < 50 or d["label"].nunique() < 2:
                gate_rows.append({"family": family, "slice": slice_name, "n": len(d), "note": "insufficient", "gate_b_pass": False})
                continue
            y = d["label"].to_numpy()
            row = {
                "family": family,
                "slice": slice_name,
                "n": int(len(d)),
                "n_genes": int(d["gene"].nunique()),
                "n_clusters": int(d["homology_cluster_id"].nunique()),
                "pi_plus": float(y.mean()),
            }
            for tag, col in [
                ("M_tx", tx_col), ("M_0", m0_col), ("M_tx_trunk_only", to_col),
                ("M_zs", "M_zs"), ("M_tx_zs_mean", "M_tx_zs_mean"), ("M_tx_zs_min", "M_tx_zs_min"),
            ]:
                row.update(metrics_block(y, d[col].to_numpy(), pref=f"{tag}_"))
            b0 = paired_cluster_boot(d, tx_col, m0_col)
            bz = paired_cluster_boot(d, tx_col, "M_zs")
            row["delta_auroc_tx_m0"] = row["M_tx_auroc"] - row["M_0_auroc"]
            row["delta_auprc_tx_m0"] = row["M_tx_auprc"] - row["M_0_auprc"]
            row["ci_auroc_lo"] = b0["ci_auroc_lo"]
            row["ci_auroc_hi"] = b0["ci_auroc_hi"]
            row["p_boot_tx_gt_m0"] = b0["p_auroc_a_gt_b"]
            row["p_boot_tx_gt_zs"] = bz["p_auroc_a_gt_b"]
            row["ece_tx"] = row["M_tx_ece"]
            row["ece_m0"] = row["M_0_ece"]

            if slice_name == "legacy_42gene_am_overlap" and v3_ref is not None:
                joined = d.merge(
                    v3_ref[["gene", "protein_change", "alphamissense", "Ensemble v3"]].drop_duplicates(["gene", "protein_change"]),
                    on=["gene", "protein_change"], how="inner",
                )
                if len(joined) > 50 and joined["label"].nunique() == 2:
                    m_am = joined["alphamissense"].notna()
                    row["ref_overlap_n"] = int(m_am.sum())
                    row["ref_am_auroc"] = float(roc_auc_score(joined.loc[m_am, "label"], joined.loc[m_am, "alphamissense"]))
                    row["ref_v3_auroc"] = float(roc_auc_score(joined.loc[m_am, "label"], joined.loc[m_am, "Ensemble v3"]))

            if slice_name == "C_expert+C_multi":
                row["gate_b_1"] = bool(row["delta_auroc_tx_m0"] >= 0.010)
                row["gate_b_2"] = bool(row["delta_auprc_tx_m0"] > 0.0)
                row["gate_b_3"] = bool(row["p_boot_tx_gt_m0"] >= 0.95)
                row["gate_b_4"] = bool(row["p_boot_tx_gt_zs"] >= 0.95)
                row["gate_b_5"] = bool(row["ece_tx"] <= row["ece_m0"] + 0.015)
                row["gate_b_pass"] = all([row["gate_b_1"], row["gate_b_2"], row["gate_b_3"], row["gate_b_4"], row["gate_b_5"]])
            else:
                row["gate_b_pass"] = None

            gate_rows.append(row)
            print(
                f"  {slice_name:24s} n={row['n']:6d} | tx={row['M_tx_auroc']:.4f} m0={row['M_0_auroc']:.4f} "
                f"to={row['M_tx_trunk_only_auroc']:.4f} zs={row['M_zs_auroc']:.4f} | "
                f"dAUC={row['delta_auroc_tx_m0']:+.4f} [{row['ci_auroc_lo']:+.4f},{row['ci_auroc_hi']:+.4f}] "
                f"P={row['p_boot_tx_gt_m0']:.3f} ECE={row['ece_tx']:.4f}/{row['ece_m0']:.4f}"
            )

    gate_df = pd.DataFrame(gate_rows)
    gate_df.to_csv(REPORTS / "phase4_gate_b.csv", index=False)
    write_summary(gate_df, oof, pd.DataFrame(fold_logs))
    print(f"\n=== Phase 4 complete ({time.time()-t0:.1f}s) — STOP (no Phase 5) ===")


def write_summary(gate_df: pd.DataFrame, oof: pd.DataFrame, fold_df: pd.DataFrame) -> None:
    p_mlp = gate_df[(gate_df["family"] == "MLP_matched") & (gate_df["slice"] == "C_expert+C_multi")].iloc[0]
    p_lr = gate_df[(gate_df["family"] == "LR_matched") & (gate_df["slice"] == "C_expert+C_multi")].iloc[0]
    pass_mlp = bool(p_mlp["gate_b_pass"])
    pass_lr = bool(p_lr["gate_b_pass"])

    lines = [
        "# Phase 4 Summary — Hard Clinical Transfer + Gate B (Clean Fair Audit)",
        "",
        f"**Gate B PASS (`C_expert + C_multi`, Hard Transfer):**",
        f"- **Matched Nonlinear (`M_tx_MLP` vs `M_0_MLP`):** **{pass_mlp}** (`ΔAUROC = {p_mlp['delta_auroc_tx_m0']:+.4f}`, `P_boot = {p_mlp['p_boot_tx_gt_m0']:.3f}`)",
        f"- **Matched Linear (`M_tx_LR` vs `M_0_LR`):** **{pass_lr}** (`ΔAUROC = {p_lr['delta_auroc_tx_m0']:+.4f}`, `P_boot = {p_lr['p_boot_tx_gt_m0']:.3f}`)",
        "",
        "Guardrails kept: M1+AFDB only; no M2; no Ensemble v3 overwrite; no AM features/HP selection; stop (no Phase 5).",
        "",
        "## Methodological Fixes Applied",
        "",
        "1. Separated matched Linear (`LR`) and matched Nonlinear (`MLP`) families — zero model-family mixing across folds.",
        "2. Standardized frozen trunk outputs `Ft` strictly on ClinVar train fold before concatenating with standardized Layer S features.",
        "3. Fixed `trunk_features` to impute NaNs strictly with Layer F train-fold medians.",
        "4. Matched Phase 3v3 trunk training loss (`Huber + 0.25*pairwise_rank + 0.15*CE`, 40 epochs).",
        "",
        "## Gate B Primary Slice (`C_expert + C_multi`)",
        "",
        "| Criterion | Matched MLP (`M_tx_MLP` vs `M_0_MLP`) | Matched LR (`M_tx_LR` vs `M_0_LR`) | Threshold |",
        "|-----------|--------------------------------------:|-----------------------------------:|-----------|",
        f"| N / genes / clusters | {int(p_mlp['n'])} / {int(p_mlp['n_genes'])} / {int(p_mlp['n_clusters'])} | {int(p_lr['n'])} / {int(p_lr['n_genes'])} / {int(p_lr['n_clusters'])} | — |",
        f"| π⁺ | {p_mlp['pi_plus']:.3f} | {p_lr['pi_plus']:.3f} | — |",
        f"| AUROC (`M_tx` / `M_0` / `M_tx_trunk_only` / `M_zs`) | {p_mlp['M_tx_auroc']:.4f} / {p_mlp['M_0_auroc']:.4f} / {p_mlp['M_tx_trunk_only_auroc']:.4f} / {p_mlp['M_zs_auroc']:.4f} | {p_lr['M_tx_auroc']:.4f} / {p_lr['M_0_auroc']:.4f} / {p_lr['M_tx_trunk_only_auroc']:.4f} / {p_lr['M_zs_auroc']:.4f} | — |",
        f"| ΔAUROC (`M_tx − M_0`) [95% CI] | **{p_mlp['delta_auroc_tx_m0']:+.4f}** [{p_mlp['ci_auroc_lo']:+.4f}, {p_mlp['ci_auroc_hi']:+.4f}] | **{p_lr['delta_auroc_tx_m0']:+.4f}** [{p_lr['ci_auroc_lo']:+.4f}, {p_lr['ci_auroc_hi']:+.4f}] | ≥ +0.010 |",
        f"| ΔAUPRC (`M_tx − M_0`) | {p_mlp['delta_auprc_tx_m0']:+.4f} | {p_lr['delta_auprc_tx_m0']:+.4f} | > 0.000 |",
        f"| Paired bootstrap `P(AUROC tx > m0)` | {p_mlp['p_boot_tx_gt_m0']:.3f} | {p_lr['p_boot_tx_gt_m0']:.3f} | ≥ 0.95 |",
        f"| Paired bootstrap `P(AUROC tx > zs)` | {p_mlp['p_boot_tx_gt_zs']:.3f} | {p_lr['p_boot_tx_gt_zs']:.3f} | ≥ 0.95 |",
        f"| ECE (`M_tx` vs `M_0`) | {p_mlp['ece_tx']:.4f} vs {p_mlp['ece_m0']:.4f} | {p_lr['ece_tx']:.4f} vs {p_lr['ece_m0']:.4f} | ≤ ECE_m0 + 0.015 |",
        f"| TPR@FPR=5% / 1% (`M_tx` vs `M_0`) | {p_mlp['M_tx_tpr@5']:.3f}/{p_mlp['M_tx_tpr@1']:.3f} vs {p_mlp['M_0_tpr@5']:.3f}/{p_mlp['M_0_tpr@1']:.3f} | {p_lr['M_tx_tpr@5']:.3f}/{p_lr['M_tx_tpr@1']:.3f} vs {p_lr['M_0_tpr@5']:.3f}/{p_lr['M_0_tpr@1']:.3f} | — |",
        f"| **Gate B PASS** | **{pass_mlp}** | **{pass_lr}** | all 5 |",
        "",
        "## Per-Fold Breakdown (`C_expert + C_multi`)",
        "",
        "| Fold | n | MLP `M_tx` | MLP `M_0` | MLP Δ | LR `M_tx` | LR `M_0` | LR Δ | `M_zs` | `M_tx_zs_min` |",
        "|-----:|--:|-----------:|----------:|------:|----------:|---------:|-----:|-------:|--------------:|",
    ]
    for _, r in fold_df.iterrows():
        lines.append(
            f"| {int(r['fold'])} | {int(r['n_em'])} | {r['MLP_tx']:.4f} | {r['MLP_m0']:.4f} | {r['MLP_tx']-r['MLP_m0']:+.4f} | "
            f"{r['LR_tx']:.4f} | {r['LR_m0']:.4f} | {r['LR_tx']-r['LR_m0']:+.4f} | {r['zs']:.4f} | {r['tx_zs_min']:.4f} |"
        )

    lines += [
        "",
        "## Zero-Shot Clinical Check (`C_expert + C_multi`, Zero ClinVar Labels)",
        "",
    ]
    d = oof[oof["cohort"].isin(["C_expert", "C_multi"])]
    b_tz = paired_cluster_boot(d, "M_tx_zs_min", "M_zs")
    lines += [
        f"- `M_zs` (`-esm_llr`) AUROC = **{roc_auc_score(d.label, d.M_zs):.4f}**, AUPRC = {average_precision_score(d.label, d.M_zs):.4f}",
        f"- `M_tx_zs_mean` (`-mean Δf_vec`) AUROC = **{roc_auc_score(d.label, d.M_tx_zs_mean):.4f}**, AUPRC = {average_precision_score(d.label, d.M_tx_zs_mean):.4f}",
        f"- `M_tx_zs_min` (`-min Δf_vec`) AUROC = **{roc_auc_score(d.label, d.M_tx_zs_min):.4f}**, AUPRC = {average_precision_score(d.label, d.M_tx_zs_min):.4f} "
        f"(**ΔAUROC = {roc_auc_score(d.label, d.M_tx_zs_min) - roc_auc_score(d.label, d.M_zs):+.4f}**, 95% CI [{b_tz['ci_auroc_lo']:+.4f}, {b_tz['ci_auroc_hi']:+.4f}], `P_boot = {b_tz['p_auroc_a_gt_b']:.3f}`)",
        "",
    ]

    for fam in ["MLP_matched", "LR_matched"]:
        sub = gate_df[gate_df["family"] == fam]
        lines += [
            f"## All Cohorts — `{fam}`",
            "",
            "| slice | n | genes | clusters | π⁺ | AUROC_tx | AUROC_m0 | AUROC_trunk_only | AUROC_zs | ΔAUROC | P_boot | AUPRC_tx | ECE_tx | TPR@5% | TPR@1% |",
            "|-------|--:|------:|---------:|---:|---------:|---------:|-----------------:|---------:|-------:|-------:|---------:|-------:|-------:|-------:|",
        ]
        for _, r in sub.iterrows():
            if r.get("n", 0) == 0 or pd.isna(r.get("M_tx_auroc", np.nan)):
                lines.append(f"| {r['slice']} | {int(r.get('n', 0))} | — | — | — | — | — | — | — | — | — | — | — | — | — |")
                continue
            lines.append(
                f"| {r['slice']} | {int(r['n'])} | {int(r['n_genes'])} | {int(r['n_clusters'])} | {r['pi_plus']:.3f} | "
                f"{r['M_tx_auroc']:.4f} | {r['M_0_auroc']:.4f} | {r['M_tx_trunk_only_auroc']:.4f} | {r['M_zs_auroc']:.4f} | "
                f"{r['delta_auroc_tx_m0']:+.4f} | {r['p_boot_tx_gt_m0']:.3f} | {r['M_tx_auprc']:.4f} | {r['ece_tx']:.4f} | "
                f"{r['M_tx_tpr@5']:.3f} | {r['M_tx_tpr@1']:.3f} |"
            )
        lines.append("")

    # Legacy reference note
    leg_row = gate_df[(gate_df["family"] == "MLP_matched") & (gate_df["slice"] == "legacy_42gene_am_overlap")]
    if len(leg_row) and pd.notna(leg_row.iloc[0].get("ref_am_auroc", np.nan)):
        lr0 = leg_row.iloc[0]
        lines += [
            "## Legacy 42-Gene External Reference (Read-Only)",
            "",
            f"- Overlap with archived `v3_oof_predictions.csv` (`n = {int(lr0['ref_overlap_n'])}` finite AM rows):",
            f"  - Archived **Ensemble v3 OOF** AUROC = `{lr0['ref_v3_auroc']:.4f}`",
            f"  - **AlphaMissense** (external reference ceiling) AUROC = `{lr0['ref_am_auroc']:.4f}`",
            f"  - Phase 4 Hard Transfer `M_tx_MLP` AUROC on legacy overlap = `{lr0['M_tx_auroc']:.4f}` (`M_0_MLP` = `{lr0['M_0_auroc']:.4f}`)",
            "",
        ]

    lines += [
        "## Notes",
        "",
        "- `C_no_ps3_bs3`: `n = 0` (`ps3_bs3_flag` is `unknown` across NCBI `variant_summary.txt.gz`; ClinVar XML/ClinGen VCEP evidence parsing required to confirm absence).",
        "- Soft Transfer deferred (optional secondary calibration report; never mixed into Gate B).",
        "",
        "**STOP — Phase 5 not started.**",
    ]
    (REPORTS / "PHASE4_SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {REPORTS / 'PHASE4_SUMMARY.md'}")


if __name__ == "__main__":
    main()
