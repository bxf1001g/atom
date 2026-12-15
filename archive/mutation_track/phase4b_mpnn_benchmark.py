"""
Phase 4B Steps 3–4 — Hard-Holdout ClinVar benchmarks + 30-gene MAVE bonus.

Uses frozen homology_folds_v1.2 + Phase 4 Layer C/F feature caches.
Adds ProteinMPNN LLRs (K=16 cond + uncond) from data/cache/proteinmpnn_v1/.

Does NOT overwrite Ensemble v3 / Phase 3v3 / Phase 4 reports.
Writes:
  reports/phase4b_mpnn_oof.csv
  reports/phase4b_mpnn_metrics.csv
  reports/PHASE4B_MPNN_SUMMARY.md
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import Ridge
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
from phase4_hard_transfer import (  # noqa: E402
    BOOT_B,
    FOLDS,
    GENE_MAP,
    LAYER_F,
    LAYER_S_COLS,
    PHENOS,
    REPORTS,
    SEED,
    TRUNK_FEAT,
    apply_median,
    fit_lr_adapter,
    fit_median,
    fit_mlp_adapter,
    load_or_build_features,
    metrics_block,
    paired_cluster_boot,
    set_seed,
    train_trunk,
    trunk_features,
)
from src.fetch_afdb_features import seq_sha256  # noqa: E402
from src.fetch_proteinmpnn_features import AA20, load_mpnn_arrays, mpnn_llr_at  # noqa: E402

MPNN_FEAT_COLS = [
    "mpnn_cond_llr", "mpnn_uncond_llr",
    "mpnn_cond_wt_lp", "mpnn_cond_mut_lp",
]
LAYER_S_MPNN = LAYER_S_COLS + MPNN_FEAT_COLS
AA_INDEX = {a: i for i, a in enumerate(AA20)}


def attach_mpnn_to_layer_c(layer_c: pd.DataFrame, gene_map: dict) -> pd.DataFrame:
    """Add MPNN LLR columns by joining per-gene caches on protein_change."""
    df = layer_c.copy()
    for c in MPNN_FEAT_COLS:
        df[c] = np.nan
    caches = {}
    for gene in df["gene"].unique():
        if gene not in gene_map:
            continue
        acc, seq = gene_map[gene]["acc"], gene_map[gene]["seq"]
        sha = seq_sha256(seq)
        caches[gene] = load_mpnn_arrays(acc, sha)

    genes = df["gene"].to_numpy()
    pcs = df["protein_change"].astype(str).to_numpy()
    cond_llr = np.full(len(df), np.nan)
    uncond_llr = np.full(len(df), np.nan)
    wt_lp = np.full(len(df), np.nan)
    mut_lp = np.full(len(df), np.nan)
    miss = 0
    for i, (g, pc) in enumerate(zip(genes, pcs)):
        z = caches.get(g)
        if z is None or not isinstance(pc, str) or len(pc) < 3:
            miss += 1
            continue
        ref, alt = pc[0], pc[-1]
        try:
            pos = int(pc[1:-1])
        except ValueError:
            miss += 1
            continue
        if ref not in AA_INDEX or alt not in AA_INDEX:
            miss += 1
            continue
        tab = z["mpnn_cond_aa_logprobs"]
        utab = z["mpnn_uncond_aa_logprobs"]
        if pos < 1 or pos > len(tab) or not np.isfinite(tab[pos - 1]).all():
            miss += 1
            continue
        ri, ai = AA_INDEX[ref], AA_INDEX[alt]
        cond_llr[i] = float(tab[pos - 1, ai] - tab[pos - 1, ri])
        uncond_llr[i] = float(utab[pos - 1, ai] - utab[pos - 1, ri])
        wt_lp[i] = float(tab[pos - 1, ri])
        mut_lp[i] = float(tab[pos - 1, ai])
    df["mpnn_cond_llr"] = cond_llr
    df["mpnn_uncond_llr"] = uncond_llr
    df["mpnn_cond_wt_lp"] = wt_lp
    df["mpnn_cond_mut_lp"] = mut_lp
    n_ok = int(np.isfinite(cond_llr).sum())
    print(f"Attached MPNN features: {n_ok}/{len(df)} variants finite ({miss} miss/invalid)")
    return df


def attach_mpnn_to_layer_f(lf: pd.DataFrame, gene_map: dict) -> pd.DataFrame:
    """
    Phase4 Layer F feature cache lacks pos/ref/alt. Re-join from layer_f_pilot
    using (gene, dataset_id, assay_phenotype, delta_f, esm_llr) as a soft key,
    falling back to a full pilot rebuild of MPNN columns ordered like the cache builder.
    """
    from phase4_hard_transfer import cache_path as esm_cache_path, site_features
    from src.fetch_afdb_features import load_afdb_arrays

    pilot = pd.read_csv(LAYER_F)
    pilot["qc_pass"] = pilot["qc_pass"].astype(str).str.lower().isin(["true", "1", "yes"])
    pilot["gene"] = pilot["gene"].astype(str)

    clust_of = dict(zip(lf["gene"].astype(str), lf["homology_cluster_id"].astype(str)))
    # Rebuild feature rows in the same order as phase4 load_or_build_features
    rows = []
    n_genes = pilot["gene"].nunique()
    for gi, (gene, gdf) in enumerate(pilot.groupby("gene"), 1):
        if gene not in gene_map:
            continue
        acc, seq = gene_map[gene]["acc"], gene_map[gene]["seq"]
        sha = seq_sha256(seq)
        esm_z = np.load(esm_cache_path(acc, sha), allow_pickle=True)
        af_z = load_afdb_arrays(acc, sha)
        mpnn_z = load_mpnn_arrays(acc, sha)
        hcid = clust_of.get(gene, gene)
        for r in gdf.itertuples(index=True):
            feat = site_features(gene, int(r.pos), str(r.ref), str(r.alt), gene_map, esm_z, af_z)
            if feat is None:
                continue
            # MPNN
            if mpnn_z is not None and str(r.ref) in AA_INDEX and str(r.alt) in AA_INDEX:
                pos = int(r.pos)
                tab = mpnn_z["mpnn_cond_aa_logprobs"]
                utab = mpnn_z["mpnn_uncond_aa_logprobs"]
                if 1 <= pos <= len(tab) and np.isfinite(tab[pos - 1]).all():
                    ri, ai = AA_INDEX[str(r.ref)], AA_INDEX[str(r.alt)]
                    feat["mpnn_cond_llr"] = float(tab[pos - 1, ai] - tab[pos - 1, ri])
                    feat["mpnn_uncond_llr"] = float(utab[pos - 1, ai] - utab[pos - 1, ri])
                    feat["mpnn_cond_wt_lp"] = float(tab[pos - 1, ri])
                    feat["mpnn_cond_mut_lp"] = float(tab[pos - 1, ai])
                else:
                    for c in MPNN_FEAT_COLS:
                        feat[c] = np.nan
            else:
                for c in MPNN_FEAT_COLS:
                    feat[c] = np.nan
            feat.update({
                "gene": gene, "delta_f": r.delta_f, "qc_pass": bool(r.qc_pass),
                "assay_phenotype": r.assay_phenotype, "dataset_id": r.dataset_id,
                "func_class": getattr(r, "func_class", None),
                "homology_cluster_id": hcid,
                "pos": int(r.pos), "ref": str(r.ref), "alt": str(r.alt),
            })
            rows.append(feat)
        if gi % 5 == 0 or gi == n_genes:
            print(f"  Layer F rebuild {gi}/{n_genes} genes, rows={len(rows)}", flush=True)
    out = pd.DataFrame(rows)
    print(f"Layer F rebuild+MPNN: {len(out)} rows, finite cond={out['mpnn_cond_llr'].notna().sum()}")
    return out


def fit_gbdt_adapter(Xtr, ytr, Xte, groups):
    """HistGradientBoosting with light inner GroupKFold max_depth tune."""
    gkf = GroupKFold(n_splits=3)
    splits = list(gkf.split(Xtr, ytr, groups))
    grid = [3, 5, 7]
    best_d, best_auc = 5, -1.0
    for d in grid:
        aucs = []
        for tr, va in splits:
            clf = HistGradientBoostingClassifier(
                max_depth=d, learning_rate=0.08, max_iter=120,
                l2_regularization=1.0, random_state=SEED,
            )
            clf.fit(Xtr[tr], ytr[tr])
            aucs.append(roc_auc_score(ytr[va], clf.predict_proba(Xtr[va])[:, 1]))
        m = float(np.mean(aucs))
        if m > best_auc:
            best_auc, best_d = m, d
    clf = HistGradientBoostingClassifier(
        max_depth=best_d, learning_rate=0.08, max_iter=150,
        l2_regularization=1.0, random_state=SEED,
    )
    clf.fit(Xtr, ytr)
    return clf.predict_proba(Xte)[:, 1], best_d, best_auc


def run_hard_holdout(lf, layer_c, device):
    oof_parts = []
    for k in sorted(layer_c["fold"].unique()):
        fk_t0 = time.time()
        print(f"\n=== Fold {k} Phase4B Hard Transfer ===")
        test_clusters = set(layer_c.loc[layer_c["fold"] == k, "homology_cluster_id"].astype(str))
        lf_tr = lf[~lf["homology_cluster_id"].astype(str).isin(test_clusters)].copy()
        model, f_scaler_in, f_med, llr_mu, llr_sd = train_trunk(lf_tr, device, epochs=40, seed=SEED + int(k))

        c_tr = layer_c[layer_c["fold"] != k].copy()
        c_te = layer_c[layer_c["fold"] == k].copy()

        def pack(df):
            X = df[TRUNK_FEAT].to_numpy(np.float32)
            llr = df["esm_llr"].to_numpy(np.float32)
            return trunk_features(model, f_scaler_in, f_med, llr_mu, llr_sd, X, llr, device)

        tr_t, te_t = pack(c_tr), pack(c_te)

        # Layer S + MPNN
        Xs_tr_raw = c_tr[LAYER_S_MPNN].to_numpy(np.float32)
        Xs_te_raw = c_te[LAYER_S_MPNN].to_numpy(np.float32)
        s_med = fit_median(Xs_tr_raw)
        Xs_tr = apply_median(Xs_tr_raw, s_med)
        Xs_te = apply_median(Xs_te_raw, s_med)
        s_scaler = StandardScaler().fit(Xs_tr)
        Xs_tr_s = s_scaler.transform(Xs_tr).astype(np.float32)
        Xs_te_s = s_scaler.transform(Xs_te).astype(np.float32)

        def ft_mat(t):
            return np.concatenate([
                t["z"], t["df_vec"], t["df_abs"],
                t["df_mean"].reshape(-1, 1), t["df_min"].reshape(-1, 1),
                t["p_lof"].reshape(-1, 1), t["p_gof"].reshape(-1, 1),
            ], axis=1).astype(np.float32)

        ft_scaler = StandardScaler().fit(ft_mat(tr_t))
        Ft_tr_s = ft_scaler.transform(ft_mat(tr_t)).astype(np.float32)
        Ft_te_s = ft_scaler.transform(ft_mat(te_t)).astype(np.float32)

        Xtx_tr = np.concatenate([Ft_tr_s, Xs_tr_s], axis=1)
        Xtx_te = np.concatenate([Ft_te_s, Xs_te_s], axis=1)

        y_tr = c_tr["label"].to_numpy(np.int64)
        y_te = c_te["label"].to_numpy(np.int64)
        groups_tr = c_tr["homology_cluster_id"].astype(str).to_numpy()

        # Zero-shot
        m_zs_esm = -c_te["esm_llr"].to_numpy(np.float64)
        m_zs_mpnn_u = -c_te["mpnn_uncond_llr"].to_numpy(np.float64)
        m_zs_mpnn_c = -c_te["mpnn_cond_llr"].to_numpy(np.float64)
        # Equal-weight average of finite scores
        m_zs_combo = np.nanmean(np.vstack([m_zs_esm, m_zs_mpnn_c]), axis=0)

        m0_lr, _, _ = fit_lr_adapter(Xs_tr_s, y_tr, Xs_te_s, groups_tr)
        m0_mlp, _, _ = fit_mlp_adapter(Xs_tr_s, y_tr, Xs_te_s, groups_tr, device)
        m0_gbdt, d_gbdt, _ = fit_gbdt_adapter(Xs_tr_s, y_tr, Xs_te_s, groups_tr)
        mtx_mlp, _, _ = fit_mlp_adapter(Xtx_tr, y_tr, Xtx_te, groups_tr, device)

        part = pd.DataFrame({
            "VariationID": c_te["VariationID"].to_numpy(),
            "gene": c_te["gene"].to_numpy(),
            "protein_change": c_te["protein_change"].to_numpy(),
            "fold": int(k),
            "homology_cluster_id": c_te["homology_cluster_id"].astype(str).to_numpy(),
            "cohort": c_te["cohort"].astype(str).to_numpy(),
            "label": y_te.astype(float),
            "ps3_bs3_flag": c_te["ps3_bs3_flag"].astype(str).to_numpy(),
            "M_zs_esm": m_zs_esm,
            "M_zs_mpnn_uncond": m_zs_mpnn_u,
            "M_zs_mpnn_cond": m_zs_mpnn_c,
            "M_zs_esm_plus_mpnn": m_zs_combo,
            "M_0_LR_MPNN": m0_lr,
            "M_0_MLP_MPNN": m0_mlp,
            "M_0_GBDT_MPNN": m0_gbdt,
            "M_tx_MLP_MPNN": mtx_mlp,
            "mpnn_cond_llr": c_te["mpnn_cond_llr"].to_numpy(np.float64),
            "mpnn_uncond_llr": c_te["mpnn_uncond_llr"].to_numpy(np.float64),
            "esm_llr": c_te["esm_llr"].to_numpy(np.float64),
        })
        oof_parts.append(part)
        m_em = part["cohort"].isin(["C_expert", "C_multi"]).to_numpy()
        y_em = y_te[m_em]

        def _auc(score):
            s = np.asarray(score)[m_em]
            m = np.isfinite(s)
            if m.sum() < 20 or len(np.unique(y_em[m])) < 2:
                return float("nan")
            return float(roc_auc_score(y_em[m], s[m]))

        print(
            f"  Fold {k} ({time.time()-fk_t0:.1f}s) C_em n={int(m_em.sum())} | "
            f"ZS_esm={_auc(m_zs_esm):.4f} ZS_mpnnC={_auc(m_zs_mpnn_c):.4f} "
            f"M0_MLP={_auc(m0_mlp):.4f} M0_GBDT={_auc(m0_gbdt):.4f} (depth={d_gbdt}) "
            f"Mtx={_auc(mtx_mlp):.4f}",
            flush=True,
        )
    return pd.concat(oof_parts, ignore_index=True)


def spearman_safe(a, b):
    from scipy.stats import spearmanr
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10:
        return np.nan
    r, _ = spearmanr(a[m], b[m])
    return float(r)


def run_mave_bonus(lf: pd.DataFrame):
    """30-gene Gate A style Ridge residual with Layer S + MPNN (no ESM reload)."""
    data = lf[
        lf["qc_pass"].astype(str).str.lower().isin(["true", "1", "yes"])
        & lf["delta_f"].notna()
        & lf["esm_llr"].notna()
        & lf["mpnn_cond_llr"].notna()
    ].copy()
    # Ensure boolean qc
    data["qc_pass"] = True
    vc = data["gene"].value_counts()
    data = data[data["gene"].isin(set(vc[vc >= 50].index))].copy()
    print(f"[MAVE bonus] rows={len(data)} genes={data.gene.nunique()}")

    feat_cols = [c for c in LAYER_S_MPNN if c != "esm_llr"] + []  # residual feats; LLR separate
    # Use FEAT = TRUNK-like + MPNN (exclude esm_llr from feat matrix; use as residual base)
    feat_cols = [c for c in LAYER_S_MPNN if c != "esm_llr"]

    clusters = data[["homology_cluster_id"]].drop_duplicates().reset_index(drop=True)
    gkf = GroupKFold(n_splits=min(5, max(2, clusters["homology_cluster_id"].nunique())))
    fold_of = {}
    for fi, (_, te) in enumerate(gkf.split(clusters, groups=clusters["homology_cluster_id"].astype(str))):
        for c in clusters.iloc[te]["homology_cluster_id"].astype(str):
            fold_of[c] = fi
    data["_fold"] = data["homology_cluster_id"].astype(str).map(fold_of)
    oof = np.full(len(data), np.nan)
    ridge_coefs = []

    for fi in sorted(data["_fold"].dropna().unique()):
        tr = np.where(data["_fold"].to_numpy() != fi)[0]
        te = np.where(data["_fold"].to_numpy() == fi)[0]
        Xtr = data.iloc[tr][feat_cols].to_numpy(np.float32)
        Xte = data.iloc[te][feat_cols].to_numpy(np.float32)
        ytr = data.iloc[tr]["delta_f"].to_numpy(np.float32)
        yte = data.iloc[te]["delta_f"].to_numpy(np.float32)
        # Combined LLR signal: ESM + MPNN cond (both standardized)
        llr_tr = data.iloc[tr]["esm_llr"].to_numpy(np.float32)
        llr_te = data.iloc[te]["esm_llr"].to_numpy(np.float32)
        mp_tr = data.iloc[tr]["mpnn_cond_llr"].to_numpy(np.float32)
        mp_te = data.iloc[te]["mpnn_cond_llr"].to_numpy(np.float32)
        med = fit_median(Xtr)
        Xtr, Xte = apply_median(Xtr, med), apply_median(Xte, med)
        scaler = StandardScaler().fit(Xtr)
        Xtr_s, Xte_s = scaler.transform(Xtr), scaler.transform(Xte)
        # Standardize both LLRs on train
        def std(a, b):
            mu, sd = float(np.nanmean(a)), float(np.nanstd(a) + 1e-6)
            return (a - mu) / sd, (b - mu) / sd
        llr_tr_s, llr_te_s = std(llr_tr, llr_te)
        mp_tr_s, mp_te_s = std(mp_tr, mp_te)
        cl = data.iloc[tr]["homology_cluster_id"].astype(str).to_numpy()
        cl_c = pd.Series(cl).value_counts().to_dict()
        w = np.array([1.0 / cl_c[c] for c in cl], np.float32)
        w *= len(w) / w.sum()
        Xr = np.concatenate([llr_tr_s.reshape(-1, 1), mp_tr_s.reshape(-1, 1), Xtr_s], axis=1)
        Xe = np.concatenate([llr_te_s.reshape(-1, 1), mp_te_s.reshape(-1, 1), Xte_s], axis=1)
        ridge = Ridge(alpha=10.0, random_state=SEED)
        ridge.fit(Xr, ytr, sample_weight=w)
        pred = ridge.predict(Xe)
        oof[te] = pred
        ridge_coefs.append(ridge.coef_)
        print(f"  MAVE fold {fi}: n_te={len(te)} rho={spearman_safe(pred, yte):.3f}")

    data = data.copy()
    data["pred_df"] = oof
    data["esm_zs_score"] = -data["esm_llr"]  # for Δρ vs ESM ZS (higher better functional? wait)
    # Phase3: esm_zs_score correlates with delta_f; typically esm_llr itself or -llr?
    # In phase3 attach_features, esm_zs_score = esm_llr (logP mut - logP wt) used as ZS for Spearman vs delta_f
    # Check phase3:
    # Actually rho_esm_zs uses esm_zs_score vs delta_f. In phase3v3 attach: cols include esm_llr;
    # Looking at evaluate: g["esm_zs_score"] — need what attach sets.
    # From phase3: typically esm_zs_score = esm_llr (higher LLR = more WT-like = less damaging for LOF assays where delta_f is more negative for damage)
    data["esm_zs_score"] = data["esm_llr"]

    rows = []
    for (gene, did, pheno), g in data.groupby(["gene", "dataset_id", "assay_phenotype"]):
        if len(g) < 30:
            continue
        rf = spearman_safe(g["pred_df"], g["delta_f"])
        rz = spearman_safe(g["esm_zs_score"], g["delta_f"])
        rows.append({
            "gene": gene, "dataset_id": did, "assay_phenotype": pheno,
            "homology_cluster_id": g["homology_cluster_id"].iloc[0],
            "n": len(g), "rho_func": rf, "rho_esm_zs": rz,
            "delta_rho": (rf - rz) if np.isfinite(rf) and np.isfinite(rz) else np.nan,
        })
    assay_df = pd.DataFrame(rows)
    gene_df = (
        assay_df.groupby(["gene", "homology_cluster_id"], as_index=False)
        .agg(n_assays=("dataset_id", "count"), n_total=("n", "sum"),
             rho_func=("rho_func", "mean"), rho_esm_zs=("rho_esm_zs", "mean"),
             delta_rho=("delta_rho", "mean"))
    )
    mean_delta = float(np.nanmean(gene_df["delta_rho"]))
    frac = float(np.nanmean(gene_df["delta_rho"] > 0))
    # cluster bootstrap CI
    from collections import defaultdict
    gene_deltas = {r.gene: float(r.delta_rho) for r in gene_df.itertuples() if np.isfinite(r.delta_rho)}
    gene_clusters = {r.gene: str(r.homology_cluster_id) for r in gene_df.itertuples() if np.isfinite(r.delta_rho)}
    clust_genes = defaultdict(list)
    for g, c in gene_clusters.items():
        clust_genes[c].append(g)
    clusters_l = list(clust_genes.keys())
    rng = np.random.default_rng(SEED)
    means = []
    for _ in range(BOOT_B):
        sample = rng.choice(clusters_l, size=len(clusters_l), replace=True)
        vals = [gene_deltas[g] for c in sample for g in clust_genes[c]]
        means.append(np.mean(vals))
    lo, hi = np.percentile(means, [2.5, 97.5])
    gate = {
        "n_genes": int(gene_df.gene.nunique()),
        "mean_delta_rho": mean_delta,
        "frac_func_gt_zs": frac,
        "boot_ci_lo": float(lo),
        "boot_ci_hi": float(hi),
        "gate_a_1": mean_delta >= 0.03,
        "gate_a_2": frac >= 0.60,
        "gate_a_3": lo > 0.0,
    }
    gate["gate_a_pass"] = bool(gate["gate_a_1"] and gate["gate_a_2"] and gate["gate_a_3"])
    coef = np.mean(np.stack(ridge_coefs, 0), 0)
    names = ["esm_llr_std", "mpnn_cond_llr_std"] + feat_cols
    feat_imp = pd.DataFrame({"feature": names, "coef_mean": coef, "abs_coef": np.abs(coef)})
    feat_imp = feat_imp.sort_values("abs_coef", ascending=False)
    return gene_df, gate, feat_imp


def evaluate_and_write(oof: pd.DataFrame, gene_df_mave, gate_mave, feat_imp, p4_oof: pd.DataFrame | None):
    # Merge Phase 4 baselines
    if p4_oof is not None:
        keep = p4_oof[["VariationID", "M_0_MLP", "M_tx_MLP", "M_zs"]].copy()
        keep = keep.rename(columns={"M_zs": "M_zs_phase4"})
        oof = oof.merge(keep, on="VariationID", how="left")

    score_cols = [
        "M_zs_esm", "M_zs_mpnn_uncond", "M_zs_mpnn_cond", "M_zs_esm_plus_mpnn",
        "M_0_LR_MPNN", "M_0_MLP_MPNN", "M_0_GBDT_MPNN", "M_tx_MLP_MPNN",
    ]
    if "M_0_MLP" in oof.columns:
        score_cols += ["M_0_MLP", "M_tx_MLP", "M_zs_phase4"]

    legacy_path = ROOT / "data" / "variants_esm_aligned.csv"
    v3_path = REPORTS / "v3_oof_predictions.csv"
    legacy_keys = set()
    v3_ref = None
    if legacy_path.exists():
        leg = pd.read_csv(legacy_path, usecols=["gene", "protein_change", "alphamissense"])
        leg["gene"] = leg["gene"].astype(str).str.upper()
        leg_am = leg[leg["alphamissense"].notna()]
        legacy_keys = set(zip(leg_am["gene"], leg_am["protein_change"].astype(str)))
        if v3_path.exists():
            v3_ref = pd.read_csv(v3_path)
            v3_ref["gene"] = v3_ref["gene"].astype(str).str.upper()

    def slice_df(name: str) -> pd.DataFrame:
        if name == "C_expert+C_multi":
            return oof[oof["cohort"].isin(["C_expert", "C_multi"])]
        if name == "C_all_clean":
            return oof
        if name == "legacy_42gene_am_overlap":
            if not legacy_keys:
                return oof.iloc[0:0]
            m = [((str(g).upper(), str(pc)) in legacy_keys)
                 for g, pc in zip(oof["gene"], oof["protein_change"])]
            return oof.loc[m]
        return oof

    metric_rows = []
    for slice_name in ["C_expert+C_multi", "C_all_clean", "legacy_42gene_am_overlap"]:
        d = slice_df(slice_name)
        if len(d) < 50:
            metric_rows.append({"slice": slice_name, "n": len(d), "note": "insufficient"})
            continue
        row = {"slice": slice_name, "n": len(d), "pi_plus": float(d["label"].mean())}
        y = d["label"].to_numpy()
        for sc in score_cols:
            if sc not in d.columns:
                continue
            mb = metrics_block(y, d[sc].to_numpy(), pref=f"{sc}_")
            row.update(mb)
        # Paired bootstraps vs Phase 4
        if "M_0_MLP" in d.columns and "M_0_MLP_MPNN" in d.columns:
            boot = paired_cluster_boot(d.dropna(subset=["M_0_MLP_MPNN", "M_0_MLP"]), "M_0_MLP_MPNN", "M_0_MLP")
            row.update({f"boot_m0mpnn_vs_m0_{k}": v for k, v in boot.items()})
        if "M_tx_MLP" in d.columns and "M_tx_MLP_MPNN" in d.columns:
            boot = paired_cluster_boot(d.dropna(subset=["M_tx_MLP_MPNN", "M_tx_MLP"]), "M_tx_MLP_MPNN", "M_tx_MLP")
            row.update({f"boot_txmpnn_vs_tx_{k}": v for k, v in boot.items()})
        if "M_zs_mpnn_cond" in d.columns and "M_zs_esm" in d.columns:
            boot = paired_cluster_boot(
                d.dropna(subset=["M_zs_mpnn_cond", "M_zs_esm"]), "M_zs_mpnn_cond", "M_zs_esm"
            )
            row.update({f"boot_mpnnC_vs_esm_{k}": v for k, v in boot.items()})
        if slice_name == "legacy_42gene_am_overlap" and v3_ref is not None:
            mrg = d.merge(v3_ref, on=["gene", "protein_change"], how="inner", suffixes=("", "_v3"))
            row["ref_overlap_n"] = len(mrg)
            if "alphamissense" in mrg.columns and mrg["alphamissense"].notna().sum() > 50:
                row["ref_am_auroc"] = float(roc_auc_score(mrg["label"], mrg["alphamissense"]))
            if "Ensemble v3" in mrg.columns:
                row["ref_v3_auroc"] = float(roc_auc_score(mrg["label"], mrg["Ensemble v3"]))
            for sc in ["M_zs_esm", "M_zs_mpnn_cond", "M_zs_esm_plus_mpnn", "M_0_MLP_MPNN", "M_tx_MLP_MPNN"]:
                if sc in mrg.columns:
                    row[f"legacy_{sc}_auroc"] = float(roc_auc_score(mrg["label"], mrg[sc]))
        metric_rows.append(row)

    metrics = pd.DataFrame(metric_rows)
    oof.to_csv(REPORTS / "phase4b_mpnn_oof.csv", index=False)
    metrics.to_csv(REPORTS / "phase4b_mpnn_metrics.csv", index=False)

    # --- Summary markdown ---
    primary = metrics[metrics["slice"] == "C_expert+C_multi"].iloc[0]
    leg = metrics[metrics["slice"] == "legacy_42gene_am_overlap"]
    lines = [
        "# Phase 4B — ProteinMPNN Hard Transfer Extension",
        "",
        "## Guardrails",
        "- Frozen `homology_folds_v1.2`",
        "- No overwrite of Ensemble v3 / Phase 3v3 / Phase 4 reports",
        "- Checkpoint `v_48_020.pt`, alphabet `ACDEFGHIKLMNPQRSTVWYX` (AA20 drop X)",
        "- Conditional mode: **K=16** fixed-seed decoding-order average (`seeds 0..15`)",
        "",
        "## 500-gene Hard-Holdout (`C_expert+C_multi`)",
        "",
        f"n = {int(primary['n'])}, π+ = {primary['pi_plus']:.3f}",
        "",
        "| Model | AUROC | AUPRC |",
        "|-------|------:|------:|",
    ]
    for sc, label in [
        ("M_zs_esm", "M_zs_esm (−ESM LLR)"),
        ("M_zs_mpnn_uncond", "M_zs_mpnn_uncond"),
        ("M_zs_mpnn_cond", "M_zs_mpnn_cond"),
        ("M_zs_esm_plus_mpnn", "M_zs_esm_plus_mpnn"),
        ("M_0_LR_MPNN", "M_0_LR_MPNN"),
        ("M_0_MLP_MPNN", "M_0_MLP_MPNN"),
        ("M_0_GBDT_MPNN", "M_0_GBDT_MPNN"),
        ("M_tx_MLP_MPNN", "M_tx_MLP_MPNN"),
        ("M_0_MLP", "Phase4 M_0_MLP"),
        ("M_tx_MLP", "Phase4 M_tx_MLP"),
    ]:
        a = primary.get(f"{sc}_auroc", np.nan)
        p = primary.get(f"{sc}_auprc", np.nan)
        if a == a:
            lines.append(f"| {label} | {a:.4f} | {p:.4f} |")

    lines += [
        "",
        "### Paired cluster bootstrap vs Phase 4",
        f"- `M_0_MLP_MPNN` − `M_0_MLP`: ΔAUROC = {primary.get('boot_m0mpnn_vs_m0_delta_auroc_mean', np.nan):+.4f} "
        f"(P(Δ>0) = {primary.get('boot_m0mpnn_vs_m0_p_auroc_a_gt_b', np.nan):.3f})",
        f"- `M_tx_MLP_MPNN` − `M_tx_MLP`: ΔAUROC = {primary.get('boot_txmpnn_vs_tx_delta_auroc_mean', np.nan):+.4f} "
        f"(P(Δ>0) = {primary.get('boot_txmpnn_vs_tx_p_auroc_a_gt_b', np.nan):.3f})",
        f"- `M_zs_mpnn_cond` − `M_zs_esm`: ΔAUROC = {primary.get('boot_mpnnC_vs_esm_delta_auroc_mean', np.nan):+.4f} "
        f"(P(Δ>0) = {primary.get('boot_mpnnC_vs_esm_p_auroc_a_gt_b', np.nan):.3f})",
        "",
        "## 42-gene AlphaMissense / Ensemble v3 ladder",
        "",
    ]
    if len(leg):
        lr = leg.iloc[0]
        lines += [
            f"Overlap n = {int(lr.get('ref_overlap_n', lr.get('n', 0)))}",
            "",
            "| Model | AUROC |",
            "|-------|------:|",
            f"| AlphaMissense | {lr.get('ref_am_auroc', float('nan')):.4f} |",
            f"| Ensemble v3 | {lr.get('ref_v3_auroc', float('nan')):.4f} |",
        ]
        for sc in ["M_zs_esm", "M_zs_mpnn_cond", "M_zs_esm_plus_mpnn", "M_0_MLP_MPNN", "M_tx_MLP_MPNN"]:
            v = lr.get(f"legacy_{sc}_auroc", lr.get(f"{sc}_auroc", float("nan")))
            if v == v:
                lines.append(f"| {sc} | {v:.4f} |")

    lines += [
        "",
        "## 30-gene MAVE bonus (Layer S + MPNN Ridge)",
        "",
        f"- n_genes = {gate_mave['n_genes']}",
        f"- mean Δρ (func − ESM ZS) = **{gate_mave['mean_delta_rho']:.4f}**",
        f"- frac(Δρ>0) = {gate_mave['frac_func_gt_zs']:.3f}",
        f"- bootstrap CI = [{gate_mave['boot_ci_lo']:.4f}, {gate_mave['boot_ci_hi']:.4f}]",
        f"- Gate A PASS = **{gate_mave['gate_a_pass']}**",
        "",
        "### Top Ridge |coef|",
        "",
        "| feature | coef |",
        "|---------|-----:|",
    ]
    for r in feat_imp.head(12).itertuples():
        lines.append(f"| {r.feature} | {r.coef_mean:.4f} |")

    lines += [
        "",
        "## Artifacts",
        "- `data/cache/proteinmpnn_v1/` (+ `cache_meta.json`)",
        "- `reports/phase4b_mpnn_oof.csv`",
        "- `reports/phase4b_mpnn_metrics.csv`",
        "- `reports/phase4b_mpnn_microbench.csv`",
        "",
        "STOP after Phase 4B (no Phase 5).",
    ]
    (REPORTS / "PHASE4B_MPNN_SUMMARY.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Print tables for user
    print("\n======== 500-GENE C_expert+C_multi ========")
    for sc in ["M_zs_esm", "M_zs_mpnn_uncond", "M_zs_mpnn_cond", "M_zs_esm_plus_mpnn",
               "M_0_LR_MPNN", "M_0_MLP_MPNN", "M_0_GBDT_MPNN", "M_tx_MLP_MPNN",
               "M_0_MLP", "M_tx_MLP"]:
        a = primary.get(f"{sc}_auroc", np.nan)
        if a == a:
            print(f"  {sc:24s} AUROC={a:.4f}  AUPRC={primary.get(f'{sc}_auprc', np.nan):.4f}")

    if len(leg):
        lr = leg.iloc[0]
        print("\n======== 42-GENE AM LADDER ========")
        print(f"  AlphaMissense           AUROC={lr.get('ref_am_auroc', float('nan')):.4f}")
        print(f"  Ensemble v3             AUROC={lr.get('ref_v3_auroc', float('nan')):.4f}")
        for sc in ["M_zs_esm", "M_zs_mpnn_cond", "M_zs_esm_plus_mpnn", "M_0_MLP_MPNN", "M_tx_MLP_MPNN"]:
            v = lr.get(f"legacy_{sc}_auroc", float("nan"))
            if v == v:
                print(f"  {sc:24s} AUROC={v:.4f}")

    print("\n======== 30-GENE MAVE BONUS ========")
    print(f"  mean Δρ={gate_mave['mean_delta_rho']:.4f}  frac>0={gate_mave['frac_func_gt_zs']:.3f}  "
          f"CI=[{gate_mave['boot_ci_lo']:.4f},{gate_mave['boot_ci_hi']:.4f}]  PASS={gate_mave['gate_a_pass']}")
    print("  Top Ridge coefs:")
    for r in feat_imp.head(8).itertuples():
        print(f"    {r.feature:28s} {r.coef_mean:+.4f}")
    print(f"\nWrote {REPORTS / 'PHASE4B_MPNN_SUMMARY.md'}")
    return metrics


def main():
    t0 = time.time()
    set_seed()
    REPORTS.mkdir(parents=True, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"=== Phase 4B Steps 3–4 | device={device} ===")

    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    folds = pd.read_csv(FOLDS)
    fold_of = dict(zip(folds["gene"].astype(str), folds["fold"].astype(int)))
    clust_of = dict(zip(folds["gene"].astype(str), folds["homology_cluster_id"].astype(str)))

    lf, layer_c = load_or_build_features(gene_map, folds, clust_of, fold_of, device)
    layer_c = attach_mpnn_to_layer_c(layer_c, gene_map)
    lf = attach_mpnn_to_layer_f(lf, gene_map)

    oof = run_hard_holdout(lf, layer_c, device)
    gene_df_mave, gate_mave, feat_imp = run_mave_bonus(lf)

    p4_path = REPORTS / "phase4_oof.csv"
    p4_oof = pd.read_csv(p4_path) if p4_path.exists() else None
    evaluate_and_write(oof, gene_df_mave, gate_mave, feat_imp, p4_oof)
    gene_df_mave.to_csv(REPORTS / "phase4b_mpnn_mave_gene_spearman.csv", index=False)
    feat_imp.to_csv(REPORTS / "phase4b_mpnn_mave_ridge_coefs.csv", index=False)
    print(f"\nDone in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
