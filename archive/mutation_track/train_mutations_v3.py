"""
v3: AlphaMissense-inspired features + stronger models.

AlphaMissense's core signal is "how surprising is the alt amino acid at this
position, given evolution + structure". We approximate the evolutionary part
with ESM-2 650M:
  - masked-marginal log-likelihood ratio (mask the site, score alt vs ref)
  - position profile (20 amino-acid log-probs = learned conservation profile)
  - entropy / conservation of the site and its neighbourhood
Then we combine with our structure features using gradient boosting + MLP,
evaluated with gene-grouped CV, and compare to AlphaMissense with a
gene-cluster bootstrap.

alphamissense is NEVER used as a training feature.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import accuracy_score, average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset
from transformers import EsmForMaskedLM, EsmTokenizer

DATA_PATH = Path("data/variants_esm_aligned.csv")
SEQ_PATH = Path("data/uniprot_sequences.json")
SMALL_EMB_PATH = Path("data/esm_variant_embeddings.pt")
LM_CACHE = Path("data/esm650_features.npz")
REPORT_PATH = Path("reports/v3_vs_alphamissense.csv")
OOF_PATH = Path("reports/v3_oof_predictions.csv")

ESM_LM = "facebook/esm2_t33_650M_UR50D"
AAS = "ACDEFGHIKLMNPQRSTVWY"
WINDOW = 1022  # ESM-2 trained context (without CLS/EOS)
MASK_BATCH = 8
NEIGHBOUR = 7
SEED = 42
N_SPLITS = 5
N_BOOT = 1000

HONEST_FEATS = [
    "plddt",
    "plddt_window",
    "contacts_10A",
    "rel_position",
    "in_domain",
    "in_disordered_region",
    "near_functional_site",
    "blosum62",
    "hydrophobicity_delta",
    "abs_hydrophobicity_delta",
    "volume_delta",
    "abs_volume_delta",
    "charge_change",
    "involves_gly_or_pro",
    "involves_cys",
]


def set_seed(seed=SEED):
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def window_start(pos0: int, length: int) -> int:
    if length <= WINDOW:
        return 0
    return int(min(max(pos0 - WINDOW // 2, 0), length - WINDOW))


# ---------------------------------------------------------------------------
# ESM-2 650M: masked marginals at variant sites + WT marginals for every residue
# ---------------------------------------------------------------------------
def compute_lm_features(df: pd.DataFrame, seqs: dict[str, str], device: str):
    if LM_CACHE.exists():
        blob = np.load(LM_CACHE, allow_pickle=True)
        if int(blob["n"]) == len(df):
            print(f"Loaded cached ESM-650M features from {LM_CACHE}")
            return blob["masked"], blob["wt_site"], blob["win_entropy"], blob["win_pref"]

    print(f"Loading {ESM_LM} (first run downloads ~2.6 GB)...")
    tok = EsmTokenizer.from_pretrained(ESM_LM)
    model = EsmForMaskedLM.from_pretrained(ESM_LM, dtype=torch.float16).to(device).eval()
    aa_ids = torch.tensor(tok.convert_tokens_to_ids(list(AAS)), device=device)
    cls_id, eos_id, mask_id = tok.cls_token_id, tok.eos_token_id, tok.mask_token_id

    def aa_logprobs(logits_rows: torch.Tensor) -> np.ndarray:
        return torch.log_softmax(logits_rows[..., aa_ids].float(), dim=-1).cpu().numpy()

    # --- WT marginals: per-residue 20-AA log-probs for every protein ---
    wt_profiles: dict[str, np.ndarray] = {}
    uniprots = sorted(df["uniprot"].unique())
    print(f"WT marginals for {len(uniprots)} proteins...")
    for uid in uniprots:
        seq = seqs[uid]
        ids = tok(seq, add_special_tokens=False)["input_ids"]
        L = len(ids)
        prof = np.zeros((L, 20), dtype=np.float32)
        if L <= WINDOW:
            starts = [0]
        else:
            starts = list(range(0, L - WINDOW, WINDOW // 2)) + [L - WINDOW]
        best_dist = np.full(L, np.inf)
        for s in starts:
            inp = torch.tensor([[cls_id] + ids[s : s + WINDOW] + [eos_id]], device=device)
            with torch.no_grad():
                lp = aa_logprobs(model(input_ids=inp).logits[0, 1:-1])
            centre = s + min(WINDOW, L) / 2
            for j in range(lp.shape[0]):
                p = s + j
                d = abs(p - centre)
                if d < best_dist[p]:
                    best_dist[p] = d
                    prof[p] = lp[j]
        wt_profiles[uid] = prof

    # --- masked marginals at unique variant sites ---
    sites = df[["uniprot", "pos"]].drop_duplicates().reset_index(drop=True)
    print(f"Masked marginals for {len(sites):,} unique sites...")
    tokenized = {u: tok(seqs[u], add_special_tokens=False)["input_ids"] for u in uniprots}
    site_lp: dict[tuple[str, int], np.ndarray] = {}
    batch_inputs, batch_keys, batch_local = [], [], []

    def flush():
        if not batch_inputs:
            return
        maxlen = max(len(x) for x in batch_inputs)
        pad = tok.pad_token_id
        inp = torch.full((len(batch_inputs), maxlen), pad, device=device)
        att = torch.zeros_like(inp)
        for i, x in enumerate(batch_inputs):
            inp[i, : len(x)] = torch.tensor(x, device=device)
            att[i, : len(x)] = 1
        with torch.no_grad():
            logits = model(input_ids=inp, attention_mask=att).logits
        rows = logits[torch.arange(len(batch_inputs), device=device), torch.tensor(batch_local, device=device)]
        lp = aa_logprobs(rows)
        for k, v in zip(batch_keys, lp):
            site_lp[k] = v
        batch_inputs.clear()
        batch_keys.clear()
        batch_local.clear()

    for n, (uid, pos) in enumerate(sites.itertuples(index=False), 1):
        ids = tokenized[uid]
        p0 = int(pos) - 1
        s = window_start(p0, len(ids))
        win = list(ids[s : s + WINDOW])
        local = p0 - s
        win[local] = mask_id
        batch_inputs.append([cls_id] + win + [eos_id])
        batch_keys.append((uid, int(pos)))
        batch_local.append(local + 1)
        if len(batch_inputs) == MASK_BATCH:
            flush()
        if n % 500 == 0:
            print(f"  {n:,}/{len(sites):,}")
    flush()

    masked = np.stack([site_lp[(u, int(p))] for u, p in zip(df["uniprot"], df["pos"])])
    wt_site = np.stack([wt_profiles[u][int(p) - 1] for u, p in zip(df["uniprot"], df["pos"])])

    # neighbourhood conservation from WT profiles
    win_entropy = np.zeros(len(df), dtype=np.float32)
    win_pref = np.zeros(len(df), dtype=np.float32)
    for i, (u, p) in enumerate(zip(df["uniprot"], df["pos"])):
        prof = wt_profiles[u]
        seq = seqs[u]
        lo, hi = max(0, int(p) - 1 - NEIGHBOUR), min(len(prof), int(p) + NEIGHBOUR)
        probs = np.exp(prof[lo:hi])
        win_entropy[i] = float((-(probs * prof[lo:hi]).sum(axis=1)).mean())
        wt_idx = [AAS.find(seq[j]) for j in range(lo, hi)]
        win_pref[i] = float(np.mean([prof[lo + k, a] for k, a in enumerate(wt_idx) if a >= 0]))

    np.savez(LM_CACHE, n=len(df), masked=masked, wt_site=wt_site, win_entropy=win_entropy, win_pref=win_pref)
    print(f"Saved → {LM_CACHE}")
    del model
    torch.cuda.empty_cache()
    return masked, wt_site, win_entropy, win_pref


def lm_feature_frame(df, masked, wt_site, win_entropy, win_pref) -> pd.DataFrame:
    ref_idx = df["ref"].map(AAS.find).to_numpy()
    alt_idx = df["alt"].map(AAS.find).to_numpy()
    r = np.arange(len(df))
    mm_ref, mm_alt = masked[r, ref_idx], masked[r, alt_idx]
    wt_ref, wt_alt = wt_site[r, ref_idx], wt_site[r, alt_idx]
    mm_p = np.exp(masked)
    feats = {
        "esm_llr_masked": mm_alt - mm_ref,
        "esm_lp_ref": mm_ref,
        "esm_lp_alt": mm_alt,
        "esm_alt_vs_best": mm_alt - masked.max(axis=1),
        "esm_alt_rank": (masked > mm_alt[:, None]).sum(axis=1),
        "esm_entropy": -(mm_p * masked).sum(axis=1),
        "esm_llr_wt": wt_alt - wt_ref,
        "esm_win_entropy": win_entropy,
        "esm_win_pref": win_pref,
    }
    for k, aa in enumerate(AAS):
        feats[f"esm_prof_{aa}"] = masked[:, k]
    return pd.DataFrame(feats)


# ---------------------------------------------------------------------------
# Models
# ---------------------------------------------------------------------------
class MLP(nn.Module):
    def __init__(self, n_in: int):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(n_in, 256),
            nn.ReLU(),
            nn.Dropout(0.3),
            nn.Linear(256, 64),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(64, 1),
        )

    def forward(self, x):
        return self.net(x)


def fit_mlp(Xtr, ytr, Xte, device, epochs=40):
    scaler = StandardScaler()
    Xtr = scaler.fit_transform(Xtr).astype(np.float32)
    Xte = scaler.transform(Xte).astype(np.float32)
    model = MLP(Xtr.shape[1]).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-2)
    loss_fn = nn.BCEWithLogitsLoss()
    loader = DataLoader(
        TensorDataset(torch.from_numpy(Xtr), torch.from_numpy(ytr.astype(np.float32))),
        batch_size=256,
        shuffle=True,
    )
    model.train()
    for _ in range(epochs):
        for xb, yb in loader:
            xb, yb = xb.to(device), yb.to(device).unsqueeze(1)
            opt.zero_grad()
            loss_fn(model(xb), yb).backward()
            opt.step()
    model.eval()
    with torch.no_grad():
        return torch.sigmoid(model(torch.from_numpy(Xte).to(device)).squeeze(1)).cpu().numpy()


def fit_gbm(Xtr, ytr, Xte):
    clf = HistGradientBoostingClassifier(
        max_iter=500,
        learning_rate=0.04,
        max_leaf_nodes=31,
        min_samples_leaf=40,
        l2_regularization=1.0,
        random_state=SEED,
    )
    clf.fit(Xtr, ytr)
    return clf.predict_proba(Xte)[:, 1]


def metrics(y, s):
    return {
        "auc": roc_auc_score(y, s),
        "ap": average_precision_score(y, s),
        "acc": accuracy_score(y, (s >= 0.5).astype(int)),
    }


def gene_bootstrap_diff(df, a, b, n_boot=N_BOOT):
    """95% CI for AUC(a) - AUC(b), resampling whole genes."""
    rng = np.random.default_rng(SEED)
    genes = df["gene"].unique()
    idx_by_gene = {g: np.flatnonzero(df["gene"].to_numpy() == g) for g in genes}
    y = df["label"].to_numpy()
    diffs = []
    for _ in range(n_boot):
        pick = rng.choice(genes, size=len(genes), replace=True)
        idx = np.concatenate([idx_by_gene[g] for g in pick])
        if len(np.unique(y[idx])) < 2:
            continue
        diffs.append(roc_auc_score(y[idx], a[idx]) - roc_auc_score(y[idx], b[idx]))
    diffs = np.array(diffs)
    return diffs.mean(), np.percentile(diffs, 2.5), np.percentile(diffs, 97.5), (diffs > 0).mean()


def main():
    set_seed()
    Path("reports").mkdir(exist_ok=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Device: {device}")

    df = pd.read_csv(DATA_PATH)
    seqs = json.loads(SEQ_PATH.read_text(encoding="utf-8"))
    masked, wt_site, win_entropy, win_pref = compute_lm_features(df, seqs, device)
    lm = lm_feature_frame(df, masked, wt_site, win_entropy, win_pref)

    small = torch.load(SMALL_EMB_PATH, map_location="cpu", weights_only=False)
    emb = np.concatenate([small["wt"].numpy(), small["delta"].numpy()], axis=1)

    y = df["label"].to_numpy().astype(int)
    groups = df["gene"].to_numpy()
    X_tab = pd.concat([df[HONEST_FEATS].reset_index(drop=True), lm], axis=1).to_numpy(dtype=np.float32)
    X_mlp = np.concatenate([X_tab, emb], axis=1).astype(np.float32)
    print(f"Tabular features: {X_tab.shape[1]}   MLP features: {X_mlp.shape[1]}")

    oof = {
        "ESM-650M zero-shot LLR": lm["esm_llr_masked"].to_numpy() * -1.0,
        "GBM (structure+ESM)": np.zeros(len(df)),
        "MLP (+embeddings)": np.zeros(len(df)),
    }
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=N_SPLITS).split(X_tab, y, groups), 1):
        oof["GBM (structure+ESM)"][te] = fit_gbm(X_tab[tr], y[tr], X_tab[te])
        oof["MLP (+embeddings)"][te] = fit_mlp(X_mlp[tr], y[tr], X_mlp[te], device)
        print(
            f"  fold {fold}: GBM AUC={roc_auc_score(y[te], oof['GBM (structure+ESM)'][te]):.3f}  "
            f"MLP AUC={roc_auc_score(y[te], oof['MLP (+embeddings)'][te]):.3f}"
        )
    oof["Ensemble v3"] = 0.6 * oof["GBM (structure+ESM)"] + 0.4 * oof["MLP (+embeddings)"]

    am = df["alphamissense"].to_numpy(dtype=float)
    has_am = np.isfinite(am)
    dfa = df[has_am].reset_index(drop=True)
    ya = y[has_am]

    rows = []

    def add_slice(name, mask):
        yy = ya[mask]
        if len(np.unique(yy)) < 2:
            return
        for model_name, s in {**oof, "AlphaMissense": am}.items():
            ss = s[has_am][mask]
            rows.append({"slice": name, "model": model_name, "n": int(mask.sum()), **metrics(yy, ss)})

    add_slice("ALL", np.ones(len(dfa), dtype=bool))
    expert = dfa["review_status"].astype(str).str.contains("expert panel|practice guideline", case=False)
    add_slice("EXPERT_REVIEW", expert.to_numpy())
    for g in ["BRCA1", "TP53", "HBB", "CDH1", "LMNA", "GLA", "PALB2"]:
        add_slice(g, (dfa["gene"] == g).to_numpy())
    tab = pd.DataFrame(rows)
    tab.to_csv(REPORT_PATH, index=False)

    print("\n" + "=" * 72)
    print("v3 vs AlphaMissense (same variants, gene-grouped out-of-fold)")
    print("=" * 72)
    for name, part in tab.groupby("slice", sort=False):
        print(f"\n[{name}]")
        print(part[["model", "n", "auc", "ap", "acc"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    ens = oof["Ensemble v3"][has_am]
    mean_d, lo, hi, p_win = gene_bootstrap_diff(dfa, ens, am[has_am])
    print("\nGene-cluster bootstrap, AUC(Ensemble v3) - AUC(AlphaMissense):")
    print(f"  mean {mean_d:+.3f}   95% CI [{lo:+.3f}, {hi:+.3f}]   P(ours better) = {p_win:.2f}")

    per_gene = []
    for g, part in dfa.groupby("gene"):
        if part["label"].nunique() < 2 or len(part) < 30:
            continue
        idx = part.index.to_numpy()
        per_gene.append(
            {
                "gene": g,
                "n": len(part),
                "ours_auc": roc_auc_score(ya[idx], ens[idx]),
                "am_auc": roc_auc_score(ya[idx], am[has_am][idx]),
            }
        )
    pg = pd.DataFrame(per_gene)
    pg["winner"] = np.where(pg["ours_auc"] > pg["am_auc"], "ours", "AlphaMissense")
    pg.sort_values("ours_auc", ascending=False).to_csv("reports/v3_per_gene.csv", index=False)
    print(f"\nPer-gene AUC wins (genes with n>=30 and both labels): ours {int((pg.winner=='ours').sum())} / {len(pg)}")

    gbm_full = HistGradientBoostingClassifier(
        max_iter=500, learning_rate=0.04, max_leaf_nodes=31, min_samples_leaf=40, l2_regularization=1.0, random_state=SEED
    ).fit(X_tab, y)
    from sklearn.inspection import permutation_importance

    names = HONEST_FEATS + list(lm.columns)
    imp = permutation_importance(gbm_full, X_tab, y, scoring="roc_auc", n_repeats=3, random_state=SEED)
    order = np.argsort(-imp.importances_mean)[:12]
    print("\nTop GBM features (permutation importance on training data, indicative only):")
    for i in order:
        print(f"  {names[i]:26s} {imp.importances_mean[i]:.4f}")

    out = df[["gene", "protein_change", "label", "alphamissense"]].copy()
    for k, v in oof.items():
        out[k] = v
    out.to_csv(OOF_PATH, index=False)
    print(f"\nSaved: {REPORT_PATH}, reports/v3_per_gene.csv, {OOF_PATH}")
    print("Research prototype only — not for medical decisions.")


if __name__ == "__main__":
    main()
