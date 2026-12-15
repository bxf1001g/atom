"""
Step 1: find where the honest model fails
Step 2: deep-dive BRCA1
"""

from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.metrics import roc_auc_score, confusion_matrix
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset

DATA_PATH = Path("data/variants.csv")
OUT_DIR = Path("reports")
SEED = 42
EPOCHS = 40
BATCH = 256
LR = 1e-3
N_SPLITS = 5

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


class TinyNet(nn.Module):
    def __init__(self, n_in: int):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(n_in, 64),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(64, 32),
            nn.ReLU(),
            nn.Dropout(0.1),
            nn.Linear(32, 1),
        )

    def forward(self, x):
        return self.net(x)


def set_seed(seed=SEED):
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def train_fold(Xtr, ytr, Xte, device):
    model = TinyNet(Xtr.shape[1]).to(device)
    pos = float(ytr.sum())
    neg = float(len(ytr) - pos)
    pos_weight = torch.tensor([neg / max(pos, 1.0)], device=device)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_weight)
    opt = torch.optim.Adam(model.parameters(), lr=LR)
    loader = DataLoader(
        TensorDataset(torch.from_numpy(Xtr), torch.from_numpy(ytr)),
        batch_size=BATCH,
        shuffle=True,
    )
    model.train()
    for _ in range(EPOCHS):
        for xb, yb in loader:
            xb, yb = xb.to(device), yb.to(device).unsqueeze(1)
            opt.zero_grad()
            loss_fn(model(xb), yb).backward()
            opt.step()
    model.eval()
    with torch.no_grad():
        prob = torch.sigmoid(model(torch.from_numpy(Xte).to(device)).squeeze(1))
    return prob.cpu().numpy()


def oof_probs(df, device):
    X_raw = df[HONEST_FEATS].to_numpy(dtype=np.float32)
    y = df["label"].to_numpy(dtype=np.float32)
    groups = df["gene"].to_numpy()
    oof = np.zeros(len(df), dtype=np.float32)
    gkf = GroupKFold(n_splits=N_SPLITS)
    for tr, te in gkf.split(X_raw, y, groups):
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(X_raw[tr]).astype(np.float32)
        Xte = scaler.transform(X_raw[te]).astype(np.float32)
        oof[te] = train_fold(Xtr, y[tr], Xte, device)
    return oof


def main():
    set_seed()
    OUT_DIR.mkdir(exist_ok=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Device: {device}")

    df = pd.read_csv(DATA_PATH).dropna(subset=HONEST_FEATS + ["label", "gene"]).reset_index(drop=True)
    print(f"Recomputing honest out-of-fold predictions on {len(df):,} variants...")
    df["prob"] = oof_probs(df, device)
    df["pred"] = (df["prob"] >= 0.5).astype(int)
    df["correct"] = (df["pred"] == df["label"]).astype(int)
    df["error_type"] = np.where(
        df["correct"] == 1,
        "ok",
        np.where(df["label"] == 1, "missed_pathogenic", "false_alarm"),
    )
    # confidence of the mistake: how wrong (far from true label)
    df["surprise"] = np.where(df["label"] == 1, 1 - df["prob"], df["prob"])

    y = df["label"].to_numpy()
    prob = df["prob"].to_numpy()
    auc = roc_auc_score(y, prob)
    cm = confusion_matrix(y, df["pred"].to_numpy())
    tn, fp, fn, tp = cm.ravel()

    print("\n" + "=" * 60)
    print("STEP 1 — WHERE THE MODEL FAILS")
    print("=" * 60)
    print(f"Overall AUC: {auc:.3f}")
    print(f"Confusion matrix @0.5 threshold:")
    print(f"  True benign predicted benign     (TN): {tn}")
    print(f"  True benign predicted pathogenic (FP false alarm): {fp}")
    print(f"  True pathogenic predicted benign (FN missed): {fn}")
    print(f"  True pathogenic predicted pathogenic (TP): {tp}")
    print()
    print("Error mix:")
    print(df["error_type"].value_counts().to_string())

    # hardest mistakes
    misses = df[df["error_type"] != "ok"].sort_values("surprise", ascending=False)
    cols = [
        "gene",
        "protein_change",
        "label",
        "prob",
        "error_type",
        "contacts_10A",
        "plddt",
        "blosum62",
        "near_functional_site",
        "review_status",
        "alphamissense",
    ]
    hard = misses.head(15)[cols]
    print("\nTop 15 most surprising mistakes:")
    print(hard.to_string(index=False))
    hard.to_csv(OUT_DIR / "hardest_mistakes.csv", index=False)

    # genes with worst performance
    gene_stats = (
        df.groupby("gene")
        .apply(
            lambda g: pd.Series(
                {
                    "n": len(g),
                    "pathogenic_frac": g["label"].mean(),
                    "acc": g["correct"].mean(),
                    "auc": roc_auc_score(g["label"], g["prob"])
                    if g["label"].nunique() > 1
                    else np.nan,
                }
            ),
            include_groups=False,
        )
        .reset_index()
        .sort_values("auc", ascending=True)
    )
    print("\nGenes where ranking is hardest (lowest AUC, n>=50):")
    print(gene_stats[gene_stats["n"] >= 50].head(8).to_string(index=False))
    gene_stats.to_csv(OUT_DIR / "gene_performance.csv", index=False)

    # ------------------------------------------------------------------
    # STEP 2 BRCA1
    # ------------------------------------------------------------------
    b = df[df["gene"] == "BRCA1"].copy()
    print("\n" + "=" * 60)
    print("STEP 2 — BRCA1 DEEP DIVE")
    print("=" * 60)
    print(f"BRCA1 variants in dataset: {len(b)}")
    print(f"  Pathogenic: {(b.label==1).sum()}   Benign: {(b.label==0).sum()}")
    if b["label"].nunique() > 1:
        print(f"  BRCA1 AUC: {roc_auc_score(b['label'], b['prob']):.3f}")
        print(f"  BRCA1 accuracy @0.5: {b['correct'].mean():.3f}")

    print("\nBRCA1 error counts:")
    print(b["error_type"].value_counts().to_string())

    # Compare feature averages: correct pathogenic vs missed pathogenic
    path = b[b["label"] == 1]
    caught = path[path["correct"] == 1]
    missed = path[path["correct"] == 0]
    feat_focus = [
        "contacts_10A",
        "plddt",
        "plddt_window",
        "blosum62",
        "near_functional_site",
        "in_domain",
        "in_disordered_region",
        "abs_volume_delta",
        "abs_hydrophobicity_delta",
        "charge_change",
    ]
    print("\nBRCA1 pathogenic mutations — feature averages:")
    print(f"{'feature':28s}  {'caught':>8s}  {'missed':>8s}")
    for f in feat_focus:
        c = caught[f].mean() if len(caught) else np.nan
        m = missed[f].mean() if len(missed) else np.nan
        print(f"  {f:26s}  {c:8.3f}  {m:8.3f}")

    print("\nBRCA1 most confident correct pathogenic calls:")
    print(
        b[(b.label == 1) & (b.correct == 1)]
        .sort_values("prob", ascending=False)
        .head(8)[["protein_change", "prob", "contacts_10A", "plddt", "blosum62", "near_functional_site"]]
        .to_string(index=False)
    )

    print("\nBRCA1 missed pathogenic (model thought benign):")
    missed_show = (
        b[b["error_type"] == "missed_pathogenic"]
        .sort_values("surprise", ascending=False)
        .head(10)[cols]
    )
    print(missed_show.to_string(index=False) if len(missed_show) else "  (none)")

    print("\nBRCA1 false alarms (model thought pathogenic, ClinVar benign):")
    fa = (
        b[b["error_type"] == "false_alarm"]
        .sort_values("surprise", ascending=False)
        .head(10)[cols]
    )
    print(fa.to_string(index=False) if len(fa) else "  (none)")

    b_out = b.sort_values("prob", ascending=False)
    b_out.to_csv(OUT_DIR / "brca1_scored.csv", index=False)

    # Simple narrative takeaways
    print("\n" + "=" * 60)
    print("PLAIN-ENGLISH TAKEAWAYS")
    print("=" * 60)
    if len(missed) and len(caught):
        if missed["contacts_10A"].mean() < caught["contacts_10A"].mean():
            print("- Missed BRCA1 pathogenic changes tend to be LESS buried (surface-ish).")
        if missed["plddt"].mean() < caught["plddt"].mean():
            print("- Missed ones often sit in LOWER-confidence structure regions.")
        if missed["near_functional_site"].mean() < caught["near_functional_site"].mean():
            print("- Caught ones are more often near functional sites.")
        if missed["blosum62"].mean() > caught["blosum62"].mean():
            print("- Missed ones often look like 'milder' amino-acid swaps (higher BLOSUM).")
    print("- Full tables saved in reports/ for you to inspect.")
    print("Reminder: research exploration only — not medical advice.")


if __name__ == "__main__":
    main()
