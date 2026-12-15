"""
Compare our honest model vs online baselines on the same variants.

Baselines available in this dataset:
- AlphaMissense (DeepMind) — already scored in variants.csv

We recompute our out-of-fold probabilities, then compare on:
- all variants
- BRCA1
- hard genes from earlier analysis
"""

from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset

DATA_PATH = Path("data/variants.csv")
OUT_PATH = Path("reports/model_comparison.csv")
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

HARD_GENES = ["HBB", "CDH1", "LMNA", "MYBPC3", "PALB2"]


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
    for tr, te in GroupKFold(n_splits=N_SPLITS).split(X_raw, y, groups):
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(X_raw[tr]).astype(np.float32)
        Xte = scaler.transform(X_raw[te]).astype(np.float32)
        oof[te] = train_fold(Xtr, y[tr], Xte, device)
    return oof


def score_block(y, scores: dict, slice_name: str):
    rows = []
    for name, s in scores.items():
        mask = np.isfinite(s)
        if mask.sum() < 20 or len(np.unique(y[mask])) < 2:
            rows.append(
                {
                    "slice": slice_name,
                    "model": name,
                    "n": int(mask.sum()),
                    "auc": np.nan,
                    "ap": np.nan,
                    "acc@0.5": np.nan,
                }
            )
            continue
        yy, ss = y[mask], s[mask]
        rows.append(
            {
                "slice": slice_name,
                "model": name,
                "n": int(mask.sum()),
                "auc": roc_auc_score(yy, ss),
                "ap": average_precision_score(yy, ss),
                "acc@0.5": accuracy_score(yy, (ss >= 0.5).astype(int)),
            }
        )
    return rows


def agreement(df):
    """Where models agree / disagree with ClinVar and each other."""
    both = df.dropna(subset=["prob_ours", "alphamissense"]).copy()
    both["ours_call"] = (both["prob_ours"] >= 0.5).astype(int)
    both["am_call"] = (both["alphamissense"] >= 0.5).astype(int)

    agree_each_other = (both["ours_call"] == both["am_call"]).mean()
    ours_right = (both["ours_call"] == both["label"]).mean()
    am_right = (both["am_call"] == both["label"]).mean()

    # cases AlphaMissense wrong, ours right (and reverse)
    am_wrong_ours_right = both[(both["am_call"] != both["label"]) & (both["ours_call"] == both["label"])]
    ours_wrong_am_right = both[(both["ours_call"] != both["label"]) & (both["am_call"] == both["label"])]

    print("\nAgreement on same variants:")
    print(f"  Our model correct @0.5     : {ours_right:.3f}")
    print(f"  AlphaMissense correct @0.5 : {am_right:.3f}")
    print(f"  Models agree with each other: {agree_each_other:.3f}")
    print(f"  AM wrong, ours right        : {len(am_wrong_ours_right)}")
    print(f"  Ours wrong, AM right        : {len(ours_wrong_am_right)}")

    cols = [
        "gene",
        "protein_change",
        "label",
        "prob_ours",
        "alphamissense",
        "review_status",
    ]
    win = am_wrong_ours_right.sort_values("prob_ours", ascending=False).head(10)
    lose = ours_wrong_am_right.sort_values("alphamissense", ascending=False).head(10)
    win.to_csv("reports/ours_beats_alphamissense.csv", index=False)
    lose.to_csv("reports/alphamissense_beats_ours.csv", index=False)

    print("\nSample: we beat AlphaMissense (ClinVar agrees with us):")
    if len(win):
        print(win[cols].to_string(index=False))
    print("\nSample: AlphaMissense beats us:")
    if len(lose):
        print(lose[cols].to_string(index=False))


def main():
    set_seed()
    Path("reports").mkdir(exist_ok=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Device: {device}")

    df = pd.read_csv(DATA_PATH).dropna(subset=HONEST_FEATS + ["label", "gene"]).reset_index(drop=True)
    print(f"Scoring {len(df):,} variants with our model (gene-grouped OOF)...")
    df["prob_ours"] = oof_probs(df, device)

    # only rows with AlphaMissense for fair paired comparison elsewhere
    print(f"AlphaMissense available for {df['alphamissense'].notna().sum():,} / {len(df):,}")

    y = df["label"].to_numpy()
    scores_all = {
        "Ours (honest NN)": df["prob_ours"].to_numpy(),
        "AlphaMissense": df["alphamissense"].to_numpy(dtype=float),
    }

    rows = []
    rows += score_block(y, scores_all, "ALL")

    bmask = df["gene"] == "BRCA1"
    rows += score_block(y[bmask], {k: v[bmask] for k, v in scores_all.items()}, "BRCA1")

    for g in HARD_GENES:
        gmask = df["gene"] == g
        if gmask.sum() == 0:
            continue
        rows += score_block(y[gmask], {k: v[gmask] for k, v in scores_all.items()}, g)

    # expert-panel subset (higher-quality labels)
    expert = df["review_status"].astype(str).str.contains("expert panel|practice guideline", case=False, na=False)
    rows += score_block(y[expert], {k: v[expert] for k, v in scores_all.items()}, "EXPERT_REVIEW")

    tab = pd.DataFrame(rows)
    tab.to_csv(OUT_PATH, index=False)

    print("\n" + "=" * 70)
    print("HEAD-TO-HEAD COMPARISON  (higher AUC/AP is better)")
    print("=" * 70)
    for slice_name, part in tab.groupby("slice", sort=False):
        print(f"\n[{slice_name}]")
        print(part[["model", "n", "auc", "ap", "acc@0.5"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    agreement(df)

    print("\n" + "=" * 70)
    print("HOW TO READ THIS")
    print("=" * 70)
    print("- AlphaMissense is a large online trained model (very strong baseline).")
    print("- Our model is tiny + uses only structure/chemistry features.")
    print("- If we win on some variants, those are interesting follow-ups.")
    print("- This is research comparison only — not clinical use.")
    print(f"\nSaved: {OUT_PATH}")
    print("Also: reports/ours_beats_alphamissense.csv")
    print("      reports/alphamissense_beats_ours.csv")


if __name__ == "__main__":
    main()
