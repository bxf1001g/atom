"""
Train a mutation classifier: pathogenic (1) vs benign (0).

Honest setup:
- features = structure + chemistry only
- split by GENE (GroupKFold) to reduce leakage
- do NOT train on alphamissense (compare against it later)
- shortcut checks: leaky score feature + shuffled labels
"""

from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.metrics import accuracy_score, roc_auc_score, average_precision_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset

DATA_PATH = Path("data/variants.csv")
WEIGHTS_PATH = Path("mutation_weights.pt")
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


def set_seed(seed: int = SEED):
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def metrics(y_true, prob):
    pred = (prob >= 0.5).astype(int)
    acc = accuracy_score(y_true, pred)
    # majority baseline on this fold's test set
    base = max(y_true.mean(), 1 - y_true.mean())
    try:
        auc = roc_auc_score(y_true, prob)
    except ValueError:
        auc = float("nan")
    try:
        ap = average_precision_score(y_true, prob)
    except ValueError:
        ap = float("nan")
    return {"acc": acc, "base": base, "edge": acc - base, "auc": auc, "ap": ap}


def train_one_fold(Xtr, ytr, Xte, yte, device, epochs=EPOCHS):
    model = TinyNet(Xtr.shape[1]).to(device)
    # class imbalance: weight positive/negative
    pos = ytr.sum()
    neg = len(ytr) - pos
    pos_weight = torch.tensor([neg / max(pos, 1.0)], device=device)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_weight)
    opt = torch.optim.Adam(model.parameters(), lr=LR)

    loader = DataLoader(
        TensorDataset(torch.from_numpy(Xtr), torch.from_numpy(ytr)),
        batch_size=BATCH,
        shuffle=True,
    )

    model.train()
    for _ in range(epochs):
        for xb, yb in loader:
            xb = xb.to(device)
            yb = yb.to(device).unsqueeze(1)
            opt.zero_grad()
            loss = loss_fn(model(xb), yb)
            loss.backward()
            opt.step()

    model.eval()
    with torch.no_grad():
        logits = model(torch.from_numpy(Xte).to(device)).squeeze(1)
        prob = torch.sigmoid(logits).cpu().numpy()
    return model, prob


def run_cv(df, feats, label_name, device, shuffle_y=False):
    X_raw = df[feats].to_numpy(dtype=np.float32)
    y = df["label"].to_numpy(dtype=np.float32)
    groups = df["gene"].to_numpy()

    if shuffle_y:
        rng = np.random.default_rng(SEED)
        y = rng.permutation(y)

    gkf = GroupKFold(n_splits=N_SPLITS)
    fold_rows = []
    last_model = None
    last_scaler = None
    oof_prob = np.zeros(len(df), dtype=np.float32)

    for fold, (tr, te) in enumerate(gkf.split(X_raw, y, groups), start=1):
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(X_raw[tr]).astype(np.float32)
        Xte = scaler.transform(X_raw[te]).astype(np.float32)

        model, prob = train_one_fold(Xtr, y[tr], Xte, y[te], device)
        oof_prob[te] = prob
        m = metrics(y[te], prob)
        fold_rows.append(m)
        print(
            f"  fold {fold}: acc={m['acc']:.3f}  base={m['base']:.3f}  "
            f"edge={m['edge']:+.3f}  AUC={m['auc']:.3f}"
        )
        last_model, last_scaler = model, scaler

    # overall OOF
    overall = metrics(y, oof_prob)
    print(
        f"  OOF overall: acc={overall['acc']:.3f}  base={overall['base']:.3f}  "
        f"edge={overall['edge']:+.3f}  AUC={overall['auc']:.3f}  AP={overall['ap']:.3f}"
    )
    return overall, last_model, last_scaler, oof_prob


def feature_saliency(model, scaler, df, feats, device, n=2000):
    """Simple input-gradient importance on a sample."""
    model.eval()
    sample = df.sample(n=min(n, len(df)), random_state=SEED)
    X = scaler.transform(sample[feats].to_numpy(dtype=np.float32)).astype(np.float32)
    xt = torch.from_numpy(X).to(device).requires_grad_(True)
    logits = model(xt).squeeze(1)
    logits.sum().backward()
    imp = xt.grad.abs().mean(dim=0).detach().cpu().numpy()
    order = np.argsort(-imp)
    print("\nTop feature importance (input gradients):")
    for i in order[:10]:
        print(f"  {feats[i]:28s}  {imp[i]:.4f}")


def main():
    set_seed()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Device: {device}")
    if device == "cuda":
        print(f"GPU: {torch.cuda.get_device_name(0)}")

    df = pd.read_csv(DATA_PATH)
    # drop rows missing core honest features
    df = df.dropna(subset=HONEST_FEATS + ["label", "gene"]).reset_index(drop=True)
    print(f"\nLoaded {len(df):,} variants across {df['gene'].nunique()} genes")
    print(f"Pathogenic (1): {(df.label==1).sum():,}   Benign (0): {(df.label==0).sum():,}")

    print("\n" + "=" * 60)
    print("EXPERIMENT A — honest features (structure + chemistry)")
    print("=" * 60)
    honest, model, scaler, oof = run_cv(df, HONEST_FEATS, "honest", device)

    print("\n" + "=" * 60)
    print("EXPERIMENT B — SHORTCUT: add AlphaMissense score as feature")
    print("=" * 60)
    df_am = df.dropna(subset=["alphamissense"]).reset_index(drop=True)
    leaky_feats = HONEST_FEATS + ["alphamissense"]
    leaky, _, _, _ = run_cv(df_am, leaky_feats, "leaky", device)

    print("\n" + "=" * 60)
    print("EXPERIMENT C — shuffled labels (should kill real signal)")
    print("=" * 60)
    shuffled, _, _, _ = run_cv(df, HONEST_FEATS, "shuffled", device, shuffle_y=True)

    # AlphaMissense alone as a reference ceiling (not trained by us)
    print("\n" + "=" * 60)
    print("REFERENCE — AlphaMissense score alone (no training)")
    print("=" * 60)
    y_am = df_am["label"].to_numpy()
    am = df_am["alphamissense"].to_numpy()
    ref = metrics(y_am, am)
    print(
        f"  AlphaMissense: acc@0.5={ref['acc']:.3f}  AUC={ref['auc']:.3f}  AP={ref['ap']:.3f}"
    )

    feature_saliency(model, scaler, df, HONEST_FEATS, device)

    # save last honest fold model + meta
    torch.save(
        {
            "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()},
            "features": HONEST_FEATS,
            "scaler_mean": scaler.mean_,
            "scaler_scale": scaler.scale_,
            "oof_auc": honest["auc"],
        },
        WEIGHTS_PATH,
    )
    print(f"\nSaved honest model → {WEIGHTS_PATH}")

    print("\n" + "=" * 60)
    print("SHORTCUT CHECK — summary")
    print("=" * 60)
    print(f"Honest AUC              : {honest['auc']:.3f}   edge={honest['edge']:+.3f}")
    print(f"Leaky (+AlphaMissense)  : {leaky['auc']:.3f}   edge={leaky['edge']:+.3f}")
    print(f"Shuffled labels AUC     : {shuffled['auc']:.3f}   edge={shuffled['edge']:+.3f}")
    print(f"AlphaMissense alone AUC : {ref['auc']:.3f}")
    print()
    if shuffled["auc"] < 0.55 and honest["auc"] > 0.65:
        print("Verdict: honest model learned real signal (shuffle kills it).")
    if leaky["auc"] - honest["auc"] > 0.05:
        print("Note: adding AlphaMissense boosts score — that feature is powerful;")
        print("      keep it out of training if you want an independent model.")
    if honest["auc"] >= 0.70:
        print("Good start: structure/chemistry features carry useful mutation signal.")
    print("Reminder: research prototype only — not for medical decisions.")


if __name__ == "__main__":
    main()
