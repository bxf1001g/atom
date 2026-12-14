"""
Improve mutation model with ESM-2 embeddings, then compare:
  A) old honest features only
  B) honest + ESM-2 (WT + mutant-WT delta at site)
  C) AlphaMissense reference
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import torch
import torch.nn as nn
from sklearn.metrics import accuracy_score, average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset
from transformers import EsmModel, EsmTokenizer

DATA_PATH = Path("data/variants.csv")
SEQ_PATH = Path("data/uniprot_sequences.json")
EMB_PATH = Path("data/esm_variant_embeddings.pt")
REPORT_PATH = Path("reports/esm_model_comparison.csv")
WEIGHTS_PATH = Path("mutation_weights_esm.pt")

ESM_MODEL = "facebook/esm2_t12_35M_UR50D"  # fits RTX 5060 8GB well
SEED = 42
EPOCHS = 40
BATCH = 256
LR = 1e-3
N_SPLITS = 5
EMB_BATCH = 4  # protein sequences per ESM forward batch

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
            nn.Linear(n_in, 128),
            nn.ReLU(),
            nn.Dropout(0.3),
            nn.Linear(128, 64),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(64, 1),
        )

    def forward(self, x):
        return self.net(x)


def set_seed(seed=SEED):
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def fetch_sequences(uniprots: list[str]) -> dict[str, str]:
    if SEQ_PATH.exists():
        seqs = json.loads(SEQ_PATH.read_text(encoding="utf-8"))
        missing = [u for u in uniprots if u not in seqs]
        if not missing:
            print(f"Loaded {len(seqs)} sequences from {SEQ_PATH}")
            return seqs
    else:
        seqs, missing = {}, list(uniprots)

    print(f"Fetching {len(missing)} sequences from UniProt...")
    for i, uid in enumerate(missing, 1):
        url = f"https://rest.uniprot.org/uniprotkb/{uid}.fasta"
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        lines = r.text.strip().splitlines()
        seq = "".join(l.strip() for l in lines if not l.startswith(">"))
        seqs[uid] = seq
        if i % 10 == 0 or i == len(missing):
            print(f"  {i}/{len(missing)}")
        time.sleep(0.05)

    SEQ_PATH.write_text(json.dumps(seqs), encoding="utf-8")
    print(f"Saved sequences → {SEQ_PATH}")
    return seqs


def _embed_sequences(seqs: list[str], tokenizer, model, device):
    """Return list of (L, D) tensors without CLS/EOS."""
    out = []
    for i in range(0, len(seqs), EMB_BATCH):
        chunk = seqs[i : i + EMB_BATCH]
        toks = tokenizer(
            chunk,
            return_tensors="pt",
            padding=True,
            truncation=True,
            max_length=2048,
            add_special_tokens=True,
        )
        toks = {k: v.to(device) for k, v in toks.items()}
        with torch.no_grad():
            hs = model(**toks).last_hidden_state  # (B, T, D)
        for b, seq in enumerate(chunk):
            # positions 1..L correspond to amino acids; 0 is CLS
            L = min(len(seq), 2046)
            out.append(hs[b, 1 : 1 + L].detach().cpu())
    return out


def filter_aligned(df: pd.DataFrame, seqs: dict[str, str]) -> pd.DataFrame:
    keep = []
    for i, row in df.iterrows():
        seq = seqs[row["uniprot"]]
        pos = int(row["pos"])  # 1-based
        if pos < 1 or pos > len(seq) or pos > 2046:
            continue
        if seq[pos - 1] != row["ref"]:
            continue
        keep.append(i)
    return df.loc[keep].reset_index(drop=True)


def build_variant_embeddings(df: pd.DataFrame, seqs: dict[str, str], device: str):
    aligned_csv = Path("data/variants_esm_aligned.csv")
    if EMB_PATH.exists() and aligned_csv.exists():
        blob = torch.load(EMB_PATH, map_location="cpu", weights_only=False)
        df_aligned = pd.read_csv(aligned_csv)
        if blob.get("model") == ESM_MODEL and len(blob["wt"]) == len(df_aligned):
            print(f"Loaded cached ESM embeddings from {EMB_PATH}")
            return blob["wt"].numpy(), blob["delta"].numpy(), df_aligned

    print(f"Loading ESM-2: {ESM_MODEL}")
    tokenizer = EsmTokenizer.from_pretrained(ESM_MODEL)
    model = EsmModel.from_pretrained(ESM_MODEL).to(device).eval()

    # --- WT embeddings once per protein ---
    wt_cache: dict[str, torch.Tensor] = {}
    uniq = sorted(df["uniprot"].unique())
    print(f"Embedding {len(uniq)} WT proteins...")
    wt_ids, wt_seqs = [], []
    for uid in uniq:
        seq = seqs[uid]
        if len(seq) > 2046:
            print(f"  warning: {uid} length {len(seq)} truncated to 2046")
        wt_ids.append(uid)
        wt_seqs.append(seq[:2046])
    for uid, emb in zip(wt_ids, _embed_sequences(wt_seqs, tokenizer, model, device)):
        wt_cache[uid] = emb  # (L, D)

    df = filter_aligned(df, seqs)
    print(f"Variants with valid sequence mapping: {len(df):,}")

    print("Embedding mutant sequences at variant sites...")
    D = next(iter(wt_cache.values())).shape[1]
    wt_vecs = np.zeros((len(df), D), dtype=np.float32)
    delta_vecs = np.zeros((len(df), D), dtype=np.float32)

    mut_seqs = []
    meta = []  # (row_index, pos0)
    for i, row in df.iterrows():
        uid = row["uniprot"]
        pos = int(row["pos"])
        seq = list(seqs[uid][:2046])
        seq[pos - 1] = row["alt"]
        mut_seqs.append("".join(seq))
        meta.append((i, pos - 1))
        wt_vecs[i] = wt_cache[uid][pos - 1].numpy()

    mut_embs = _embed_sequences(mut_seqs, tokenizer, model, device)
    for (i, pos0), memb in zip(meta, mut_embs):
        if pos0 >= memb.shape[0]:
            continue
        delta_vecs[i] = memb[pos0].numpy() - wt_vecs[i]

    torch.save(
        {
            "model": ESM_MODEL,
            "wt": torch.from_numpy(wt_vecs),
            "delta": torch.from_numpy(delta_vecs),
        },
        EMB_PATH,
    )
    df.to_csv(aligned_csv, index=False)
    print(f"Saved embeddings → {EMB_PATH}")
    return wt_vecs, delta_vecs, df


def metrics(y_true, prob):
    pred = (prob >= 0.5).astype(int)
    acc = accuracy_score(y_true, pred)
    base = max(y_true.mean(), 1 - y_true.mean())
    return {
        "acc": acc,
        "base": base,
        "edge": acc - base,
        "auc": roc_auc_score(y_true, prob),
        "ap": average_precision_score(y_true, prob),
    }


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
    return model, prob.cpu().numpy()


def run_cv(X, y, groups, device, label: str):
    oof = np.zeros(len(y), dtype=np.float32)
    last_model, last_scaler = None, None
    print(f"\n{label}")
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=N_SPLITS).split(X, y, groups), 1):
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(X[tr]).astype(np.float32)
        Xte = scaler.transform(X[te]).astype(np.float32)
        model, prob = train_fold(Xtr, y[tr], Xte, device)
        oof[te] = prob
        m = metrics(y[te], prob)
        print(f"  fold {fold}: AUC={m['auc']:.3f}  acc={m['acc']:.3f}  edge={m['edge']:+.3f}")
        last_model, last_scaler = model, scaler
    overall = metrics(y, oof)
    print(
        f"  OOF: AUC={overall['auc']:.3f}  AP={overall['ap']:.3f}  "
        f"acc={overall['acc']:.3f}  edge={overall['edge']:+.3f}"
    )
    return overall, oof, last_model, last_scaler


def score_slice(name, y, scores: dict):
    rows = []
    for model_name, s in scores.items():
        mask = np.isfinite(s)
        if mask.sum() < 20 or len(np.unique(y[mask])) < 2:
            continue
        m = metrics(y[mask], s[mask])
        rows.append({"slice": name, "model": model_name, "n": int(mask.sum()), **m})
    return rows


def main():
    set_seed()
    Path("reports").mkdir(exist_ok=True)
    Path("data").mkdir(exist_ok=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Device: {device}")
    if device == "cuda":
        print(f"GPU: {torch.cuda.get_device_name(0)}")

    df0 = pd.read_csv(DATA_PATH).dropna(subset=HONEST_FEATS + ["label", "gene", "uniprot"]).reset_index(drop=True)
    seqs = fetch_sequences(sorted(df0["uniprot"].unique().tolist()))

    wt_vecs, delta_vecs, df = build_variant_embeddings(df0, seqs, device)

    y = df["label"].to_numpy(dtype=np.float32)
    groups = df["gene"].to_numpy()
    honest = df[HONEST_FEATS].to_numpy(dtype=np.float32)
    X_old = honest
    X_esm = np.concatenate([honest, wt_vecs, delta_vecs], axis=1).astype(np.float32)
    print(f"Feature dims — old: {X_old.shape[1]}  esm-enhanced: {X_esm.shape[1]}")

    old_m, old_oof, _, _ = run_cv(X_old, y, groups, device, "A) OLD honest features only")
    esm_m, esm_oof, model, scaler = run_cv(X_esm, y, groups, device, "B) HONEST + ESM-2 embeddings")

    am = df["alphamissense"].to_numpy(dtype=float)
    print("\nC) AlphaMissense reference")
    am_mask = np.isfinite(am)
    am_metrics = metrics(y[am_mask], am[am_mask])
    print(
        f"  AUC={am_metrics['auc']:.3f}  AP={am_metrics['ap']:.3f}  "
        f"acc={am_metrics['acc']:.3f}"
    )

    rows = []
    scores = {
        "Ours old": old_oof,
        "Ours + ESM-2": esm_oof,
        "AlphaMissense": am,
    }
    rows += score_slice("ALL", y, scores)
    for gene in ["BRCA1", "HBB", "CDH1", "LMNA", "GLA"]:
        mask = df["gene"].to_numpy() == gene
        rows += score_slice(gene, y[mask], {k: v[mask] for k, v in scores.items()})

    tab = pd.DataFrame(rows)
    tab.to_csv(REPORT_PATH, index=False)

    print("\n" + "=" * 70)
    print("COMPARISON")
    print("=" * 70)
    for slice_name, part in tab.groupby("slice", sort=False):
        print(f"\n[{slice_name}]")
        show = part[["model", "n", "auc", "ap", "acc"]].copy()
        print(show.to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    torch.save(
        {
            "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()},
            "honest_feats": HONEST_FEATS,
            "esm_model": ESM_MODEL,
            "scaler_mean": scaler.mean_,
            "scaler_scale": scaler.scale_,
            "oof_auc": esm_m["auc"],
        },
        WEIGHTS_PATH,
    )

    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"Old model AUC     : {old_m['auc']:.3f}")
    print(f"ESM-enhanced AUC  : {esm_m['auc']:.3f}   ({esm_m['auc'] - old_m['auc']:+.3f})")
    print(f"AlphaMissense AUC : {am_metrics['auc']:.3f}")
    print(f"Saved weights → {WEIGHTS_PATH}")
    print(f"Saved report  → {REPORT_PATH}")
    print("Research prototype only — not for medical decisions.")


if __name__ == "__main__":
    main()
