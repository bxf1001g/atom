"""
Train a small stock model + hunt for shortcuts (leakage / fake edge).

Dataset: borismarjanovic/price-volume-data-for-all-us-stocks-etfs
Task: predict next-day UP vs DOWN from past price/volume only.
"""

from pathlib import Path

import kagglehub
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset

# ---------------------------------------------------------------------------
# 1) Download / locate data
# ---------------------------------------------------------------------------
print("Downloading / locating dataset...")
root = Path(kagglehub.dataset_download(
    "borismarjanovic/price-volume-data-for-all-us-stocks-etfs"
))
print("Dataset path:", root)

# Prefer top-level Stocks/ (avoid duplicate Data/Stocks)
stocks_dir = root / "Stocks"
if not stocks_dir.exists():
    stocks_dir = root / "Data" / "Stocks"
candidates = sorted(stocks_dir.glob("*.txt")) + sorted(stocks_dir.glob("*.csv"))
print(f"Found {len(candidates)} files in {stocks_dir}")
if not candidates:
    raise SystemExit("No data files found in dataset.")

# Peek one file so we know the columns
sample = pd.read_csv(candidates[0])
print("Sample file:", candidates[0].name)
print("Columns:", list(sample.columns))
print(sample.head(2))
print()

# ---------------------------------------------------------------------------
# 2) Build features from a handful of liquid tickers
#    Features use ONLY past info (shift) — no same-day leakage.
# ---------------------------------------------------------------------------
TICKERS_WANTED = 40          # enough variety, still fast
MIN_ROWS = 1500              # skip tiny / short histories
LOOKBACK = 5                 # past returns used as features


def load_one(path: Path) -> pd.DataFrame | None:
    try:
        df = pd.read_csv(path)
    except Exception:
        return None

    df.columns = [str(c).strip().lower() for c in df.columns]
    if not {"date", "close", "volume", "open", "high", "low"}.issubset(df.columns):
        return None

    df = df[["date", "open", "high", "low", "close", "volume"]].copy()
    df["date"] = pd.to_datetime(df["date"], errors="coerce")
    df = df.dropna().sort_values("date")
    if len(df) < MIN_ROWS:
        return None

    df["ret_1d"] = df["close"].pct_change()
    df["vol_chg"] = df["volume"].pct_change()
    df["hl_range"] = (df["high"] - df["low"]) / df["close"].replace(0, np.nan)
    df["gap"] = (df["open"] - df["close"].shift(1)) / df["close"].shift(1)

    # Past returns (lagged) — legitimate features
    for lag in range(1, LOOKBACK + 1):
        df[f"ret_lag{lag}"] = df["ret_1d"].shift(lag)
        df[f"vol_lag{lag}"] = df["vol_chg"].shift(lag)

    # Target: tomorrow UP?
    df["y"] = (df["ret_1d"].shift(-1) > 0).astype(float)

    # SHORTCUT / LEAKAGE feature (same-day return) — should look "amazing"
    # but it uses information you would NOT have for predicting tomorrow
    # Wait — for next-day prediction, today's return IS known at close.
    # True leakage = using tomorrow's return / close as a feature.
    df["leak_tomorrow_ret"] = df["ret_1d"].shift(-1)  # true future leak

    df["ticker"] = path.stem.replace(".us", "")
    return df.dropna().reset_index(drop=True)


frames = []
for path in candidates:
    if len(frames) >= TICKERS_WANTED:
        break
    one = load_one(path)
    if one is not None:
        frames.append(one)

data = pd.concat(frames, ignore_index=True)
print(f"Loaded {data['ticker'].nunique()} tickers, {len(data):,} rows")
print("Date range:", data["date"].min().date(), "→", data["date"].max().date())
print()

legit_feats = (
    [f"ret_lag{i}" for i in range(1, LOOKBACK + 1)]
    + [f"vol_lag{i}" for i in range(1, LOOKBACK + 1)]
    + ["hl_range", "gap"]
)
leak_feats = legit_feats + ["leak_tomorrow_ret"]


# ---------------------------------------------------------------------------
# 3) Time-based split (critical for markets — no random shuffle of days)
# ---------------------------------------------------------------------------
data = data.sort_values("date")
cut = int(len(data) * 0.8)
train_df = data.iloc[:cut]
test_df = data.iloc[cut:]


def make_xy(df: pd.DataFrame, feats: list[str]):
    X = df[feats].to_numpy(dtype=np.float32)
    y = df["y"].to_numpy(dtype=np.float32).reshape(-1, 1)
    # clip crazy outliers from pct_change
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    X = np.clip(X, -5, 5)
    return X, y


# ---------------------------------------------------------------------------
# 4) Tiny PyTorch classifier
# ---------------------------------------------------------------------------
device = "cuda" if torch.cuda.is_available() else "cpu"
print("Device:", device)


class TinyNet(nn.Module):
    def __init__(self, n_in: int):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(n_in, 32),
            nn.ReLU(),
            nn.Linear(32, 16),
            nn.ReLU(),
            nn.Linear(16, 1),
        )

    def forward(self, x):
        return self.net(x)


def train_eval(feats: list[str], label: str, epochs: int = 25, shuffle_y: bool = False):
    Xtr, ytr = make_xy(train_df, feats)
    Xte, yte = make_xy(test_df, feats)
    if shuffle_y:
        rng = np.random.default_rng(0)
        ytr = rng.permutation(ytr)
        yte = rng.permutation(yte)

    model = TinyNet(Xtr.shape[1]).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)
    loss_fn = nn.BCEWithLogitsLoss()

    loader = DataLoader(
        TensorDataset(
            torch.from_numpy(Xtr),
            torch.from_numpy(ytr),
        ),
        batch_size=4096,
        shuffle=True,
    )

    model.train()
    for _ in range(epochs):
        for xb, yb in loader:
            xb, yb = xb.to(device), yb.to(device)
            opt.zero_grad()
            loss = loss_fn(model(xb), yb)
            loss.backward()
            opt.step()

    model.eval()
    with torch.no_grad():
        logits = model(torch.from_numpy(Xte).to(device))
        pred = (torch.sigmoid(logits) > 0.5).float().cpu().numpy()
        acc = (pred == yte).mean()
        # baseline: always guess majority class on test
        base = max(yte.mean(), 1 - yte.mean())

    print(f"[{label}]")
    print(f"  features : {len(feats)}")
    print(f"  test acc : {acc:.3f}   (majority baseline {base:.3f})")
    print(f"  edge     : {acc - base:+.3f}")
    return acc, base, model


print("=" * 60)
print("EXPERIMENT A — honest features only (past returns/volume)")
print("=" * 60)
acc_a, base_a, model_a = train_eval(legit_feats, "honest")

print()
print("=" * 60)
print("EXPERIMENT B — SHORTCUT: include tomorrow's return (leakage)")
print("=" * 60)
acc_b, base_b, _ = train_eval(leak_feats, "leaky (future in features)")

print()
print("=" * 60)
print("EXPERIMENT C — shuffle labels (should kill any real signal)")
print("=" * 60)
acc_c, base_c, _ = train_eval(legit_feats, "shuffled labels", shuffle_y=True)

# Save honest model weights
state = {k: v.detach().cpu() for k, v in model_a.state_dict().items()}
torch.save(state, "stock_weights.pt")
print()
print("Saved honest model → stock_weights.pt")

print()
print("=" * 60)
print("SHORTCUT CHECK — what did we learn?")
print("=" * 60)
print(f"Honest model edge     : {acc_a - base_a:+.3f}")
print(f"Leaky shortcut edge   : {acc_b - base_b:+.3f}  ← if huge, model cheated")
print(f"Shuffled-label edge   : {acc_c - base_c:+.3f}  ← should be ~0")
print()
if acc_b - base_b > 0.20:
    print("Verdict: the LEAKY model found a shortcut (future data).")
    print("That 'edge' is fake — you cannot trade on tomorrow's return.")
if abs(acc_a - base_a) < 0.02:
    print("Verdict: honest past-only features show little/no real edge.")
    print("Markets are noisy; tiny models rarely find free shortcuts.")
elif acc_a - base_a > 0.02 and abs(acc_c - base_c) < 0.02:
    print("Verdict: small honest edge survived; still treat with caution")
    print("(transaction costs, regime change, overfitting can erase it).")
