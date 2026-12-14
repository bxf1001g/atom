"""
ClinMAVE pilot — different evidence than ClinVar.

1) Download overlapping genes via ClinMAVE API
2) Explain labels (LoF / GoF / normal)
3) Train a small model on functional classes
4) Where possible, compare scores to AlphaMissense on our ClinVar slice
"""

from __future__ import annotations

import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import accuracy_score, average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

BASE = "https://ngdc.cncb.ac.cn/clinmave/api"
OUT = Path("data/clinmave")
REPORT = Path("reports/clinmave_pilot.csv")
SEED = 42

PILOT_GENES = [
    "BRCA1",
    "TP53",
    "CDH1",
    "GLA",
    "HBB",
    "LMNA",
    "PAH",
    "LDLR",
    "PTEN",
    "MSH2",
    "MYBPC3",
    "PALB2",
]

SESSION = requests.Session()
SESSION.headers.update(
    {
        "User-Agent": "Mozilla/5.0 (academic research; ClinMAVE pilot)",
        "Accept": "*/*",
    }
)


def api_get(path: str, params=None, timeout=180):
    r = SESSION.get(BASE + path, params=params, timeout=timeout)
    r.raise_for_status()
    return r


def download_gene(gene: str) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    dest = OUT / f"{gene}.csv"
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  cache hit {dest}")
        return dest

    r = api_get("/download", {"geneName": gene})
    tid = r.text.strip().strip('"')
    print(f"  {gene}: task {tid}")
    for i in range(240):
        prog = int(api_get("/download/progress", {"taskId": tid}).text.strip())
        if i % 5 == 0:
            print(f"    progress {prog}%")
        if prog >= 100:
            break
        time.sleep(2)
    else:
        raise TimeoutError(f"download timed out for {gene}")

    f = api_get("/download/file", {"taskId": tid}, timeout=600)
    dest.write_bytes(f.content)
    print(f"  saved {dest} ({dest.stat().st_size:,} bytes)")
    return dest


AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*", "Stop": "*",
}


def parse_protein_change(text: str):
    """Extract ref, pos, alt from HGVS protein change (1-letter or 3-letter)."""
    if not isinstance(text, str):
        return None, None, None
    # p.Lys7Glu or p.K7E
    m = re.search(r"p\.([A-Z][a-z]{2}|[A-Z\*])(\d+)([A-Z][a-z]{2}|[A-Z\*]|Ter)", text)
    if not m:
        return None, None, None
    ref_raw, pos, alt_raw = m.group(1), int(m.group(2)), m.group(3)
    ref = AA3.get(ref_raw, ref_raw if len(ref_raw) == 1 else None)
    alt = AA3.get(alt_raw, alt_raw if len(alt_raw) == 1 else None)
    if ref is None or alt is None:
        return None, None, None
    return ref, pos, alt


def normalize_function_label(row: pd.Series) -> str | None:
    """Map ClinMAVE functional classification into loF / goF / normal."""
    val = str(row.get("Functional classification", "")).strip().lower()
    if val == "loss-of-function":
        return "lof"
    if val == "gain-of-function":
        return "gof"
    if val == "functionally normal":
        return "normal"
    return None


def load_pilot_tables(paths: list[Path]) -> pd.DataFrame:
    frames = []
    for p in paths:
        df = pd.read_csv(p)
        df["source_file"] = p.stem
        frames.append(df)
    data = pd.concat(frames, ignore_index=True)
    print(f"\nRaw rows: {len(data):,}")
    print(f"Columns ({len(data.columns)}): {list(data.columns)}")
    print("\nSample row:")
    print(data.iloc[0].to_string())
    return data


def build_features(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    change_col = "Identifier" if "Identifier" in out.columns else None
    gene_col = "Gene name" if "Gene name" in out.columns else "source_file"
    score_col = "Score" if "Score" in out.columns else None

    parsed = out[change_col].map(parse_protein_change) if change_col else [(None, None, None)] * len(out)
    out["ref"] = [x[0] for x in parsed]
    out["pos"] = [x[1] for x in parsed]
    out["alt"] = [x[2] for x in parsed]
    out["gene"] = out[gene_col].astype(str).str.upper()
    out["func_label"] = out.apply(normalize_function_label, axis=1)
    out["mave_score"] = pd.to_numeric(out[score_col], errors="coerce") if score_col else np.nan
    if "Molecular consequence" in out.columns:
        out["is_missense"] = out["Molecular consequence"].astype(str).str.contains(
            "Missense", case=False, na=False
        )
    else:
        out["is_missense"] = out["ref"].notna() & out["alt"].notna() & (out["alt"] != "*")

    print(f"\nParsed protein changes using column: {change_col}")
    print(f"Gene column: {gene_col}")
    print("Function label counts:")
    print(out["func_label"].value_counts(dropna=False).to_string())
    print(f"Missense rows: {int(out['is_missense'].sum()):,}")
    print(f"Parsed AA changes: {out['ref'].notna().sum():,}")
    return out


def aa_features(df: pd.DataFrame) -> np.ndarray:
    """Cheap chemistry features — no ESM yet in pilot."""
    # Kyte-Doolittle hydrophobicity / volume-ish proxies
    hydro = {
        "A": 1.8, "C": 2.5, "D": -3.5, "E": -3.5, "F": 2.8, "G": -0.4, "H": -3.2,
        "I": 4.5, "K": -3.9, "L": 3.8, "M": 1.9, "N": -3.5, "P": -1.6, "Q": -3.5,
        "R": -4.5, "S": -0.8, "T": -0.7, "V": 4.2, "W": -0.9, "Y": -1.3,
    }
    vol = {
        "A": 88, "C": 108, "D": 111, "E": 138, "F": 189, "G": 60, "H": 153,
        "I": 166, "K": 168, "L": 166, "M": 162, "N": 114, "P": 112, "Q": 143,
        "R": 173, "S": 89, "T": 116, "V": 140, "W": 227, "Y": 193,
    }
    charge = {**{a: 0 for a in hydro}, "D": -1, "E": -1, "K": 1, "R": 1, "H": 0.5}

    rows = []
    for r, a, p in zip(df["ref"], df["alt"], df["pos"]):
        if r not in hydro or a not in hydro or p is None:
            rows.append([np.nan] * 7)
            continue
        rows.append(
            [
                float(p),
                hydro[a] - hydro[r],
                abs(hydro[a] - hydro[r]),
                vol[a] - vol[r],
                abs(vol[a] - vol[r]),
                charge[a] - charge[r],
                float(r in "GP" or a in "GP"),
            ]
        )
    return np.array(rows, dtype=np.float32)


def train_lof_vs_normal(df: pd.DataFrame):
    sub = df[df["func_label"].isin(["lof", "normal"])].copy()
    sub = sub[sub["is_missense"]].copy()
    sub = sub.dropna(subset=["ref", "alt", "pos", "gene"])
    # missense only, drop synonymous-like
    sub = sub[(sub["ref"] != sub["alt"]) & (sub["alt"] != "*")]
    # one row per gene:refposalt:dataset to reduce exact dupes a bit
    if "Dataset ID" in sub.columns:
        sub = sub.drop_duplicates(subset=["gene", "ref", "pos", "alt", "Dataset ID"])
    else:
        sub = sub.drop_duplicates(subset=["gene", "ref", "pos", "alt", "func_label"])
    if len(sub) < 200:
        print(f"Not enough LoF/normal missense rows for training ({len(sub)}).")
        return None

    y = (sub["func_label"] == "lof").astype(int).to_numpy()
    X = aa_features(sub)
    # add mave_score only as LEAK check later — not in honest features
    groups = sub["gene"].to_numpy()
    print(f"\nTrain set: {len(sub):,} missense  LoF={y.sum():,}  normal={(y==0).sum():,}  genes={sub['gene'].nunique()}")

    oof = np.zeros(len(sub), dtype=np.float32)
    gkf = GroupKFold(n_splits=min(5, sub["gene"].nunique()))
    for fold, (tr, te) in enumerate(gkf.split(X, y, groups), 1):
        scaler = StandardScaler()
        Xtr = np.nan_to_num(scaler.fit_transform(X[tr]))
        Xte = np.nan_to_num(scaler.transform(X[te]))
        clf = HistGradientBoostingClassifier(
            max_iter=300,
            learning_rate=0.05,
            max_leaf_nodes=31,
            min_samples_leaf=20,
            random_state=SEED,
        )
        clf.fit(Xtr, y[tr])
        oof[te] = clf.predict_proba(Xte)[:, 1]
        if len(np.unique(y[te])) > 1:
            print(f"  fold {fold}: AUC={roc_auc_score(y[te], oof[te]):.3f}")

    if len(np.unique(y)) > 1:
        m = {
            "auc": roc_auc_score(y, oof),
            "ap": average_precision_score(y, oof),
            "acc": accuracy_score(y, (oof >= 0.5).astype(int)),
        }
        print(f"OOF AUC={m['auc']:.3f}  AP={m['ap']:.3f}  acc={m['acc']:.3f}")
    else:
        m = None

    # LEAK check: using mave_score itself to predict label (should be strong if labels come from score)
    if sub["mave_score"].notna().mean() > 0.5 and len(np.unique(y)) > 1:
        s = sub["mave_score"].to_numpy(dtype=float)
        # try both directions
        auc1 = roc_auc_score(y, np.nan_to_num(s, nan=np.nanmedian(s)))
        auc2 = roc_auc_score(y, -np.nan_to_num(s, nan=np.nanmedian(s)))
        print(f"Shortcut check (mave_score alone): AUC={max(auc1, auc2):.3f}  ← if ~1.0, labels are score-derived")

    sub = sub.copy()
    sub["oof_prob"] = oof
    return sub, m


def compare_to_clinvar_am(sub: pd.DataFrame):
    clin = Path("data/variants.csv")
    if not clin.exists():
        print("No ClinVar file for cross-check.")
        return
    cv = pd.read_csv(clin)
    cv["key"] = cv["gene"].astype(str) + ":" + cv["protein_change"].astype(str)
    # rebuild protein_change like R175H
    sub = sub.copy()
    sub["protein_change"] = sub["ref"] + sub["pos"].astype(int).astype(str) + sub["alt"]
    sub["key"] = sub["gene"] + ":" + sub["protein_change"]

    # one ClinMAVE row per key: prefer LoF over normal if conflict
    order = {"lof": 2, "gof": 1, "normal": 0}
    sub["_ord"] = sub["func_label"].map(order).fillna(-1)
    sub = sub.sort_values("_ord", ascending=False).drop_duplicates("key")

    merged = cv.merge(sub[["key", "func_label", "oof_prob", "mave_score"]], on="key", how="inner")
    print(f"\nOverlap with our ClinVar set: {len(merged):,} variants")
    if len(merged) == 0:
        return

    print("ClinVar label vs ClinMAVE function:")
    print(pd.crosstab(merged["classification"], merged["func_label"]).to_string())

    # Among ClinVar P/B, does ClinMAVE LoF enrich pathogenic?
    mb = merged[merged["label"].isin([0, 1]) & merged["func_label"].isin(["lof", "normal"])]
    if len(mb) >= 50 and mb["label"].nunique() > 1:
        # treat ClinMAVE LoF as positive score
        score = (mb["func_label"] == "lof").astype(float)
        print(f"ClinMAVE LoF vs ClinVar pathogenic AUC: {roc_auc_score(mb['label'], score):.3f}")
        if mb["alphamissense"].notna().any():
            am = mb.dropna(subset=["alphamissense"])
            print(f"AlphaMissense on same overlap AUC: {roc_auc_score(am['label'], am['alphamissense']):.3f}")
            if "oof_prob" in mb and mb["oof_prob"].notna().any():
                print(f"Our ClinMAVE-trained model on overlap AUC: {roc_auc_score(mb['label'], mb['oof_prob']):.3f}")

    merged.to_csv("reports/clinmave_clinvar_overlap.csv", index=False)
    print("Saved reports/clinmave_clinvar_overlap.csv")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    Path("reports").mkdir(exist_ok=True)

    print("ClinMAVE stats...")
    stats = api_get("/stat/homestat").json()
    print(stats)

    print("\nGene summary (paginated)...")
    genes = []
    page = 1
    while True:
        payload = api_get(
            "/fetch/table/genesummary", {"page": page, "size": 100}
        ).json()
        chunk = payload.get("data", [])
        genes.extend(chunk)
        total_pages = int(payload.get("totalPages", page))
        print(f"  page {page}/{total_pages} (+{len(chunk)})")
        if page >= total_pages or not chunk:
            break
        page += 1
    (OUT / "genesummary.json").write_text(json.dumps(genes), encoding="utf-8")
    available = {g["geneName"] for g in genes}
    todo = [g for g in PILOT_GENES if g in available]
    print(f"Total genes listed: {len(available)}")
    print(f"Pilot genes available: {todo}")
    if not todo:
        # fall back to largest genes in ClinMAVE for a still-useful pilot
        ranked = sorted(genes, key=lambda g: int(g.get("totalDatasets") or 0), reverse=True)
        todo = [g["geneName"] for g in ranked[:8]]
        print(f"No ClinVar overlap names found; using top datasets genes: {todo}")

    print("\nDownloading gene CSVs...")
    paths = []
    for g in todo:
        try:
            paths.append(download_gene(g))
        except Exception as e:
            print(f"  FAILED {g}: {e}")

    if not paths:
        raise SystemExit("No ClinMAVE files downloaded.")

    raw = load_pilot_tables(paths)
    raw.to_csv(OUT / "pilot_raw_concat.csv", index=False)

    data = build_features(raw)
    data.to_csv(OUT / "pilot_parsed.csv", index=False)

    result = train_lof_vs_normal(data)
    if result is None:
        return
    sub, metrics = result
    sub.to_csv(OUT / "pilot_scored.csv", index=False)
    if metrics:
        pd.DataFrame([{**metrics, "n": len(sub)}]).to_csv(REPORT, index=False)

    compare_to_clinvar_am(sub)

    print("\n" + "=" * 60)
    print("PILOT TAKEAWAY")
    print("=" * 60)
    print("This uses LAB functional labels (ClinMAVE), not ClinVar doctor labels.")
    print("Next: scale to more genes + add ESM features if the signal looks real.")
    print("Academic use only per ClinMAVE license.")


if __name__ == "__main__":
    main()
