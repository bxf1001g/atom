"""
Phase 3b — Build Layer F: anchored Δf + QC + phenotype buckets for pilot genes.
No clinical labels. Writes:
  data/clinmave/layer_f_pilot.csv
  reports/mave_qc_audit.csv
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[2]
CLINMAVE = ROOT / "data" / "clinmave"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
FOLDS = ROOT / "reports" / "splits" / "homology_folds_v1.2.csv"
DL_REPORT = ROOT / "reports" / "phase3_pilot_downloads.csv"
OUT_LAYER = CLINMAVE / "layer_f_pilot.csv"
QC_AUDIT = ROOT / "reports" / "mave_qc_audit.csv"
META = ROOT / "reports" / "phase3_layer_f_meta.csv"

AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
PAT = re.compile(r"p\.([A-Z][a-z]{2}|[A-Z\*])(\d+)([A-Z][a-z]{2}|[A-Z\*]|Ter|\*)")


def seq_sha256(seq: str) -> str:
    return hashlib.sha256(seq.encode()).hexdigest()


def parse_change(text: str):
    if not isinstance(text, str):
        return None, None, None
    m = PAT.search(text)
    if not m:
        return None, None, None
    r, pos, a = m.group(1), int(m.group(2)), m.group(3)
    ref = AA3.get(r, r if len(r) == 1 else None)
    if a in ("Ter", "*", "Stop"):
        alt = "*"
    else:
        alt = AA3.get(a, a if len(a) == 1 else None)
    if ref is None or alt is None:
        return None, None, None
    return ref, pos, alt


def map_class(val: str) -> str | None:
    v = str(val).strip().lower()
    if v == "loss-of-function":
        return "lof"
    if v == "gain-of-function":
        return "gof"
    if v == "functionally normal":
        return "normal"
    return None


def bucket_phenotype(pheno: str, technique: str = "") -> str:
    t = f"{pheno} {technique}".lower()
    if any(k in t for k in ("abundance", "stability", "vamp", "degrada", "express", "protein level")):
        return "abundance"
    if any(k in t for k in ("catalytic", "phosphatase", "kinase", "enzym", "activity", "hdr", "repair", "uptake", "functionality", "anti-prolif")):
        return "activity"
    if any(k in t for k in ("bind", "interact", "ppi", "ligand", "affinity")):
        return "binding"
    if any(k in t for k in ("growth", "prolif", "fitness", "organism", "viability", "survival", "cytokine", "activation marker")):
        return "growth"
    return "other"


def mad(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan
    med = np.median(x)
    return float(np.median(np.abs(x - med)))


def auroc_mw(pos: np.ndarray, neg: np.ndarray) -> float:
    """AUROC separating pos from neg via Mann-Whitney (pos should rank higher)."""
    pos = pos[np.isfinite(pos)]
    neg = neg[np.isfinite(neg)]
    if len(pos) < 2 or len(neg) < 2:
        return np.nan
    # P(pos > neg)
    u, _ = mannwhitneyu(pos, neg, alternative="greater")
    return float(u / (len(pos) * len(neg)))


def normalize_dataset(g: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Orient + QC + Δf for one dataset_id group. Returns scored rows + audit."""
    audit = {
        "dataset_id": g["dataset_id"].iloc[0],
        "gene": g["gene"].iloc[0],
        "n_rows": len(g),
        "norm_tier": 0,
        "qc_pass": False,
        "auroc_ctrl": np.nan,
        "snr_ctrl": np.nan,
        "m_syn": np.nan,
        "m_non": np.nan,
        "n_syn": 0,
        "n_non": 0,
        "n_normal": 0,
        "n_lof": 0,
        "assay_phenotype": g["assay_phenotype"].iloc[0],
        "reason": "",
    }
    scores = g["raw_score"].to_numpy(dtype=float)
    cons = g["consequence"].astype(str).str.lower()
    cls = g["func_class"]

    syn_mask = cons.str.contains("synonymous", na=False)
    non_mask = cons.str.contains("nonsense", na=False) | (g["alt"] == "*")
    normal_mask = cls == "normal"
    lof_mask = cls == "lof"

    S_syn = scores[syn_mask.values]
    S_non = scores[non_mask.values]
    S_normal = scores[normal_mask.values]
    S_lof = scores[lof_mask.values]
    audit["n_syn"] = int(syn_mask.sum())
    audit["n_non"] = int(non_mask.sum())
    audit["n_normal"] = int(normal_mask.sum())
    audit["n_lof"] = int(lof_mask.sum())

    if len(S_syn) >= 10 and len(S_non) >= 10:
        tier = 1
        syn_ref, non_ref = S_syn, S_non
    elif len(S_normal) >= 10 and len(S_lof) >= 10:
        tier = 2
        syn_ref, non_ref = S_normal, S_lof
    else:
        audit["norm_tier"] = 3
        audit["reason"] = "insufficient_controls"
        out = g.copy()
        out["delta_f"] = np.nan
        out["qc_pass"] = False
        out["norm_tier"] = 3
        out["oriented_score"] = scores
        return out, audit

    audit["norm_tier"] = tier
    m_syn = float(np.median(syn_ref))
    m_non = float(np.median(non_ref))
    # Orient: want m_syn > m_non
    flip = -1.0 if m_syn < m_non else 1.0
    s = scores * flip
    syn_o = syn_ref * flip
    non_o = non_ref * flip
    m_syn = float(np.median(syn_o))
    m_non = float(np.median(non_o))
    audit["m_syn"] = m_syn
    audit["m_non"] = m_non

    auroc = auroc_mw(syn_o, non_o)
    snr = (m_syn - m_non) / max(mad(syn_o), mad(non_o), 1e-6)
    audit["auroc_ctrl"] = auroc
    audit["snr_ctrl"] = snr
    qc = bool(np.isfinite(auroc) and auroc >= 0.80 and snr >= 2.0)
    audit["qc_pass"] = qc
    if not qc:
        audit["reason"] = f"qc_fail auroc={auroc:.3f} snr={snr:.3f}"

    denom = m_syn - m_non
    if abs(denom) < 1e-12:
        delta = np.full_like(s, np.nan)
        audit["qc_pass"] = False
        audit["reason"] = "zero_denominator"
    else:
        delta = (s - m_syn) / denom
        delta = np.clip(delta, -3.0, 3.0)

    out = g.copy()
    out["oriented_score"] = s
    out["delta_f"] = delta
    out["qc_pass"] = qc
    out["norm_tier"] = tier
    return out, audit


def load_pilot_genes() -> list[str]:
    if DL_REPORT.exists():
        d = pd.read_csv(DL_REPORT)
        genes = d.loc[d["download_ok"] == "y", "gene"].astype(str).tolist()
    else:
        genes = [p.stem for p in CLINMAVE.glob("*.csv") if p.stem.isupper() or p.stem in {
            "PTEN", "TP53", "BRCA1", "BRCA2", "MSH2", "LDLR"
        }]
    # filter real gene files
    out = []
    for g in genes:
        p = CLINMAVE / f"{g}.csv"
        if p.exists() and p.stat().st_size > 1000:
            out.append(g)
    return sorted(set(out))


def main():
    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    folds = pd.read_csv(FOLDS) if FOLDS.exists() else pd.DataFrame()
    fold_map = {}
    if len(folds):
        for _, r in folds.iterrows():
            fold_map[r["gene"]] = {
                "uniprot": r["uniprot"],
                "homology_cluster_id": r["homology_cluster_id"],
                "fold": int(r["fold"]),
            }

    genes = load_pilot_genes()
    print(f"Pilot genes with downloads: {len(genes)} → {genes}")

    frames = []
    audits = []
    meta_rows = []

    for gene in genes:
        path = CLINMAVE / f"{gene}.csv"
        raw = pd.read_csv(path)
        raw["gene"] = gene
        # UniProt
        if gene in gene_map:
            acc = gene_map[gene]["acc"]
            seq = gene_map[gene]["seq"]
        elif gene in fold_map:
            # sequence may be in map via fold uniprot — try gene_map by scanning
            acc = fold_map[gene]["uniprot"]
            seq = None
            for g, info in gene_map.items():
                if info.get("acc") == acc:
                    seq = info["seq"]
                    break
            if seq is None:
                print(f"  SKIP {gene}: no sequence for {acc}")
                continue
        else:
            print(f"  SKIP {gene}: not in UniProt map / folds")
            continue

        sha = seq_sha256(seq)
        cluster = fold_map.get(gene, {}).get("homology_cluster_id", acc)
        fold = fold_map.get(gene, {}).get("fold", -1)

        parsed = raw["Identifier"].map(parse_change)
        raw["ref"] = [x[0] for x in parsed]
        raw["pos"] = [x[1] for x in parsed]
        raw["alt"] = [x[2] for x in parsed]
        raw["raw_score"] = pd.to_numeric(raw["Score"], errors="coerce")
        raw["dataset_id"] = raw["Dataset ID"].astype(str)
        raw["consequence"] = raw["Molecular consequence"].astype(str)
        raw["func_class"] = raw["Functional classification"].map(map_class)
        tech = raw["MAVE technique"].astype(str) if "MAVE technique" in raw.columns else ""
        raw["assay_phenotype"] = [
            bucket_phenotype(p, t) for p, t in zip(raw["Phenotype"].astype(str), tech)
        ]
        raw["uniprot"] = acc
        raw["seq_sha256"] = sha
        raw["homology_cluster_id"] = cluster
        raw["fold"] = fold
        raw["L"] = len(seq)

        # ref-AA validation (pos may be float after pandas None→NaN coercion)
        ok_ref = []
        for ref, pos, alt in zip(raw["ref"], raw["pos"], raw["alt"]):
            if ref is None or (isinstance(ref, float) and np.isnan(ref)):
                ok_ref.append(False)
                continue
            if pos is None or (isinstance(pos, float) and np.isnan(pos)):
                ok_ref.append(False)
                continue
            try:
                pos_i = int(pos)
            except (TypeError, ValueError):
                ok_ref.append(False)
                continue
            if pos_i < 1 or pos_i > len(seq):
                ok_ref.append(False)
                continue
            ok_ref.append(seq[pos_i - 1] == ref)
        raw["ref_match"] = ok_ref
        # store integer positions where possible
        raw["pos"] = pd.to_numeric(raw["pos"], errors="coerce").astype("Int64")

        # Keep missense + synonymous + nonsense for controls; primary targets missense
        keep_cons = raw["consequence"].str.contains(
            "Missense|Synonymous|Nonsense", case=False, na=False
        )
        sub = raw[keep_cons & raw["ref_match"] & raw["raw_score"].notna()].copy()

        scored_parts = []
        for did, g in sub.groupby("dataset_id"):
            scored, audit = normalize_dataset(g)
            scored_parts.append(scored)
            audits.append(audit)

        if not scored_parts:
            meta_rows.append({"gene": gene, "n_raw": len(raw), "n_layer": 0, "n_qc": 0})
            continue
        scored_all = pd.concat(scored_parts, ignore_index=True)
        # Primary regression rows: missense, qc_pass, finite delta_f
        miss = scored_all["consequence"].str.contains("Missense", case=False, na=False)
        n_qc = int((miss & scored_all["qc_pass"] & scored_all["delta_f"].notna()).sum())
        meta_rows.append(
            {
                "gene": gene,
                "uniprot": acc,
                "homology_cluster_id": cluster,
                "fold": fold,
                "L": len(seq),
                "n_raw": len(raw),
                "n_layer": int(len(scored_all)),
                "n_missense_qc": n_qc,
                "n_datasets": int(scored_all["dataset_id"].nunique()),
            }
        )
        frames.append(scored_all)
        print(f"  {gene}: layer={len(scored_all)} missense_qc={n_qc} datasets={scored_all['dataset_id'].nunique()}")

    if not frames:
        raise SystemExit("No Layer F rows built")

    layer = pd.concat(frames, ignore_index=True)
    # Conflict flag at canonical key within same phenotype
    key = ["uniprot", "seq_sha256", "pos", "ref", "alt"]
    def conflict_flag(g):
        classes = set(g["func_class"].dropna())
        if ("normal" in classes and (("lof" in classes) or ("gof" in classes))) or (
            "lof" in classes and "gof" in classes
        ):
            return True
        return False

    conflict_keys = set()
    for _, g in layer.dropna(subset=["pos"]).groupby(key + ["assay_phenotype"]):
        if conflict_flag(g):
            conflict_keys.add(tuple(g.iloc[0][c] for c in key) + (g.iloc[0]["assay_phenotype"],))

    layer["conflict_same_phenotype"] = [
        tuple(row[c] for c in key) + (row["assay_phenotype"],) in conflict_keys
        for _, row in layer.iterrows()
    ]

    cols = [
        "gene", "uniprot", "seq_sha256", "homology_cluster_id", "fold", "L",
        "dataset_id", "assay_phenotype", "phenotype_raw", "technique",
        "consequence", "ref", "pos", "alt", "raw_score", "oriented_score",
        "delta_f", "qc_pass", "norm_tier", "func_class", "ref_match",
        "conflict_same_phenotype", "Identifier", "Publication",
    ]
    layer["phenotype_raw"] = layer["Phenotype"] if "Phenotype" in layer.columns else ""
    layer["technique"] = layer["MAVE technique"] if "MAVE technique" in layer.columns else ""
    # ensure columns
    for c in cols:
        if c not in layer.columns:
            layer[c] = np.nan
    layer[cols].to_csv(OUT_LAYER, index=False)

    audit_df = pd.DataFrame(audits)
    QC_AUDIT.parent.mkdir(parents=True, exist_ok=True)
    audit_df.to_csv(QC_AUDIT, index=False)
    meta_df = pd.DataFrame(meta_rows)
    meta_df.to_csv(META, index=False)

    qc_genes = meta_df[meta_df["n_missense_qc"] >= 50]
    print(f"\nWrote {OUT_LAYER} ({len(layer):,} rows)")
    print(f"Wrote {QC_AUDIT} ({len(audit_df)} datasets; qc_pass={audit_df['qc_pass'].sum()})")
    print(f"Genes with ≥50 QC missense: {len(qc_genes)}")
    print(qc_genes[["gene", "n_missense_qc", "homology_cluster_id", "fold"]].to_string(index=False))


if __name__ == "__main__":
    main()
