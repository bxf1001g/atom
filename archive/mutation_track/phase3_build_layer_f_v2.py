"""
Rebuild Layer F with src/mave_qc_clean.py (Phase 3 parsing fix).
Writes:
  data/clinmave/layer_f_pilot.csv
  reports/mave_qc_audit.csv
  reports/phase3_layer_f_meta.csv
  reports/phase3_qc_sanity.md
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.mave_qc_clean import (  # noqa: E402
    CORE_PHENOTYPES,
    EXCLUDED_PHENOTYPES,
    qc_and_normalize_dataset,
)

CLINMAVE = ROOT / "data" / "clinmave"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
FOLDS = ROOT / "reports" / "splits" / "homology_folds_v1.2.csv"
DL_REPORT = ROOT / "reports" / "phase3_pilot_downloads.csv"
OUT_LAYER = CLINMAVE / "layer_f_pilot.csv"
QC_AUDIT = ROOT / "reports" / "mave_qc_audit.csv"
META = ROOT / "reports" / "phase3_layer_f_meta.csv"
SANITY = ROOT / "reports" / "phase3_qc_sanity.md"


def seq_sha256(seq: str) -> str:
    return hashlib.sha256(seq.encode()).hexdigest()


def load_pilot_genes() -> list[str]:
    if DL_REPORT.exists():
        d = pd.read_csv(DL_REPORT)
        genes = d.loc[d["download_ok"].astype(str) == "y", "gene"].astype(str).tolist()
    else:
        genes = [p.stem for p in CLINMAVE.glob("*.csv") if p.stem == p.stem.upper() or len(p.stem) <= 10]
    skip = {"gene_inventory", "layer_f_pilot", "pilot_parsed", "pilot_raw_concat", "pilot_scored"}
    out = []
    for g in genes:
        if g in skip or g.startswith("pilot") or g.startswith("layer_"):
            continue
        p = CLINMAVE / f"{g}.csv"
        if p.exists() and p.stat().st_size > 1000:
            out.append(g)
    return sorted(set(out))


def main():
    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    folds = pd.read_csv(FOLDS) if FOLDS.exists() else pd.DataFrame()
    fold_map = {}
    for _, r in folds.iterrows():
        fold_map[str(r["gene"])] = {
            "uniprot": r["uniprot"],
            "homology_cluster_id": r["homology_cluster_id"],
            "fold": int(r["fold"]),
        }

    genes = load_pilot_genes()
    print(f"Pilot genes: {len(genes)}")

    frames, audits, meta_rows = [], [], []

    for gene in genes:
        if gene not in gene_map:
            print(f"  SKIP {gene}: no UniProt map")
            continue
        acc = gene_map[gene]["acc"]
        seq = gene_map[gene]["seq"]
        sha = seq_sha256(seq)
        cluster = fold_map.get(gene, {}).get("homology_cluster_id", acc)
        fold = fold_map.get(gene, {}).get("fold", -1)
        L = len(seq)

        raw = pd.read_csv(CLINMAVE / f"{gene}.csv", low_memory=False)
        if "Dataset ID" not in raw.columns:
            print(f"  SKIP {gene}: no Dataset ID")
            continue

        gene_parts = []
        n_qc_aa = 0
        for did, gdf in raw.groupby(raw["Dataset ID"].astype(str)):
            dedup, audit = qc_and_normalize_dataset(
                gdf,
                dataset_id=str(did),
                gene=gene,
                uniprot_accession=acc,
                canonical_seq=seq,
                seq_sha256=sha,
            )
            audits.append(audit)
            if dedup is not None and audit["qc_pass"]:
                dedup = dedup.copy()
                dedup["homology_cluster_id"] = cluster
                dedup["fold"] = fold
                dedup["L"] = L
                dedup["uniprot"] = acc
                # standardize column names for Phase 3 trainer
                dedup["pos"] = dedup["aa_pos"]
                dedup["ref"] = dedup["ref_aa"]
                dedup["alt"] = dedup["alt_aa"]
                # trainer uses assay_phenotype as head bucket
                dedup["assay_phenotype"] = dedup["head_phenotype"]
                gene_parts.append(dedup)
                n_qc_aa += len(dedup)

        if gene_parts:
            scored = pd.concat(gene_parts, ignore_index=True)
            frames.append(scored)
            print(
                f"  {gene}: qc_aa={n_qc_aa} datasets_pass="
                f"{sum(1 for a in audits if a['gene']==gene and a['qc_pass'])} "
                f"L={L}"
            )
        else:
            print(f"  {gene}: no passing datasets")

        meta_rows.append(
            {
                "gene": gene,
                "uniprot": acc,
                "homology_cluster_id": cluster,
                "fold": fold,
                "L": L,
                "n_missense_qc": n_qc_aa,
                "n_datasets_pass": sum(1 for a in audits if a["gene"] == gene and a["qc_pass"]),
            }
        )

    audit_df = pd.DataFrame(audits)
    QC_AUDIT.parent.mkdir(parents=True, exist_ok=True)
    audit_df.to_csv(QC_AUDIT, index=False)
    pd.DataFrame(meta_rows).to_csv(META, index=False)

    if frames:
        layer = pd.concat(frames, ignore_index=True)
        # map func_class
        def map_cls(v):
            s = str(v).lower()
            if "loss" in s:
                return "lof"
            if "gain" in s:
                return "gof"
            if "normal" in s:
                return "normal"
            return None

        layer["func_class"] = layer["raw_class"].map(map_cls)
        layer["conflict_same_phenotype"] = False
        layer["consequence"] = "Missense"
        layer.to_csv(OUT_LAYER, index=False)
        print(f"\nWrote {OUT_LAYER} ({len(layer):,} dedup missense rows)")
    else:
        print("\nNo Layer F rows")

    print(f"Wrote {QC_AUDIT}")
    write_sanity(audit_df, meta_rows)
    print(f"Wrote {SANITY}")


def write_sanity(audit_df: pd.DataFrame, meta_rows: list):
    qc = audit_df[audit_df["qc_pass"] == True]  # noqa: E712
    excl = audit_df[audit_df["reason"].astype(str).str.startswith("excluded_phenotype")]
    lines = [
        "# Phase 3 QC Sanity (post mave_qc_clean)",
        "",
        f"- Datasets total: **{len(audit_df)}**",
        f"- qc_pass: **{int(qc['qc_pass'].sum())}**",
        f"- excluded pathway/drug: **{len(excl)}**",
        "",
        "## Tier counts (all datasets)",
        "",
        audit_df["norm_tier"].value_counts().sort_index().to_string(),
        "",
        "## Tier counts (qc_pass only)",
        "",
        qc["norm_tier"].value_counts().sort_index().to_string() if len(qc) else "(none)",
        "",
        f"- n_syn==0 among all: **{(audit_df['n_syn']==0).sum()}** / {len(audit_df)}",
        f"- n_syn>0 among all: **{(audit_df['n_syn']>0).sum()}**",
        f"- mean n_syn (all): **{audit_df['n_syn'].mean():.1f}**",
        f"- auroc_ctrl==1.000 among qc_pass: **{((qc['auroc_ctrl']>=0.999).sum()) if len(qc) else 0}** / {len(qc)}",
        f"- auroc_ctrl median (qc_pass): **{qc['auroc_ctrl'].median() if len(qc) else float('nan'):.4f}**",
        "",
        "## Phenotype routing (all datasets)",
        "",
        audit_df["assay_phenotype"].value_counts().to_string(),
        "",
        "## qc_pass by head_phenotype",
        "",
        qc["head_phenotype"].value_counts().to_string() if len(qc) else "(none)",
        "",
        "## Exclusion reasons (top)",
        "",
        audit_df.loc[~audit_df["qc_pass"], "reason"].value_counts().head(20).to_string(),
        "",
        "## Genes with ≥50 QC missense AA",
        "",
    ]
    meta = pd.DataFrame(meta_rows)
    ok = meta[meta["n_missense_qc"] >= 50]
    lines.append(ok.sort_values("n_missense_qc", ascending=False).to_string(index=False))
    lines += [
        "",
        f"- N genes ≥50: **{len(ok)}**",
        f"- N homology clusters: **{ok['homology_cluster_id'].nunique()}**",
        "",
        "## Sanity checklist",
        "",
        f"1. Tier-1 fires: **{(qc['norm_tier']==1).sum() if len(qc) else 0}** qc_pass datasets",
        f"2. auroc not all 1.0: **{((qc['auroc_ctrl']<0.999).sum() if len(qc) else 0)}** qc_pass with auroc<0.999",
        f"3. pathway_marker excluded: **{(audit_df['assay_phenotype']=='pathway_marker').sum()}**",
        f"4. drug_sensitivity excluded: **{(audit_df['assay_phenotype']=='drug_sensitivity').sum()}**",
        f"5. F9 abundance_stability/activity (not other): see phenotype routing",
        "",
    ]
    # F9 detail
    f9 = audit_df[audit_df["gene"] == "F9"]
    if len(f9):
        lines.append("### F9 routing")
        lines.append(f9[["dataset_id", "raw_phenotype", "assay_phenotype", "qc_pass", "norm_tier", "n_syn", "reason"]].to_string(index=False))
        lines.append("")
    SANITY.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
