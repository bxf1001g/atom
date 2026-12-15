"""
Phase 1b — Expanded NCBI ClinVar missense table + mutually exclusive cohorts.
Protocol v1.2 §2 Layer C / §6.1.
No model training.
"""
from __future__ import annotations

import gzip
import io
from pathlib import Path

import pandas as pd
import requests

OUT = Path("data/clinvar")
REPORT = Path("reports")
URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"


def assign_cohort(review_status: str) -> str:
    rs = str(review_status).lower()
    if "expert panel" in rs or "practice guideline" in rs:
        return "C_expert"
    if "multiple submitters" in rs and "no conflict" in rs:
        return "C_multi"
    if "single submitter" in rs:
        return "C_single"
    return "C_other"


def map_label(clinsig: str):
    s = str(clinsig).lower()
    # unambiguous P/LP vs B/LB only
    pathogenic = any(
        x in s
        for x in [
            "pathogenic",
            "likely pathogenic",
        ]
    )
    benign = any(x in s for x in ["benign", "likely benign"])
    # exclude uncertain / conflicting / drug response etc.
    if "uncertain" in s or "conflict" in s or "not provided" in s:
        return None
    if "pathogenic" in s and "benign" in s:
        return None
    if pathogenic and not benign:
        # allow Pathogenic/Likely pathogenic style
        if "benign" in s:
            return None
        return 1
    if benign and not pathogenic:
        return 0
    return None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    raw_path = OUT / "variant_summary.txt.gz"

    if not raw_path.exists() or raw_path.stat().st_size < 1_000_000:
        print(f"Downloading {URL} ...")
        with requests.get(URL, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(raw_path, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    if chunk:
                        f.write(chunk)
        print(f"Saved {raw_path} ({raw_path.stat().st_size:,} bytes)")
    else:
        print(f"Using cached {raw_path}")

    print("Reading ClinVar variant_summary (this can take a few minutes)...")
    # Read in chunks; keep GRCh38 missense-like rows
    usecols = [
        "Type",
        "Name",
        "GeneSymbol",
        "ClinicalSignificance",
        "ClinSigSimple",
        "Assembly",
        "Chromosome",
        "Start",
        "Stop",
        "ReferenceAllele",
        "AlternateAllele",
        "ReviewStatus",
        "NumberSubmitters",
        "LastEvaluated",
        "RCVaccession",
        "PhenotypeIDS",
        "PhenotypeList",
        "OriginSimple",
        "VariationID",
    ]
    # Column names in file may vary slightly — detect header
    with gzip.open(raw_path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
    print("n columns", len(header))
    cols = [c for c in usecols if c in header]
    missing = [c for c in usecols if c not in header]
    if missing:
        print("missing optional cols:", missing)

    parts = []
    for chunk in pd.read_csv(
        raw_path,
        sep="\t",
        compression="gzip",
        usecols=cols,
        chunksize=200_000,
        low_memory=False,
    ):
        if "Assembly" in chunk.columns:
            chunk = chunk[chunk["Assembly"] == "GRCh38"]
        if "Type" in chunk.columns:
            chunk = chunk[chunk["Type"].astype(str).str.contains("single nucleotide", case=False, na=False)]
        # missense heuristic from Name HGVS protein change
        name = chunk["Name"].astype(str)
        is_missense = name.str.contains(r"p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}", regex=True, na=False)
        # exclude synonymous Ter etc. roughly: ref aa != alt aa handled later
        chunk = chunk[is_missense].copy()
        if len(chunk):
            parts.append(chunk)
        print(f"  kept so far {sum(len(p) for p in parts):,} missense-like SNV rows")

    df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    print(f"Total missense-like GRCh38 SNV rows: {len(df):,}")

    df["label"] = df["ClinicalSignificance"].map(map_label)
    labeled = df[df["label"].isin([0, 1])].copy()
    print(f"Unambiguous P/LP vs B/LB: {len(labeled):,}")
    print(labeled["label"].value_counts().to_string())

    labeled["cohort"] = labeled["ReviewStatus"].map(assign_cohort)
    # mutually exclusive primary cohorts
    labeled["cohort_primary"] = labeled["cohort"].where(
        labeled["cohort"].isin(["C_expert", "C_multi", "C_single"]), "C_other"
    )
    labeled["ps3_bs3_flag"] = "unknown"  # XML/ClinGen parse deferred
    labeled["assertion_criteria"] = ""
    labeled["review_stars"] = pd.NA

    # Deduplicate VariationID keeping highest-priority cohort
    prio = {"C_expert": 0, "C_multi": 1, "C_single": 2, "C_other": 3}
    labeled["_prio"] = labeled["cohort_primary"].map(prio)
    labeled = labeled.sort_values(["_prio", "NumberSubmitters"], ascending=[True, False])
    dedup = labeled.drop_duplicates("VariationID", keep="first").copy()

    out_path = OUT / "clinvar_missense_expanded.parquet"
    csv_path = OUT / "clinvar_missense_expanded.csv"
    keep_cols = [
        c
        for c in [
            "VariationID",
            "Name",
            "GeneSymbol",
            "ClinicalSignificance",
            "label",
            "ReviewStatus",
            "cohort_primary",
            "NumberSubmitters",
            "LastEvaluated",
            "Chromosome",
            "Start",
            "Stop",
            "ReferenceAllele",
            "AlternateAllele",
            "PhenotypeList",
            "OriginSimple",
            "RCVaccession",
            "ps3_bs3_flag",
            "assertion_criteria",
            "review_stars",
        ]
        if c in dedup.columns
    ]
    dedup[keep_cols].to_csv(csv_path, index=False)
    try:
        dedup[keep_cols].to_parquet(out_path, index=False)
    except Exception as e:
        print("parquet skip:", e)

    summary = {
        "n_rows_raw_missense_like": len(df),
        "n_labeled": len(labeled),
        "n_dedup_variation": len(dedup),
        "n_genes": int(dedup["GeneSymbol"].nunique()),
        "n_pathogenic": int((dedup["label"] == 1).sum()),
        "n_benign": int((dedup["label"] == 0).sum()),
    }
    cohort_counts = dedup["cohort_primary"].value_counts().to_dict()
    print("\nSummary:", summary)
    print("Cohorts:", cohort_counts)
    pd.DataFrame([summary]).to_csv(REPORT / "phase1_clinvar_summary.csv", index=False)
    dedup["cohort_primary"].value_counts().rename_axis("cohort").reset_index(name="n").to_csv(
        REPORT / "phase1_clinvar_cohorts.csv", index=False
    )
    gene_n = (
        dedup.groupby("GeneSymbol")
        .agg(n=("label", "size"), n_path=("label", "sum"))
        .assign(n_benign=lambda x: x["n"] - x["n_path"])
        .sort_values("n", ascending=False)
    )
    gene_n.to_csv(REPORT / "phase1_clinvar_gene_counts.csv")
    print(f"Genes with >=1 labeled missense: {len(gene_n)}")
    print(f"Target >=200 genes: {'PASS' if len(gene_n) >= 200 else 'FAIL'}")
    print(f"Saved {csv_path}")


if __name__ == "__main__":
    main()
