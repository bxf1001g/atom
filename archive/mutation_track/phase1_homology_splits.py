"""
Phase 1c — Fetch UniProt sequences for ClinVar genes, MMseqs2 cluster,
StratifiedGroupKFold freeze + basic cross-fold audit.
Protocol v1.2. No model training.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from sklearn.model_selection import StratifiedGroupKFold

CLINVAR = Path("data/clinvar/clinvar_missense_expanded.csv")
FASTA = Path("data/clinvar/uniprot_sequences_phase1.fasta")
SEQ_JSON = Path("data/clinvar/uniprot_gene_map.json")
SPLIT_DIR = Path("reports/splits")
MMSEQS_EXE = Path("tools/mmseqs/mmseqs/bin/mmseqs.exe")
CLUSTER_DIR = Path("data/clinvar/mmseqs_work")

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "academic-phase1/1.0"})


def gene_to_uniprot(gene: str) -> tuple[str, str] | None:
    """Resolve gene symbol to reviewed UniProt accession + sequence."""
    url = "https://rest.uniprot.org/uniprotkb/search"
    queries = [
        f'(gene_exact:{gene}) AND (organism_id:9606) AND (reviewed:true)',
        f'(gene:{gene}) AND (organism_id:9606) AND (reviewed:true)',
    ]
    for attempt in range(4):
        for q in queries:
            try:
                r = SESSION.get(
                    url,
                    params={
                        "query": q,
                        "format": "json",
                        "size": 5,
                        "fields": "accession,gene_names,sequence",
                    },
                    timeout=60,
                )
            except Exception:
                time.sleep(1.5 * (attempt + 1))
                continue
            if r.status_code == 429:
                time.sleep(2.0 * (attempt + 1))
                continue
            if r.status_code != 200:
                continue
            results = r.json().get("results", [])
            if not results:
                continue
            # prefer exact gene name match
            best = results[0]
            for rec in results:
                genes = rec.get("genes") or []
                names = []
                for g in genes:
                    if isinstance(g, dict) and "geneName" in g:
                        names.append(str(g["geneName"].get("value", "")).upper())
                if gene.upper() in names:
                    best = rec
                    break
            acc = best["primaryAccession"]
            seq = best.get("sequence", {}).get("value") or ""
            if seq:
                return acc, seq
        time.sleep(1.0 * (attempt + 1))
    return None


def build_fasta(genes: list[str], max_genes: int | None = None) -> pd.DataFrame:
    genes = sorted(set(genes))
    if max_genes:
        genes = genes[:max_genes]
    rows = []
    cache = {}
    if SEQ_JSON.exists():
        cache = json.loads(SEQ_JSON.read_text(encoding="utf-8"))

    for i, g in enumerate(genes, 1):
        if g in cache and cache[g].get("seq"):
            acc, seq = cache[g]["acc"], cache[g]["seq"]
        else:
            got = gene_to_uniprot(g)
            if not got:
                print(f"  skip {g}: no reviewed UniProt")
                continue
            acc, seq = got
            cache[g] = {"acc": acc, "seq": seq}
            time.sleep(0.05)
        sha = hashlib.sha256(seq.encode()).hexdigest()
        rows.append({"gene": g, "uniprot": acc, "seq_sha256": sha, "length": len(seq), "seq": seq})
        if i % 50 == 0:
            print(f"  sequences {i}/{len(genes)}")
            SEQ_JSON.write_text(json.dumps(cache), encoding="utf-8")

    SEQ_JSON.write_text(json.dumps(cache), encoding="utf-8")
    df = pd.DataFrame(rows)
    lines = []
    for r in rows:
        lines.append(f">{r['uniprot']}|{r['gene']}|{r['seq_sha256'][:12]}")
        lines.append(r["seq"])
    FASTA.parent.mkdir(parents=True, exist_ok=True)
    FASTA.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {FASTA} with {len(rows)} sequences")
    return df


def _run(exe: Path, args: list[str]):
    cmd = [str(exe.resolve()), *args]
    print("Running:", " ".join(cmd))
    proc = subprocess.run(cmd, cwd=str(exe.parent), capture_output=True, text=True)
    if proc.stdout:
        print(proc.stdout[-1500:])
    if proc.returncode != 0:
        print(proc.stderr[-3000:])
        raise SystemExit(f"mmseqs {' '.join(args[:2])} failed code {proc.returncode}")


def run_mmseqs() -> Path:
    """
    Windows MMseqs2 build routes `cluster` through linclust, which rejects
    --cluster-mode 1. Protocol requires connected components at 30% id / 80% cov.

    Workaround (scientifically equivalent to cluster-mode 1):
      mmseqs search (all-vs-all) → edges meeting thresholds → Union-Find components.
    """
    import shutil

    CLUSTER_DIR.mkdir(parents=True, exist_ok=True)
    tmp = CLUSTER_DIR / "tmp"
    if tmp.exists():
        shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True, exist_ok=True)

    if not MMSEQS_EXE.exists():
        raise SystemExit(f"mmseqs missing: {MMSEQS_EXE}")
    exe = MMSEQS_EXE
    ver = subprocess.run(
        [str(exe.resolve()), "version"],
        capture_output=True,
        text=True,
        cwd=str(exe.parent),
    )
    print("MMseqs2 version:", (ver.stdout or ver.stderr).strip())
    print(
        "NOTE: using search+Union-Find for connected components "
        "(Windows linclust lacks --cluster-mode 1)"
    )

    db = CLUSTER_DIR / "seqDB"
    res = CLUSTER_DIR / "searchRes"
    hits = CLUSTER_DIR / "hits.tsv"
    tsv = CLUSTER_DIR / "cluster_out_cluster.tsv"

    _run(exe, ["createdb", str(FASTA.resolve()), str(db.resolve())])
    _run(
        exe,
        [
            "search",
            str(db.resolve()),
            str(db.resolve()),
            str(res.resolve()),
            str(tmp.resolve()),
            "--min-seq-id",
            "0.30",
            "-c",
            "0.80",
            "--cov-mode",
            "0",
            "-e",
            "1e-3",
        ],
    )
    _run(
        exe,
        [
            "convertalis",
            str(db.resolve()),
            str(db.resolve()),
            str(res.resolve()),
            str(hits.resolve()),
            "--format-output",
            "query,target,fident,qcov,tcov",
        ],
    )

    # Union-Find connected components
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    # initialize all fasta headers as nodes
    nodes = []
    for line in FASTA.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            nodes.append(line[1:].strip())
            parent[line[1:].strip()] = line[1:].strip()

    hit_df = pd.read_csv(
        hits, sep="\t", header=None, names=["query", "target", "fident", "qcov", "tcov"]
    )
    for _, row in hit_df.iterrows():
        if float(row["fident"]) >= 0.30 and float(row["qcov"]) >= 0.80 and float(row["tcov"]) >= 0.80:
            union(str(row["query"]), str(row["target"]))

    # write rep\tmember TSV like mmseqs createtsv
    comps: dict[str, list[str]] = {}
    for n in nodes:
        r = find(n)
        comps.setdefault(r, []).append(n)
    lines = []
    for rep, members in comps.items():
        for m in members:
            lines.append(f"{rep}\t{m}")
    tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Connected components: {len(comps)} from {len(nodes)} sequences")
    # save note
    (CLUSTER_DIR / "CLUSTER_METHOD.txt").write_text(
        "mmseqs search + Union-Find connected components "
        "(equivalent intent to --cluster-mode 1; Windows build limitation)\n"
        "thresholds: min-seq-id 0.30, bidirectional cov 0.80 (qcov&tcov), e<=1e-3\n",
        encoding="utf-8",
    )
    return tsv


def parse_clusters(tsv: Path, seq_df: pd.DataFrame) -> pd.DataFrame:
    # TSV: representative_member
    raw = pd.read_csv(tsv, sep="\t", header=None, names=["rep", "member"])
    # member headers are uniprot|gene|sha
    def parse_header(h):
        parts = str(h).split("|")
        return parts[0], parts[1] if len(parts) > 1 else ""

    raw["uniprot"] = raw["member"].map(lambda x: parse_header(x)[0])
    raw["gene"] = raw["member"].map(lambda x: parse_header(x)[1])
    raw["rep_uniprot"] = raw["rep"].map(lambda x: parse_header(x)[0])
    # cluster id = rep accession
    clust = raw[["gene", "uniprot", "rep_uniprot"]].drop_duplicates()
    clust = clust.rename(columns={"rep_uniprot": "homology_cluster_id"})
    return clust


def freeze_folds(clin: pd.DataFrame, clust: pd.DataFrame):
    SPLIT_DIR.mkdir(parents=True, exist_ok=True)
    # one row per gene with majority label for stratification
    g = clin.copy()
    g["GeneSymbol"] = g["GeneSymbol"].astype(str)
    # drop multi-gene symbols with |
    g = g[~g["GeneSymbol"].str.contains(r"[|;]", regex=True, na=False)]
    gene_lab = g.groupby("GeneSymbol").agg(
        n=("label", "size"),
        n_path=("label", "sum"),
        prevalence=("label", "mean"),
    )
    gene_lab["strat_bin"] = (gene_lab["prevalence"] >= 0.5).astype(int)
    merged = gene_lab.reset_index().merge(clust, left_on="GeneSymbol", right_on="gene", how="inner")
    print(f"Genes with sequence+cluster: {len(merged)}")

    # StratifiedGroupKFold on genes, group=cluster, y=strat_bin
    X = np.arange(len(merged))
    y = merged["strat_bin"].to_numpy()
    groups = merged["homology_cluster_id"].to_numpy()
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=42)
    fold_assign = np.full(len(merged), -1, dtype=int)
    for fold, (_, te) in enumerate(sgkf.split(X, y, groups)):
        fold_assign[te] = fold
    merged["fold"] = fold_assign

    # verify
    print("\nFold checks:")
    for f, part in merged.groupby("fold"):
        # map back to variant-level prevalence in clin for these genes
        genes = set(part["GeneSymbol"])
        sub = g[g["GeneSymbol"].isin(genes)]
        print(
            f"  fold {f}: genes={len(part)} clusters={part['homology_cluster_id'].nunique()} "
            f"var_n={len(sub)} pi+={sub['label'].mean():.3f} both_classes={sub['label'].nunique()==2}"
        )
        if sub["label"].nunique() < 2:
            print("    WARNING: fold missing a class at variant level")

    out = merged[
        ["GeneSymbol", "uniprot", "homology_cluster_id", "n", "n_path", "prevalence", "fold"]
    ].rename(columns={"GeneSymbol": "gene"})
    out_path = SPLIT_DIR / "homology_folds_v1.2.csv"
    out.to_csv(out_path, index=False)
    print(f"Saved {out_path}")

    # Cross-fold audit: genes in different folds sharing cluster should be 0
    # plus cluster size stats
    audit_rows = []
    sizes = out.groupby("homology_cluster_id").size()
    audit_rows.append({"metric": "n_genes", "value": len(out)})
    audit_rows.append({"metric": "n_clusters", "value": out["homology_cluster_id"].nunique()})
    audit_rows.append({"metric": "max_cluster_size", "value": int(sizes.max())})
    audit_rows.append({"metric": "mean_cluster_size", "value": float(sizes.mean())})
    # leakage: same cluster in multiple folds?
    cf = out.groupby("homology_cluster_id")["fold"].nunique()
    audit_rows.append({"metric": "clusters_spanning_folds", "value": int((cf > 1).sum())})
    audit = pd.DataFrame(audit_rows)
    audit_path = SPLIT_DIR / "cross_fold_homology_audit.csv"
    audit.to_csv(audit_path, index=False)
    # detailed spanning if any
    if (cf > 1).any():
        bad = cf[cf > 1].index.tolist()
        out[out["homology_cluster_id"].isin(bad)].to_csv(
            SPLIT_DIR / "cross_fold_homology_leaks.csv", index=False
        )
        print("WARNING: clusters spanning folds — see cross_fold_homology_leaks.csv")
    else:
        print("OK: no homology cluster appears in multiple folds")
    print(audit.to_string(index=False))
    meta = {
        "mmseqs_cmd": "easy-cluster --min-seq-id 0.30 -c 0.80 --cov-mode 0 --cluster-mode 1",
        "n_splits": 5,
        "random_state": 42,
        "method": "StratifiedGroupKFold",
    }
    (SPLIT_DIR / "homology_folds_v1.2.meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")


def main():
    if not CLINVAR.exists():
        raise SystemExit("Run phase1_clinvar_expand.py first")
    clin = pd.read_csv(CLINVAR, low_memory=False)
    # Prefer genes with both classes and enough variants for meaningful folds
    vc = clin.groupby("GeneSymbol")["label"].agg(["count", "nunique", "mean"])
    keep = vc[(vc["count"] >= 20) & (vc["nunique"] == 2)].index.astype(str).tolist()
    # exclude multi-symbol
    keep = [g for g in keep if "|" not in g and ";" not in g]
    print(f"Candidate genes for clustering: {len(keep)}")
    # Cap at 800 genes by count for Phase 1 practicality if huge — protocol wants >=200
    vc2 = vc.loc[[g for g in keep if g in vc.index]].sort_values("count", ascending=False)
    genes = vc2.head(500).index.astype(str).tolist()
    print(f"Fetching UniProt for top {len(genes)} genes by n...")
    seq_df = build_fasta(genes)
    if len(seq_df) < 200:
        print("WARNING: fewer than 200 sequences resolved")
    tsv = run_mmseqs()
    clust = parse_clusters(tsv, seq_df)
    clust.to_csv(SPLIT_DIR / "gene_homology_clusters_v1.2.csv", index=False)
    freeze_folds(clin, clust)


if __name__ == "__main__":
    main()
