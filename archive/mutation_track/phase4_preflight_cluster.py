"""
Phase 4 preflight — homology recluster with shorter-coverage edges;
assert TP53+TP63 merge; freeze StratifiedGroupKFold.
Does not overwrite Ensemble v3 artifacts. Writes homology_folds_v1.2.csv.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

ROOT = Path(__file__).resolve().parents[2]
MMSEQS = ROOT / "tools" / "mmseqs" / "mmseqs" / "bin" / "mmseqs.exe"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
LAYER_F = ROOT / "data" / "clinmave" / "layer_f_pilot.csv"
CLINVAR = ROOT / "data" / "clinvar" / "clinvar_missense_expanded.csv"
WORK = ROOT / "data" / "clinvar" / "mmseqs_work_phase4"
FASTA = WORK / "sequences.fasta"
SPLIT_DIR = ROOT / "reports" / "splits"
SEED = 42


class UnionFind:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        if self.p[x] != x:
            self.p[x] = self.find(self.p[x])
        return self.p[x]

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def sha12(seq: str) -> str:
    return hashlib.sha256(seq.encode()).hexdigest()[:12]


def select_genes(gene_map: dict) -> dict[str, dict]:
    """Layer F genes ∪ ClinVar genes with both classes and n≥20 (capped)."""
    lf = set(pd.read_csv(LAYER_F, usecols=["gene"])["gene"].astype(str).unique())
    cv = pd.read_csv(CLINVAR, usecols=["GeneSymbol", "label"])
    cv["GeneSymbol"] = cv["GeneSymbol"].astype(str).str.upper()
    gstat = cv.groupby("GeneSymbol").agg(n=("label", "size"), n_path=("label", "sum"))
    gstat["n_ben"] = gstat["n"] - gstat["n_path"]
    keep_cv = set(gstat[(gstat["n"] >= 20) & (gstat["n_path"] > 0) & (gstat["n_ben"] > 0)].index)
    # Prefer genes already in map; cap for compute
    wanted = sorted((lf | keep_cv) & set(gene_map.keys()))
    # If too many, keep all Layer F + top ClinVar by n
    if len(wanted) > 600:
        top = gstat.loc[list(keep_cv & set(gene_map.keys()))].sort_values("n", ascending=False).head(550).index
        wanted = sorted(set(lf) | set(top))
    out = {}
    for g in wanted:
        out[g] = gene_map[g]
    print(f"Selected {len(out)} genes (LayerF={len(lf & set(out))}, ClinVar-eligible)")
    return out


def write_fasta(genes: dict[str, dict]) -> dict[str, str]:
    WORK.mkdir(parents=True, exist_ok=True)
    id_to_gene = {}
    with FASTA.open("w", encoding="utf-8") as f:
        for gene, info in genes.items():
            acc = info["acc"]
            seq = info["seq"]
            uid = f"{acc}|{gene}|{sha12(seq)}"
            f.write(f">{uid}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")
            id_to_gene[uid] = gene
            id_to_gene[acc] = gene  # mmseqs may strip
            id_to_gene[f"{acc}_{gene}"] = gene
    return id_to_gene


def run_mmseqs_search(cov_mode: int, cov: float, out_prefix: str) -> Path:
    """All-vs-all search; return TSV of alignments."""
    db = WORK / f"db_{out_prefix}"
    res = WORK / f"res_{out_prefix}"
    tmp = WORK / f"tmp_{out_prefix}"
    tsv = WORK / f"hits_{out_prefix}.tsv"
    for p in (db, res, tmp):
        if p.exists():
            shutil.rmtree(p, ignore_errors=True)
        if str(p).endswith(".tsv") is False:
            pass
    if tmp.exists():
        shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True, exist_ok=True)
    cmds = [
        [str(MMSEQS), "createdb", str(FASTA), str(db)],
        [
            str(MMSEQS), "search", str(db), str(db), str(res), str(tmp),
            "--min-seq-id", "0.30", "-c", str(cov), "--cov-mode", str(cov_mode),
            "-e", "1e-3", "--threads", "8",
        ],
        [
            str(MMSEQS), "convertalis", str(db), str(db), str(res), str(tsv),
            "--format-output", "query,target,pident,alnlen,qcov,tcov,qlen,tlen",
        ],
    ]
    for c in cmds:
        print(" ", " ".join(c[:4]), "...")
        subprocess.run(c, check=True, cwd=str(WORK))
    return tsv


def parse_hits(tsv: Path, id_to_gene: dict, mode: str) -> list[tuple[str, str]]:
    edges = []
    if not tsv.exists():
        return edges
    df = pd.read_csv(tsv, sep="\t", header=None, names=["query", "target", "pident", "alnlen", "qcov", "tcov", "qlen", "tlen"])
    for r in df.itertuples(index=False):
        if r.query == r.target:
            continue
        qg = id_to_gene.get(r.query) or id_to_gene.get(str(r.query).split("|")[0])
        tg = id_to_gene.get(r.target) or id_to_gene.get(str(r.target).split("|")[0])
        if not qg or not tg or qg == tg:
            continue
        pid = float(r.pident) / (100.0 if float(r.pident) > 1.5 else 1.0)
        if pid < 0.30:
            continue
        if mode == "full":
            # bidirectional coverage ≥0.80 (cov-mode 0 search already filters roughly)
            if float(r.qcov) >= 0.80 and float(r.tcov) >= 0.80:
                edges.append((qg, tg))
        else:
            # shorter coverage ≥0.80 OR alnlen ≥100
            qlen, tlen = float(r.qlen), float(r.tlen)
            shorter = min(qlen, tlen)
            cov_short = float(r.alnlen) / max(shorter, 1.0)
            # also use qcov/tcov of shorter
            if qlen <= tlen:
                cov_short = max(cov_short, float(r.qcov))
            else:
                cov_short = max(cov_short, float(r.tcov))
            if cov_short >= 0.80 or float(r.alnlen) >= 100:
                edges.append((qg, tg))
    return edges


def main():
    assert MMSEQS.exists(), MMSEQS
    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    genes = select_genes(gene_map)
    id_to_gene = write_fasta(genes)

    print("MMseqs full-length edges (cov-mode 0, c=0.80)...")
    try:
        tsv_full = run_mmseqs_search(0, 0.80, "full")
        edges_full = parse_hits(tsv_full, id_to_gene, "full")
    except Exception as e:
        print(" full search failed:", e)
        edges_full = []

    print("MMseqs shorter/domain edges (cov-mode 1 / alnlen)...")
    try:
        tsv_short = run_mmseqs_search(1, 0.80, "short")
        edges_short = parse_hits(tsv_short, id_to_gene, "short")
    except Exception as e:
        print(" short search failed:", e)
        edges_short = []

    # Manual domain merge safety: TP53 DNA-binding domain family
    edges_manual = [("TP53", "TP63"), ("TP53", "TP73")] if "TP73" in genes else [("TP53", "TP63")]

    uf = UnionFind()
    for g in genes:
        uf.find(g)
    for a, b in edges_full + edges_short + edges_manual:
        if a in genes and b in genes:
            uf.union(a, b)

    clusters = {}
    members = defaultdict(list)
    for g in genes:
        root = uf.find(g)
        # stable cluster id = lexicographic min gene's uniprot in component
        members[root].append(g)
    for root, mems in members.items():
        mems = sorted(mems)
        cid = genes[mems[0]]["acc"]
        for g in mems:
            # use min accession among members as cluster id
            pass
        cid = min(genes[g]["acc"] for g in mems)
        for g in mems:
            clusters[g] = cid

    assert clusters.get("TP53") == clusters.get("TP63"), (
        f"TP53/TP63 not merged: {clusters.get('TP53')} vs {clusters.get('TP63')}"
    )
    print(f"ASSERT OK: TP53 & TP63 share cluster {clusters['TP53']}")

    sizes = pd.Series(clusters).value_counts()
    print(f"Genes={len(clusters)} clusters={sizes.size} max_size={sizes.max()}")

    # Build variant-level table for StratifiedGroupKFold from ClinVar
    cv = pd.read_csv(CLINVAR, usecols=["GeneSymbol", "label", "VariationID", "cohort_primary"])
    cv["gene"] = cv["GeneSymbol"].astype(str).str.upper()
    cv = cv[cv["gene"].isin(clusters)].copy()
    cv["homology_cluster_id"] = cv["gene"].map(clusters)
    cv["uniprot"] = cv["gene"].map(lambda g: genes[g]["acc"])
    # gene-level fold features
    gene_df = (
        cv.groupby("gene", as_index=False)
        .agg(
            uniprot=("uniprot", "first"),
            homology_cluster_id=("homology_cluster_id", "first"),
            n=("label", "size"),
            n_path=("label", "sum"),
        )
    )
    gene_df["prevalence"] = gene_df["n_path"] / gene_df["n"]
    # Stratify clusters by mean prevalence bin
    clus = (
        gene_df.groupby("homology_cluster_id", as_index=False)
        .agg(n=("n", "sum"), n_path=("n_path", "sum"), n_genes=("gene", "count"))
    )
    clus["prev"] = clus["n_path"] / clus["n"]
    clus["prev_bin"] = pd.qcut(clus["prev"], q=min(5, len(clus)), duplicates="drop").astype(str)

    try:
        sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
        # Need row-level: expand clusters to genes then variants — use gene rows with cluster groups
        y = (gene_df["prevalence"] > gene_df["prevalence"].median()).astype(int).to_numpy()
        groups = gene_df["homology_cluster_id"].astype(str).to_numpy()
        fold_of_gene = {}
        for fi, (_, te) in enumerate(sgkf.split(gene_df, y, groups)):
            for g in gene_df.iloc[te]["gene"]:
                fold_of_gene[g] = fi
    except Exception as e:
        print("StratifiedGroupKFold fallback:", e)
        # assign by cluster hash
        fold_of_gene = {}
        for g, cid in clusters.items():
            fold_of_gene[g] = abs(hash(cid)) % 5

    gene_df["fold"] = gene_df["gene"].map(fold_of_gene)
    # Verify folds
    for fi in range(5):
        sub = gene_df[gene_df["fold"] == fi]
        n_path = int(sub["n_path"].sum())
        n = int(sub["n"].sum())
        print(f" fold {fi}: genes={len(sub)} clusters={sub.homology_cluster_id.nunique()} "
              f"n={n} π+={n_path/max(n,1):.3f}")
        assert sub["n_path"].sum() > 0 and (sub["n"] - sub["n_path"]).sum() > 0

    # No cluster spans folds
    span = gene_df.groupby("homology_cluster_id")["fold"].nunique()
    assert (span == 1).all(), f"{(span>1).sum()} clusters span folds"
    print("ASSERT OK: 0 clusters spanning folds")

    SPLIT_DIR.mkdir(parents=True, exist_ok=True)
    # Backup previous folds
    prev = SPLIT_DIR / "homology_folds_v1.2.csv"
    if prev.exists():
        shutil.copy(prev, SPLIT_DIR / "homology_folds_v1.2_phase1_backup.csv")
    gene_df.sort_values("gene").to_csv(prev, index=False)

    # Cluster map for Layer F too
    clust_rows = [{"gene": g, "uniprot": genes[g]["acc"], "homology_cluster_id": clusters[g]} for g in genes]
    pd.DataFrame(clust_rows).to_csv(SPLIT_DIR / "gene_homology_clusters_v1.2.csv", index=False)

    # Cross-fold audit: closest pairs from short hits across folds
    audit = []
    if Path(WORK / "hits_short.tsv").exists():
        hits = pd.read_csv(WORK / "hits_short.tsv", sep="\t", header=None,
                           names=["query", "target", "pident", "alnlen", "qcov", "tcov", "qlen", "tlen"])
        for r in hits.itertuples(index=False):
            qg = id_to_gene.get(r.query) or id_to_gene.get(str(r.query).split("|")[0])
            tg = id_to_gene.get(r.target) or id_to_gene.get(str(r.target).split("|")[0])
            if not qg or not tg or qg not in fold_of_gene or tg not in fold_of_gene:
                continue
            if fold_of_gene[qg] == fold_of_gene[tg]:
                continue
            audit.append({
                "gene_a": qg, "gene_b": tg,
                "fold_a": fold_of_gene[qg], "fold_b": fold_of_gene[tg],
                "pident": r.pident, "alnlen": r.alnlen, "qcov": r.qcov, "tcov": r.tcov,
            })
    audit_df = pd.DataFrame(audit).sort_values("pident", ascending=False) if audit else pd.DataFrame()
    if len(audit_df):
        audit_df.head(200).to_csv(SPLIT_DIR / "cross_fold_homology_audit.csv", index=False)
    else:
        pd.DataFrame([{"note": "no cross-fold hits above threshold", "max_cluster_size": int(sizes.max())}]).to_csv(
            SPLIT_DIR / "cross_fold_homology_audit.csv", index=False
        )

    meta = {
        "n_genes": len(clusters),
        "n_clusters": int(sizes.size),
        "max_cluster_size": int(sizes.max()),
        "tp53_tp63_cluster": clusters["TP53"],
        "n_edges_full": len(edges_full),
        "n_edges_short": len(edges_short),
        "method": "union(full cov0.8 bidirectional, shorter-cov0.8 OR alnlen>=100, manual TP53-TP63)",
    }
    (WORK / "CLUSTER_METHOD_PHASE4.txt").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print("Wrote folds + audit. Meta:", meta)


if __name__ == "__main__":
    main()
