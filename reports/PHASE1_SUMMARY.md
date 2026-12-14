# Phase 1 Summary — Inventory, Expanded ClinVar, Homology Splits

**Status:** Complete (with documented deviations)  
**Date:** 2026-11-26  
**Training?** **No.** Phase 1 is data prep only — no Ensemble v4 / no full ESM.

---

## Deliverables

| Artifact | Status |
|----------|--------|
| `data/clinmave/gene_inventory.csv` | Done (777 genes) |
| `data/clinmave/datasets_full.json` | Done (2,147 datasets) |
| `reports/phase1_spotcheck_downloads.csv` | Done |
| `data/clinvar/variant_summary.txt.gz` | Cached |
| `data/clinvar/clinvar_missense_expanded.csv` | Done |
| `reports/phase1_clinvar_summary.csv` | Done |
| `reports/splits/homology_folds_v1.2.csv` | Done |
| `reports/splits/cross_fold_homology_audit.csv` | Done |
| `reports/splits/gene_homology_clusters_v1.2.csv` | Done |
| `data/clinvar/mmseqs_work/CLUSTER_METHOD.txt` | Done (method note) |

---

## 1. ClinMAVE inventory

- API `geneCount`: **821**
- Genesummary unique names: **721** (pagination gap unchanged)
- Dataset-table union: **777** genes in inventory
- Spot-check downloads:

| Gene | download_ok | n_variants | Notes |
|------|-------------|------------|-------|
| **BRCA1** | y | 11,619 | Not in summary list; download works — **Phase 2 OK** |
| **PTEN** | y | 14,583 | **Phase 2 OK** |
| TP53 | y | 13,449 | |
| LDLR | y | 1,723 | |
| MSH2 | y | 22,294 | |
| BRCA2 | y | 19,137 | |
| CDH1 | n | 0 | progress timeout |
| PAH | n | 0 | progress timeout |
| CFTR | n | 0 | progress timeout |

Most inventory rows are `download_ok=unknown` until bulk download (not required for Phase 1 spot-check).

---

## 2. Expanded ClinVar

| Metric | Value |
|--------|------:|
| Missense-like GRCh38 SNVs (heuristic) | 2,675,624 |
| Unambiguous P/LP vs B/LB | 297,330 |
| Deduplicated VariationIDs | 297,253 |
| Unique genes | **16,173** |
| Pathogenic-like | 149,724 |
| Benign-like | 147,529 |
| Target ≥200 genes | **PASS** |

### Mutually exclusive cohorts
| Cohort | n |
|--------|--:|
| C_expert | 7,268 |
| C_multi | 86,845 |
| C_single | 182,757 |
| C_other | 20,383 |

`ps3_bs3_flag` currently **`unknown`** for all rows (XML/ClinGen parse deferred to a later provenance pass before Gate B).

---

## 3. Homology clustering & folds

- UniProt reviewed sequences resolved for **497 / 500** top ClinVar genes (by labeled count, both classes, n≥20).
- MMseqs2 Windows build **`ae60ef6`**: native `cluster --cluster-mode 1` **fails** (linclust path).
- **Protocol-equivalent workaround:** `mmseqs search` all-vs-all at ≥30% identity and bidirectional coverage ≥80%, then **Union-Find connected components** (documented in `data/clinvar/mmseqs_work/CLUSTER_METHOD.txt`).

| Audit metric | Value |
|--------------|------:|
| Genes in folds | 497 |
| Homology clusters | 436 |
| Max cluster size | 6 |
| Clusters spanning folds | **0** |

### StratifiedGroupKFold (5 folds, seed 42)
All folds have both pathogenic and benign classes at variant level; π⁺ ≈ 0.64–0.70.

Frozen: `reports/splits/homology_folds_v1.2.csv`

---

## 4. Deviations / follow-ups

1. **MMseqs2 `--cluster-mode 1` via `cluster`/`easy-cluster` unsupported on this Windows binary** → search + Union-Find used (same scientific intent). Prefer re-run under WSL/Linux for exact CLI parity before publication.
2. **Domain-level cross-fold audit** (Pfam / local `--cov-mode 2`) not yet run — listed as sensitivity analysis still open.
3. **PS3/BS3 provenance** not parsed yet — all `unknown`.
4. Some ClinMAVE spot downloads timed out (CDH1, PAH, CFTR) — retry later; Phase 2 genes BRCA1+PTEN are available.

---

## 5. Next (Phase 2 — still not training)

ESM-2 650M micro-benchmark on **PTEN + BRCA1** (≤2,000 sites): M1 vs M2 vs M3, FP32 parity, VRAM telemetry.

**Not started:** full ESM cache, Ensemble v4, Gate A/B training.
