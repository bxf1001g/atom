# Phase 3 Summary — Functional Pilot + Gate A

**Status:** Complete
**Clinical training?** **No.** Layer F only; Mode A assay-blind homology-cluster CV.
**Primary feature mode:** M1 (WT-marginal); ablation lock suggestion: **M2**

## Deliverables

| Artifact | Status |
|----------|--------|
| `data/clinmave/layer_f_pilot.csv` | Done |
| `reports/mave_qc_audit.csv` | Done |
| `reports/phase3_gene_spearman_M1.csv` | Done |
| `reports/phase3_oof_M1.csv` | Done |
| `reports/phase3_m1_vs_m2_assays.csv` | Done |
| `reports/phase3_gate_a.csv` | Done |

## Gate A (primary = M1, Mode A)

| Metric | Value | Threshold | Pass |
|--------|------:|-----------|:----:|
| N_genes | 25 | 20–50 | — |
| N_clusters | 25 | — | — |
| Mean Δρ (func − ESM-ZS) | -0.0518 | ≥ +0.030 | False |
| Frac genes func > ZS | 0.280 | ≥ 0.60 | False |
| Bootstrap 95% CI lo | -0.0845 | > 0 | False |
| **Gate A** | | | **False** |

## M1 vs M2 assay ablation

- Assays compared: **10**
- Frac M2>M1: **0.70**
- Mean ρ(M2)−ρ(M1): **0.0057**
- Lock suggestion: **M2**

| dataset_id | gene | n | ρ M1 | ρ M2 | Δ |
|------------|------|--:|-----:|-----:|--:|
| dataset1063 | MSH2 | 34639 | 0.308 | 0.316 | 0.007 |
| dataset0639 | GCK | 20437 | 0.508 | 0.497 | -0.010 |
| dataset0550 | F9 | 17406 | 0.486 | 0.495 | 0.009 |
| dataset0552 | F9 | 17405 | 0.348 | 0.354 | 0.005 |
| dataset0553 | F9 | 17405 | 0.509 | 0.509 | 0.000 |
| dataset0551 | F9 | 17405 | 0.513 | 0.513 | -0.000 |
| dataset0554 | F9 | 17404 | 0.595 | 0.594 | -0.000 |
| dataset0339 | CHEK2 | 18071 | 0.316 | 0.325 | 0.008 |
| dataset1982 | TP53 | 17220 | 0.426 | 0.436 | 0.010 |
| dataset1476 | PTEN | 7111 | 0.459 | 0.487 | 0.028 |

## Per-gene Spearman (M1 OOF vs Δf)

| gene | n | ρ_func | ρ_ESM-ZS | Δρ |
|------|--:|-------:|---------:|---:|
| MLH1 | 98 | 0.550 | 0.435 | 0.115 |
| PTPN11 | 955 | 0.023 | -0.041 | 0.064 |
| MED12 | 1624 | 0.065 | 0.030 | 0.034 |
| SOS1 | 1875 | 0.043 | 0.027 | 0.016 |
| HNF1A | 986 | 0.012 | -0.003 | 0.015 |
| MTOR | 5263 | 0.043 | 0.032 | 0.012 |
| BRCA2 | 9979 | 0.202 | 0.199 | 0.003 |
| NF1 | 1205 | -0.027 | -0.024 | -0.004 |
| TSC2 | 131 | 0.236 | 0.243 | -0.007 |
| TP53 | 10481 | 0.445 | 0.458 | -0.013 |
| VKORC1 | 558 | -0.073 | -0.036 | -0.037 |
| MSH2 | 22269 | 0.273 | 0.314 | -0.041 |
| CHEK2 | 10447 | 0.265 | 0.309 | -0.043 |
| SMAD4 | 478 | 0.029 | 0.076 | -0.047 |
| LDLR | 660 | 0.429 | 0.479 | -0.050 |
| STAT3 | 900 | -0.022 | 0.039 | -0.061 |
| FOXP1 | 794 | -0.019 | 0.044 | -0.063 |
| GCK | 11565 | 0.448 | 0.511 | -0.064 |
| VHL | 1390 | 0.345 | 0.419 | -0.074 |
| MET | 262 | -0.023 | 0.115 | -0.138 |
| F9 | 40240 | 0.415 | 0.556 | -0.141 |
| SMARCA4 | 2283 | -0.203 | -0.047 | -0.156 |
| BRCA1 | 6348 | 0.134 | 0.306 | -0.173 |
| IL2RG | 610 | 0.048 | 0.263 | -0.215 |
| PTEN | 11916 | 0.245 | 0.471 | -0.226 |

## M2 CV Gate (subset assays) PASS=False
meanΔρ=-0.0809, frac=0.143

## Affine ablation

Per-assay affine disabled by default. Mode A forbids fitting affine on test assays; primary Gate A uses affine OFF.

## Next

Gate A **FAIL** → do not scale to Phase 5; diagnose features/QC/phenotype buckets before Phase 4.