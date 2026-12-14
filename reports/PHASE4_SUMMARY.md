# Phase 4 Summary — Hard Clinical Transfer + Gate B (Clean Fair Audit)

**Gate B PASS (`C_expert + C_multi`, Hard Transfer):**
- **Matched Nonlinear (`M_tx_MLP` vs `M_0_MLP`):** **False** (`ΔAUROC = -0.0002`, `P_boot = 0.303`)
- **Matched Linear (`M_tx_LR` vs `M_0_LR`):** **False** (`ΔAUROC = +0.0054`, `P_boot = 1.000`)

Guardrails kept: M1+AFDB only; no M2; no Ensemble v3 overwrite; no AM features/HP selection; stop (no Phase 5).

## Methodological Fixes Applied

1. Separated matched Linear (`LR`) and matched Nonlinear (`MLP`) families — zero model-family mixing across folds.
2. Standardized frozen trunk outputs `Ft` strictly on ClinVar train fold before concatenating with standardized Layer S features.
3. Fixed `trunk_features` to impute NaNs strictly with Layer F train-fold medians.
4. Matched Phase 3v3 trunk training loss (`Huber + 0.25*pairwise_rank + 0.15*CE`, 40 epochs).

## Gate B Primary Slice (`C_expert + C_multi`)

| Criterion | Matched MLP (`M_tx_MLP` vs `M_0_MLP`) | Matched LR (`M_tx_LR` vs `M_0_LR`) | Threshold |
|-----------|--------------------------------------:|-----------------------------------:|-----------|
| N / genes / clusters | 29838 / 499 / 423 | 29838 / 499 / 423 | — |
| π⁺ | 0.566 | 0.566 | — |
| AUROC (`M_tx` / `M_0` / `M_tx_trunk_only` / `M_zs`) | 0.9535 / 0.9537 / 0.9513 / 0.9089 | 0.9486 / 0.9432 / 0.9472 / 0.9089 | — |
| ΔAUROC (`M_tx − M_0`) [95% CI] | **-0.0002** [-0.0009, +0.0005] | **+0.0054** [+0.0030, +0.0078] | ≥ +0.010 |
| ΔAUPRC (`M_tx − M_0`) | -0.0003 | +0.0052 | > 0.000 |
| Paired bootstrap `P(AUROC tx > m0)` | 0.303 | 1.000 | ≥ 0.95 |
| Paired bootstrap `P(AUROC tx > zs)` | 1.000 | 1.000 | ≥ 0.95 |
| ECE (`M_tx` vs `M_0`) | 0.0303 vs 0.0317 | 0.0326 vs 0.0352 | ≤ ECE_m0 + 0.015 |
| TPR@FPR=5% / 1% (`M_tx` vs `M_0`) | 0.777/0.531 vs 0.780/0.544 | 0.755/0.519 vs 0.735/0.462 | — |
| **Gate B PASS** | **False** | **False** | all 5 |

## Per-Fold Breakdown (`C_expert + C_multi`)

| Fold | n | MLP `M_tx` | MLP `M_0` | MLP Δ | LR `M_tx` | LR `M_0` | LR Δ | `M_zs` | `M_tx_zs_min` |
|-----:|--:|-----------:|----------:|------:|----------:|---------:|-----:|-------:|--------------:|
| 0 | 5278 | 0.9611 | 0.9608 | +0.0003 | 0.9557 | 0.9491 | +0.0067 | 0.9198 | 0.9420 |
| 1 | 6244 | 0.9442 | 0.9451 | -0.0009 | 0.9405 | 0.9356 | +0.0049 | 0.8841 | 0.9006 |
| 2 | 7373 | 0.9669 | 0.9670 | -0.0000 | 0.9615 | 0.9570 | +0.0045 | 0.9304 | 0.9439 |
| 3 | 4828 | 0.9346 | 0.9345 | +0.0001 | 0.9276 | 0.9241 | +0.0035 | 0.8792 | 0.8897 |
| 4 | 6115 | 0.9569 | 0.9580 | -0.0011 | 0.9542 | 0.9459 | +0.0083 | 0.9243 | 0.9374 |

## Zero-Shot Clinical Check (`C_expert + C_multi`, Zero ClinVar Labels)

- `M_zs` (`-esm_llr`) AUROC = **0.9089**, AUPRC = 0.9359
- `M_tx_zs_mean` (`-mean Δf_vec`) AUROC = **0.9264**, AUPRC = 0.9479
- `M_tx_zs_min` (`-min Δf_vec`) AUROC = **0.9254**, AUPRC = 0.9469 (**ΔAUROC = +0.0165**, 95% CI [+0.0093, +0.0243], `P_boot = 1.000`)

## All Cohorts — `MLP_matched`

| slice | n | genes | clusters | π⁺ | AUROC_tx | AUROC_m0 | AUROC_trunk_only | AUROC_zs | ΔAUROC | P_boot | AUPRC_tx | ECE_tx | TPR@5% | TPR@1% |
|-------|--:|------:|---------:|---:|---------:|---------:|-----------------:|---------:|-------:|-------:|---------:|-------:|-------:|-------:|
| C_expert+C_multi | 29838 | 499 | 423 | 0.566 | 0.9535 | 0.9537 | 0.9513 | 0.9089 | -0.0002 | 0.303 | 0.9645 | 0.0303 | 0.777 | 0.531 |
| C_expert | 4142 | 82 | 76 | 0.719 | 0.9247 | 0.9249 | 0.9218 | 0.8760 | -0.0002 | 0.403 | 0.9671 | 0.0724 | 0.642 | 0.410 |
| C_multi | 25696 | 497 | 421 | 0.542 | 0.9564 | 0.9566 | 0.9542 | 0.9125 | -0.0002 | 0.312 | 0.9640 | 0.0254 | 0.796 | 0.557 |
| C_single | 45198 | 500 | 426 | 0.458 | 0.9336 | 0.9338 | 0.9299 | 0.8896 | -0.0002 | 0.377 | 0.9298 | 0.0214 | 0.720 | 0.486 |
| C_all_clean | 78806 | 504 | 428 | 0.518 | 0.9396 | 0.9397 | 0.9366 | 0.8946 | -0.0001 | 0.404 | 0.9464 | 0.0112 | 0.734 | 0.494 |
| C_no_ps3_bs3 | 0 | — | — | — | — | — | — | — | — | — | — | — | — | — |
| legacy_42gene_am_overlap | 8157 | 37 | 37 | 0.741 | 0.9112 | 0.9096 | 0.9060 | 0.8634 | +0.0016 | 0.822 | 0.9629 | 0.0682 | 0.557 | 0.330 |

## All Cohorts — `LR_matched`

| slice | n | genes | clusters | π⁺ | AUROC_tx | AUROC_m0 | AUROC_trunk_only | AUROC_zs | ΔAUROC | P_boot | AUPRC_tx | ECE_tx | TPR@5% | TPR@1% |
|-------|--:|------:|---------:|---:|---------:|---------:|-----------------:|---------:|-------:|-------:|---------:|-------:|-------:|-------:|
| C_expert+C_multi | 29838 | 499 | 423 | 0.566 | 0.9486 | 0.9432 | 0.9472 | 0.9089 | +0.0054 | 1.000 | 0.9604 | 0.0326 | 0.755 | 0.519 |
| C_expert | 4142 | 82 | 76 | 0.719 | 0.9210 | 0.9123 | 0.9189 | 0.8760 | +0.0087 | 0.994 | 0.9648 | 0.0747 | 0.600 | 0.342 |
| C_multi | 25696 | 497 | 421 | 0.542 | 0.9512 | 0.9463 | 0.9499 | 0.9125 | +0.0049 | 1.000 | 0.9596 | 0.0271 | 0.774 | 0.540 |
| C_single | 45198 | 500 | 426 | 0.458 | 0.9261 | 0.9199 | 0.9243 | 0.8896 | +0.0062 | 1.000 | 0.9211 | 0.0194 | 0.687 | 0.444 |
| C_all_clean | 78806 | 504 | 428 | 0.518 | 0.9332 | 0.9273 | 0.9316 | 0.8946 | +0.0060 | 1.000 | 0.9402 | 0.0093 | 0.707 | 0.461 |
| C_no_ps3_bs3 | 0 | — | — | — | — | — | — | — | — | — | — | — | — | — |
| legacy_42gene_am_overlap | 8157 | 37 | 37 | 0.741 | 0.9035 | 0.8943 | 0.9016 | 0.8634 | +0.0091 | 0.996 | 0.9589 | 0.0776 | 0.521 | 0.278 |

## Legacy 42-Gene External Reference (Read-Only)

- Overlap with archived `v3_oof_predictions.csv` (`n = 8157` finite AM rows):
  - Archived **Ensemble v3 OOF** AUROC = `0.9016`
  - **AlphaMissense** (external reference ceiling) AUROC = `0.9318`
  - Phase 4 Hard Transfer `M_tx_MLP` AUROC on legacy overlap = `0.9112` (`M_0_MLP` = `0.9096`)

## Notes

- `C_no_ps3_bs3`: `n = 0` (`ps3_bs3_flag` is `unknown` across NCBI `variant_summary.txt.gz`; ClinVar XML/ClinGen VCEP evidence parsing required to confirm absence).
- Soft Transfer deferred (optional secondary calibration report; never mixed into Gate B).

**STOP — Phase 5 not started.**