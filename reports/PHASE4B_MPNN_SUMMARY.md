# Phase 4B — ProteinMPNN Hard Transfer Extension

## Guardrails
- Frozen `homology_folds_v1.2`
- No overwrite of Ensemble v3 / Phase 3v3 / Phase 4 reports
- Checkpoint `v_48_020.pt`, alphabet `ACDEFGHIKLMNPQRSTVWYX` (AA20 drop X)
- Conditional mode: **K=16** fixed-seed decoding-order average (`seeds 0..15`)

## 500-gene Hard-Holdout (`C_expert+C_multi`)

n = 29838, π+ = 0.566

| Model | AUROC | AUPRC |
|-------|------:|------:|
| M_zs_esm (−ESM LLR) | 0.9089 | 0.9359 |
| M_zs_mpnn_uncond | 0.7723 | 0.8405 |
| M_zs_mpnn_cond | 0.8082 | 0.8616 |
| M_zs_esm_plus_mpnn | 0.9217 | 0.9428 |
| M_0_LR_MPNN | 0.9447 | 0.9566 |
| M_0_MLP_MPNN | 0.9563 | 0.9666 |
| M_0_GBDT_MPNN | 0.9569 | 0.9670 |
| M_tx_MLP_MPNN | 0.9561 | 0.9664 |
| Phase4 M_0_MLP | 0.9537 | 0.9648 |
| Phase4 M_tx_MLP | 0.9535 | 0.9645 |

### Paired cluster bootstrap vs Phase 4
- `M_0_MLP_MPNN` − `M_0_MLP`: ΔAUROC = +0.0026 (P(Δ>0) = 1.000)
- `M_tx_MLP_MPNN` − `M_tx_MLP`: ΔAUROC = +0.0025 (P(Δ>0) = 1.000)
- `M_zs_mpnn_cond` − `M_zs_esm`: ΔAUROC = -0.1003 (P(Δ>0) = 0.000)

## 42-gene AlphaMissense / Ensemble v3 ladder

Overlap n = 8157

| Model | AUROC |
|-------|------:|
| AlphaMissense | 0.9318 |
| Ensemble v3 | 0.9016 |
| M_zs_esm | 0.8634 |
| M_zs_mpnn_cond | 0.8083 |
| M_zs_esm_plus_mpnn | 0.8801 |
| M_0_MLP_MPNN | 0.9123 |
| M_tx_MLP_MPNN | 0.9142 |

## 30-gene MAVE bonus (Layer S + MPNN Ridge)

- n_genes = 30
- mean Δρ (func − ESM ZS) = **0.0759**
- frac(Δρ>0) = 0.833
- bootstrap CI = [0.0445, 0.1104]
- Gate A PASS = **True**

### Top Ridge |coef|

| feature | coef |
|---------|-----:|
| mut_lp | 0.0846 |
| plddt_x_glypro | -0.0816 |
| esm_llr_std | 0.0792 |
| site_entropy | -0.0769 |
| glypro | 0.0660 |
| burial_x_d_hydro | 0.0591 |
| rsa | 0.0493 |
| cn8 | -0.0476 |
| d_hydro | -0.0437 |
| mpnn_cond_mut_lp | 0.0386 |
| alt_rank | 0.0292 |
| mpnn_cond_llr_std | 0.0278 |

## Artifacts
- `data/cache/proteinmpnn_v1/` (+ `cache_meta.json`)
- `reports/phase4b_mpnn_oof.csv`
- `reports/phase4b_mpnn_metrics.csv`
- `reports/phase4b_mpnn_microbench.csv`

STOP after Phase 4B (no Phase 5).
