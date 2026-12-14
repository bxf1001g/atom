# Phase 2 Summary — ESM-2 650M Micro-Benchmark

**Status:** Complete
**Training?** **No.** Compute / VRAM / precision / caching pilot only.
**Device:** NVIDIA GeForce RTX 5060 Laptop GPU (8 GB)
**Model:** `facebook/esm2_t33_650M_UR50D`
**Locked precision for cache:** `fp16`

## Deliverables

| Artifact | Status |
|----------|--------|
| `reports/esm_microbench_rtx5060.csv` | Done |
| `reports/esm_microbench_fp32_parity.csv` | Done |
| `data/cache/esm650m_v1.2/*.npz` | Done (2 proteins) |
| `reports/PHASE2_SUMMARY.md` | Done |

## FP32 parity (50 mutations: 25 PTEN + 25 BRCA1)

| Precision | Mode | mean_abs_diff | max_abs_diff | Spearman | Pass |
|-----------|------|---------------|--------------|----------|------|
| bf16 | M1 | 0.046754 | 0.317218 | 0.998487 | False |
| bf16 | M2 | 0.051197 | 0.289598 | 0.999616 | False |
| fp16 | M1 | 0.005228 | 0.018791 | 0.999880 | True |
| fp16 | M2 | 0.006138 | 0.038621 | 1.000000 | True |

Gate: ρ ≥ 0.999 and mean_abs_diff < 0.02 → **PASS** for at least one low precision.

## Telemetry

| Gene | Mode | Sites | Wall (s) | ms/site | Alloc MB | Reserved MB | Cache KB |
|------|------|------:|---------:|--------:|---------:|------------:|---------:|
| PTEN | M1 | 403 | 0.21 | 0.5 | 6322 | 6736 | 1885.8 |
| PTEN | M2 | 403 | 12.72 | 31.6 | 6446 | 6916 | 1885.8 |
| BRCA1 | M1 | 1597 | 0.98 | 0.6 | 6490 | 6966 | 8093.5 |
| BRCA1 | M2 | 1597 | 145.70 | 91.2 | 6707 | 7128 | 8093.5 |
| PTEN | M3 | 250 | 10.22 | 40.9 | 6358 | 6770 | 1885.8 |
| BRCA1 | M3 | 250 | 23.03 | 92.1 | 6490 | 6990 | 8093.5 |

## Windowing

- PTEN L=403 ≤ 1022 → full-length, no crop.
- BRCA1 L=1863 > 1022 → centered window / tiled WT-marginal (stride 512, keep central 512).

## Pre-registered LLR sign

`LLR = log P(mut) − log P(wt)` (more negative → more deleterious). Not flipped post-hoc.

## Decision (protocol §2.3)

M2 compute-feasible on this 2-gene pilot; biological lock deferred to Phase 3 (≥10 assays M2 vs M1).

## Not done (by design)

- Full ClinMAVE ESM cache
- Ensemble v4 / Gate A/B training
- Claiming M2 biological superiority from 2 genes
