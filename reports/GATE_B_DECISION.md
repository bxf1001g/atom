# Gate B decision

**Date:** 2026-12-04  
**Status:** Gate B **NOT MET**. Human ClinVar scale-up is archived.

## Pre-registered requirement

Gate B required the MAVE-transfer model to beat the matched no-MAVE baseline by **+0.010 AUROC** on the frozen hard-transfer set (`homology_folds_v1.2`), with the paired homology-cluster bootstrap also supporting the lift.

## Observed result

Phase 4B added ProteinMPNN `v_48_020` (K=16) to the same frozen folds.

- `M_0_MLP_MPNN` − Phase 4 `M_0_MLP` = **+0.0026 AUROC** (paired cluster bootstrap P(Δ>0) = **1.000**).
- The lift is real and too small. It does not meet +0.010.
- Best 42-gene ladder AUROC is **0.914** (`M_tx_MLP_MPNN`). AlphaMissense on the same overlap is **0.9318**.

## Decision

Human ClinVar Phase 5 scale-up is **formally archived**. No further ESM caching, adapter training, or leaderboard chasing will be done on this branch.

Active development moves to the **Universal Non-Human Vulnerability Scanner + Blocker Screening** track: physics features only (ESM-2 WT-marginal, ProteinMPNN, assembly-aware surface geometry), then small-molecule screening against residues that stay exposed on the intact biological assembly.

Phase 3v3, Phase 4, and Phase 4B reports stay in place as the record of this negative result.
