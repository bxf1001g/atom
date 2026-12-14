# Test B integrity audit

Cohort 1 remains empty. Its label is **INCONCLUSIVE**. The PASS bar was not lowered, and no biological score was refit.

Preregistered manifest SHA-256: `3b1d22bc6906b0dc0879ac1ea3d1f685708d154268d2dfd0e3e4fe25e6da7c0c`.

## What the numbers can and cannot say

- Cohort 1 has no residues, so precision, recall, enrichment, and Fisher p are undefined. Labeling that state FAIL treats a missing experiment as a negative result.
- Cohorts 2 and 3 are the earlier dev and held-out viruses. Their PDB entries predate the PeSTo checkpoint `i_v4_1_2021-09-07`. A high score there is not a post-2022 temporal test.
- `s_viral = z_esm + z_mpnn_assembly` reverses the conserved tail. That direction was chosen after the held-out v3 diagnostic showed the conserved tail pointing away from the receptor. Cohort 2 is therefore not an independent confirmation of the viral patch.
- The bar accepts a PASS if any one of three methods clears it. Under a null score, that family of tests false-passes more often than 0.05.
- Receptor contacts form patches. A Fisher exact test on residues treats those contacts as independent, so the reported p-values are anti-conservative when neighboring residues share a label.

## Synthetic framework, non-biological

Seed `20261214`, `500` null replicates. Labels and scores are numeric arrays. No protein sequence or structure is used.

| case | status | calls | enrichment 4.5 | enrichment 8.0 | p 8.0 |
|:-----|:-------|------:|---------------:|---------------:|------:|
| empty_cohort | INCONCLUSIVE | 0 | NA | NA | NA |
| null_top10 | MIXED | 30 | 1.50 | 1.48 | 0.107 |
| null_discrete_0.50 | MIXED | 177 | 1.02 | 1.10 | 0.177 |
| anti_aligned_top10 | FAIL | 30 | 0.00 | 0.00 | 1.000 |
| planted_signal_top10 | PASS | 30 | 4.50 | 4.44 | 0.000 |
| planted_signal_discrete | PASS | 81 | 4.44 | 4.44 | 0.000 |
| eight_angstrom_only_top10 | MIXED | 30 | 0.00 | 4.44 | 0.000 |

Null family-wise PASS rate across 3 top-10 tests: **0.068** (34 of 500 replicates). With 500 draws the standard error is about 0.011, so this is a small step above 0.05, not a large inflation.
Draws where a residue-level Fisher p falls below 0.05 while the matching cluster-level p does not: **0.212**.

The single null top-10 draw is MIXED, not PASS: enrichment 1.48 at 8.0 Å with Fisher p 0.107. MIXED only requires enrichment above 1 and recall above 0, so noise can enter that bin. It does not clear p < 0.05.

A planted signal reaches PASS, and an anti-aligned score is FAIL. The evaluator can detect a real separation in numeric data. It has not been shown that separation on a new virus.

