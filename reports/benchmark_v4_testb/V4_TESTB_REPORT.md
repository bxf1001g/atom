# atom v4 Test B

Rules, the empty temporal cohort, and the rejection list were locked in `temporal_manifest_v4.json` before PeSTo was run on the held-out set, the dev set, or WSSV VP28. ESM-2 and ProteinMPNN tables for those earlier targets were loaded, not recomputed. Co-crystal distances were not recomputed.

Cohort 1 is empty: no post-2022 unbound viral homo-oligomer of 120-900 residues passed identity, coverage, resolution, and host-protein-receptor filters together. An empty cohort has no enrichment, recall, or Fisher p, so Test B on that cohort is **INCONCLUSIVE**. The PASS / MIXED / FAIL bar is unchanged for a populated cohort. Cohorts 2 and 3 are reported separately and do not change the verdict.

`s_viral = z_esm + z_mpnn_assembly`. `s_viral_patch` is the mean of `s_viral` over structural outer neighbors within 10.0 A. PeSTo uses output channel 0 (`i_pp`) and a fixed 0.50 call.

## Test A + PeSTo seam leakage

Glue geometry is `rsa_monomer >= 0.25` and (`delta_rsa >= 0.15` or `partner_cn8 >= 3`). A monomer seam call is glue geometry with chain-A-only `p_pesto >= 0.50`. Removed means that residue is outside the geometric outer mask.

| target | cohort | glue | monomer p>=0.50 on glue | assembly p>=0.50 on glue | geometric outer | monomer p>=0.50 on outer | assembly p>=0.50 on outer | seam FPs removed |
|:-------|:-------|-----:|------------------------:|-------------------------:|----------------:|-------------------------:|--------------------------:|-----------------:|
| VSV G | heldout | 25 | 16 | 0 | 158 | 6 | 2 | 16 |
| Hendra G | heldout | 25 | 24 | 0 | 136 | 8 | 0 | 24 |
| MRV-1 Lang | heldout | 48 | 44 | 4 | 40 | 1 | 0 | 44 |
| CAV-2 fiber | dev | 40 | 22 | 0 | 41 | 3 | 0 | 22 |
| MRV-3 T3D | dev | 75 | 73 | 6 | 46 | 9 | 3 | 73 |
| MNoV P | dev | 39 | 34 | 0 | 108 | 11 | 0 | 34 |
| WSSV VP28 | vp28 | 30 | 24 | 0 | 34 | 3 | 0 | 24 |

## Test B scorecard

Denominator: structural outer residues that map to the co-crystal. Enrichment is precision divided by the contact rate in that set. Status on Cohort 2 and Cohort 3 is descriptive. The verdict uses Cohort 1 only.

| cohort | target | outer n | method | calls | P/R 4.5 | enr 4.5 | p 4.5 | P/R 8.0 | enr 8.0 | p 8.0 | status |
|:-------|:-------|--------:|:-------|------:|:--------|--------:|------:|:--------|--------:|------:|:-------|
| temporal | pooled | 0 | v4_atom_pesto_discrete | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |
| temporal | pooled | 0 | v4_atom_pesto_top10 | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |
| temporal | pooled | 0 | v4_atom_viral_patch_top10 | 0 | NA | NA | NA | NA | NA | NA | INCONCLUSIVE |
| heldout | VSV G | 155 | v4_atom_pesto_discrete | 2 | 0.00 / 0.00 | 0.00 | 1.000 | 0.00 / 0.00 | 0.00 | 1.000 | FAIL |
| heldout | VSV G | 155 | v4_atom_pesto_top10 | 10 | 0.00 / 0.00 | 0.00 | 1.000 | 0.00 / 0.00 | 0.00 | 1.000 | FAIL |
| heldout | VSV G | 155 | v4_atom_viral_patch_top10 | 10 | 0.70 / 0.50 | 7.75 | 0.000 | 0.90 / 0.43 | 6.64 | 0.000 | PASS |
| heldout | Hendra G | 128 | v4_atom_pesto_discrete | 0 | NA / 0.00 | NA | NA | NA / 0.00 | NA | NA | FAIL |
| heldout | Hendra G | 128 | v4_atom_pesto_top10 | 10 | 0.80 / 0.42 | 5.39 | 0.000 | 0.90 / 0.27 | 3.49 | 0.000 | PASS |
| heldout | Hendra G | 128 | v4_atom_viral_patch_top10 | 10 | 0.60 / 0.32 | 4.04 | 0.001 | 0.60 / 0.18 | 2.33 | 0.018 | PASS |
| heldout | MRV-1 Lang | 40 | v4_atom_pesto_discrete | 0 | NA / 0.00 | NA | NA | NA / 0.00 | NA | NA | FAIL |
| heldout | MRV-1 Lang | 40 | v4_atom_pesto_top10 | 10 | 0.60 / 0.75 | 3.00 | 0.001 | 0.70 / 0.64 | 2.55 | 0.002 | PASS |
| heldout | MRV-1 Lang | 40 | v4_atom_viral_patch_top10 | 10 | 0.30 / 0.38 | 1.50 | 0.312 | 0.50 / 0.45 | 1.82 | 0.079 | MIXED |
| heldout | pooled | 323 | v4_atom_pesto_discrete | 2 | 0.00 / 0.00 | 0.00 | 1.000 | 0.00 / 0.00 | 0.00 | 1.000 | FAIL |
| heldout | pooled | 323 | v4_atom_pesto_top10 | 30 | 0.47 / 0.34 | 3.68 | 0.000 | 0.53 / 0.25 | 2.65 | 0.000 | PASS |
| heldout | pooled | 323 | v4_atom_viral_patch_top10 | 30 | 0.53 / 0.39 | 4.20 | 0.000 | 0.67 / 0.31 | 3.31 | 0.000 | PASS |
| dev | CAV-2 fiber | 41 | v4_atom_pesto_discrete | 0 | NA / 0.00 | NA | NA | NA / 0.00 | NA | NA | FAIL |
| dev | CAV-2 fiber | 41 | v4_atom_pesto_top10 | 10 | 0.40 / 0.25 | 1.02 | 0.612 | 0.50 / 0.22 | 0.89 | 0.792 | FAIL |
| dev | CAV-2 fiber | 41 | v4_atom_viral_patch_top10 | 10 | 0.20 / 0.12 | 0.51 | 0.968 | 0.50 / 0.22 | 0.89 | 0.792 | FAIL |
| dev | MRV-3 T3D | 36 | v4_atom_pesto_discrete | 1 | 0.00 / 0.00 | 0.00 | 1.000 | 1.00 / 0.08 | 2.77 | 0.361 | MIXED |
| dev | MRV-3 T3D | 36 | v4_atom_pesto_top10 | 10 | 0.30 / 0.30 | 1.08 | 0.580 | 0.50 / 0.38 | 1.38 | 0.243 | MIXED |
| dev | MRV-3 T3D | 36 | v4_atom_viral_patch_top10 | 10 | 0.40 / 0.40 | 1.44 | 0.269 | 0.40 / 0.31 | 1.11 | 0.527 | MIXED |
| dev | MNoV P | 97 | v4_atom_pesto_discrete | 0 | NA / 0.00 | NA | NA | NA / 0.00 | NA | NA | FAIL |
| dev | MNoV P | 97 | v4_atom_pesto_top10 | 10 | 0.70 / 0.54 | 5.22 | 0.000 | 0.90 / 0.38 | 3.64 | 0.000 | PASS |
| dev | MNoV P | 97 | v4_atom_viral_patch_top10 | 10 | 0.60 / 0.46 | 4.48 | 0.000 | 1.00 / 0.42 | 4.04 | 0.000 | PASS |
| dev | pooled | 174 | v4_atom_pesto_discrete | 1 | 0.00 / 0.00 | 0.00 | 1.000 | 1.00 / 0.02 | 2.90 | 0.345 | MIXED |
| dev | pooled | 174 | v4_atom_pesto_top10 | 30 | 0.47 / 0.36 | 2.08 | 0.001 | 0.63 / 0.32 | 1.84 | 0.000 | PASS |
| dev | pooled | 174 | v4_atom_viral_patch_top10 | 30 | 0.40 / 0.31 | 1.78 | 0.014 | 0.63 / 0.32 | 1.84 | 0.000 | PASS |

## Outer-surface AUROC

Higher score is the positive class. `p_pesto_monomer` and unsmoothed `s_viral` are diagnostics. The pre-registered continuous scores are `p_pesto_assembly` and `s_viral_patch`.

| cohort | target | pesto asm 4.5 | pesto asm 8.0 | pesto mono 4.5 | pesto mono 8.0 | s_viral 4.5 | s_viral 8.0 | s_viral_patch 4.5 | s_viral_patch 8.0 |
|:-------|:-------|-------------:|-------------:|---------------:|---------------:|------------:|------------:|------------------:|------------------:|
| heldout | VSV G | 0.187 | 0.201 | 0.120 | 0.106 | 0.766 | 0.675 | 0.820 | 0.836 |
| heldout | Hendra G | 0.921 | 0.922 | 0.782 | 0.810 | 0.709 | 0.603 | 0.794 | 0.702 |
| heldout | MRV-1 Lang | 0.934 | 0.815 | 0.695 | 0.571 | 0.562 | 0.561 | 0.590 | 0.636 |
| heldout | pooled | 0.570 | 0.575 | 0.504 | 0.490 | 0.703 | 0.621 | 0.773 | 0.740 |
| dev | CAV-2 fiber | 0.552 | 0.534 | 0.630 | 0.722 | 0.450 | 0.449 | 0.434 | 0.508 |
| dev | MRV-3 T3D | 0.592 | 0.686 | 0.392 | 0.528 | 0.623 | 0.575 | 0.769 | 0.640 |
| dev | MNoV P | 0.953 | 0.947 | 0.835 | 0.859 | 0.830 | 0.774 | 0.958 | 0.949 |
| dev | pooled | 0.677 | 0.745 | 0.595 | 0.696 | 0.644 | 0.625 | 0.724 | 0.734 |

Cohort 1 Test B verdict: **INCONCLUSIVE**

Cohort 1 has zero viruses, so enrichment, recall, and Fisher p are undefined. This is not evidence that the methods miss receptor sites. The populated-cohort bar was not relaxed. Held-out and dev passes are descriptive rescores of pre-2022 structures, including the set that motivated the sign of `s_viral`.

