# Held-out v3 ablation

Targets and the PASS / MIXED / FAIL bars were locked in `heldout_manifest.json` before ESM-2, ProteinMPNN, or co-crystal distances. `src/atom_universal_scanner.py` was not modified. The held-out pool does not include `2J2J`, `1KKE`, or `3LQ6`.

Test A PASS requires every buried seam residue to be labeled glue, no glue residue to be called outer, and monomer-only seam false positives removed on at least two targets. Otherwise Test A is FAIL.

Test B PASS requires either `v3_no_esm_gate` or `v3_top10` to be enriched above 1 at both 4.5 A and 8.0 A, with recall above 0 and one-sided Fisher p below 0.05 at 8.0 A. MIXED means 8.0 A enrichment with recall above 0, while significance or the 4.5 A enrichment is missed. FAIL means neither call set is enriched at 8.0 A.

`v3_no_esm_gate` is the frozen v2 outer rule with only `z_esm <= -0.75` removed. `evo_minus_pocket <= -0.50` and `delta_mpnn > -1` stay. `v3_top10` is the top 10 structural outer residues per target by `-evo_minus_pocket`.

## Locked pairs

- **VSV G** (`Vesicular stomatitis Indiana virus`) — apo `5I2S` trimer, canonical 1–413, co-crystal `5OYL` pathogen A vs human LDLR CR2 chains D. Mapped residues 409. Identity mismatches: none.
- **Hendra G** (`Henipavirus hendraense`) — apo `2X9M` dimer, canonical 186–603, co-crystal `2VSK` pathogen A, C vs human ephrin-B2 chains B, D. Mapped residues 400. Identity mismatches: none.
- **MRV-1 Lang sigma1** (`Mammalian orthoreovirus 1 Lang`) — apo `4XC5` trimer, canonical 55–216, co-crystal `4ODB` pathogen A, B, C vs human JAM-A chains D, E, F. Mapped residues 161. Identity mismatches: none.

FCV, CDV, and BVDV NADL were checked against the RCSB assembly, resolution, length, and protein-receptor rules and were not locked. The replacement third target is mammalian orthoreovirus serotype 1 Lang (`4XC5` / `4ODB`, UniProt `P04506`). It shares no PDB ID with dev-set T3D (`1KKE` / `3EOY`, UniProt `P03528`). It is the same protein family as that dev-set target.

## Test A — oligomer-glue filtering

| target | buried seam | caught as glue | glue rule / labeled glue | monomer outer | seam FPs removed | glue still called outer |
|:-------|------------:|---------------:|-------------------------:|--------------:|-----------------:|------------------------:|
| VSV G | 15 | 15 | 25 / 25 | 14 | 3 | 0 |
| Hendra G | 9 | 9 | 25 / 25 | 16 | 0 | 0 |
| MRV-1 Lang sigma1 | 29 | 29 | 48 / 48 | 19 | 9 | 0 |
| Pooled | 53 | 53 | 98 / 98 | 49 | 12 | 0 |

Test A verdict: **PASS**

## Test B — held-out receptor recovery

The denominator is structural outer residues that map to the co-crystal (`rsa_assembly >= 0.25`, `delta_rsa < 0.15`, `partner_cn8 < 3`). Enrichment is precision divided by the contact rate in that set.

| target | outer n | 4.5 outer/mapped/glue | 8.0 outer/mapped/glue | rule | calls | P/R 4.5 | enrich 4.5 | p 4.5 | P/R 8.0 | enrich 8.0 | p 8.0 |
|:-------|--------:|:----------------------|:----------------------|:-----|------:|:--------|----------:|------:|:--------|----------:|------:|
| VSV G | 155 | 14 / 18 / 0 | 21 / 47 / 0 | frozen v2 | 11 | 0.00 / 0.00 | 0.00 | 1.000 | 0.00 / 0.00 | 0.00 | 1.000 |
| VSV G | 155 | 14 / 18 / 0 | 21 / 47 / 0 | v3_no_esm_gate | 64 | 0.09 / 0.43 | 1.04 | 0.558 | 0.12 / 0.38 | 0.92 | 0.709 |
| VSV G | 155 | 14 / 18 / 0 | 21 / 47 / 0 | v3_top10 | 10 | 0.00 / 0.00 | 0.00 | 1.000 | 0.00 / 0.00 | 0.00 | 1.000 |
| Hendra G | 128 | 19 / 37 / 1 | 33 / 85 / 4 | frozen v2 | 14 | 0.00 / 0.00 | 0.00 | 1.000 | 0.00 / 0.00 | 0.00 | 1.000 |
| Hendra G | 128 | 19 / 37 / 1 | 33 / 85 / 4 | v3_no_esm_gate | 55 | 0.22 / 0.63 | 1.47 | 0.047 | 0.25 / 0.42 | 0.99 | 0.607 |
| Hendra G | 128 | 19 / 37 / 1 | 33 / 85 / 4 | v3_top10 | 10 | 0.00 / 0.00 | 0.00 | 1.000 | 0.00 / 0.00 | 0.00 | 1.000 |
| MRV-1 Lang sigma1 | 40 | 8 / 19 / 5 | 11 / 42 / 14 | frozen v2 | 9 | 0.22 / 0.25 | 1.11 | 0.590 | 0.22 / 0.18 | 0.81 | 0.791 |
| MRV-1 Lang sigma1 | 40 | 8 / 19 / 5 | 11 / 42 / 14 | v3_no_esm_gate | 19 | 0.21 / 0.50 | 1.05 | 0.592 | 0.26 / 0.45 | 0.96 | 0.695 |
| MRV-1 Lang sigma1 | 40 | 8 / 19 / 5 | 11 / 42 / 14 | v3_top10 | 10 | 0.10 / 0.12 | 0.50 | 0.924 | 0.10 / 0.09 | 0.36 | 0.976 |
| Pooled | 323 | 41 / 74 / 6 | 65 / 174 / 18 | frozen v2 | 34 | 0.06 / 0.05 | 0.46 | 0.950 | 0.06 / 0.03 | 0.29 | 0.997 |
| Pooled | 323 | 41 / 74 / 6 | 65 / 174 / 18 | v3_no_esm_gate | 138 | 0.16 / 0.54 | 1.26 | 0.090 | 0.20 / 0.42 | 0.97 | 0.638 |
| Pooled | 323 | 41 / 74 / 6 | 65 / 174 / 18 | v3_top10 | 30 | 0.03 / 0.02 | 0.26 | 0.986 | 0.03 / 0.02 | 0.17 | 0.999 |

`v3_no_esm_gate` pooled status: **FAIL**. `v3_top10` pooled status: **FAIL**.

Test B verdict: **FAIL**

## Diagnostic AUROC (not part of PASS/FAIL)

A value above 0.5 means the named direction ranks receptor contacts ahead of other structural outer residues. `+z_esm` and `+z_mpnn_assembly` point the opposite way from the usual conserved / fold-critical tail.

| target | -z_esm 4.5 | -z_esm 8.0 | +z_esm 4.5 | +z_esm 8.0 | -evo-pocket 4.5 | -evo-pocket 8.0 | -z_mpnn asm 4.5 | -z_mpnn asm 8.0 | +z_mpnn asm 4.5 | +z_mpnn asm 8.0 |
|:-------|----------:|----------:|----------:|----------:|----------------:|----------------:|----------------:|----------------:|----------------:|----------------:|
| VSV G | 0.283 | 0.326 | 0.717 | 0.674 | 0.506 | 0.446 | 0.312 | 0.406 | 0.688 | 0.594 |
| Hendra G | 0.336 | 0.366 | 0.664 | 0.634 | 0.554 | 0.460 | 0.310 | 0.446 | 0.690 | 0.554 |
| MRV-1 Lang sigma1 | 0.371 | 0.367 | 0.629 | 0.633 | 0.348 | 0.310 | 0.527 | 0.514 | 0.473 | 0.486 |
| Pooled | 0.330 | 0.361 | 0.670 | 0.639 | 0.509 | 0.445 | 0.341 | 0.435 | 0.659 | 0.565 |

## Dev-set check (not in the held-out score)

Same structural-outer universe as the original benchmark, rescored from the existing residue tables. No new ESM-2 or ProteinMPNN run. These numbers are not pooled with the held-out targets.

| target | outer n | rule | calls | P/R 4.5 | enrich 4.5 | p 4.5 | P/R 8.0 | enrich 8.0 | p 8.0 |
|:-------|--------:|:-----|------:|:--------|----------:|------:|:--------|----------:|------:|
| CAV-2 2J2J | 41 | frozen v2 | 6 | 0.33 / 0.12 | 0.85 | 0.772 | 0.33 / 0.09 | 0.59 | 0.952 |
| CAV-2 2J2J | 41 | v3_no_esm_gate | 23 | 0.30 / 0.44 | 0.78 | 0.945 | 0.43 / 0.43 | 0.78 | 0.985 |
| Reovirus T3D 1KKE | 36 | frozen v2 | 0 | NA / 0.00 | NA | NA | NA / 0.00 | NA | NA |
| Reovirus T3D 1KKE | 36 | v3_no_esm_gate | 12 | 0.33 / 0.40 | 1.20 | 0.440 | 0.42 / 0.38 | 1.15 | 0.447 |
| MNoV 3LQ6 | 97 | frozen v2 | 13 | 0.08 / 0.08 | 0.57 | 0.866 | 0.23 / 0.12 | 0.93 | 0.676 |
| MNoV 3LQ6 | 97 | v3_no_esm_gate | 60 | 0.18 / 0.85 | 1.37 | 0.061 | 0.35 / 0.88 | 1.41 | 0.002 |
| Dev pooled (not in held-out score) | 174 | frozen v2 | 19 | 0.16 / 0.08 | 0.70 | 0.848 | 0.26 / 0.08 | 0.76 | 0.854 |
| Dev pooled (not in held-out score) | 174 | v3_no_esm_gate | 95 | 0.23 / 0.56 | 1.03 | 0.471 | 0.38 / 0.60 | 1.10 | 0.190 |

## Verdict

- Test A, oligomer-glue filtering: **PASS**
- Test B, v3 ablation on the held-out pool: **FAIL**

