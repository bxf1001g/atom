# WSSV VP28 — assembly-aware vulnerability scan

Physics layer only. Oligomer seams are labeled from the biological assembly before any residue is called an outer-surface target.

## Coverage

- Canonical sequence: UniProt `Q9ICB7`, L = **542**
- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **361–542** (182 residues)
- Structural coverage: **182/542 = 33.6%**
- Assembly (remark350): **A, B, C**
- Device: NVIDIA GeForce RTX 5060 Laptop GPU
- Wall time: **33.2 s**

`delta_rsa = rsa_monomer - rsa_assembly`. `delta_mpnn = mean_mpnn_assembly_llr - mean_mpnn_mono_llr`.

## True outer receptor targets

Exposed on the intact assembly, conserved, and not made much more fold-critical by the partner chains (`delta_mpnn > -1`).

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN | evo − pocket |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|-------------:|
| 1 | G525 | 0.49 | 0.49 | 0.00 | 0 | -0.08 | -2.08 |
| 2 | T439 | 0.58 | 0.58 | 0.00 | 0 | -0.11 | -1.42 |
| 3 | T380 | 0.42 | 0.42 | 0.00 | 0 | -0.16 | -1.11 |
| 4 | S412 | 0.29 | 0.29 | 0.00 | 0 | -0.22 | -1.05 |
| 5 | S523 | 0.51 | 0.51 | 0.00 | 0 | -0.47 | -0.87 |
| 6 | G506 | 0.78 | 0.78 | 0.00 | 0 | -0.13 | -0.52 |

## Oligomer interface glue

Exposed on one chain and buried, or packed, once the biological assembly is intact.

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|
| 1 | V532 | 0.59 | 0.05 | 0.54 | 14 | -2.55 |
| 2 | S393 | 0.71 | 0.17 | 0.53 | 16 | -4.15 |
| 3 | D488 | 0.70 | 0.24 | 0.47 | 11 | -0.56 |
| 4 | I477 | 0.48 | 0.03 | 0.46 | 19 | -1.19 |
| 5 | I485 | 0.83 | 0.40 | 0.43 | 15 | -5.06 |
| 6 | W447 | 0.87 | 0.45 | 0.42 | 14 | -0.08 |
| 7 | A475 | 0.50 | 0.08 | 0.42 | 13 | -4.08 |
| 8 | N541 | 0.49 | 0.08 | 0.41 | 9 | -2.83 |
| 9 | N450 | 0.57 | 0.15 | 0.41 | 9 | -2.86 |
| 10 | R479 | 0.59 | 0.23 | 0.36 | 13 | -4.79 |

## Top 10 Core_Collapse_Hotspot residues

Buried sites that are conserved and that ProteinMPNN also penalizes. These are structural-shell weak points.

| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |
|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|
| 1 | V398 | 0.00 | 14 | -5.259 | -4.004 | -2.04 | -0.66 | -1.37 |
| 2 | G428 | 0.00 | 13 | -5.036 | -5.551 | -1.73 | -1.55 | -0.18 |
| 3 | V396 | 0.00 | 13 | -4.978 | -5.556 | -1.65 | -1.56 | -0.09 |
| 4 | F402 | 0.00 | 14 | -4.967 | -4.090 | -1.63 | -0.71 | -0.92 |
| 5 | G524 | 0.16 | 7 | -4.707 | -3.890 | -1.28 | -0.60 | -0.68 |
| 6 | T364 | 0.13 | 11 | -4.695 | -3.927 | -1.26 | -0.62 | -0.64 |
| 7 | L420 | 0.00 | 14 | -4.650 | -5.080 | -1.20 | -1.28 | 0.09 |
| 8 | T511 | 0.01 | 14 | -4.509 | -5.282 | -1.00 | -1.40 | 0.40 |
| 9 | L512 | 0.01 | 12 | -4.364 | -4.435 | -0.80 | -0.91 | 0.11 |
| 10 | L462 | 0.11 | 11 | -4.358 | -3.844 | -0.79 | -0.57 | -0.22 |

## Class counts (covered residues use the four mechanism labels)

- True_Outer_Receptor_Target: 6
- Oligomer_Interface_Glue: 40
- Core_Collapse_Hotspot: 16
- Surface_Structural_Anchor: 2
- Tolerant_or_Mixed: 118
- Uncovered: 360

Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.
