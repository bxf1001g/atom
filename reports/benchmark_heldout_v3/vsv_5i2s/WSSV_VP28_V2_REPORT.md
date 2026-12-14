# WSSV VP28 — assembly-aware vulnerability scan

Physics layer only. Oligomer seams are labeled from the biological assembly before any residue is called an outer-surface target.

## Coverage

- Canonical sequence: UniProt `Q9ICB7`, L = **422**
- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **1–413** (413 residues)
- Structural coverage: **413/422 = 97.9%**
- Assembly (remark350): **A, B, C**
- Device: NVIDIA GeForce RTX 5060 Laptop GPU
- Wall time: **37.0 s**

`delta_rsa = rsa_monomer - rsa_assembly`. `delta_mpnn = mean_mpnn_assembly_llr - mean_mpnn_mono_llr`.

## True outer receptor targets

Exposed on the intact assembly, conserved, and not made much more fold-critical by the partner chains (`delta_mpnn > -1`).

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN | evo − pocket |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|-------------:|
| 1 | W72 | 0.72 | 0.72 | 0.00 | 0 | -0.00 | -3.49 |
| 2 | N320 | 0.73 | 0.73 | 0.00 | 0 | 0.00 | -2.65 |
| 3 | Y116 | 0.62 | 0.62 | 0.00 | 0 | 0.00 | -2.56 |
| 4 | Y73 | 0.48 | 0.48 | 0.00 | 0 | 0.00 | -2.27 |
| 5 | P111 | 0.67 | 0.67 | 0.00 | 0 | -0.00 | -2.07 |
| 6 | K93 | 0.30 | 0.30 | 0.00 | 0 | -0.01 | -2.03 |
| 7 | F109 | 0.32 | 0.32 | 0.00 | 0 | 0.00 | -1.79 |
| 8 | C114 | 0.36 | 0.36 | 0.00 | 0 | 0.00 | -1.47 |
| 9 | S88 | 0.34 | 0.34 | 0.00 | 0 | -0.00 | -1.37 |
| 10 | E90 | 0.65 | 0.65 | 0.00 | 0 | -0.01 | -0.84 |
| 11 | G294 | 0.68 | 0.68 | 0.00 | 0 | 0.01 | -0.74 |

## Oligomer interface glue

Exposed on one chain and buried, or packed, once the biological assembly is intact.

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|
| 1 | G390 | 0.68 | 0.05 | 0.63 | 13 | 0.01 |
| 2 | H389 | 0.81 | 0.22 | 0.58 | 20 | 0.15 |
| 3 | M391 | 0.80 | 0.27 | 0.53 | 20 | -1.31 |
| 4 | G388 | 0.57 | 0.07 | 0.50 | 18 | -0.02 |
| 5 | L279 | 0.49 | 0.03 | 0.46 | 15 | -5.39 |
| 6 | I278 | 0.49 | 0.06 | 0.43 | 12 | -6.21 |
| 7 | V275 | 0.59 | 0.17 | 0.42 | 11 | -5.83 |
| 8 | Y281 | 0.44 | 0.04 | 0.40 | 17 | -3.39 |
| 9 | H22 | 0.42 | 0.08 | 0.34 | 10 | -0.22 |
| 10 | R277 | 0.39 | 0.09 | 0.29 | 13 | -2.58 |

## Top 10 Core_Collapse_Hotspot residues

Buried sites that are conserved and that ProteinMPNN also penalizes. These are structural-shell weak points.

| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |
|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|
| 1 | C92 | 0.02 | 16 | -12.999 | -5.265 | -4.62 | -1.48 | -3.14 |
| 2 | C59 | 0.00 | 16 | -11.466 | -5.127 | -3.75 | -1.41 | -2.35 |
| 3 | C284 | 0.00 | 12 | -10.746 | -5.120 | -3.35 | -1.40 | -1.95 |
| 4 | C219 | 0.07 | 12 | -10.535 | -5.322 | -3.23 | -1.52 | -1.71 |
| 5 | W167 | 0.00 | 18 | -10.289 | -3.960 | -3.09 | -0.74 | -2.35 |
| 6 | C158 | 0.00 | 12 | -10.167 | -5.531 | -3.02 | -1.64 | -1.38 |
| 7 | P307 | 0.05 | 13 | -9.943 | -3.664 | -2.89 | -0.57 | -2.32 |
| 8 | L302 | 0.00 | 18 | -9.846 | -4.984 | -2.84 | -1.32 | -1.51 |
| 9 | C153 | 0.08 | 13 | -9.508 | -5.258 | -2.65 | -1.48 | -1.17 |
| 10 | G228 | 0.00 | 14 | -9.505 | -5.479 | -2.65 | -1.61 | -1.04 |

## Class counts (covered residues use the four mechanism labels)

- True_Outer_Receptor_Target: 11
- Oligomer_Interface_Glue: 25
- Core_Collapse_Hotspot: 51
- Surface_Structural_Anchor: 14
- Tolerant_or_Mixed: 312
- Uncovered: 9

Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.
