# WSSV VP28 — assembly-aware vulnerability scan

Physics layer only. Oligomer seams are labeled from the biological assembly before any residue is called an outer-surface target.

## Coverage

- Canonical sequence: UniProt `Q9ICB7`, L = **604**
- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **186–603** (418 residues)
- Structural coverage: **418/604 = 69.2%**
- Assembly (remark350): **A, B**
- Device: NVIDIA GeForce RTX 5060 Laptop GPU
- Wall time: **15.8 s**

`delta_rsa = rsa_monomer - rsa_assembly`. `delta_mpnn = mean_mpnn_assembly_llr - mean_mpnn_mono_llr`.

## True outer receptor targets

Exposed on the intact assembly, conserved, and not made much more fold-critical by the partner chains (`delta_mpnn > -1`).

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN | evo − pocket |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|-------------:|
| 1 | N446 | 0.37 | 0.37 | 0.00 | 0 | -0.02 | -2.64 |
| 2 | D360 | 0.37 | 0.37 | 0.00 | 0 | -0.01 | -2.50 |
| 3 | N570 | 0.53 | 0.53 | 0.00 | 0 | -0.00 | -2.45 |
| 4 | Q427 | 0.33 | 0.33 | 0.00 | 0 | 0.00 | -2.32 |
| 5 | E569 | 0.60 | 0.60 | 0.00 | 1 | 0.20 | -2.24 |
| 6 | G359 | 0.59 | 0.59 | 0.00 | 0 | -0.02 | -2.12 |
| 7 | N417 | 0.25 | 0.25 | 0.00 | 0 | 0.00 | -2.09 |
| 8 | E430 | 0.33 | 0.33 | 0.00 | 0 | -0.00 | -2.07 |
| 9 | E288 | 0.42 | 0.42 | 0.00 | 0 | -0.01 | -1.61 |
| 10 | D423 | 0.49 | 0.49 | 0.00 | 0 | -0.01 | -1.57 |
| 11 | N226 | 0.53 | 0.53 | 0.00 | 0 | -0.04 | -1.29 |
| 12 | K596 | 0.49 | 0.49 | 0.00 | 0 | -0.01 | -1.06 |
| 13 | S419 | 0.58 | 0.58 | 0.00 | 0 | -0.00 | -1.00 |
| 14 | D289 | 0.30 | 0.30 | 0.00 | 0 | -0.06 | -0.98 |
| 15 | K541 | 0.25 | 0.25 | 0.00 | 0 | -0.00 | -0.96 |

## Oligomer interface glue

Exposed on one chain and buried, or packed, once the biological assembly is intact.

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|
| 1 | I209 | 0.74 | 0.11 | 0.64 | 17 | -5.41 |
| 2 | T211 | 0.73 | 0.34 | 0.39 | 10 | 0.27 |
| 3 | F266 | 0.41 | 0.10 | 0.31 | 14 | -6.97 |
| 4 | T206 | 0.32 | 0.01 | 0.30 | 11 | -1.30 |
| 5 | E213 | 0.61 | 0.36 | 0.25 | 8 | -3.49 |
| 6 | P208 | 0.49 | 0.24 | 0.25 | 9 | -0.55 |
| 7 | L202 | 0.63 | 0.44 | 0.19 | 6 | 1.09 |
| 8 | D585 | 0.48 | 0.31 | 0.18 | 7 | -0.55 |
| 9 | T268 | 0.36 | 0.18 | 0.17 | 6 | -3.44 |
| 10 | S204 | 0.40 | 0.23 | 0.17 | 9 | -0.61 |

## Top 10 Core_Collapse_Hotspot residues

Buried sites that are conserved and that ProteinMPNN also penalizes. These are structural-shell weak points.

| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |
|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|
| 1 | F364 | 0.02 | 13 | -9.600 | -3.694 | -4.93 | -0.55 | -4.39 |
| 2 | C282 | 0.11 | 14 | -9.136 | -4.270 | -4.51 | -0.89 | -3.62 |
| 3 | L362 | 0.00 | 14 | -8.244 | -5.302 | -3.70 | -1.51 | -2.18 |
| 4 | Y363 | 0.06 | 16 | -8.201 | -5.242 | -3.66 | -1.48 | -2.18 |
| 5 | G355 | 0.10 | 14 | -8.106 | -5.528 | -3.57 | -1.65 | -1.92 |
| 6 | P365 | 0.00 | 18 | -7.610 | -5.471 | -3.12 | -1.62 | -1.50 |
| 7 | L414 | 0.00 | 15 | -7.530 | -4.442 | -3.05 | -1.00 | -2.05 |
| 8 | C574 | 0.00 | 16 | -7.361 | -4.813 | -2.89 | -1.22 | -1.67 |
| 9 | L294 | 0.00 | 16 | -6.999 | -5.306 | -2.56 | -1.52 | -1.05 |
| 10 | L413 | 0.00 | 14 | -6.846 | -4.839 | -2.42 | -1.23 | -1.19 |

## Class counts (covered residues use the four mechanism labels)

- True_Outer_Receptor_Target: 15
- Oligomer_Interface_Glue: 25
- Core_Collapse_Hotspot: 33
- Surface_Structural_Anchor: 12
- Tolerant_or_Mixed: 333
- Uncovered: 186

Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.
