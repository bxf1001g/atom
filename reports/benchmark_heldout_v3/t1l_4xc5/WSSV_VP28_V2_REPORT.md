# WSSV VP28 — assembly-aware vulnerability scan

Physics layer only. Oligomer seams are labeled from the biological assembly before any residue is called an outer-surface target.

## Coverage

- Canonical sequence: UniProt `Q9ICB7`, L = **218**
- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **55–216** (162 residues)
- Structural coverage: **162/218 = 74.3%**
- Assembly (remark350): **A, B, C**
- Device: NVIDIA GeForce RTX 5060 Laptop GPU
- Wall time: **16.2 s**

`delta_rsa = rsa_monomer - rsa_assembly`. `delta_mpnn = mean_mpnn_assembly_llr - mean_mpnn_mono_llr`.

## True outer receptor targets

Exposed on the intact assembly, conserved, and not made much more fold-critical by the partner chains (`delta_mpnn > -1`).

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN | evo − pocket |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|-------------:|
| 1 | G200 | 0.42 | 0.42 | 0.00 | 0 | -0.24 | -2.61 |
| 2 | N101 | 0.63 | 0.63 | 0.00 | 0 | -0.10 | -2.04 |
| 3 | T199 | 0.26 | 0.26 | 0.00 | 1 | -0.39 | -1.34 |
| 4 | T86 | 0.45 | 0.45 | 0.00 | 0 | -0.15 | -1.33 |
| 5 | G170 | 0.79 | 0.79 | 0.00 | 0 | -0.28 | -1.17 |
| 6 | S141 | 0.74 | 0.74 | 0.00 | 0 | -0.65 | -1.14 |
| 7 | S137 | 0.49 | 0.49 | 0.00 | 0 | -0.10 | -1.02 |
| 8 | T84 | 0.29 | 0.29 | 0.00 | 1 | -0.19 | -0.80 |
| 9 | T103 | 0.47 | 0.47 | 0.00 | 0 | -0.09 | -0.53 |

## Oligomer interface glue

Exposed on one chain and buried, or packed, once the biological assembly is intact.

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|
| 1 | I154 | 0.58 | 0.10 | 0.48 | 16 | -3.42 |
| 2 | P208 | 0.57 | 0.11 | 0.45 | 14 | -1.06 |
| 3 | R60 | 0.73 | 0.31 | 0.43 | 11 | -0.69 |
| 4 | F161 | 0.46 | 0.04 | 0.42 | 17 | -6.34 |
| 5 | V72 | 0.41 | 0.02 | 0.39 | 13 | -2.69 |
| 6 | N70 | 0.62 | 0.25 | 0.37 | 6 | -3.30 |
| 7 | A163 | 0.43 | 0.06 | 0.37 | 12 | -1.87 |
| 8 | P156 | 0.37 | 0.01 | 0.36 | 13 | -0.08 |
| 9 | T210 | 0.43 | 0.07 | 0.36 | 14 | -3.14 |
| 10 | L63 | 0.38 | 0.02 | 0.36 | 14 | -3.44 |

## Top 10 Core_Collapse_Hotspot residues

Buried sites that are conserved and that ProteinMPNN also penalizes. These are structural-shell weak points.

| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |
|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|
| 1 | I191 | 0.02 | 13 | -6.696 | -4.489 | -2.69 | -1.06 | -1.63 |
| 2 | I211 | 0.02 | 12 | -6.519 | -5.016 | -2.50 | -1.36 | -1.14 |
| 3 | L115 | 0.00 | 11 | -6.203 | -4.813 | -2.17 | -1.25 | -0.92 |
| 4 | P214 | 0.22 | 10 | -5.921 | -4.124 | -1.87 | -0.85 | -1.02 |
| 5 | I133 | 0.01 | 12 | -5.829 | -4.103 | -1.77 | -0.84 | -0.93 |
| 6 | L189 | 0.01 | 12 | -5.719 | -5.021 | -1.65 | -1.37 | -0.29 |
| 7 | Y213 | 0.00 | 10 | -5.468 | -5.359 | -1.39 | -1.56 | 0.18 |
| 8 | D66 | 0.19 | 9 | -5.272 | -4.091 | -1.18 | -0.83 | -0.35 |
| 9 | L113 | 0.00 | 12 | -5.102 | -4.654 | -1.00 | -1.15 | 0.16 |
| 10 | G129 | 0.14 | 11 | -5.066 | -5.429 | -0.96 | -1.60 | 0.64 |

## Class counts (covered residues use the four mechanism labels)

- True_Outer_Receptor_Target: 9
- Oligomer_Interface_Glue: 48
- Core_Collapse_Hotspot: 13
- Surface_Structural_Anchor: 2
- Tolerant_or_Mixed: 90
- Uncovered: 56

Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.
