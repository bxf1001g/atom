# WSSV VP28 — assembly-aware vulnerability scan

Physics layer only. Oligomer seams are labeled from the biological assembly before any residue is called an outer-surface target.

## Coverage

- Canonical sequence: UniProt `Q9ICB7`, L = **455**
- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **250–455** (206 residues)
- Structural coverage: **206/455 = 45.3%**
- Assembly (remark350): **A, B, C**
- Device: NVIDIA GeForce RTX 5060 Laptop GPU
- Wall time: **12.0 s**

`delta_rsa = rsa_monomer - rsa_assembly`. `delta_mpnn = mean_mpnn_assembly_llr - mean_mpnn_mono_llr`.

## True outer receptor targets

Exposed on the intact assembly, conserved, and not made much more fold-critical by the partner chains (`delta_mpnn > -1`).

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN | evo − pocket |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|-------------:|
| 1 | S265 | 0.29 | 0.29 | 0.00 | 1 | -0.91 | -2.17 |

## Oligomer interface glue

Exposed on one chain and buried, or packed, once the biological assembly is intact.

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|
| 1 | T398 | 0.62 | 0.05 | 0.57 | 21 | -3.00 |
| 2 | A445 | 0.56 | 0.01 | 0.55 | 11 | -0.26 |
| 3 | I307 | 0.61 | 0.10 | 0.51 | 12 | -3.00 |
| 4 | L270 | 0.53 | 0.02 | 0.51 | 15 | -2.03 |
| 5 | G285 | 0.58 | 0.08 | 0.50 | 9 | -1.56 |
| 6 | L287 | 0.50 | 0.01 | 0.50 | 18 | -1.60 |
| 7 | A396 | 0.47 | 0.03 | 0.44 | 13 | -3.53 |
| 8 | V289 | 0.63 | 0.20 | 0.44 | 12 | -5.23 |
| 9 | R314 | 0.50 | 0.08 | 0.42 | 15 | -4.54 |
| 10 | P260 | 0.40 | 0.02 | 0.39 | 16 | -0.12 |

## Top 10 Core_Collapse_Hotspot residues

Buried sites that are conserved and that ProteinMPNN also penalizes. These are structural-shell weak points.

| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |
|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|
| 1 | N264 | 0.08 | 13 | -8.764 | -3.577 | -2.40 | -0.53 | -1.87 |
| 2 | Y450 | 0.00 | 11 | -7.453 | -5.215 | -1.64 | -1.45 | -0.19 |
| 3 | L428 | 0.01 | 13 | -7.026 | -4.847 | -1.39 | -1.24 | -0.15 |
| 4 | A257 | 0.17 | 10 | -6.627 | -3.748 | -1.16 | -0.62 | -0.54 |
| 5 | V448 | 0.02 | 11 | -6.289 | -4.020 | -0.96 | -0.78 | -0.19 |
| 6 | L263 | 0.22 | 11 | -6.008 | -3.559 | -0.80 | -0.52 | -0.28 |
| 7 | G424 | 0.01 | 12 | -5.935 | -5.392 | -0.76 | -1.55 | 0.79 |
| 8 | R452 | 0.12 | 13 | -5.755 | -3.880 | -0.65 | -0.70 | 0.04 |

## Class counts (covered residues use the four mechanism labels)

- True_Outer_Receptor_Target: 1
- Oligomer_Interface_Glue: 75
- Core_Collapse_Hotspot: 8
- Surface_Structural_Anchor: 4
- Tolerant_or_Mixed: 118
- Uncovered: 249

Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.
