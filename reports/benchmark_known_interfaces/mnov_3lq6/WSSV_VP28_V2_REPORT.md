# WSSV VP28 — assembly-aware vulnerability scan

Physics layer only. Oligomer seams are labeled from the biological assembly before any residue is called an outer-surface target.

## Coverage

- Canonical sequence: UniProt `Q9ICB7`, L = **541**
- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **228–540** (313 residues)
- Structural coverage: **313/541 = 57.9%**
- Assembly (remark350): **A, B**
- Device: NVIDIA GeForce RTX 5060 Laptop GPU
- Wall time: **12.1 s**

`delta_rsa = rsa_monomer - rsa_assembly`. `delta_mpnn = mean_mpnn_assembly_llr - mean_mpnn_mono_llr`.

## True outer receptor targets

Exposed on the intact assembly, conserved, and not made much more fold-critical by the partner chains (`delta_mpnn > -1`).

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN | evo − pocket |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|-------------:|
| 1 | T441 | 0.72 | 0.72 | 0.00 | 0 | -0.44 | -2.71 |
| 2 | D231 | 0.41 | 0.41 | 0.00 | 2 | -0.36 | -2.29 |
| 3 | R476 | 0.34 | 0.34 | 0.00 | 0 | 0.01 | -2.16 |
| 4 | T301 | 0.49 | 0.49 | 0.00 | 0 | -0.04 | -2.08 |
| 5 | A442 | 0.84 | 0.84 | 0.00 | 1 | -0.08 | -1.89 |
| 6 | T508 | 0.56 | 0.56 | 0.00 | 1 | 0.02 | -1.86 |
| 7 | T480 | 0.48 | 0.48 | 0.00 | 0 | -0.31 | -1.78 |
| 8 | S504 | 0.68 | 0.68 | 0.00 | 0 | -0.04 | -1.70 |
| 9 | T482 | 0.61 | 0.61 | 0.00 | 0 | -0.11 | -1.44 |
| 10 | G302 | 0.40 | 0.40 | 0.00 | 0 | -0.11 | -1.37 |
| 11 | G483 | 0.38 | 0.38 | 0.00 | 0 | -0.06 | -1.33 |
| 12 | P425 | 0.76 | 0.76 | 0.00 | 0 | -0.00 | -0.64 |
| 13 | P522 | 0.46 | 0.46 | 0.00 | 0 | -0.06 | -0.53 |

## Oligomer interface glue

Exposed on one chain and buried, or packed, once the biological assembly is intact.

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|
| 1 | A446 | 0.57 | 0.01 | 0.57 | 11 | -3.98 |
| 2 | T343 | 0.55 | 0.06 | 0.49 | 14 | 0.56 |
| 3 | T346 | 0.85 | 0.41 | 0.44 | 10 | -1.94 |
| 4 | S463 | 0.59 | 0.17 | 0.42 | 9 | -3.70 |
| 5 | A444 | 0.54 | 0.15 | 0.40 | 8 | -0.33 |
| 6 | P248 | 0.42 | 0.03 | 0.39 | 10 | -0.07 |
| 7 | L239 | 0.61 | 0.25 | 0.37 | 12 | -0.41 |
| 8 | L350 | 0.41 | 0.06 | 0.35 | 11 | -2.15 |
| 9 | D313 | 0.53 | 0.19 | 0.35 | 10 | 0.30 |
| 10 | S282 | 0.29 | 0.01 | 0.28 | 13 | -3.89 |

## Top 10 Core_Collapse_Hotspot residues

Buried sites that are conserved and that ProteinMPNN also penalizes. These are structural-shell weak points.

| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |
|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|
| 1 | G495 | 0.03 | 13 | -6.718 | -5.511 | -3.52 | -1.52 | -1.99 |
| 2 | L491 | 0.01 | 13 | -5.832 | -4.378 | -2.39 | -0.89 | -1.50 |
| 3 | P233 | 0.11 | 6 | -5.802 | -5.365 | -2.35 | -1.44 | -0.91 |
| 4 | G333 | 0.13 | 13 | -5.304 | -5.537 | -1.72 | -1.54 | -0.18 |
| 5 | L453 | 0.01 | 13 | -5.300 | -4.713 | -1.71 | -1.08 | -0.64 |
| 6 | L475 | 0.01 | 14 | -5.216 | -3.906 | -1.61 | -0.63 | -0.98 |
| 7 | G273 | 0.16 | 11 | -5.170 | -5.525 | -1.55 | -1.53 | -0.02 |
| 8 | Y477 | 0.00 | 13 | -4.959 | -5.631 | -1.28 | -1.59 | 0.31 |
| 9 | I497 | 0.01 | 13 | -4.874 | -4.346 | -1.17 | -0.87 | -0.30 |
| 10 | V269 | 0.01 | 15 | -4.842 | -5.070 | -1.13 | -1.28 | 0.14 |

## Class counts (covered residues use the four mechanism labels)

- True_Outer_Receptor_Target: 13
- Oligomer_Interface_Glue: 39
- Core_Collapse_Hotspot: 21
- Surface_Structural_Anchor: 10
- Tolerant_or_Mixed: 230
- Uncovered: 228

Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.
