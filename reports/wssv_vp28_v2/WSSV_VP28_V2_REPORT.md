# WSSV VP28 — assembly-aware vulnerability scan

Physics layer only. Oligomer seams are labeled from the biological assembly before any residue is called an outer-surface target.

## Coverage

- Canonical sequence: UniProt `Q9ICB7`, L = **204**
- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **32–201** (170 residues)
- Structural coverage: **170/204 = 83.3%**
- Assembly (remark350): **A, B, C**
- Device: NVIDIA GeForce RTX 5060 Laptop GPU
- Wall time: **41.2 s**

`delta_rsa = rsa_monomer - rsa_assembly`. `delta_mpnn = mean_mpnn_assembly_llr - mean_mpnn_mono_llr`.

## True outer receptor targets

Exposed on the intact assembly, conserved, and not made much more fold-critical by the partner chains (`delta_mpnn > -1`).

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN | evo − pocket |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|-------------:|
| 1 | D164 | 0.26 | 0.26 | 0.00 | 0 | -0.16 | -2.10 |
| 2 | K131 | 0.34 | 0.34 | 0.00 | 1 | -0.30 | -1.83 |
| 3 | S129 | 0.38 | 0.38 | 0.00 | 0 | -0.10 | -1.78 |
| 4 | D166 | 0.33 | 0.33 | 0.00 | 0 | -0.03 | -1.68 |
| 5 | G113 | 0.43 | 0.43 | 0.00 | 0 | -0.29 | -1.45 |
| 6 | E167 | 0.33 | 0.33 | 0.00 | 0 | -0.12 | -1.19 |
| 7 | T170 | 0.29 | 0.29 | 0.00 | 0 | -0.09 | -0.87 |
| 8 | N127 | 0.33 | 0.33 | 0.00 | 0 | -0.10 | -0.51 |

## Oligomer interface glue

Exposed on one chain and buried, or packed, once the biological assembly is intact.

| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN |
|-----:|:--------|---------:|-------------:|-----:|------------:|------:|
| 1 | T201 | 1.00 | 0.55 | 0.45 | 13 | -0.63 |
| 2 | I44 | 0.45 | 0.01 | 0.45 | 15 | -5.64 |
| 3 | T155 | 0.43 | 0.00 | 0.43 | 17 | -3.28 |
| 4 | I143 | 0.46 | 0.04 | 0.42 | 13 | -2.79 |
| 5 | K147 | 0.62 | 0.21 | 0.42 | 10 | -3.28 |
| 6 | F149 | 0.41 | 0.02 | 0.39 | 20 | -5.17 |
| 7 | N47 | 0.37 | 0.00 | 0.37 | 21 | -3.61 |
| 8 | S157 | 0.37 | 0.00 | 0.37 | 13 | 0.97 |
| 9 | G151 | 0.35 | 0.00 | 0.35 | 11 | -5.51 |
| 10 | I37 | 0.39 | 0.04 | 0.34 | 10 | -4.51 |

## Top 10 Core_Collapse_Hotspot residues

Buried sites that are conserved and that ProteinMPNN also penalizes. These are structural-shell weak points.

| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |
|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|
| 1 | N126 | 0.00 | 14 | -9.015 | -5.491 | -4.13 | -1.67 | -2.45 |
| 2 | I163 | 0.01 | 13 | -8.210 | -4.024 | -3.40 | -0.79 | -2.61 |
| 3 | V124 | 0.03 | 14 | -7.896 | -4.238 | -3.12 | -0.92 | -2.20 |
| 4 | I132 | 0.01 | 13 | -7.643 | -3.602 | -2.89 | -0.54 | -2.36 |
| 5 | F122 | 0.02 | 12 | -7.046 | -5.252 | -2.36 | -1.53 | -0.83 |
| 6 | F171 | 0.00 | 15 | -6.456 | -4.708 | -1.83 | -1.20 | -0.63 |
| 7 | V194 | 0.01 | 12 | -6.248 | -4.876 | -1.64 | -1.30 | -0.34 |
| 8 | T121 | 0.01 | 14 | -5.756 | -5.264 | -1.20 | -1.54 | 0.33 |
| 9 | V161 | 0.04 | 10 | -5.194 | -4.981 | -0.70 | -1.37 | 0.67 |
| 10 | K123 | 0.09 | 13 | -5.187 | -3.935 | -0.69 | -0.74 | 0.04 |

## Class counts (covered residues use the four mechanism labels)

- True_Outer_Receptor_Target: 8
- Oligomer_Interface_Glue: 30
- Core_Collapse_Hotspot: 13
- Surface_Structural_Anchor: 5
- Tolerant_or_Mixed: 114
- Uncovered: 34

Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.
