# WSSV VP28 — universal physics vulnerability scan

Physics layer only (ESM-2 650M M1 WT-marginal, ProteinMPNN `v_48_020.pt` K=16, chain-A RSA/CN8). No ClinVar-trained adapter was applied.

## Coverage

- Canonical sequence: UniProt `Q9ICB7`, L = **204**
- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **32–201** (170 residues)
- Structural coverage: **170/204 = 83.3%**
- Device: NVIDIA GeForce RTX 5060 Laptop GPU
- Wall time: **14.6 s**

RSA is Shrake–Rupley SASA on chain A alone (crystal neighbors removed) divided by Tien 2013 MaxASA. CN8 counts Cβ (Cα for Gly) neighbors within 8 Å on that same chain.

## Top 10 Surface_Binding_Hotspot residues

Surface-exposed sites evolution refuses to change even though the fold tolerates the swap. These are the prime outer-surface blocking positions.

| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |
|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|
| 1 | I44 | 0.45 | 8 | -5.557 | 0.069 | -1.02 | 1.67 | -2.70 |
| 2 | T135 | 0.26 | 7 | -7.267 | -3.021 | -2.56 | -0.19 | -2.37 |
| 3 | D164 | 0.26 | 7 | -5.657 | -1.067 | -1.11 | 0.99 | -2.10 |
| 4 | K131 | 0.34 | 10 | -5.587 | -1.412 | -1.05 | 0.78 | -1.83 |
| 5 | S129 | 0.38 | 3 | -5.564 | -1.464 | -1.03 | 0.75 | -1.78 |
| 6 | D166 | 0.33 | 7 | -5.679 | -1.803 | -1.13 | 0.55 | -1.68 |
| 7 | E38 | 0.39 | 8 | -5.490 | -1.824 | -0.96 | 0.53 | -1.50 |
| 8 | G113 | 0.43 | 5 | -5.605 | -2.073 | -1.07 | 0.38 | -1.45 |
| 9 | E167 | 0.33 | 8 | -5.730 | -2.688 | -1.18 | 0.01 | -1.19 |
| 10 | T170 | 0.29 | 10 | -6.008 | -3.638 | -1.43 | -0.56 | -0.87 |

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

- Surface_Binding_Hotspot: 11
- Core_Collapse_Hotspot: 13
- Surface_Structural_Anchor: 8
- Tolerant_or_Mixed: 138
- Uncovered: 34

Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.
