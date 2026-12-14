# WSSV VP28 trimer audit

Monomer RSA and monomer ProteinMPNN scores are the Phase 4C scan already stored in `vp28_residue_hotspots.csv`. This file does not replace that scan.

## Biological trimer

REMARK 350 author/PISA biological units:

- Biomolecule 1: A, B, C
- Biomolecule 2: D, E, F
- Biomolecule 3: G, H, I
- Biomolecule 4: J, K, L

Verified trimer used for the audit: **A, B, C**.
Cα pairs closer than 8 Å: A–B = 59, A–C = 55, B–C = 58 (total 172).
Chain A residues with at least one heavy-atom neighbor on B or C: 90.

`partner_cn8` counts partner residues on chains B and C that place any heavy atom within 8 Å of the chain A residue.
`delta_rsa = rsa_monomer - rsa_trimer`. `delta_mpnn = mean_mpnn_trimer_llr - mean_mpnn_mono_llr`.

## Surface hotspots and strongly buried sites

All 11 `Surface_Binding_Hotspot` residues, plus any other residue with `delta_rsa >= 0.25`.

| residue | prior label | RSA mono | RSA trimer | ΔRSA | partner CN8 | MPNN mono | MPNN trimer | ΔMPNN | bucket |
|:--------|:------------|---------:|-----------:|-----:|------------:|----------:|------------:|------:|:-------|
| I44 | Surface_Binding_Hotspot | 0.45 | 0.01 | 0.45 | 15 | 0.069 | -5.569 | -5.638 | Trimer_Interface_Glue |
| T135 | Surface_Binding_Hotspot | 0.26 | 0.18 | 0.08 | 7 | -3.021 | -2.546 | 0.474 | Trimer_Interface_Glue |
| D164 | Surface_Binding_Hotspot | 0.26 | 0.26 | 0.00 | 0 | -1.067 | -1.226 | -0.159 | True_Outer_Receptor_Target |
| K131 | Surface_Binding_Hotspot | 0.34 | 0.34 | 0.00 | 1 | -1.412 | -1.711 | -0.299 | True_Outer_Receptor_Target |
| S129 | Surface_Binding_Hotspot | 0.38 | 0.38 | -0.00 | 0 | -1.464 | -1.564 | -0.100 | True_Outer_Receptor_Target |
| D166 | Surface_Binding_Hotspot | 0.33 | 0.33 | -0.00 | 0 | -1.803 | -1.831 | -0.028 | True_Outer_Receptor_Target |
| E38 | Surface_Binding_Hotspot | 0.39 | 0.39 | 0.00 | 2 | -1.824 | -5.490 | -3.666 | True_Outer_Receptor_Target |
| G113 | Surface_Binding_Hotspot | 0.43 | 0.43 | 0.00 | 0 | -2.073 | -2.365 | -0.292 | True_Outer_Receptor_Target |
| E167 | Surface_Binding_Hotspot | 0.33 | 0.33 | -0.00 | 0 | -2.688 | -2.805 | -0.117 | True_Outer_Receptor_Target |
| T170 | Surface_Binding_Hotspot | 0.29 | 0.29 | 0.00 | 0 | -3.638 | -3.726 | -0.088 | True_Outer_Receptor_Target |
| N127 | Surface_Binding_Hotspot | 0.33 | 0.33 | -0.00 | 0 | -4.074 | -4.169 | -0.095 | True_Outer_Receptor_Target |
| T201 | Tolerant_or_Mixed | 1.00 | 0.55 | 0.45 | 13 | -0.790 | -1.419 | -0.629 | Trimer_Interface_Glue |
| T155 | Tolerant_or_Mixed | 0.43 | 0.00 | 0.43 | 17 | -2.428 | -5.709 | -3.281 | Trimer_Interface_Glue |
| I143 | Tolerant_or_Mixed | 0.46 | 0.04 | 0.42 | 13 | -2.017 | -4.811 | -2.794 | Trimer_Interface_Glue |
| K147 | Tolerant_or_Mixed | 0.62 | 0.21 | 0.42 | 10 | -0.805 | -4.081 | -3.275 | Trimer_Interface_Glue |
| F149 | Tolerant_or_Mixed | 0.41 | 0.02 | 0.39 | 20 | 0.009 | -5.164 | -5.173 | Trimer_Interface_Glue |
| N47 | Tolerant_or_Mixed | 0.37 | 0.00 | 0.37 | 21 | -1.894 | -5.504 | -3.610 | Trimer_Interface_Glue |
| S157 | Tolerant_or_Mixed | 0.37 | 0.00 | 0.37 | 13 | -2.907 | -1.941 | 0.965 | Trimer_Interface_Glue |
| G151 | Tolerant_or_Mixed | 0.35 | 0.00 | 0.35 | 11 | 0.122 | -5.392 | -5.514 | Trimer_Interface_Glue |
| I37 | Tolerant_or_Mixed | 0.39 | 0.04 | 0.34 | 10 | -1.002 | -5.514 | -4.512 | Trimer_Interface_Glue |
| D75 | Tolerant_or_Mixed | 0.54 | 0.22 | 0.33 | 13 | -1.115 | -2.139 | -1.024 | Trimer_Interface_Glue |
| S199 | Tolerant_or_Mixed | 0.34 | 0.03 | 0.31 | 8 | -1.537 | -3.507 | -1.969 | Trimer_Interface_Glue |
| F158 | Tolerant_or_Mixed | 0.31 | 0.01 | 0.31 | 10 | -3.912 | -4.102 | -0.190 | Trimer_Interface_Glue |
| G200 | Surface_Structural_Anchor | 0.39 | 0.09 | 0.30 | 9 | -4.168 | -4.914 | -0.746 | Trimer_Interface_Glue |
| H40 | Tolerant_or_Mixed | 0.28 | 0.02 | 0.26 | 17 | 0.990 | -5.689 | -6.679 | Trimer_Interface_Glue |
| E109 | Tolerant_or_Mixed | 0.48 | 0.23 | 0.25 | 7 | -0.725 | -0.977 | -0.252 | Trimer_Interface_Glue |

## Bucket counts

- Trimer_Interface_Glue: 30
- True_Outer_Receptor_Target: 9
- Other_Covered: 131
- Uncovered: 34

### The 11 surface hotspots

- True_Outer_Receptor_Target: D164, K131, S129, D166, E38, G113, E167, T170, N127
- Trimer_Interface_Glue: I44, T135
