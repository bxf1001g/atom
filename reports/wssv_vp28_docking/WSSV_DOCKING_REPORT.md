# WSSV VP28 trimer docking screen

Rigid AutoDock Vina 1.2.7 screen of 20 feed-grade natural products against the intact biological trimer (2ED6 chains A, B, C). The monomer interface seam around I44 is occupied by chains B and C, so it is not an open pocket.

- Wall time: **7.1 min** (428 s)
- Exhaustiveness 16, 9 modes, seed 42
- Ligand efficiency = −affinity / heavy atoms

## Grid boxes (Chain A heavy-atom centroids)

| patch | residues | center (Å) | size (Å) |
|:------|:---------|:-----------|:---------|
| patch_B_DEDE | D164, D166, E167, T170 | (18.906, 101.634, 104.339) | 22.0 × 22.0 × 22.0 |
| patch_A_loop127 | N127, S129, K131, T135 | (23.066, 107.573, 102.469) | 22.0 × 22.0 × 22.0 |

## Top 10 — acidic velcro patch D164/D166/E167/T170

| rank | ligand | kcal/mol | LE | residues ≤4 Å | polar ≤3.5 Å | min dist (Å) |
|-----:|:-------|---------:|---:|:--------------|-------------:|-------------:|
| 1 | rutin | -6.07 | 0.141 | E167,T170 | 2 | 3.22 |
| 2 | egcg | -5.98 | 0.181 | T170 | 3 | 2.96 |
| 3 | ursolic_acid | -5.78 | 0.175 | D164,D166,E167 | 0 | 3.29 |
| 4 | stigmasterol | -5.70 | 0.190 | D166,E167 | 0 | 3.63 |
| 5 | berberine | -5.51 | 0.221 | — | 0 | 6.52 |
| 6 | lupeol | -5.44 | 0.175 | D166,E167 | 0 | 3.36 |
| 7 | piperine | -5.42 | 0.258 | D166,E167 | 1 | 3.45 |
| 8 | betulinic_acid | -5.34 | 0.162 | D166,E167 | 2 | 3.02 |
| 9 | betulin | -5.13 | 0.160 | D166,E167 | 1 | 2.91 |
| 10 | quercetin | -5.09 | 0.231 | E167 | 3 | 3.15 |

## Top 10 — protrusion loop N127/S129/K131/T135

| rank | ligand | kcal/mol | LE | residues ≤4 Å | polar ≤3.5 Å | min dist (Å) |
|-----:|:-------|---------:|---:|:--------------|-------------:|-------------:|
| 1 | egcg | -6.94 | 0.210 | S129,K131 | 4 | 2.71 |
| 2 | kaempferol | -6.39 | 0.304 | K131,T135 | 0 | 3.58 |
| 3 | ursolic_acid | -6.37 | 0.193 | K131 | 0 | 3.20 |
| 4 | rutin | -6.25 | 0.145 | S129,K131 | 1 | 2.76 |
| 5 | baicalein | -6.11 | 0.305 | — | 0 | 4.35 |
| 6 | resveratrol | -6.11 | 0.359 | T135 | 0 | 3.59 |
| 7 | piperine | -5.96 | 0.284 | T135 | 0 | 3.76 |
| 8 | quercetin | -5.93 | 0.269 | S129,K131 | 1 | 2.73 |
| 9 | stigmasterol | -5.86 | 0.195 | S129,K131 | 0 | 3.39 |
| 10 | rosmarinic_acid | -5.62 | 0.216 | N127,S129 | 1 | 2.70 |

A hit that scores well but lists no touched residues is sitting in the search box without contacting the mapped hotspot.
