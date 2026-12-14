# WSSV VP28 docking screen v2

Same two 22 Å boxes on the intact trimer. Poses that do not touch a mapped hotspot heavy atom within 4 Å are removed from the leaderboard.

- Wall time this run: **3.1 min**
- Exhaustiveness 16, 9 modes, seed 42
- `on_target = n_target_residues_touched_4A >= 1`
- Decoy baseline uses on-target decoys only. `z_vs_decoys = (affinity - decoy_mean) / decoy_sd`. A negative z is tighter than the background cloud.
- `delta_vs_best_decoy = affinity - best on-target decoy` (negative means tighter than the best decoy).

## Grid boxes

| patch | residues | center (Å) | size (Å) |
|:------|:---------|:-----------|:---------|
| patch_B_DEDE | D164, D166, E167, T170 | (18.906, 101.634, 104.339) | 22.0 × 22.0 × 22.0 |
| patch_A_loop127 | N127, S129, K131, T135 | (23.066, 107.573, 102.469) | 22.0 × 22.0 × 22.0 |

## Decoy baseline (on-target controls only)

- patch_B_DEDE: n=8, mean=-4.05, sd=0.56, best=-5.29 kcal/mol
- patch_A_loop127: n=12, mean=-4.41, sd=0.56, best=-5.27 kcal/mol

## On-target leaderboard — D164/D166/E167/T170

| rank | ligand | kcal/mol | z vs decoys | Δ vs best decoy | residues ≤4 Å | polar | min Å |
|-----:|:-------|---------:|------------:|----------------:|:--------------|------:|------:|
| 1 | rutin | -6.07 | -3.64 | -0.79 | E167,T170 | 2 | 3.22 |
| 2 | egcg | -5.98 | -3.47 | -0.69 | T170 | 3 | 2.96 |
| 3 | ursolic_acid | -5.78 | -3.11 | -0.50 | D164,D166,E167 | 0 | 3.29 |
| 4 | stigmasterol | -5.70 | -2.97 | -0.42 | D166,E167 | 0 | 3.63 |
| 5 | lupeol | -5.44 | -2.50 | -0.15 | D166,E167 | 0 | 3.36 |
| 6 | piperine | -5.42 | -2.46 | -0.14 | D166,E167 | 1 | 3.45 |
| 7 | betulinic_acid | -5.34 | -2.33 | -0.06 | D166,E167 | 2 | 3.02 |
| 8 | betulin | -5.13 | -1.93 | 0.16 | D166,E167 | 1 | 2.91 |
| 9 | quercetin | -5.09 | -1.87 | 0.19 | E167 | 3 | 3.15 |
| 10 | baicalein | -5.01 | -1.73 | 0.27 | D166,E167 | 2 | 2.94 |

## On-target leaderboard — N127/S129/K131/T135

| rank | ligand | kcal/mol | z vs decoys | Δ vs best decoy | residues ≤4 Å | polar | min Å |
|-----:|:-------|---------:|------------:|----------------:|:--------------|------:|------:|
| 1 | egcg | -6.94 | -4.49 | -1.66 | S129,K131 | 4 | 2.71 |
| 2 | kaempferol | -6.39 | -3.52 | -1.12 | K131,T135 | 0 | 3.58 |
| 3 | ursolic_acid | -6.37 | -3.49 | -1.10 | K131 | 0 | 3.20 |
| 4 | rutin | -6.25 | -3.27 | -0.97 | S129,K131 | 1 | 2.76 |
| 5 | resveratrol | -6.11 | -3.01 | -0.83 | T135 | 0 | 3.59 |
| 6 | piperine | -5.96 | -2.75 | -0.68 | T135 | 0 | 3.76 |
| 7 | quercetin | -5.93 | -2.70 | -0.65 | S129,K131 | 1 | 2.73 |
| 8 | stigmasterol | -5.86 | -2.58 | -0.59 | S129,K131 | 0 | 3.39 |
| 9 | rosmarinic_acid | -5.62 | -2.15 | -0.34 | N127,S129 | 1 | 2.70 |
| 10 | berberine | -5.61 | -2.12 | -0.33 | K131 | 0 | 3.72 |

## Rejected (Off-Target)

These candidate poses scored inside the box but did not contact the mapped residues within 4 Å. They are excluded from the ranked leaderboard.

| patch | ligand | kcal/mol | min dist (Å) |
|:------|:-------|---------:|-------------:|
| patch_A_loop127 | baicalein | -6.11 | 4.35 |
| patch_B_DEDE | berberine | -5.51 | 6.52 |
| patch_B_DEDE | kaempferol | -4.86 | 5.43 |
| patch_B_DEDE | eugenol | -3.73 | 7.03 |
