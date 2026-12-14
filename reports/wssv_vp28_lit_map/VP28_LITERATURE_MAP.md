# VP28 literature map — three published landmarks on the v2 scanner

No new docking. Scanner numbers are the chain-A rows in `reports/wssv_vp28_v2/vp28_residue_hotspots.csv`, measured on the intact ABC assembly (Shrake-Rupley, 1.40 Å probe). Geometry is the rigid crystal `vp28_trimer_ABC_clean.pdb`. Pose distances use the 100 HDOCK models already on disk and the 13 ClusPro cluster centers already reported (balanced ranks 0–9, plus electrostatic, hydrophobic, and vdw rank 0).

Residue names in `2ED6` match the published numbers: M139, N154, S156, and L98–G105.

The trimer axis used below runs from Thr32 (membrane-proximal stalk) through the Cα center and on to the membrane-distal tip. Clearance is the distance to the nearest heavy-atom van der Waals surface.

## Landmark A — central trimer pocket (PMC11743120)

Published claim being mapped: N154, S156, and M139, across chains A, B, and C, as the site where epicatechin and kaempferol were docked at −8.7 to −8.8 kcal/mol. Those docking scores were not repeated here.

| residue | RSA monomer | RSA assembly | ΔRSA | partner CN8 | z_esm | z_mpnn | ΔMPNN | mechanism |
|:--------|------------:|-------------:|-----:|------------:|------:|-------:|------:|:----------|
| M139 | 0.024 | 0.000 | 0.024 | 5 | 0.232 | 1.580 | 0.017 | Tolerant_or_Mixed |
| N154 | 0.134 | 0.005 | 0.128 | 11 | 1.382 | −0.332 | −2.246 | Tolerant_or_Mixed |
| S156 | 0.138 | 0.028 | 0.111 | 11 | 0.878 | −0.203 | −0.093 | Tolerant_or_Mixed |

All three are buried on the intact trimer. Assembly RSA is 0.000–0.028, under the 0.25 outer-surface cut. z_esm is positive, so none are conserved relative to the rest of VP28. N154 and S156 each pack against 11 partner residues, and N154 becomes much harsher in the assembly MPNN (ΔMPNN −2.25), but the monomer RSA is already below 0.25, so the glue rule does not fire. The scanner label for all three is Tolerant_or_Mixed.

### Cavity geometry

The side-chain centroid of M139, N154, and S156 on chains A, B, and C sits on the 3-fold axis (0.01 Å off axis), about three quarters of the way from the stalk to the distal tip (axial fraction 0.75). A sphere of radius 2.70 Å fits there.

The atoms that actually touch that void are the N154 carbonyls, 4.22–4.35 Å from the center on all three chains. The side chains themselves sit off the axis: N154 at 5.9 Å, S156 at 7.6 Å, M139 at 10.6 Å. The named triad A154 / B156 / C139 is a long triangle (side-chain edges 9.43, 15.47, and 17.74 Å), and the two symmetry copies match those edges within 0.2 Å. M139 is not a wall of the small axial void. It is buried protein farther out.

Mouths of the near-axis tube, from the widest point inside a 10 Å disk at each height:

| direction | tightest clearance | axial position |
|:----------|-------------------:|---------------:|
| Distal, toward the outside tip | 1.15 Å | 17.75 |
| Proximal, toward Thr32 | 0.97 Å | −15.25 |

A connected-path search on a 0.35 Å lattice (6-connected voxels) then asks whether a probe can leave the void at all:

| probe radius | result |
|-------------:|:-------|
| 1.40 Å (water) | reaches the distal exterior |
| 1.75 Å | sealed |
| 2.00 Å | sealed |
| 2.20 Å (half of a 4.4 Å aromatic thickness) | sealed |

The room inside (2.70 Å) is wider than the door. A water-sized probe can still thread out toward the distal tip. A probe the thickness of epicatechin, kaempferol, or EGCG cannot. This is the rigid crystal. Side chains were not moved.

### Distance to the sites atom already screened

Minimum heavy-atom distance from M139/N154/S156 to each site:

| site | distance | closest pair |
|:-----|--------:|:-------------|
| patch_A_loop127 (N127, S129, K131, T135) | 10.04 Å | B S156 O → B T135 O |
| patch_B_DEDE (D164, D166, E167, T170) | 14.38 Å | A S156 C → A T170 O |
| G113–Q114 | 13.52 Å | B N154 CA → B Q114 O |

The central void and the three screened sites are separate. The closest approach is a backbone–backbone pair 10 Å away.

## Landmark B — MAb C-33 epitope (PMID 31935436)

L98–G105. Same scanner columns.

| residue | RSA assembly | ΔRSA | z_esm | z_mpnn | mechanism |
|:--------|-------------:|-----:|------:|-------:|:----------|
| L98 | 0.030 | 0.000 | 0.025 | −1.200 | Tolerant_or_Mixed |
| V99 | 0.007 | 0.000 | 0.028 | −1.604 | Tolerant_or_Mixed |
| I100 | 0.043 | 0.000 | −0.212 | −1.252 | Tolerant_or_Mixed |
| T101 | 0.007 | 0.000 | −0.490 | −0.721 | Tolerant_or_Mixed |
| P102 | 0.014 | 0.000 | 0.008 | −1.265 | Tolerant_or_Mixed |
| V103 | 0.174 | 0.000 | 0.127 | −0.313 | Tolerant_or_Mixed |
| E104 | 0.236 | 0.000 | −0.435 | 1.259 | Tolerant_or_Mixed |
| G105 | 0.465 | 0.000 | −0.470 | 0.986 | Tolerant_or_Mixed |

ΔRSA is zero for the whole stretch, and partner CN8 is 0 except G105 (1). On the intact trimer only G105 clears RSA 0.25. E104 is just under it (0.236). L98–V103 are buried. None have z_esm ≤ −0.75. Several buried positions are harsh by MPNN (V99 z_mpnn −1.60, P102 −1.27, I100 −1.25, L98 −1.20) and still fall in Tolerant_or_Mixed, because the core label also requires evolutionary conservation and the surface-anchor label requires monomer RSA ≥ 0.25.

Stored PmRab7 poses within 4.5 Å of this stretch:

| set | within 4.5 Å | closest |
|:----|-------------:|:--------|
| HDOCK models 1–100 | 24 / 100 | model 17, 2.20 Å, C E104 |
| ClusPro cluster centers | 0 / 13 | balanced rank 07, 6.43 Å, A G105 |

Closest approach of any stored pose to each epitope residue:

| residue | closest | pose |
|:--------|--------:|:-----|
| L98 | 6.22 Å | HDOCK 27 |
| V99 | 6.71 Å | HDOCK 27 |
| I100 | 8.52 Å | HDOCK 60 |
| T101 | 5.78 Å | HDOCK 97 |
| P102 | 4.02 Å | HDOCK 60 |
| V103 | 2.72 Å | HDOCK 64 |
| E104 | 2.20 Å | HDOCK 17 |
| G105 | 2.22 Å | HDOCK 22 |

L98–T101 stay beyond 4.5 Å in every stored pose. The touches that do occur are at the exposed end of the peptide. In the HDOCK top 10, that is model 1 (3.24 Å, B G105) and model 9 (3.19 Å, A G105).

## Landmark C — neutralization window 35–95

The window is 61 residues, all covered by `2ED6`. Counts from the same scanner table:

| cut | residues |
|:----|--------:|
| RSA assembly ≥ 0.25 | 19 |
| z_esm ≤ −0.75 | 2 |
| both | 1 |

The only residue that is both solvent-exposed on the assembly and strongly conserved is E38.

| residue | RSA monomer | RSA assembly | ΔRSA | partner CN8 | z_esm | z_mpnn | ΔMPNN | mechanism |
|:--------|------------:|-------------:|-----:|------------:|------:|-------:|------:|:----------|
| E38 | 0.391 | 0.391 | 0.000 | 2 | −0.964 | 0.534 | −3.666 | Tolerant_or_Mixed |

E38 stays exposed when the partners are added, and the evolutionary score passes the cut. Assembly MPNN still drops by 3.67, so the true-outer rule (ΔMPNN > −1) does not fire, and partner CN8 of 2 is not enough for the glue rule. The other conserved residue in the window is I44 (z_esm −1.02), and that one is buried on the assembly (RSA 0.006) and already labeled Oligomer_Interface_Glue.

Label counts inside 35–95: Tolerant_or_Mixed 47, Oligomer_Interface_Glue 11, Surface_Structural_Anchor 3, True_Outer_Receptor_Target 0. Every true-outer residue from the v2 scan (N127, S129, K131, G113, D164, D166, E167, T170) sits past this window.

## Verdict

The M139 / N154 / S156 site is a buried cavity. A 2.70 Å sphere fits on the trimer axis beside the N154 carbonyls, and the door to the outside closes between a 1.40 Å probe and a 1.75 Å probe. Epicatechin, kaempferol, and EGCG do not fit through that throat on the rigid `2ED6` trimer. M139 itself is 10.6 Å off the axis and has assembly RSA 0.000.

Atom's blind map does not recover these three landmarks as the outer receptor face, and the crystal explains why.

- Landmark A is internal, evolutionarily tolerant, and 10–14 Å from loop127, DEDE, and G113–Q114. The scanner labels it Tolerant_or_Mixed. A published docking score at this pocket is a claim about a site the intact crystal does not present as an open outside pocket.
- Landmark B is a linear antibody epitope whose first six residues are buried on the trimer. Only G105 is truly exposed, and it is not conserved enough for the outer-target rule. Some HDOCK poses graze that exposed end. None of the ClusPro centers do, and no stored pose reaches L98–T101.
- Landmark C holds the trimer seam (11 glue residues, including I44) and one exposed conserved residue, E38, which the scanner already kept off the true-outer list because assembly MPNN penalizes it. The eight true-outer residues atom did rank are all outside 35–95.

The three published anchors and the v2 outer list are different places. This audit does not re-score the published ligands and does not move the screened patches.
