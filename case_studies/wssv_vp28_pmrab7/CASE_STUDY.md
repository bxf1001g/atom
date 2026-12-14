# WSSV VP28 + PmRab7 — lab handoff

Assembly-aware audit of the White Spot Syndrome Virus envelope protein VP28 (UniProt `Q9ICB7`, crystal `2ED6`, biological trimer, canonical residues 32–201, 170/204 = 83.3% covered) against shrimp *Penaeus monodon* Rab7 (`ABB70064`). Every number below is copied from the reports already in `reports/`. This folder does not add a new score.

Open the trimer from `viewers/`:

```text
chimerax inspect_vp28.cxc
pymol inspect_vp28.pml
```

Orange sticks are the v2 outer candidates (`G113`, `N127`, `S129`, `K131`, `D164`, `D166`, `E167`, `T170`). Blue sticks are the v4 consensus hits (`G105`, `P145`). Pink is the oligomer-glue seam residue `I44`. Vermillion is the sealed axial cavity (`M139`, `N154`, `S156`). Sky blue is the MAb C-33 stretch `L98–E104`. `G105` is drawn blue because it is both the only solvent-exposed residue of that epitope and a v4 consensus hit.

Three complex poses are loaded and hidden. In ChimeraX, `show #2 models`, `show #3 models`, or `show #4 models`. In PyMOL, `enable cluspro_g113`, `enable cluspro_k131`, or `enable hdock_model1`. Chain R is GTP-locked PmRab7 in each pose. Ligand poses for the HPLC shortlist are hidden PyMOL objects (`egcg_loop`, `kaempferol_loop`, `rutin_loop`, `rutin_dede`, `egcg_dede`).

## What was tested

| Question | Where the number lives |
|:---------|:-----------------------|
| Which residues are outside on the intact trimer? | `reports/wssv_vp28_v2/WSSV_VP28_V2_REPORT.md` |
| Does the assembly mask remove seam false positives? | `reports/benchmark_v4_testb/V4_TESTB_REPORT.md` |
| Do frozen v4 scores put the same residues on top? | `tables/vp28_v4_top10.csv` |
| Do EGCG, kaempferol, and rutin beat on-target decoys? | `reports/wssv_vp28_docking_v2/WSSV_DOCKING_V2_REPORT.md` |
| Where does rigid docking place PmRab7? | `reports/wssv_vp28_hdock/hdock_top10_contacts.md`, `reports/wssv_vp28_cluspro/CLUSPRO_CONTACT_REPORT.md` |
| Can both membranes be satisfied at once? | `reports/wssv_vp28_membrane/MEMBRANE_FILTER.md` |
| Does AlphaFold 3 recover the complex? | `reports/wssv_vp28_af3/VP28_PMRAB7_CONTACT.md`, `reports/wssv_vp28_af3_gtp/VP28_PMRAB7_GTP_CONTACT.md` |
| Are the published pockets on the outer surface? | `reports/wssv_vp28_lit_map/VP28_LITERATURE_MAP.md` |

## Evidence ledger

| Test | Status | Verified result |
|:-----|:-------|:----------------|
| v4 oligomer-seam mask on VP28 | **PASS** | Glue geometry covers 30 residues. Monomer-only PeSTo (`>= 0.50`) fires on 24 of them, and the assembly mask removes all 24. Assembly PeSTo on that glue set is 0. Geometric outer count is 34. |
| `I44` as oligomer glue | **PASS** | RSA monomer 0.45, RSA assembly 0.01, ΔRSA 0.45, partner CN8 15, ΔMPNN −5.64. Label `Oligomer_Interface_Glue`. Inside the 35–95 window, `I44` is the buried conserved seam residue (z_esm −1.02, RSA assembly 0.006). |
| v2 outer list (`G113`, `N127`, `S129`, `K131`, `D164`, `D166`, `E167`, `T170`) | **HYPOTHESIS** | Eight residues pass the frozen outer rule on the intact trimer. No binding experiment in this repository confirms them. |
| v4 Top-10 consensus (`G105`, `P145`) | **HYPOTHESIS** | Both residues are in the PeSTo Top 10 (ranks 7 and 9) and the viral-patch Top 10 (ranks 8 and 1). PeSTo also ranks `S129`, `K131`, and `T170` inside its Top 10. The viral-patch Top 10 does not. `G113` is PeSTo landmark rank 22. |
| Small-molecule screen, on-target poses only | **HYPOTHESIS** | Loop box (`N127/S129/K131/T135`): EGCG −6.94 kcal/mol (z −4.49 vs decoys), kaempferol −6.39 (z −3.52), rutin −6.25 (z −3.27). DEDE box (`D164/D166/E167/T170`): rutin −6.07 (z −3.64), EGCG −5.98 (z −3.47). Decoy means are −4.41 (loop, n=12) and −4.05 (DEDE, n=8). Kaempferol on DEDE was off-target (−4.86, minimum distance 5.43 Å) and has no pose in this folder. |
| HDOCK top 10 | **HYPOTHESIS** | Best model scores −190.08, confidence 0.690, under the 0.70 line. Models 1 and 9 touch both screened patches on one chain. The other eight stay 16–23 Å away and pile onto `G113`/`Q114`. The ten poses do not share one site. |
| ClusPro balanced rank 0 | **WARN** | Largest balanced cluster contacts `G113` at 3.38 Å and `Q114` at 2.81 Å, using Switch I and Switch II, 18–20 Å from both screened patches. Its membrane angle is 117.9°, inside the pre-registered WARN band (90–120°, both anchors free). |
| ClusPro electrostatic rank 00 | **HYPOTHESIS** | The only strict membrane **PASS** in the filter: angle 139.8°, both anchors free, and it touches `K131` (2.95 Å) and `D164` (2.75 Å) together. It does not use either Rab7 switch. |
| Membrane-axis filter on `G113–Q114` | **WARN** | Across HDOCK models 1–10 and the ClusPro centers, that strip scores 0 PASS, 6 WARN, 5 FAIL. The three largest balanced clusters sit at 117.9°, 115.1°, and 113.3°. |
| AlphaFold 3, VP28 trimer + PmRab7 | **FAIL** | Five samples, ipTM 0.14–0.16, VP28–Rab7 pair ipTM 0.07–0.09, minimum PAE 20.7–25.8 Å. The template search used `5HLJ` (VP24), not `2ED6`. Neither screened patch is grabbed. |
| AlphaFold 3, same complex plus GTP/Mg | **FAIL** | GTP is in the Rab7 pocket (Rab7–GTP ipTM 0.92–0.94). The protein interface is not: pair ipTM 0.06–0.09, minimum PAE 24–29 Å. Zero of five models put both switches on `G113–Q114` and clear pair ipTM 0.60. The one close geometry (model 0, 2.65 Å and 3.40 Å) has switch pLDDT 51 and 44 and fails the membrane rule at 88.4°. |
| Rigid `M139` / `N154` / `S156` cavity | **FAIL** | Assembly RSA is 0.000, 0.005, and 0.028. A 2.70 Å sphere sits on the 3-fold axis. A 1.40 Å water probe can still leave toward the distal tip. A 1.75 Å probe is sealed, and so is a 2.20 Å probe (half of a 4.4 Å aromatic thickness). Epicatechin, kaempferol, and EGCG do not fit that throat on the rigid crystal. The void is 10.04–14.38 Å from the two screened patches and 13.52 Å from `G113–Q114`. |
| Published landmarks as the outer face | **FAIL** | Landmark A is buried and labeled `Tolerant_or_Mixed`. Landmark B (`L98–G105`) is buried through `V103`; only `G105` clears RSA 0.25, and it misses the conservation cut. Landmark C (residues 35–95) contains 11 glue residues and zero true-outer residues. The eight v2 outer residues all sit past residue 95. |

## Three results that should travel with any positive claim

1. **The central cavity is sealed on the rigid trimer.** A published docking score at `M139` / `N154` / `S156` describes a site the intact `2ED6` crystal does not open to an aromatic ligand. `M139` itself is 10.6 Å off the axis, with assembly RSA 0.000.
2. **AlphaFold 3 does not fold this complex.** With GTP and magnesium present, every VP28–Rab7 pair ipTM is 0.06–0.09. The apo job is the same failure class (ipTM 0.16, pair ipTM 0.07–0.09).
3. **The membrane filter warns on `G113–Q114`.** The poses that use the Rab7 switches land on that strip, and the pre-registered axis rule scores them WARN (angles 113–118°) rather than PASS. The only PASS pose is the electrostatic cluster on `K131` and `D164`, and that pose does not use the switches.

## Files in this folder

| Path | Source |
|:-----|:-------|
| `structures/vp28_trimer_ABC_clean.pdb` | `reports/wssv_vp28_ppi_inputs/` |
| `structures/pmrab7_gtp_core_clean.pdb` | same, chain R, residues 7–178 |
| `structures/cluspro_balanced_rank0_G113_Q114.pdb` | ClusPro job 1487233, `model.000.00.pdb` |
| `structures/cluspro_electrostatic_rank00_K131_D164.pdb` | ClusPro job 1487233, `model.002.00.pdb` |
| `structures/hdock_model1.pdb` | HDOCK model 1 |
| `structures/ligands/` | On-target Vina poses for EGCG, kaempferol, and rutin |
| `tables/` | Hotspots, docking screen, HDOCK top 10, ClusPro, membrane filter, literature map, v4 Top 10 |

Copies only. The reports they came from were left in place.

Wet-lab tests that can falsify the three open claims are in `LAB_EXPERIMENTS_WANTED.md`. Observations and critiques go in a GitHub issue using `.github/ISSUE_TEMPLATE/lab_validation_report.md`.
