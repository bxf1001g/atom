# Known-interface benchmark — frozen atom v2

The scanner in `src/atom_universal_scanner.py` was not modified. Each scan saw only the apo oligomer. Co-crystal coordinates were used afterwards as ground truth.

Test A bar: every buried seam residue is labeled glue, no seam residue is called True_Outer, at least 5 monomer-only outer calls are seam residues, and at least 2 targets contribute one. Otherwise MIXED if any seam false outer is removed, else FAIL.

Test B bar, pooled on structural outer residues (`rsa_assembly >= 0.25`, `delta_rsa < 0.15`, `partner_cn8 < 3`) that map onto the co-crystal: PASS if the 8.0 Å enrichment is above 1, recall is above 0, one-sided Fisher p is below 0.05, and the 4.5 Å enrichment is also above 1. MIXED if the 8.0 Å set is enriched with recall above 0 but that bar is missed. FAIL if 8.0 Å enrichment is not above 1, recall is 0, or there is no True_Outer call.

Monomer-only outer: `rsa_monomer >= 0.25`, `z_esm <= -0.75`, `evo_minus_pocket <= -0.50`, partners ignored. A seam false outer is one of those residues that also meets the glue rule.

## Inputs

- **CAV-2 fiber head** — apo `2J2J` biological assembly 1, canonical 361–542, co-crystal `2J1K` pathogen C, H, I vs receptor J, P, T. Mapped residues 182. Identity mismatches: none.
- **Reovirus T3D sigma1** — apo `1KKE` biological assembly 1, canonical 250–455, co-crystal `3EOY` pathogen A, B, C vs receptor G, H, I. Mapped residues 161. Identity mismatches: A408 crystal A:T408, A408 crystal B:T408, A408 crystal C:T408.
- **MNoV-1 VP1 P domain** — apo `3LQ6` biological assembly 1, canonical 228–540, co-crystal `6C6Q` pathogen A, B vs receptor D, F. Mapped residues 302. Identity mismatches: E296 crystal A:K296, E296 crystal B:K296.

CAV-2 biological assembly 1 is chains A, B, and D in the RCSB file. D was renamed to C. Coordinates were not moved. `1KKE` chain B is one residue shorter at the N-terminus (251–455) than chains A and C (250–455).

## Test A — oligomer-glue filtering

| target | buried seam | caught as glue | glue rule / labeled glue | monomer outer | seam FPs removed | glue still called outer |
|:-------|------------:|---------------:|-------------------------:|--------------:|-----------------:|------------------------:|
| CAV-2 fiber head | 21 | 21 | 40 / 40 | 14 | 8 | 0 |
| Reovirus T3D sigma1 | 45 | 45 | 75 / 75 | 24 | 21 | 0 |
| MNoV-1 VP1 P domain | 23 | 23 | 39 / 39 | 17 | 4 | 0 |
| Pooled | 89 | 89 | 154 / 154 | 55 | 33 | 0 |

## Test B — blind receptor recovery

Counts below are restricted to structural outer residues that have an identity mapping onto the co-crystal. Enrichment is precision divided by the contact rate in that outer set. AUROC uses the negative score, so a value above 0.5 means higher rank tracks the receptor.

| target | outer n | contacts 4.5 (outer / all mapped / on glue) | contacts 8.0 (outer / all mapped / on glue) | calls | P/R 4.5 | enrich 4.5 | p 4.5 | P/R 8.0 | enrich 8.0 | p 8.0 |
|:-------|--------:|:--------------------------------------------|:--------------------------------------------|------:|:--------|----------:|------:|:--------|----------:|------:|
| CAV-2 fiber head | 41 | 16 / 23 / 2 | 23 / 49 / 6 | 6 | 0.33 / 0.12 | 0.85 | 0.772 | 0.33 / 0.09 | 0.59 | 0.952 |
| Reovirus T3D sigma1 | 36 | 10 / 21 / 3 | 13 / 47 / 14 | 0 | NA / 0.00 | NA | NA | NA / 0.00 | NA | NA |
| MNoV-1 VP1 P domain | 97 | 13 / 18 / 0 | 24 / 43 / 0 | 13 | 0.08 / 0.08 | 0.57 | 0.866 | 0.23 / 0.12 | 0.93 | 0.676 |
| Pooled | 174 | 39 / 62 / 5 | 60 / 139 / 20 | 19 | 0.16 / 0.08 | 0.70 | 0.848 | 0.26 / 0.08 | 0.76 | 0.854 |

### AUROC on outer residues

| target | −z_esm 4.5 | −z_esm 8.0 | −evo−pocket 4.5 | −evo−pocket 8.0 | −z_mpnn assembly 4.5 | −z_mpnn assembly 8.0 |
|:-------|----------:|----------:|----------------:|----------------:|---------------------:|---------------------:|
| CAV-2 fiber head | 0.470 | 0.454 | 0.417 | 0.377 | 0.593 | 0.621 |
| Reovirus T3D sigma1 | 0.369 | 0.435 | 0.462 | 0.595 | 0.365 | 0.398 |
| MNoV-1 VP1 P domain | 0.290 | 0.379 | 0.628 | 0.700 | 0.172 | 0.198 |
| Pooled | 0.370 | 0.416 | 0.502 | 0.575 | 0.365 | 0.368 |

### Top 10 outer residues

Ranked inside the structural outer set. Pooled is the sum of the three top-10 lists.

| target | k | −evo−pocket ≤4.5 | −evo−pocket ≤8.0 | −z_esm ≤4.5 | −z_esm ≤8.0 |
|:-------|--:|-----------------:|-----------------:|------------:|------------:|
| CAV-2 fiber head | 10 | 5 | 6 | 4 | 4 |
| Reovirus T3D sigma1 | 10 | 3 | 6 | 0 | 1 |
| MNoV-1 VP1 P domain | 10 | 1 | 4 | 0 | 2 |
| Pooled | 30 | 9 | 16 | 4 | 7 |

## Verdict

- Test A, glue rejection: **PASS**
- Test B, blind receptor recovery: **FAIL**

The glue labels match the scanner's own seam rule on every buried seam residue. The empirical part of Test A is the seam false-outer count: those are monomer-only outer calls that sit on the oligomer seam, and the assembly label removes all of them.

Reovirus T3D sigma1 calls S265 as True_Outer outside the co-crystal overlap, so those calls are not in the Test B denominator.

Co-crystal mutations that failed the identity check were left unmapped and are not counted as contacts or as misses. `3EOY` carries A408T relative to UniProt `P03528`. `6C6Q` carries E296K relative to UniProt `Q2V8W4`. The apo structures match UniProt at those positions.
