# Experiments that would falsify the VP28 claims

Three computational claims are still open. Each test below is designed so a single clear result can retire one of them. Report the outcome with the template at the bottom, or open a GitHub issue from `.github/ISSUE_TEMPLATE/lab_validation_report.md`.

Proteins: WSSV VP28 ectodomain trimer (`2ED6`, residues 32–201) and *Penaeus monodon* Rab7 (`ABB70064`). Compounds named below are the individual molecules, not extracts.

## 1. Mutagenesis — `G113`/`Q114` versus `K131`/`D164`/`E167`

**Claim being tested.** ClusPro's switch-using poses land on `G113–Q114` and receive a membrane **WARN**. The only membrane **PASS** pose lands on `K131` and `D164` and does not use the switches. The v2 outer list contains `K131`, `D164`, and `E167`, and also `G113`.

**Do this.** On the same VP28 background, make two surface groups and one seam control:

- Switch-strip group: `G113A` and `Q114A` (single mutants, plus the double mutant if expression allows).
- Acidic/basic face group: `K131A`, `D164A`, and `E167A` (singles, plus the triple if expression allows).
- Seam control: `I44A`. This residue is oligomer glue (RSA assembly 0.01, partner CN8 15). It is expected to damage the trimer, so it checks that the assay notices a folding/assembly hit.

Confirm the trimer still assembles for every surface mutant (size-exclusion or an equivalent oligomer readout) before scoring binding. Measure PmRab7 binding, or WSSV entry if that is the assay already running in the lab, against wild-type VP28.

**What kills which claim.**

- Binding lost only in the `G113`/`Q114` group, with the trimer still intact: the switch-strip hypothesis stands, and the `K131`/`D164` membrane-PASS pose is not the binding site.
- Binding lost only in the `K131`/`D164`/`E167` group, with the trimer still intact: the v2 outer face stands, and `G113–Q114` is not required.
- Both groups lose binding: the two sites are not separated by this assay.
- Neither group loses binding, while `I44A` does: both computational sites are retired for that readout.
- A surface mutant that no longer forms the trimer is unscored for binding. Say so.

## 2. HPLC-pure EGCG, kaempferol, and rutin, tested one at a time

**Claim being tested.** On-target Vina poses beat the decoy cloud: EGCG −6.94 kcal/mol on the loop box (z −4.49), kaempferol −6.39 on the loop box (z −3.52), rutin −6.07 on the DEDE box (z −3.64) and −6.25 on the loop box (z −3.27). Kaempferol did not produce an on-target DEDE pose. These are docking ranks, not measured affinities.

**Do this.** Assay each compound only after HPLC shows purity **above 95%** for that bottle. Run EGCG, kaempferol, and rutin as three separate samples. Do not report a mixture, a fraction, or a crude extract as if it were one of these three. Use an ELISA, or an equivalent binding readout, of purified VP28 trimer. Include a no-compound well and a chemically unrelated on-target decoy from the same screen (the docking decoy means were −4.41 kcal/mol on the loop box and −4.05 kcal/mol on the DEDE box).

**What kills the claim.**

- A compound above 95% purity shows no binding above the decoy/background wells: that docking hit is retired.
- A hit appears only when the three compounds are mixed, and disappears when each is retested alone: the mixture result does not support any one pose.
- Binding is indifferent to the surface mutations in test 1: the pose that named those residues is retired even if the ELISA well is positive.

## 3. Does the axial cavity breathe open?

**Claim being tested.** On rigid `2ED6`, the void beside `N154` holds a 2.70 Å sphere, a 1.40 Å water probe can still exit toward the distal tip, and a 1.75 Å probe is sealed. A 2.20 Å probe, used as half of a 4.4 Å aromatic thickness, is sealed. Epicatechin, kaempferol, and EGCG do not fit that throat. `M139` is 10.6 Å off the axis.

**Do this.** Ask whether an aromatic probe can reach `M139` / `N154` / `S156` on the intact trimer in solution. A suitable readout is one the lab already trusts for a buried site (STD-NMR or WaterLOGSY against the purified trimer, a crosslink, or hydrogen-exchange protection that changes only when the throat opens). Pair it with a surface-exposed control residue from the v2 list so a negative cavity result is not a dead assay.

**What kills the claim.**

- A purified flavonoid, or a probe thicker than 1.75 Å, reaches the axial triad on the intact trimer: the rigid-crystal seal does not hold in solution, and the cavity warning is withdrawn.
- The same probe reaches a v2 outer residue and does not reach the triad: the seal stands.
- The trimer dissociates during the experiment: the result does not describe the intact cavity.

## Reporting template

Copy this block into the GitHub issue.

```text
Lab / contact:
Date:
Experiment: [1 mutagenesis | 2 HPLC-ELISA | 3 cavity breathing]

Protein prep:
- VP28 construct and residues:
- Oligomer check (method and result):
- PmRab7 construct, nucleotide state:

Mutations tested (experiment 1):
- Genotype:
- Trimer still assembled: [yes | no | not checked]
- Binding or entry vs wild type (number, n, control):

Compounds (experiment 2):
- Name:
- Supplier / lot:
- HPLC purity (%), method, chromatogram attached: [yes | no]
- Tested alone: [yes | no]
- ELISA or binding number, n, background, decoy control:

Cavity probe (experiment 3):
- Probe and radius or molecule:
- Readout:
- Reached M139/N154/S156: [yes | no]
- Reached a v2 outer control residue: [yes | no]
- Trimer intact at the end: [yes | no]

Which ledger row this supports or retires:
Contradiction of a number in CASE_STUDY.md (quote the row):
Attachments:
```
