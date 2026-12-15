# atom

**atom** audits the outer surface of a homo-oligomeric protein after the biological assembly is taken into account. It masks residues that are only exposed on a free monomer, checks whether a rigid cavity can actually pass a probe, drops docking poses whose membrane axes point the wrong way, and ranks the remaining outer residues.

Two frozen scores are used, with no refitting:

1. `v4_atom_viral_patch` — `s_viral = z_esm + z_mpnn_assembly`, averaged over structural outer neighbors inside a 10.0 Å Cα radius, Top 10 per target.
2. `v4_atom_pesto` — PeSTo interface probability (`i_pp`, channel 0) on the intact biological assembly, restricted to the same outer mask, Top 10 per target.

The outer mask is `rsa_assembly >= 0.25`, `delta_rsa < 0.15`, and `partner_cn8 < 3`.

Earlier mutation-classification experiments (ClinVar, ClinMAVE, ESM-2) are documented in `RESEARCH_PROTOCOL.md` and `THIRD_PARTY_BRIEFING.md`. Their scripts are in `archive/mutation_track/`. The benchmark claims below are only the oligomer-interface audits.

## Benchmark summary

| Test | Cohort | Verdict | What was measured |
|:-----|:-------|:--------|:------------------|
| **A. Oligomer-seam masking** | 11 homo-oligomers: 6 prior + 5 unseen v4.1 | **100% PASS** | **297/297** buried seam residues caught, **0** leaked into outer calls, **380** monomer-only PeSTo (`>= 0.50`) seam false positives removed. WSSV VP28, scored separately, adds **24** more removed. |
| **B. Blind outer-interface recovery** | v4.1 unseen pairs, manifest locked before any model ran | **PARTIAL** | `v4_atom_pesto`: **1.95×** at 4.5 Å (Fisher **p = 0.0171**) and **1.55×** at 8.0 Å (Fisher **p = 0.0409**). Spatial-patch permutation **p = 0.207 / 0.344**. Mean per-protein AUROC **0.490 / 0.475**. `v4_atom_viral_patch`: **1.06× / 1.13×**, Fisher p 0.507 / 0.371. |

Test A adds three published buried-seam tables: known-interface **89/89** (`reports/benchmark_known_interfaces/BENCHMARK_REPORT.md`), held-out v3 **53/53** (`reports/benchmark_heldout_v3/HELDOUT_V3_REPORT.md`), and unseen v4.1 **155/155** (`reports/benchmark_v4_1_unseen/V4_1_UNSEEN_REPORT.md`). Each table reports zero seam residues left in the outer calls. The 380 PeSTo removals are the v4 seam-false-positive column on those same six prior targets (213) plus the five unseen targets (167), from `reports/benchmark_v4_testb/V4_TESTB_REPORT.md` and the v4.1 report. VP28's 24 removals are the extra row in the v4 table and are not inside the 380.

Test B uses the locked manifest `reports/benchmark_v4_1_unseen/manifest_v4_1.json`, SHA-256 `76211ca7722ce425f81d6c9a118212cb175d3b4de1e3547ebd03c15716e4c1d3`. Enrichment above 1 at both distance cutoffs, with recall above 0, is real for PeSTo. The PASS bar also requires Fisher p < 0.05 at 8.0 Å, spatial-patch p < 0.05, and mean per-protein AUROC above 0.60. PeSTo clears the Fisher test and misses the patch test and the AUROC bar, so the verdict is **PARTIAL**. The viral-patch score does not clear either significance test on this cohort.

Read these before treating a high score as a new discovery:

- `reports/benchmark_v4_testb/INTEGRITY_AUDIT_v4.md` — the empty post-2022 viral cohort is **INCONCLUSIVE**, and a family of three tests false-passes more often than 0.05 under a null score.
- `reports/benchmark_v4_1_unseen/V4_1_UNSEEN_REPORT.md` — the five locked veterinary, livestock, and crop pairs and the spatial-patch null.

## Featured case study — WSSV VP28 + PmRab7

The lab handoff is [`case_studies/wssv_vp28_pmrab7/`](case_studies/wssv_vp28_pmrab7/CASE_STUDY.md). It packages the trimer, GTP-locked PmRab7, three representative complex poses, the small-molecule poses for EGCG, kaempferol, and rutin, and the summary tables. The evidence ledger marks each test **PASS**, **WARN**, **FAIL**, or **HYPOTHESIS**, including three results that constrain any positive claim: the sealed `M139/N154/S156` cavity, the AlphaFold 3 GTP-complex failure (pair ipTM 0.06–0.09), and the membrane-axis **WARN** on `G113–Q114`.

View the trimer:

```text
cd case_studies/wssv_vp28_pmrab7/viewers
chimerax inspect_vp28.cxc
pymol inspect_vp28.pml
```

Labs that can run the three falsification tests are invited to do so. The protocol and the reporting block are in [`LAB_EXPERIMENTS_WANTED.md`](case_studies/wssv_vp28_pmrab7/LAB_EXPERIMENTS_WANTED.md). File the outcome as a GitHub issue; the form is [`.github/ISSUE_TEMPLATE/lab_validation_report.md`](.github/ISSUE_TEMPLATE/lab_validation_report.md).

## Installation

Python 3.12 and a CUDA build of PyTorch that matches the GPU. CPU fallback is implemented for ProteinMPNN and PeSTo when the card runs out of memory.

```text
python -m venv .venv
.venv\Scripts\activate
pip install torch numpy pandas scipy biopython gemmi transformers scikit-learn matplotlib
```

Clone the two external models next to the code. Both directories are gitignored.

```text
git clone https://github.com/dauparas/ProteinMPNN.git external/ProteinMPNN
git clone https://github.com/LBM-EPFL/PeSTo.git external/PeSTo
```

ProteinMPNN needs the `v_48_020` weights inside its own checkout. PeSTo needs the released `i_v4_1` checkpoint (the file used here is dated 2021-09-07). ESM-2 is `facebook/esm2_t33_650M_UR50D` and is downloaded by Hugging Face on first use. Weights, archives, and cache directories are not in this repository.

Re-run the locked unseen benchmark from the repository root:

```text
python src/benchmark_v4_1_unseen.py --lock
python src/benchmark_v4_1_unseen.py --sanity
python src/benchmark_v4_1_unseen.py --run
```

`--sanity` checks the gap-tolerant aligner against the existing `2J2J` v4 table. `--lock` rewrites the manifest only when you intend to start a new preregistration; the published SHA-256 above is the one the Test B numbers belong to.

## What is not in the git tree

`external/` (PeSTo and ProteinMPNN), model weights (`*.pt` and related), raw downloaded archives, `data/**/raw/`, report caches, and every file larger than 25 MB. Those files stay on the machine that generated the reports.
