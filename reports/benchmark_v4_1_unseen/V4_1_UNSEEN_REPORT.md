# atom v4.1 — Unseen Homo-Oligomer vs. Hetero-Complex Benchmark

- **Manifest:** `reports/benchmark_v4_1_unseen/manifest_v4_1.json` (locked before running any models or ground-truth contacts)
- **Manifest SHA-256:** `76211ca7722ce425f81d6c9a118212cb175d3b4de1e3547ebd03c15716e4c1d3`
- **Targets:** 5 distinct veterinary / livestock / agricultural protein families, zero overlap with prior benchmarks
- **Frozen v4 methods (zero parameter fitting):** `v4_atom_viral_patch` (`s_viral = z_esm + z_mpnn_assembly`, `10.0 Å` Cα outer mean, Top-10) and `v4_atom_pesto` (`PeSTo i_v4_1` channel 0 on intact biological assembly, structural outer mask, Top-10).

## 1. Locked Unseen PDB Pairs

| # | Target | Apo PDB (BA1) | Modeled A | Bound Complex (Deposition) | Partner | Identity / Cov |
|--:|:-------|:--------------|----------:|:---------------------------|:--------|---------------:|
| 1 | BVDV-1 E2 (Bovine viral diarrhea virus 1-NADL) | `4ILD` (2-mer, L=253, 3.27 Å) | 92.9% | `26NN` (2026-05-07, 3.10 Å) | Bovine CD46 SCR1-2 | 98.4% / 97.7% |
| 2 | Porcine APN (Sus scrofa) | `5LDS` (2-mer, L=945, 2.00 Å) | 95.2% | `7VPP` (2021-10-17, 2.69 Å) | PDCoV Spike RBD | 99.7% / 95.9% |
| 3 | Bovine Bestrophin-2 (Bos taurus) | `6VX6` (5-mer, L=410, 3.00 Å) | 89.3% | `8ECY` (2022-09-02, 2.00 Å) | Bovine Glutamine synthetase | 100.0% / 100.0% |
| 4 | Rice SPS3 (Oryza sativa Japonica Group) | `9JQS` (2-mer, L=327, 1.99 Å) | 99.4% | `9KAG` (2024-10-28, 3.60 Å) | Rice Fibrillin-5 homolog | 99.4% / 99.7% |
| 5 | Durian DzTI-4 (Durio zibethinus) | `8WFO` (2-mer, L=194, 1.55 Å) | 97.9% | `8WK1` (2023-09-26, 2.00 Å) | Bovine cationic trypsin | 100.0% / 100.0% |

## 2. Test A — Oligomer-Seam Masking & PeSTo Seam Leakage

| Target | Buried Seam Caught | Seam Leaked to Outer | Monomer PeSTo (≥0.50) Seam FPs | Assembly PeSTo on Glue | Seam FPs Removed | Mapped Outer n |
|:-------|-------------------:|---------------------:|-------------------------------:|-----------------------:|-----------------:|---------------:|
| BVDV-1 E2 (`4ILD`) | 6/6 (100.0%) | 0 | 13 | 2 | 13 | 113 |
| Porcine APN (`5LDS`) | 15/15 (100.0%) | 0 | 0 | 0 | 0 | 281 |
| Bovine Bestrophin-2 (`6VX6`) | 103/103 (100.0%) | 0 | 119 | 0 | 119 | 36 |
| Rice SPS3 (`9JQS`) | 21/21 (100.0%) | 0 | 33 | 3 | 33 | 103 |
| Durian DzTI-4 (`8WFO`) | 10/10 (100.0%) | 0 | 2 | 5 | 2 | 60 |
| **Pooled** | **155/155 (100.0%)** | **0** | **167** | **10** | **167** | **593** |

## 3. Test B — Outer Interface Recovery (Pooled Top-10, Fisher & 1,000-Replicate Spatial Patch Permutation)

Spatial-patch permutation test: `1000` replicates (`seed=20261214`), contiguous `10.0 Å` Cα patches matching Top-10 call size per target.

| Method | Calls | P/R 4.5 Å | Enr 4.5 Å | Fisher p 4.5 Å | Patch p 4.5 Å | P/R 8.0 Å | Enr 8.0 Å | Fisher p 8.0 Å | Patch p 8.0 Å | Mean AUROC 4.5/8.0 | Method Status |
|:-------|------:|:----------|----------:|---------------:|--------------:|:----------|----------:|---------------:|--------------:|-------------------:|:--------------|
| `v4_atom_viral_patch` | 50 | 0.12 / 0.09 | 1.06 | 0.5073 | 0.6304 | 0.22 / 0.10 | 1.13 | 0.3711 | 0.6124 | 0.468 / 0.424 | **FAIL** |
| `v4_atom_pesto` | 50 | 0.22 / 0.16 | 1.95 | 0.0171 | 0.2068 | 0.30 / 0.13 | 1.55 | 0.0409 | 0.3437 | 0.490 / 0.475 | **PARTIAL** |

## 4. Per-Protein Outer-Surface AUROCs & Top-10 Breakdown

| Target | Outer n | Contacts 4.5/8.0 | `s_viral_patch` AUROC 4.5/8.0 | `s_viral_patch` Enr 8.0 | `p_pesto_assembly` AUROC 4.5/8.0 | `p_pesto_assembly` Enr 8.0 |
|:-------|--------:|-----------------:|------------------------------:|------------------------:|---------------------------------:|---------------------------:|
| BVDV-1 E2 (`4ILD`→`26NN`) | 113 | 19 / 31 | 0.562 / 0.471 | 0.73 | 0.608 / 0.569 | 1.09 |
| Porcine APN (`5LDS`→`7VPP`) | 281 | 13 / 21 | 0.548 / 0.516 | 1.34 | 0.313 / 0.354 | 0.00 |
| Bovine Bestrophin-2 (`6VX6`→`8ECY`) | 36 | 2 / 4 | 0.059 / 0.031 | 0.00 | 0.191 / 0.180 | 0.00 |
| Rice SPS3 (`9JQS`→`9KAG`) | 103 | 14 / 26 | 0.505 / 0.410 | 0.00 | 0.768 / 0.725 | 2.38 |
| Durian DzTI-4 (`8WFO`→`8WK1`) | 60 | 19 / 33 | 0.663 / 0.695 | 1.45 | 0.570 / 0.549 | 1.09 |
| **Mean / Pooled** | **593** | **67 / 115** | **0.468 / 0.424** | **1.13** | **0.490 / 0.475** | **1.55** |

## 5. Final Verdict: **PARTIAL**

### Step 1 Numerical Sanity Check (`2J2J`)
- Verified `Bio.Align.PairwiseAligner` gap-tolerant wrapper against `reports/benchmark_v4_testb/cav2_2j2j_v4_residues.csv` (`reports/benchmark_v4_1_unseen/sanity_2J2J.json`):
  - `rsa_monomer`: max `|diff| = 2.95e-08`, `rsa_assembly`: `2.92e-08`, `delta_rsa`: `3.86e-08`, `partner_cn8`: `0.0`
  - `z_esm`: `4.90e-07`, `z_mpnn_assembly`: `6.66e-16`, `s_viral`: `4.90e-07`, `s_viral_patch`: `1.39e-07`
  - `p_pesto_assembly`: `9.97e-17`, `p_pesto_monomer`: `1.11e-16`
  - `mechanism_label`: **100% exact match**

### Key Takeaways
1. **Test A passes completely (100%):** Across 5 unseen homo-oligomers (`2-mer` to `5-mer`), the structural assembly mask caught **155/155 (100.0%)** buried oligomer-seam residues, leaked **0** seam residues into outer calls, and removed **167/167** monomer-only PeSTo (`>= 0.50`) seam false positives (notably **119** on the `6VX6` Bestrophin-2 pentamer and **33** on `9JQS` Rice SPS3).
2. **Test B is `PARTIAL` — and the spatial-patch permutation test proved essential:**
   - `v4_atom_pesto` achieved pooled enrichment `1.95×` at `4.5 Å` (Fisher `p = 0.0171`) and `1.55×` at `8.0 Å` (Fisher `p = 0.0409`), clearing residue-level Fisher significance at both cutoffs, but did **not** clear the 1,000-replicate contiguous `10.0 Å` Cα spatial-patch null (`p_patch_4p5 = 0.2068`, `p_patch_8p0 = 0.3437`; null mean `7.25` and `12.34` TPs vs. observed `11` and `15`) or the mean per-protein AUROC bar (`0.490 / 0.475` vs. `> 0.60`; pooled AUROC `0.673 / 0.667`). It performed strongly on `9JQS→9KAG` (`AUROC 0.768/0.725`, `Enr8 2.38×`), modestly on `4ILD→26NN` (`AUROC 0.608/0.569`, `Enr4.5 1.78×`) and `8WFO→8WK1` (`AUROC 0.570/0.549`, `Enr4.5 1.26×`), and poorly on the two atypical outer interfaces (`5LDS→7VPP`, opportunistic viral RBD on a 900-aa host peptidase, `AUROC 0.313/0.354`; `6VX6→8ECY`, transmembrane channel pentamer with only `36` outer residues and `2/4` contacts, `AUROC 0.191/0.180`).
   - `v4_atom_viral_patch` (`z_esm + z_mpnn_assembly`, `10 Å` Cα outer mean) scored **FAIL** on these 5 unseen pairs (`Enr4.5 = 1.06×`, `p = 0.5073`, `p_patch = 0.6304`; `Enr8.0 = 1.13×`, `p = 0.3711`, `p_patch = 0.6124`; mean per-protein AUROC `0.468 / 0.424`), showing positive discrimination primarily on `8WFO→8WK1` (`AUROC 0.663/0.695`, `Enr8 1.45×`) and modest enrichment on `5LDS→7VPP` (`Enr4.5 2.16×`, `Enr8 1.34×`).


