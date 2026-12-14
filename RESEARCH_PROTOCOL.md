# Research Protocol — Functional→Clinical Transfer (v1.2, locked before Ensemble v4)

**Status:** **v1.2 accepted (Phase 0 complete, 2026-11-26).** Methodology freeze remains: no full ESM generation or v4 training until Phase gates allow.  
**Preserved:** All Ensemble v3 scripts, datasets, weights, and reports remain untouched as historical baselines.  
**License:** ClinMAVE academic use only.  
**Phase 0 cross-check:** `reports/PHASE0_CROSSCHECK.md`

---

## 0. Objectives (locked)

### Primary
Learn **phenotype-aware protein mutation effects** from experimental MAVE data, then **transfer** those representations to **clinical pathogenicity** prediction on **variants/genes in unseen protein homology clusters** (Hard Transfer).

### Secondary
Continue ClinVar-based modeling and **compare** to AlphaMissense, without optimizing solely to beat AM’s ClinVar AUC.

### Non-goals (early phases)
- Claiming overall AM defeat on ClinVar AUC
- Using AlphaMissense scores as training features
- Automatic “prefer LoF” conflict resolution
- GNN-first redesign before assay harmonization
- Claiming clinical diagnostic readiness without wet-lab or prospective validation

---

## 1. Corrections from the audit

### 1.1 Corrected ClinMAVE–ClinVar concordance (replaces “0.901”)

**Problem (confirmed):** Prior overlap analysis preferred LoF when assays disagreed, inflating concordance.

**Recomputed on the same pilot files** (`TP53`, `LDLR`, `PTEN`, `MSH2`), missense only.  
Artifact: `reports/clinmave_clinvar_concordance_corrected.csv`

| Policy | Overlap n | Concordance AUC vs ClinVar label | AlphaMissense AUC (same rows) |
|--------|-----------|----------------------------------|-------------------------------|
| **A — Exclude conflicts (PRIMARY clean)** | 1,073 | **0.895** | 0.961 |
| B — Majority vote | 1,090 | 0.887 | 0.961 |
| C — Continuous score (all keys) | 1,178 | 0.913 | 0.963 |
| C — Continuous score (exclude conflicts) | 1,073 | **0.931** | 0.961 |
| D — OLD biased prefer-LoF (historical) | 1,173 | 0.904 | 0.963 |

**Locked interpretation:**
- Quote **Policy A (0.895)** as the primary binary concordance figure, not 0.901/0.904.
- Continuous score concordance is promising but uses within-dataset z-scoring heuristics; treat as **secondary** until assay metadata is fully curated.
- AlphaMissense remains stronger on this clinical overlap (~0.96).
- **1,671 / 31,768** unique AA keys still have conflicting functional classes in the pilot — must be handled explicitly in all future runs.
- **ACMG PS3/BS3 circularity disclosure (v1.2):** Hard gene-family holdout prevents **direct MAVE training-data overlap** with test genes. However, ClinVar test labels may still incorporate independent experimental functional evidence through **ACMG/AMP PS3/BS3** criteria (especially for expert-panel genes such as `TP53`, `PTEN`, `MSH2`, and `BRCA1`). This provenance must be audited and reported, and a secondary evaluation slice excluding variants whose clinical assertions explicitly rely on PS3/BS3 must be reported where source records allow (§6.1).

**Conflict handling (locked):**
1. **Primary benchmark:** exclude conflicting keys.  
2. **Retain assay-level rows** in the training store (do not destroy repeats).  
3. **Secondary experiments:** majority vote; continuous normalized scores.  
4. **Never** auto-prioritize LoF.

**GoF (locked):** separate class / auxiliary head — **not** merged into LoF, and **not** inferred solely from a positive normalized continuous score (§3.4).

---

### 1.2 Why 721 vs 821 ClinMAVE genes?

| Source | Count |
|--------|-------|
| `/api/stat/homestat` → `geneCount` | **821** |
| `/api/fetch/table/genesummary` → `totalRows` | **821** |
| Unique `geneName` returned by paging `page`+`size=100` | **721** |

**Conclusion (confirmed):** The public genesummary pagination is **incomplete** relative to the claimed 821 (100 genes not returned across pages; 0 duplicate names). This is an **API/catalog gap**, not proof those genes lack data.

**Additional observation:** `download?geneName=BRCA1|CDH1|PAH` **accepts tasks** even when the gene is absent from the 721-name list — download-by-name may still work. Dataset table endpoint appears separately paginated (only 20 rows without paging params).

**Protocol requirement before scale-up:**
1. Build a gene inventory from **paginated dataset table** + homestat.  
2. For each candidate gene, verify download file non-empty.  
3. Maintain `data/clinmave/gene_inventory.csv` with: `in_summary` (y/n), `download_ok` (y/n), `n_variants`, `n_datasets`, `n_syn`, `n_non`.  
4. Do not assume 721 is the full universe.

---

### 1.3 Why 37 vs 42 ClinVar genes?

| Filter | Genes |
|--------|------:|
| Genes in `data/variants.csv` | **42** |
| Both pathogenic & benign labels present | 42 |
| `n ≥ 30` and both labels (full ClinVar table) | **38** |
| Rows in `reports/v3_per_gene.csv` (AM-finite subset + `n≥30` + both labels) | **37** |

Genes below `n≥30` on the full table: `CHEK2` (17), `MUTYH` (12), `NF2` (8), `RAD51D` (13).

**Conclusion (confirmed):**  
- **42** = dataset gene count.  
- **37** = genes kept in the **AlphaMissense-comparable per-gene report** after requiring finite AM scores, both classes, and `n≥30`.  
These are not contradictory; they are different filters. Future papers/tables must state the filter explicitly.

---

## 2. Data layers (what we store)

### Layer F — Functional (ClinMAVE / MAVE) *(v1.2)*
- **Grain:** assay-level variant record (`dataset_id` + canonical primary variant key §3.2).
- **Targets:**
  - Primary: **phenotype-specific anchored continuous score** $\Delta f$ (within-dataset; $0 \approx \text{WT/synonymous}$, $-1 \approx \text{nonsense/null}$).
  - Auxiliary: `{LoF, GoF, Normal}` multiclass head — where `GoF` labels are assigned **only** from validated assay-specific GoF annotations, never auto-inferred from $\Delta f > 0$.
- **Required metadata:** `dataset_id`, `technique`, normalized `assay_phenotype` bucket (`stability/abundance`, `catalytic/activity`, `binding/interaction`, `organismal/growth`, `other`), `publication`, raw `score`, `classification`, `norm_tier` (1/2/3), and `qc_pass` (bool).
- **Conflict interpretation:** Disagreement across different `assay_phenotype` buckets (e.g., Normal in abundance vs. LoF in catalytic activity) reflects distinct biological mechanisms and is modeled via phenotype-specific output heads (§5), not collapsed as noise.

### Layer C — Clinical (ClinVar) *(v1.2)*
- **Legacy slice (frozen comparability):** `data/variants.csv` (42 genes; `n=8,033` AM-comparable in `data/variants_esm_aligned.csv`).
- **Expanded transfer cohort (required before Phase 4):** Direct pull from NCBI ClinVar (`variant_summary.txt.gz` + XML/ClinGen VCEP provenance where available), filtered to single-nucleotide missense variants with unambiguous Pathogenic/Likely Pathogenic (`1`) vs. Benign/Likely Benign (`0`) labels, targeting **$\ge 200$ unique genes** spanning diverse homology clusters.
- **Required provenance columns:** `review_status`, `review_stars`, `assertion_criteria`, `last_evaluated_date`, `condition`, `submitter_count`, `ps3_bs3_flag` (`confirmed_used` / `confirmed_absent` / `unknown` from ClinGen/ClinVar evidence records where parseable).
- **Rule:** Never train the functional foundation on Layer C labels in the primary transfer experiment.

### Layer S — Sequence/structure features
- Canonical UniProt sequence with immutable `seq_sha256` digest.
- Optional non-clinical structure/conservation features (e.g., AlphaFold DB geometry: pLDDT, RSA, contact count; PhyloP/PhastCons) only when ref-AA alignment against canonical UniProt passes 100%.
- ESM-2 650M features: WT-marginal and/or masked-marginal log-probs and explicitly separated embeddings (`wt_embed` vs. `masked_site_embed`) — **after** Phase 2 micro-benchmark.

---

## 3. Normalization & identity rules (locked, v1.2)

1. **Missense definition:** `Molecular consequence == Missense` and parsed `ref/pos/alt` with `ref != alt` and `alt != *`.
2. **Primary database variant key (v1.2):**
   - **Canonical primary key (deduplication, joins, ESM caching):**
     `(uniprot_accession, seq_sha256, aa_pos, ref_aa, alt_aa)`
   - **Retained secondary metadata fields:** `gene_symbol`, `transcript_accession_version` (e.g., `NM_000546.6`), `genomic_coords` (GRCh38 `chr:pos:ref:alt`), and human-readable label `GENE:REFPOSALT` (display/reporting only — never used as a join or cache key).
3. **Transcript-to-UniProt validation:** ClinMAVE identifiers use transcript HGVS (`NM_...`). Every mapped variant must pass exact `ref_aa == canonical_uniprot_seq[aa_pos - 1]` verification. Failures are logged and excluded from Layer S joins (retained only in raw assay tables).
4. **Score orientation, QC gating, and normalization ($\Delta f$, v1.2):**
   - **Step 1 — Orient raw assay scores FIRST (no post-hoc double flipping):**
     - Define reference anchors:
       - **Tier 1 (preferred):** $\ge 10$ synonymous controls ($S_{\text{syn}}$) and $\ge 10$ nonsense controls ($S_{\text{non}}$).
       - **Tier 2 (fallback):** absent Tier 1 controls, $\ge 10$ `Normal` and $\ge 10$ `LoF` variants ($S_{\text{syn}} \leftarrow S_{\text{normal}}$, $S_{\text{non}} \leftarrow S_{\text{LoF}}$).
       - **Tier 3 (ranking-only):** lacks both control sets; excluded from regression targets (usable only in within-assay ranking loss if direction is explicitly documented in assay metadata).
     - Compute raw medians $m_{\text{syn}} = \text{median}(S_{\text{syn}})$ and $m_{\text{non}} = \text{median}(S_{\text{non}})$.
     - If $m_{\text{syn}} < m_{\text{non}}$, multiply **all raw scores in that dataset by $-1$**: $s'_i = -s_i$; otherwise $s'_i = s_i$. Recompute $m'_{\text{syn}} > m'_{\text{non}}$.
   - **Step 2 — Mandatory Control-Separation QC Rejection Rule:**
     - Compute non-parametric separation between oriented controls:
       1. Mann-Whitney AUROC separating $S'_{\text{syn}}$ from $S'_{\text{non}}$: must satisfy **$\text{AUROC}_{\text{ctrl}} \ge 0.80$**.
       2. Robust signal-to-noise ratio:
          $$\text{SNR}_{\text{ctrl}} = \frac{m'_{\text{syn}} - m'_{\text{non}}}{\max(\text{MAD}(S'_{\text{syn}}),\, \text{MAD}(S'_{\text{non}}),\, 10^{-6})} \ge 2.0$$
     - Assays failing either QC check are flagged `qc_pass = False` and **excluded from primary regression training** (logged in `reports/mave_qc_audit.csv`).
   - **Step 3 — Compute anchored score (do NOT flip sign again):**
     $$\Delta f_i = \frac{s'_i - m'_{\text{syn}}}{m'_{\text{syn}} - m'_{\text{non}}}$$
     By construction, synonymous/WT $\approx 0$, nonsense/LoF $\approx -1$, and values $> 0$ exceed the WT median.
   - **Step 4 — Clipping & GoF biological boundary:**
     - Winsorize extreme outliers to $[-3.0, +3.0]$.
     - **Biological rule:** $\Delta f > 0$ means "above WT baseline on that specific assay" (e.g., hyper-stabilized protein in an abundance assay), **not** automatically Gain-of-Function. GoF classification remains strictly tied to validated assay-specific GoF annotations.
5. **Conflicts:** A canonical variant key is flagged as conflicting if assay-level classes include both `{Normal}` and `{LoF|GoF}`, or both `{LoF}` and `{GoF}`. Record separately whether conflicts occur **within the same `assay_phenotype`** (technical disagreement) vs. **across different `assay_phenotype` buckets** (mechanistic divergence).

---

## 4. Split design (leakage-safe, v1.2)

Three nested independence axes. **Primary transfer eval enforces all three.**

### 4.1 Assay / dataset split (functional CV)
- Group by `dataset_id` (and study/publication ID when available) so repeated measurements from the same study never leak across folds.

### 4.2 Variant-key split (secondary)
- Group by canonical primary variant key `(uniprot_accession, seq_sha256, aa_pos, ref_aa, alt_aa)` for analyses pooling assays.

### 4.3 Sequence-homology clustering & stratified group splits (v1.2 — critical)
Manual pathway buckets are retired. Full-length clustering is explicitly parameterized and audited:

1. **Exact clustering specification:**
   - Tool: **MMseqs2** (record exact binary version via `mmseqs version` in split metadata).
   - Command flags (locked):
     ```bash
     mmseqs easy-cluster uniprot_all.fasta cluster_out tmp \
       --min-seq-id 0.30 \
       -c 0.80 \
       --cov-mode 0 \
       --cluster-mode 1
     ```
   - `--cov-mode 0` enforces bidirectional $\ge 80\%$ coverage of **both** query and target sequences.
   - `--cluster-mode 1` enforces **connected-component clustering** (not greedy representative set-cover), preventing cross-cluster pairs from exceeding the 30% identity / 80% coverage threshold.
2. **Domain-level homology & cross-fold leakage audit (required deliverable):**
   - Run an all-vs-all local alignment (`mmseqs search --cov-mode 2 -c 0.50` or Pfam/InterPro domain overlap check) across final folds and write `reports/splits/cross_fold_homology_audit.csv` listing:
     - Top closest cross-fold sequence pairs (identity, alignment length, coverage).
     - Max cluster size (checking for connected-component chaining).
     - Shared Pfam/conserved functional domains across train/test folds (flagged for sensitivity analysis).
3. **Primary benchmark — Hard Transfer (Zero-Shot Homology Cluster Holdout):**
   - If `homology_cluster_id` $K$ is assigned to a clinical test fold, **no gene in cluster $K$** may appear in either **Layer F (MAVE) training** or **Layer C (ClinVar) adapter training**.
   - Prevents direct MAVE training-data overlap with test genes (while auditing residual ClinVar PS3/BS3 label provenance per §1.1 and §6.1).
4. **Secondary benchmark — Soft Transfer (Clinical Calibration):**
   - Cluster $K$ is excluded from Layer C training, but Layer F (MAVE) data for genes in $K$ is permitted during functional pretraining.
   - Reported strictly as **assay-to-clinic calibration**, never unseen-gene generalization.
5. **Stratified group fold assignment (v1.2):**
   - Replace ordinary `GroupKFold` with **`StratifiedGroupKFold(n_splits=5)`** (or constrained integer-programming group balancing if class ratios deviate $> 5\%$ across folds) grouped by `homology_cluster_id`.
   - **Mandatory fold verification:** Assert every test fold contains both pathogenic and benign classes, non-trivial cluster counts, and balanced positive prevalence. Freeze assignments in `reports/splits/homology_folds_v1.2.csv` before any Phase 3–4 training.

### 4.4 What is forbidden
- Random row splits on ClinMAVE without dataset/key/cluster grouping.
- Training the clinical head (or Hard-Transfer functional trunk) on any gene in a held-out clinical test homology cluster.
- Using test-assay labels to fit any calibration parameters in assay-blind evaluation.
- Using AlphaMissense (or other end-to-end clinical predictors) as features.
- Tuning thresholds, signs, or ensemble weights on the frozen clinical test cohort.

---

## 5. Leakage-safe architecture (v1.2 — phenotype-conditioned, proposed for v4)

To resolve the contradiction between assay-specific biology (e.g., abundance vs. catalytic activity) and a single universal scalar, the functional model uses a **shared biological encoder** feeding **assay-phenotype-specific functional heads**:

```text
   Layer S: Sequence / ESM / Non-clinical Structure & Conservation
                               │
                               ▼
         ┌──────────────────────────────────────────┐
         │   Shared Biological Encoder Trunk        │  ◄── NO dataset_id input
         │   outputs: latent representation z       │
         └─────────────────────┬────────────────────┘
                               │
                               ▼
         ┌──────────────────────────────────────────┐
         │  Phenotype-Conditioned Functional Heads  │  ◄── Masked multi-task loss
         │  • Δf_abundance   (stability/VAMP-seq)   │      only matching phenotype
         │  • Δf_activity    (catalytic/enzymatic)  │      head updated per row
         │  • Δf_binding     (PPI / ligand binding) │
         │  • Δf_growth      (organismal / fitness) │
         │  • Δf_other       (fallback / sparse)    │
         │  • Aux logits: {LoF, GoF*, Normal}       │  (*validated GoF only)
         └──────────┬───────────────────────┬───────┘
                    │                       │
    [Phase 3 Eval]  ▼                       ▼   [Phase 4 Clinical Transfer]
   ┌─────────────────────────┐     ┌────────────────────────────────────────┐
   │ Mode A (PRIMARY):       │     │ Clinical Adapter (ClinVar train only)  │
   │   Assay-Blind Eval      │     │ Inputs: [z, Δf_vec (all 5 heads),      │
   │   Select head matching  │     │          |Δf_vec|, p(LoF), p(GoF),     │
   │   test assay_phenotype  │     │          raw Layer S skip features]    │
   │   (zero test labels)    │     │ Outputs: calibrated P(Pathogenic)      │
   │                         │     └───────────────────┬────────────────────┘
   │ Mode B (SECONDARY):     │                         ▼
   │   Assay-Calibrated      │           Hard-Holdout ClinVar Test Clusters
   │   Affine fit ONLY on    │           (vs Matched No-MAVE Control & AM)
   │   explicit independent  │
   │   reference controls    │
   └─────────────────────────┘
```

**Training & inference rules (v1.2)**
1. **Functional stage (Layer F only, `qc_pass == True`):**
   - **Phenotype head activation rule:** In Phase 3 (20–50 genes), a dedicated phenotype head is active only if its bucket spans **$\ge 3$ independent homology clusters** in the training fold; sparser buckets route into `Δf_other` until scale-up.
   - **Loss (primary — no per-assay affine distortion by default):**
     $$\mathcal{L}_{\text{func}} = \lambda_{\text{reg}}\,\text{Huber}(\widehat{\Delta f}_{p(i)}, \Delta f_i) + \lambda_{\text{rank}}\,\mathcal{L}_{\text{pairwise\_rank}}(\widehat{\Delta f}_{p(i)}, \Delta f_i \mid \text{dataset\_id}) + \lambda_{\text{aux}}\,\text{CE}_{\text{class}}$$
     where $p(i)$ is the biological `assay_phenotype` of row $i$.
   - **Affine calibration ablation (Phase 3 diagnostic only):** Because $\Delta f$ is already control-anchored (§3.4), per-assay affine parameters $(a_d, b_d)$ are **disabled by default** so they cannot undermine the universal scale. Test adding a discardable $(a_d, b_d)$ head only as a controlled ablation; keep it only if it improves **assay-blind** unseen-cluster Spearman without hurting calibration.
2. **Unseen-assay evaluation modes (strictly separated):**
   - **Mode A — Assay-Blind (PRIMARY):** Predict using the head matching the test assay's documented `assay_phenotype` with **zero access to test assay IDs or test labels**.
   - **Mode B — Assay-Calibrated (SECONDARY, optional):** Allowed only when a new assay supplies an independent held-out control set (synonymous/nonsense reference panel) for explicit, documented post-hoc linear alignment.
3. **Clinical adapter stage (Layer C train clusters only):**
   - Freeze (or low-LR fine-tune) the shared encoder + phenotype heads.
   - Feed the full multi-phenotype vector (`Δf_vec`, `|Δf_vec|`), latent `z`, and auxiliary probabilities (plus optional Layer S skip features) into the clinical adapter so the adapter can learn that loss of *either* abundance *or* catalytic activity—or extreme positive deviation—can cause disease.
4. **Matched No-MAVE Control specification (`Baseline 0`, v1.2 — mandatory):**
   To ensure Phase 4 measures **experimental MAVE pretraining** rather than model capacity or tuning advantages, `Baseline 0` must match the MAVE-transfer pipeline on all five axes:
   - **Identical inputs:** exact same Layer S raw sequence, ESM, and non-clinical structural/conservation features.
   - **Comparable capacity:** equivalent encoder + head parameter budget and regularization family (e.g., identical MLP width/depth/dropout or identical GBM/ridge stack), initialized from scratch with zero Layer F weights.
   - **Zero MAVE exposure:** no MAVE measurements, MAVE-derived features, or MAVE-selected hyperparameters.
   - **Identical clinical splits:** exact same Layer C training and validation homology clusters (`homology_folds_v1.2.csv`).
   - **Identical tuning budget:** exact same inner cluster-CV hyperparameter search space and trial count.

**Ensemble v3** remains a separate ClinVar-supervised baseline (secondary objective), not the transfer backbone.

---

## 6. Locked evaluation benchmark (v1.2)

### 6.1 Mutually exclusive ClinVar cohorts & PS3/BS3 audit slice (v1.2)
Assign every clean ClinVar variant (`label ∈ {0, 1}`) to **exactly one** mutually exclusive primary cohort using strict top-down priority:

| Priority | Cohort ID | Mutually Exclusive Rule |
|---------:|-----------|-------------------------|
| 1 | `C_expert` | `review_status` contains `reviewed by expert panel` or `practice guideline` |
| 2 | `C_multi` | Not in `C_expert`, AND `criteria provided, multiple submitters, no conflicts` |
| 3 | `C_single` | Not in `C_expert`/`C_multi`, AND `criteria provided, single submitter` |
| — | `C_all_clean` | Union of clean binary variants (`label ∈ {0, 1}`) for historical comparability only |
| — | `C_no_ps3_bs3` | **Secondary provenance-audited slice:** variants within `C_expert + C_multi` whose clinical assertions do **not** cite ACMG PS3/BS3 functional evidence (where ascertainable from ClinGen/ClinVar source records); variants with unknown provenance reported separately |

### 6.2 Metrics (locked, v1.2)
**Primary clinical metrics**
- AUROC and **AUPRC reported alongside positive-class prevalence ($\pi_+$)** (since AUPRC baseline equals $\pi_+$).
- **Number of independent homology clusters ($N_{\text{clusters}}$)** and unique genes ($N_{\text{genes}}$) reported alongside every metric table.
- **Paired homology-cluster bootstrap** ($B = 2{,}000$ resamples drawing identical clusters for both compared models) for 95% CIs and $P_{\text{boot}}$ on $\Delta \text{AUROC}$ and $\Delta \text{AUPRC}$.
- Calibration (ECE) on clinical adapter outputs.

**Secondary**
- Operating points at high specificity (FPR 5%, 1%) — **not** Acc@0.5 vs. AM.
- Per-gene AUROC only with `n≥30`, both classes, and bootstrap; apply Benjamini–Hochberg FDR when testing multiple genes.

**Functional metrics**
- Within-assay Spearman ($\rho$) and Pearson ($r$) of assay-blind $\widehat{\Delta f}_{p(i)}$ vs. anchored MAVE $\Delta f$ (dataset- and homology-cluster OOF), reported overall and stratified by `assay_phenotype`.
- Macro-F1 / AUROC for LoF vs. Normal; validated GoF reported separately.

### 6.3 Baselines (locked, v1.2)
0. **Matched No-MAVE Control (`M_0`, MANDATORY):** Identical Layer S features, comparable capacity, identical clinical splits, and identical HP tuning budget trained solely on Layer C train clusters (§5.4).
1. **ESM-650M Zero-Shot LLR (`M_zs`):** Unsupervised log-likelihood ratio with **pre-registered sign** (§7 Phase 2.3) — zero clinical and zero MAVE training.
2. **Ensemble v3 OOF (Legacy):** Archived ClinVar-supervised baseline in `reports/v3_oof_predictions.csv` (comparable only on legacy 42-gene slice).
3. **AlphaMissense (Reference Ceiling):** External benchmark only; never used in training or feature selection.
4. **Oracle Assay Score:** Within-assay $\Delta f$ itself (functional upper bound only).

### 6.4 Frozen comparison sets
Until an explicit protocol amendment:
- **Legacy AM comparison set:** keys with finite `alphamissense` in `data/variants_esm_aligned.csv` (**n=8,033**, 42 genes).
- **Expanded Hard-Transfer set (Phase 4 primary):** NCBI ClinVar pull ($\ge 200$ genes) with cluster splits saved in `reports/splits/homology_folds_v1.2.csv`.

### 6.5 Internal Research Go/No-Go Decision Rules (locked, v1.2)

*(Note: These thresholds are internal compute-budgeting decision rules for this project, not claimed as established field standards.)* Compute scaling stops automatically if a gate fails. Report **$N_{\text{clusters}}$**, **$N_{\text{genes}}$**, and **positive-class prevalence $\pi_+$** alongside every gate check.

#### Gate A — Phase 3 → Phase 4 (Functional Generalization Gate)
Evaluated on 20–50 pilot genes (`n ≥ 50` variants per gene) under **Hard homology-cluster CV** using **Mode A (assay-blind)** predictions:
1. **Mean rank gain over zero-shot ESM:**
   $$\overline{\Delta \rho} = \frac{1}{|G_{\text{eval}}|}\sum_{g \in G_{\text{eval}}} \left(\rho_{\text{func}}(g) - \rho_{\text{ESM-ZS}}(g)\right) \ge +0.030$$
2. **Consistency across unseen genes:**
   $$\frac{1}{|G_{\text{eval}}|}\sum_{g \in G_{\text{eval}}} \mathbb{I}\!\left[\rho_{\text{func}}(g) > \rho_{\text{ESM-ZS}}(g)\right] \ge 0.60$$
3. **Uncertainty check (paired cluster bootstrap over homology clusters):** 95% CI lower bound of $\overline{\Delta \rho} > 0.000$.

*If Gate A fails:* Do **not** scale to Phase 5. Diagnose feature bottleneck (e.g., add AF geometry / PhyloP conservation), QC thresholds, or phenotype bucketing before adding genes.

#### Gate B — Phase 4 → Phase 5 (Hard Clinical Transfer Gate)
Evaluated on the **expanded NCBI ClinVar cohort** (`C_expert + C_multi` primary slice; also audited on `C_no_ps3_bs3`) under **Hard homology-cluster holdout**, comparing **MAVE-Transfer (`M_tx`)** against **Matched No-MAVE (`M_0`)** and **Zero-Shot ESM (`M_zs`)** using **paired homology-cluster bootstrap** ($B = 2{,}000$, identical sampled clusters per pair):
1. **Positive transfer lift over Matched No-MAVE:**
   $$\Delta \text{AUROC}_{\text{tx}-0} = \text{AUROC}(M_{\text{tx}}) - \text{AUROC}(M_0) \ge +0.010$$
   $$\Delta \text{AUPRC}_{\text{tx}-0} = \text{AUPRC}(M_{\text{tx}}) - \text{AUPRC}(M_0) > 0.000 \quad (\text{reported with } \pi_+)$$
2. **Paired cluster bootstrap significance:**
   $$P_{\text{boot}}^{\text{paired}}\!\left(\text{AUROC}(M_{\text{tx}}) > \text{AUROC}(M_0)\right) \ge 0.95$$
3. **No degradation vs. zero-shot ESM or calibration:**
   - $P_{\text{boot}}^{\text{paired}}\!\left(\text{AUROC}(M_{\text{tx}}) > \text{AUROC}(M_{\text{zs}})\right) \ge 0.95$
   - $\text{ECE}(M_{\text{tx}}) \le \text{ECE}(M_0) + 0.015$

*If Gate B fails:* Conclude cleanly as a negative/diagnostic finding rather than spending days caching ESM over 700+ genes.

---

## 7. Phased compute plan (no full ESM yet)

### Phase 0 — Inventory & protocol acceptance *(COMPLETE)*
- Correct concordance (**done** → `reports/clinmave_clinvar_concordance_corrected.csv`)
- Gene count explanations (**done** in this document)
- Protocol v1.2 locked + third-party briefing cross-check (**done** → `reports/PHASE0_CROSSCHECK.md`)

### Phase 1 — ClinMAVE inventory + Expanded ClinVar + Homology Clustering (no large ESM) *(COMPLETE — see `reports/PHASE1_SUMMARY.md`)*
- Paginate ClinMAVE **dataset** API fully; build `data/clinmave/gene_inventory.csv`; spot-check downloads for summary-missing genes (`BRCA1`, `CDH1`, `PAH`, …) and verify Phase 2 candidate genes have sufficient QC-passing MAVE rows. **Done** (BRCA1+PTEN OK for Phase 2; some timeouts).
- Pull and filter expanded NCBI ClinVar missense table ($\ge 200$ genes) with full provenance columns (§2) and mutually exclusive cohorts (§6.1). **Done** (16,173 genes; `ps3_bs3_flag=unknown` pending XML pass).
- Run MMseqs2 connected-component clustering (`--min-seq-id 0.30 -c 0.80 --cov-mode 0 --cluster-mode 1`), generate `reports/splits/cross_fold_homology_audit.csv`, and freeze `StratifiedGroupKFold` splits in `reports/splits/homology_folds_v1.2.csv`. **Done with documented Windows workaround:** search + Union-Find (native `--cluster-mode 1` unsupported on this win64 linclust path); 0 clusters spanning folds.

### Phase 2 — ESM-2 650M Micro-Benchmark, Windowing & Caching Spec (RTX 5060, 8 GB VRAM, v1.2) *(COMPLETE — see `reports/PHASE2_SUMMARY.md`)*

#### 2.1 Micro-benchmark scope & prerequisites
- **Scope:** Treat this 2-gene run strictly as a **compute, memory, numerical-precision, and caching pilot** — **not** proof of general biological superiority of M2 over M1.
- **Test genes (2):** One standard-length gene (`PTEN`, 403 aa) and one long gene exceeding context (`BRCA1`, 1,863 aa), capped at **$\le 2{,}000$ unique residue positions** total.
- **Prerequisite check (Phase 1 output):** Confirm both `PTEN` and `BRCA1` have verified downloadable, QC-passing MAVE assays in `data/clinmave/` before using them for any pilot correlation check; if either lacks clean MAVE data, substitute the nearest length-matched QC-passing gene from `gene_inventory.csv`.
- **Precision & FP32 parity check (v1.2):**
  - Load `facebook/esm2_t33_650M_UR50D` in `torch.bfloat16` (and test `torch.float16`), `torch.inference_mode()`.
  - On a fixed subset of **50 mutations** (25 `PTEN`, 25 `BRCA1`), compare `bf16` and `fp16` LLR outputs against an **`fp32` reference** (CPU or GPU). Record `max_abs_diff`, `mean_abs_diff`, and Spearman rank correlation vs. `fp32` (require $\rho \ge 0.999$ and `mean_abs_diff < 0.02` before locking lower precision).
- **Telemetry required in `reports/esm_microbench_rtx5060.csv`:**
  - `peak_allocated_vram_mb` AND `peak_reserved_vram_mb` (`torch.cuda.max_memory_allocated` & `max_memory_reserved`)
  - Wall time per residue (`ms/site`) AND wall time per full protein (`s/protein`)
  - On-disk cache footprint (`KB/protein`)

#### 2.2 Long-protein centered windowing rule (locked before any caching)
ESM-2 has a 1,024-token context (`<cls>` + 1,022 residues + `<eos>`), with $O(L^2)$ attention memory.
- **If protein length $L \le 1{,}022$:** Run full-length sequence with no cropping.
- **If $L > 1{,}022$:** For target 1-indexed residue position $p$:
  $$\text{start} = \max\!\left(1,\; \min(p - 511,\; L - 1021)\right), \quad \text{end} = \text{start} + 1021$$
  Slice `seq[start-1 : end]` (length 1,022) and map target index to $p' = p - \text{start} + 1$ (accounting for `<cls>` at index 0).
- **Tile optimization for WT-marginal on $L > 1{,}022$:** Overlapping 1,022-aa tiles with stride 512, taking logits/embeddings from the central 512 residues of each interior tile (3–4 forward passes for `BRCA1`).

#### 2.3 Pre-registered LLR sign & three feature modes
- **Pre-registered LLR direction (locked — NEVER flipped post-hoc):**
  $$\text{LLR}(a_{\text{mut}}, a_{\text{wt}}) = \log P(a_{\text{mut}}) - \log P(a_{\text{wt}})$$
  More negative LLR indicates a less probable (more deleterious) substitution.
  - Against functional $\Delta f$ (WT $\approx 0$, LoF $\approx -1$): correlate $+\text{LLR}$ with $\Delta f$ (expected positive Spearman).
  - Against clinical pathogenicity $y \in \{0=\text{benign}, 1=\text{pathogenic}\}$: score $-\text{LLR}$ for AUROC/AUPRC (higher $-\text{LLR} \to$ more pathogenic).

| Mode | Forward Passes per Protein | Exact Outputs Computed (v1.2 naming) |
|------|----------------------------|--------------------------------------|
| **M1 — WT-marginal LLR + WT embed** | 1 pass (or 3–4 tiles if $L>1022$) | Unmasked WT 20-AA log-probs `wt_aa_logprobs (L, 20)` + unmasked layer-33 **`wt_embed (L, 1280)`** |
| **M2 — Masked-marginal LLR + Masked contextual embed** | $N_{\text{sites}}$ passes (batched masked copies) | Masked-site 20-AA log-probs `masked_aa_logprobs (L, 20)` + masked-input layer-33 **`masked_site_embed (L, 1280)`** (distinct from `wt_embed`) |
| **M3 — Mutant delta embedding (tiny check)** | 1 pass per **variant** (500-variant subset only) | $h(x_{\text{mut}}) - h(x_{\text{WT}})$ at mutated site |

- **Decision rule after Phase 2:**
  - Phase 2 establishes compute feasibility and `bf16`/`fp16` parity.
  - If M2 is affordable within the laptop compute budget, verify whether **M2 beats M1 across $\ge 10$ independent Phase 3 pilot assays** (not just 2 genes) before locking M2 for Phase 5 scale-up; if M2 exceeds budget or fails to beat M1 across pilot assays, lock **M1 (`wt_aa_logprobs` + `wt_embed`)**.

#### 2.4 On-disk cache layout (idempotent, resumable, v1.2)
- One compressed file per canonical UniProt sequence: `data/cache/esm650m_v1.2/<uniprot_accession>_<seq_sha256[:12]>.npz` (isoform changes automatically yield distinct cache keys and never silently collide).
- Explicitly separated arrays (all `float16` after FP32 parity passes):
  - `wt_aa_logprobs`: `(L, 20)` — unmasked WT-marginal log-probs for all 20 AAs.
  - `wt_embed`: `(L, 1280)` — unmasked wild-type layer-33 representation.
  - `masked_aa_logprobs`: `(L, 20)` — optional (only if M2 computed).
  - `masked_site_embed`: `(L, 1280)` — optional (only if M2 computed; never stored under `wt_embed`).
  - `cache_meta`: JSON string with `model_id`, `precision`, `window_len=1022`, `seq_sha256`, and `esm_pkg_version`.

### Phase 3 — Functional pilot (20–50 genes, phenotype-conditioned) *(COMPLETE — Gate A FAIL — see `reports/PHASE3_SUMMARY.md`)*
- Anchored $\Delta f$ (`qc_pass == True` only) + within-assay pairwise ranking loss + aux `{LoF, GoF*, Normal}` classes. **Done** (25 genes, 83/111 datasets `qc_pass`).
- Dataset- and 30%-homology-cluster CV (`Mode A: assay-blind` primary). **Done.**
- Run controlled ablations: M1 vs. M2 across $\ge 10$ assays; affine head off (default) vs. on. **Done** (M2 > M1 on 7/10 assays, mean Δρ≈0.006).
- No clinical-label training in this phase.
- **Stop check:** Must pass **Gate A (§6.5)** before proceeding to Phase 4. **FAIL** (M1 mean Δρ=−0.052, frac=0.28, CI lo<0). Do **not** scale to Phase 5; diagnose before Phase 4.

### Phase 4 — Transfer experiment (core thesis)
- Hard homology-cluster clinical adapter vs. **Matched No-MAVE Control (`M_0`)**, **Zero-Shot ESM (`M_zs`)**, and **AlphaMissense**.
- Report separately on mutually exclusive `C_expert`, `C_multi`, `C_single`, `C_all_clean`, and provenance-audited `C_no_ps3_bs3` (and report Soft Transfer separately as calibration).
- **Stop check:** Must pass **Gate B (§6.5)** before scaling to Phase 5.

### Phase 5 — Scale (only if Phase 4 passes Gate B)
- Expand genes; keep site-level ESM cache keyed by `(uniprot_accession, seq_sha256, aa_pos)`.
- Prefer site-level LLR/profile features over mutant-specific embeddings for millions of variants.

---

## 8. Reporting rules (anti-hype, v1.2)

1. Always state **policy** (A/B/C) for MAVE label aggregation and `qc_pass` exclusion counts.
2. Always state mutually exclusive **ClinVar cohort** (`C_expert` / `C_multi` / `C_single` / `C_no_ps3_bs3`), **$N_{\text{clusters}}$**, **$N_{\text{genes}}$**, and **positive prevalence $\pi_+$** alongside AUPRC.
3. Do not lead with Acc@0.5 vs. AlphaMissense.
4. Do not call per-gene edges “wins” without cluster-bootstrap uncertainty and FDR correction.
5. Distinguish **functional performance (assay-blind vs. calibrated)**, **clinical transfer (Hard vs. Soft)**, and **ClinVar-supervised baselines**.
6. Ensemble v3 numbers remain valid **only** as ClinVar-supervised baselines under their original protocol.
7. Always report **Matched No-MAVE Control (`Baseline 0`)** alongside any MAVE-transfer model using **paired homology-cluster bootstrap**.
8. Never claim Hard Transfer eliminates ACMG PS3/BS3 circularity in ClinVar test labels; disclose test-label functional provenance and report `C_no_ps3_bs3` where establishable.

---

## 9. Immediate next actions

1. ~~Commit / lock `RESEARCH_PROTOCOL.md` v1.2~~ (**done** — Phase 0).
2. **Next (await explicit go):** Run **Phase 1** — ClinMAVE dataset inventory + expanded NCBI ClinVar pull (with provenance) + MMseqs2 `--cluster-mode 1` 30% clustering + cross-fold homology audit + `StratifiedGroupKFold` (`homology_folds_v1.2.csv`).
3. ~~**Phase 2:** `PTEN` + `BRCA1` ESM-2 650M micro-benchmark~~ (**done** — `fp16` locked; M2 feasible on pilot; biological M1/M2 lock deferred to Phase 3).

**Phase 3v3 done — Gate A PASS** (MLP residual + AFDB geometry; mean Δρ=+0.054, frac=0.73). See `reports/PHASE3V3_SUMMARY.md`.  
**Next (await explicit go):** Phase 4 Hard Transfer.  
**Not authorized yet:** Phase 5 scale-up or v3 artifact deletion.

---

## 10. Document control

| Field | Value |
|-------|-------|
| Protocol version | **1.2** |
| Date | 2026-11-26 |
| Supersedes | Protocol v1.1 (corrects ACMG PS3/BS3 circularity wording + provenance audit slice; locks MMseqs2 `--cluster-mode 1 --cov-mode 0` + `StratifiedGroupKFold` + cross-fold audit; fixes orientation-first $\Delta f$ + control-separation QC; upgrades trunk to phenotype-conditioned multi-head + assay-blind/calibrated separation; separates `wt_embed` vs. `masked_site_embed`; strengthens primary DB key; tightens Matched No-MAVE spec, paired bootstrap, and Phase 2 FP32/VRAM/sign checks) |
| Related artifacts | `reports/clinmave_clinvar_concordance_corrected.csv`, `reports/v3_*.csv`, `reports/mave_qc_audit.csv` (pending), `reports/splits/homology_folds_v1.2.csv`, `reports/splits/cross_fold_homology_audit.csv`, `reports/esm_microbench_rtx5060.csv`, `reports/PHASE2_SUMMARY.md` |