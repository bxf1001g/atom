# Independent Briefing — Protein Mutation AI Project (“atom”)

**Purpose of this document:** Give a third party enough context to challenge our approach, methods, and claims.  
**Project path:** `D:\Git\atom`  
**Date of briefing:** 2026-11-26  
**Briefing aligns with:** `RESEARCH_PROTOCOL.md` **v1.2** (locked 2026-11-26)  
**Hardware:** Windows laptop — AMD Ryzen 7, 24 GB RAM, NVIDIA RTX 5060 Laptop GPU (8 GB VRAM)

**Current locations:** The Phase 1–4 and mutation-training scripts named below are in `archive/mutation_track/`. `atom.py`, `display.py`, and `train_stocks.py` are not in the public tree.

---

## 1. What the user asked for (intent)

### Original / evolving goals
1. Learn **AI basics**, then train a small model and inspect weights.
2. Explore hard problems; briefly tried **stock prediction**, then pivoted.
3. Focus on **health / proteins** with **zero prior biology knowledge**, aiming for work that could eventually help people.
4. Chose **missense mutation pathogenicity** as the first serious track (ClinVar-based).
5. Asked to **compare against online models** (especially AlphaMissense) and later to **beat** AlphaMissense by studying its ideas and adding advanced features.
6. Proposed training on **ClinMAVE** (~2.18M experimental MAVE variants, 821 genes) as a different evidence source.
7. After a critical audit, **paused** “beat AM / full v4 training” and locked a **methodology-first** protocol.

### Current stated research objective (user decisions after audit)
- **Primary (Hard Transfer):** Learn **phenotype-aware protein mutation effects** from experimental **MAVE data**, then **transfer** those representations to **clinical pathogenicity** on **variants/genes in unseen protein homology clusters** (MMseqs2 connected-component holdout — not gene-symbol holdout alone).
- **Secondary:** Keep improving ClinVar-based models and compare to AlphaMissense — **do not optimize only to beat AM AUC**.
- Conflict policy, GoF handling, ClinVar cohorts, anchored $\Delta f$ MAVE scores, homology splits, gates, and compute budgeting are specified in `RESEARCH_PROTOCOL.md` **v1.2**.

---

## 2. What we are doing (high-level pipeline)

```text
Public mutation data (ClinVar slice ± ClinMAVE pilot)
        ↓
Feature engineering (structure/chemistry ± ESM language-model features)
        ↓
Train small models on GPU (PyTorch / sklearn GBM)
        ↓
Evaluate with gene-grouped CV + compare to AlphaMissense
        ↓
Audit → correct biased metrics → lock protocol before scaling
```

**Not claimed:** clinical diagnostic tool, wet-lab validation, or a finished medical product.

---

## 3. Timeline of work (what was built)

| Phase | What | Main artifacts |
|-------|------|----------------|
| Basics | Neural net intro; bias/ReLU; tiny regression; weight save/load | `atom.py`, `weights.pt` |
| Stocks (abandoned) | Kaggle price data; shortcut/leakage demos | `train_stocks.py` |
| ClinVar v1 | Pathogenic vs benign classifier; gene GroupKFold; shortcut checks | `train_mutations.py`, `data/variants.csv`, `mutation_weights.pt` |
| Mistakes / BRCA1 | Error analysis + BRCA1 deep dive | `analyze_mistakes_brca1.py`, `reports/` |
| vs AlphaMissense | Head-to-head on same variants | `compare_models.py`, `reports/model_comparison.csv` |
| ESM-35M upgrade | WT + mutant−WT embeddings | `train_mutations_esm.py`, `mutation_weights_esm.pt` |
| Ensemble v3 | ESM-650M masked LLR/profiles + GBM/MLP ensemble | `train_mutations_v3.py`, `reports/v3_*.csv` |
| ClinMAVE pilot | Download 4 genes; LoF vs normal; overlap with ClinVar | `clinmave_pilot.py`, `data/clinmave/` |
| Critical audit | Leakage, bias, methodology review (no v4 training) | Chat audit + user decisions |
| Protocol lock | Corrected concordance; gene-count explanations; roadmap | `RESEARCH_PROTOCOL.md`, `reports/clinmave_clinvar_concordance_corrected.csv` |

---

## 4. Data we used

### 4.1 ClinVar missense slice (main clinical table)
- **File:** `data/variants.csv` (also `data/variants_esm_aligned.csv`)
- **Source:** Kaggle curated ClinVar missense + AlphaFold-derived features (`zainabjaved3456/clinvar-missense-variants-alphafold-features`)
- **Size:** **8,184** variants, **42** genes
- **Labels:** 6,049 pathogenic-like (`label=1`), 2,135 benign-like (`label=0`)
- **Includes:** structure/chemistry features + **AlphaMissense** score column (used as **baseline only**, not as a training feature in honest runs)
- **Caveats:** ~46% single-submitter review status; labels can be noisy; possible circularity with computational predictors in ClinVar generally

### 4.2 ClinMAVE pilot (experimental functional evidence)
- **Source:** https://ngdc.cncb.ac.cn/clinmave/ (academic use)
- **Genes downloaded:** TP53, LDLR, PTEN, MSH2
- **Raw rows:** 52,049 (10 datasets)
- **Missense with functional classes (assay-level):** ~46.8k; after cleaning for LoF/normal training ~37k in pilot script
- **Classes:** Functionally normal / Loss-of-function / Gain-of-function
- **Important:** **1,671 / 31,768** unique AA changes have **conflicting** functional classes across assays

### 4.3 What ClinVar vs AlphaMissense vs ClinMAVE are
| Resource | Role |
|----------|------|
| **ClinVar** | Database of **clinical** variant interpretations |
| **AlphaMissense** | **AI predictor** of missense pathogenicity (DeepMind); not the same as ClinVar |
| **ClinMAVE** | Curated **lab MAVE/DMS** functional measurements |

They address related questions with **different evidence types**.

---

## 5. Models and results (achievements + limits)

### 5.1 ClinVar-supervised progression (AUROC, gene-grouped OOF where applicable)

| Model | Approx. AUROC | Notes |
|-------|---------------|-------|
| Structure/chemistry NN (“honest”) | **0.861** | Shuffle labels → ~0.50 (signal real, not pure noise) |
| + ESM-2 35M embeddings | **0.875** | Modest gain; helped some hard genes (e.g. CDH1) |
| Ensemble v3 (structure + ESM-650M features + GBM/MLP) | **0.900** | Best ClinVar-supervised model so far |
| AlphaMissense (same variants with scores) | **0.931** | Stronger overall (n=8,033) |

**Gene-cluster bootstrap (v3 − AM):** mean about **−0.032** AUC; probability v3 better ≈ **0.03** → overall gap to AM is real under that test.

**Per-gene:** v3 beat AM on **7 / 37** filtered genes (e.g. BRCA1, CDH1, MYBPC3) — edges not all statistically established.

### 5.2 ClinMAVE pilot
| Result | Number | Meaning |
|--------|--------|---------|
| Cheap chemistry model on LoF vs normal (gene-grouped) | AUC **0.624** | Weak features |
| Raw MAVE `Score` alone vs LoF/normal | AUC **~0.93** | Labels largely score-derived per assay |
| Transfer of that cheap model → ClinVar | AUC **0.632** | Expected failure under label shift + weak features |

### 5.3 Corrected ClinMAVE↔ClinVar concordance (important)
Earlier “**0.901**” used **prefer-LoF** on conflicts → **biased upward**.

| Policy | Overlap n | AUC vs ClinVar |
|--------|-----------|----------------|
| **Exclude conflicts (PRIMARY)** | 1,073 | **0.895** |
| Majority vote | 1,090 | 0.887 |
| Continuous normalized score (exclude conflicts) | 1,073 | 0.931 |
| Old biased prefer-LoF | 1,173 | 0.904 |

AlphaMissense on the same overlaps remains ~**0.96**.

---

## 6. Critical problems we already admitted

1. **Biased concordance metric** (fixed in corrected report).  
2. **Mixing incompatible MAVE assays** if scores aren’t normalized per dataset.  
3. **Conflicting multi-assay labels** not handled rigorously at first.  
4. **Ensemble v3 mix weights (0.6/0.4) not nested-CV chosen.**  
5. **Feature importance computed on full training set** (not honest OOF).  
6. **Acc@0.5 vs AlphaMissense is unfair** (AM uses different thresholds).  
7. **ClinMAVE gene catalog pagination returns 721 names while API claims 821.**  
8. **ClinVar-supervised models are not the same scientific claim as MAVE→clinical transfer.**  
9. **No wet-lab validation; research prototype only.**

---

## 7. Counting discrepancies explained

| Numbers | Meaning |
|---------|---------|
| **42 vs 37 genes** | 42 genes in ClinVar table; 37 remain in AM-comparable per-gene report after finite AM + both classes + `n≥30` |
| **721 vs 821 ClinMAVE genes** | API metadata says 821; paginated gene summary only yields 721 unique names — inventory gap; some missing names may still download by gene name |

---

## 8. What we are doing now (current status)

### Phase 0 — complete
- **Protocol v1.2 is locked** in `RESEARCH_PROTOCOL.md` (accepted 2026-11-26).  
- Cross-check vs this briefing and audit items: **`reports/PHASE0_CROSSCHECK.md`**.

### Frozen
- Ensemble v3 artifacts preserved as **ClinVar-supervised baselines**.  
- **No full ESM feature generation** across ClinMAVE.  
- **No Ensemble v4 training** until Phase gates allow.

### Locked protocol (v1.2)
See **`RESEARCH_PROTOCOL.md`** for:
- Hard Transfer on **unseen homology clusters** (Soft Transfer reported separately)  
- Conflict policies (exclude primary; never prefer LoF)  
- GoF as separate class (not inferred from $\Delta f > 0$)  
- Anchored phenotype-specific $\Delta f$ as primary functional target  
- Assay / variant-key / **MMseqs2 cluster** splits + cross-fold homology audit  
- Mutually exclusive ClinVar cohorts + `C_no_ps3_bs3` provenance slice  
- Phased compute: Phase 1 inventory/ClinVar/clustering → ESM micro-benchmark → functional pilot (Gate A) → transfer experiment (Gate B) → scale only if gates pass  

### Awaiting
Explicit user go for **Phase 1** (ClinMAVE dataset inventory + expanded ClinVar pull + homology clustering). Phase 0 does **not** start Phase 1.

---

## 9. Honest claim boundary (for third-party reviewers)

**Fair to say**
- Built an end-to-end educational-to-research pipeline on a consumer GPU.  
- ClinVar-supervised models learn real signal (shuffle controls).  
- Closed much of the gap toward AlphaMissense (0.861 → 0.900) but did **not** beat it overall.  
- ClinMAVE functional labels show substantial concordance with ClinVar under a **clean conflict policy (~0.895)**.  
- Methodology was audited; biased metrics were corrected; a transfer-focused protocol was locked.

**Not fair to say**
- We beat AlphaMissense overall.  
- We have a clinically usable predictor.  
- ClinMAVE training already yields strong clinical transfer (pilot transfer AUC ~0.63 with toy features).  
- More data alone will solve the remaining gap without assay harmonization and leakage-safe splits.

---

## 10. Questions we want a third opinion on

> **Note (post–Phase 0):** Protocol **v1.2** is written to address the questions below; see the mapping in **`reports/PHASE0_CROSSCHECK.md` §1**. Residual execution risks (not Phase 0 blockers) are listed in **`reports/PHASE0_CROSSCHECK.md` §3**.

1. Is **MAVE→clinical transfer with gene holdout** the right primary thesis vs improving ClinVar-supervised models?  
2. Is **excluding conflicting MAVE keys** too conservative, or necessary for clean science?  
3. Should continuous MAVE regression be primary, with clinical adapter secondary (as protocol states)?  
4. Given RTX 5060 (8 GB), is **ESM-650M masked LLR + cache** the right feature budget before MSA/conservation databases?  
5. How strongly should we discount ClinVar performance because of label noise / possible predictor circularity?  
6. What minimum evidence would justify scaling to hundreds of ClinMAVE genes?  
7. Any fatal flaws in the locked split/architecture plan in `RESEARCH_PROTOCOL.md`?

---

## 11. Key files to inspect

| Path | Why |
|------|-----|
| `RESEARCH_PROTOCOL.md` | Locked methodology |
| `THIRD_PARTY_BRIEFING.md` | This briefing |
| `train_mutations_v3.py` | Best ClinVar-supervised pipeline |
| `clinmave_pilot.py` | ClinMAVE pilot (historical; conflict policy superseded) |
| `reports/v3_vs_alphamissense.csv` | v3 vs AM |
| `reports/v3_per_gene.csv` | Per-gene comparison |
| `reports/clinmave_clinvar_concordance_corrected.csv` | Debiased concordance |
| `data/variants.csv` | ClinVar working set |
| `data/clinmave/*.csv` | ClinMAVE pilot downloads |

---

## 12. One-paragraph summary

We are building a laptop-scale research project to predict whether protein missense mutations are harmful. We trained ClinVar-supervised models up to Ensemble v3 (**AUROC ~0.900**), still below AlphaMissense (**~0.931**). We piloted ClinMAVE experimental labels, found real but previously **overstated** concordance with ClinVar, and—after a hard audit—**stopped scaling** to lock a transfer-learning protocol: learn functional effects from MAVE, then predict clinical pathogenicity on unseen genes, with strict conflict handling and evaluation rules. **No clinical deployment claims.** We need independent critique of the thesis, metrics, and protocol before further compute.
