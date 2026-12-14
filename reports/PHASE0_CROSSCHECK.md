# Phase 0 Cross-Check — Protocol v1.2 vs Third-Party Briefing

**Date:** 2026-11-26  
**Inputs:** `THIRD_PARTY_BRIEFING.md` (third-opinion packet), critical audit findings, user Protocol **v1.2**  
**Outcome:** Protocol v1.2 **accepted and locked** for Phase 0. Phase 1 not started.

---

## 1. Does v1.2 answer the third-party questions?

| Third-party question (§10 of briefing) | v1.2 response | Status |
|----------------------------------------|---------------|--------|
| 1. Is MAVE→clinical transfer with gene holdout the right thesis? | Upgraded to **Hard Transfer** on **MMseqs2 homology clusters** (30% id, connected components), not just gene symbols | **Addressed** |
| 2. Is excluding conflicting MAVE keys too conservative? | Primary = exclude; secondary = majority + continuous; never prefer LoF; conflicts split into same-phenotype vs cross-phenotype | **Addressed** |
| 3. Continuous MAVE regression primary? | Yes — anchored $\Delta f$ primary; LoF/GoF/Normal auxiliary; GoF not inferred from $\Delta f>0$ | **Addressed** |
| 4. ESM-650M LLR right budget on RTX 5060? | Phase 2 micro-benchmark M1/M2/M3 + FP32 parity + VRAM telemetry before scale | **Addressed** |
| 5. How hard to discount ClinVar for circularity? | Explicit **PS3/BS3 provenance** disclosure + `C_no_ps3_bs3` secondary slice | **Addressed** |
| 6. Minimum evidence before scaling to 700+ genes? | **Gate A** (functional) and **Gate B** (clinical transfer vs Matched No-MAVE) with paired cluster bootstrap | **Addressed** |
| 7. Fatal flaws in prior split/architecture plan? | Replaces manual families; phenotype-conditioned heads; assay-blind vs calibrated modes; Matched No-MAVE control | **Addressed** |

---

## 2. Audit issues → v1.2 mapping

| Audit / briefing issue | Covered in v1.2? |
|------------------------|------------------|
| Biased 0.901 concordance | Yes — primary quote **0.895** (Policy A); artifact retained |
| Assay score scale mixing | Yes — orientation-first $\Delta f$, control QC, `qc_pass` |
| Conflicting multi-assay labels | Yes — conflict flags + phenotype-aware interpretation |
| Arbitrary ensemble weights / test tuning | Yes — forbidden; gates use pre-registered metrics |
| Acc@0.5 vs AM unfair | Yes — banned as lead metric |
| 721 vs 821 / 37 vs 42 confusion | Yes — documented; inventory required in Phase 1 |
| Weak ClinMAVE→ClinVar transfer (0.63) | Yes — toy features; Phase 3–4 required before claims |
| AM as training feature | Forbidden |
| Clinical diagnostic claims | Explicit non-goal |

---

## 3. Residual risks (still open — not blockers for Phase 0)

| Risk | Severity | Notes |
|------|----------|-------|
| PS3/BS3 flags may be sparsely parseable from ClinVar | Medium | Protocol already requires `unknown` bucket and separate reporting |
| Phenotype bucket taxonomy may be ambiguous for some ClinMAVE assays | Medium | Needs curation rubric in Phase 1–3 |
| BRCA1 may lack QC-passing MAVE for Phase 2 | Medium | Protocol allows length-matched substitute from inventory |
| MMseqs2 30% clustering can still leave domain-level leakage | Medium | Cross-fold homology audit is mandatory deliverable |
| Expanded ClinVar ≥200 genes is a large Phase 1 lift | Low for Phase 0 | Expected; gated before Phase 4 |
| Protocol complexity vs solo laptop execution | Low | Gates intentionally stop compute if transfer fails |

**No residual risk blocks Phase 0 lock.** All are Phase 1+ execution items.

---

## 4. Consistency with locked numbers

Verified against `reports/clinmave_clinvar_concordance_corrected.csv`:

| Claim in v1.2 | File value | Match |
|---------------|------------|-------|
| Policy A AUC 0.895 | 0.895037… | Yes |
| Policy B 0.887 | 0.886501… | Yes (rounded) |
| Continuous exclude conflicts 0.931 | 0.930769… | Yes (rounded) |
| Old biased 0.904 | 0.903974… | Yes (rounded) |

---

## 5. Phase 0 checklist

| Item | Status |
|------|--------|
| Corrected concordance artifact present | **Done** |
| Gene-count explanations in protocol | **Done** |
| Protocol v1.2 written to `RESEARCH_PROTOCOL.md` | **Done** (this Phase 0) |
| Third-party briefing cross-checked vs v1.2 | **Done** (this file) |
| Ensemble v3 artifacts left untouched | **Confirmed** (no v3 edits in Phase 0) |
| Full ESM / v4 training | **Not started** (correct) |
| Phase 1 inventory / ClinVar expand / MMseqs2 | **Not started** (awaits explicit Phase 1 go) |

---

## 6. Phase 0 decision

**ACCEPT Protocol v1.2 as the locked methodology.**

Next authorized step when user requests: **Phase 1** (ClinMAVE inventory + expanded ClinVar + homology clustering).  
**Not authorized:** full ESM cache across ClinMAVE, Ensemble v4 training, or deletion of v3 baselines.
