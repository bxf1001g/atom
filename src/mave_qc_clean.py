"""
Clean ClinMAVE parsing, phenotype bucketing, QC & deduplication (Phase 3 fix).

Fixes confirmed bugs:
1. Quarantine pathway_marker / drug_sensitivity BEFORE abundance/expression matches.
2. Tier-1 Synonymous vs Nonsense from RAW rows BEFORE missense filtering.
3. Non-tautological Tier-2a: Normal-missense vs Nonsense (never Normal vs LoF).
4. Deduplicate to single-AA grain via median Δf.
"""
from __future__ import annotations

import re
from typing import Optional

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
VALID_AA1 = set(AA3_TO_1.values())
# ClinMAVE Identifier embeds p.Arg175His (or p.R175H); also accept standalone
MISSENSE_3_RE = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\b")
MISSENSE_1_RE = re.compile(r"p\.([A-Z])(\d+)([A-Z])\b")
STANDALONE_1_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")

CORE_PHENOTYPES = {"abundance_stability", "activity", "binding", "growth"}
EXCLUDED_PHENOTYPES = {"pathway_marker", "drug_sensitivity"}

# Map clean buckets → Phase 3 head names (protocol heads)
PHENO_TO_HEAD = {
    "abundance_stability": "abundance",
    "activity": "activity",
    "binding": "binding",
    "growth": "growth",
    "other": "other",
    "pathway_marker": "pathway_marker",
    "drug_sensitivity": "drug_sensitivity",
}


def map_assay_phenotype(phenotype_str: str, technique_str: str = "") -> str:
    """
    Order-sensitive phenotype classifier.
    CRITICAL: pathway_marker and drug_sensitivity BEFORE abundance/expression/growth.
    """
    p = str(phenotype_str or "").strip().lower()
    _t = str(technique_str or "").strip().lower()

    pathway_kw = (
        "cytokine", "ifng", "tnfa", "il2", "cd25", "pd1", "pd-1",
        "activation marker", "surface activation", "surface marker",
    )
    if any(k in p for k in pathway_kw):
        return "pathway_marker"

    drug_kw = (
        "sensitivity to drug", "drug sensitivity", "drug resistance",
        "niraparib", "olaparib", "rucaparib", "talazoparib", "veliparib",
        "cisplatin", "parp", "chemotherapy",
    )
    # Avoid bare "inhibitor" alone — too broad; require drug context
    if any(k in p for k in drug_kw) or ("inhibitor" in p and "sensitivity" in p):
        return "drug_sensitivity"

    # Deliberately does NOT match generic 'expression'
    abundance_kw = (
        "abundance", "stability", "vamp", "secretion", "trafficking",
        "anchoring", "folding", "surface level", "protein level",
    )
    if any(k in p for k in abundance_kw):
        return "abundance_stability"

    activity_kw = (
        "activity", "phosphatase", "carboxylation", "kinase", "catalytic",
        "enzym", "repair", "transactivation", "transcriptional", "uptake",
        "channel", "conductance", "splicing", "functionality",
    )
    if any(k in p for k in activity_kw):
        return "activity"

    binding_kw = ("binding", "interaction", "affinity", "ppi", "dimeriz")
    if any(k in p for k in binding_kw):
        return "binding"

    growth_kw = ("proliferation", "growth", "viability", "survival", "fitness", "depletion")
    if any(k in p for k in growth_kw):
        return "growth"

    return "other"


def _mad(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return float("nan")
    med = np.median(x)
    return float(np.median(np.abs(x - med)))


def _mw_auroc(pos_high: np.ndarray, neg_low: np.ndarray) -> float:
    """AUROC where pos_high is expected > neg_low (Mann-Whitney)."""
    pos_high = np.asarray(pos_high, dtype=float)
    neg_low = np.asarray(neg_low, dtype=float)
    pos_high = pos_high[np.isfinite(pos_high)]
    neg_low = neg_low[np.isfinite(neg_low)]
    if len(pos_high) < 2 or len(neg_low) < 2:
        return float("nan")
    u_stat, _ = mannwhitneyu(pos_high, neg_low, alternative="two-sided")
    return float(u_stat / (len(pos_high) * len(neg_low)))


def parse_single_aa_missense(protein_change: str) -> Optional[tuple[str, int, str]]:
    """Parse p.Arg175His / p.R175H into (ref, pos, alt); None if non-missense."""
    s = str(protein_change or "").strip()
    # Prefer the protein HGVS fragment after 'p.' (ClinMAVE Identifier is NM_...(p.Xxx))
    p_idx = s.find("p.")
    frag = s[p_idx:] if p_idx >= 0 else s

    # Reject multi-mutations / indels / fs / stops / synonymous / uncertain / ranges
    # Check only inside protein fragment so NM_ transcript underscores are ignored.
    flow = frag.lower()
    if any(tok in flow for tok in (";", ",", "del", "ins", "dup", "fs")):
        return None
    if any(tok in frag for tok in ("*", "Ter", "=", "?")):
        return None
    # Range multi-AA: p.Met1_Ala5...
    if re.search(r"p\.[A-Za-z]+\d+_", frag):
        return None

    m3 = MISSENSE_3_RE.search(frag)
    if m3:
        r3, pos_s, a3 = m3.groups()
        r1, a1 = AA3_TO_1.get(r3), AA3_TO_1.get(a3)
        if r1 and a1 and r1 != a1:
            return r1, int(pos_s), a1
        return None
    m1 = MISSENSE_1_RE.search(frag)
    if m1:
        r1, pos_s, a1 = m1.groups()
        if r1 in VALID_AA1 and a1 in VALID_AA1 and r1 != a1:
            return r1, int(pos_s), a1
    m0 = STANDALONE_1_RE.match(s)
    if m0:
        r1, pos_s, a1 = m0.groups()
        if r1 in VALID_AA1 and a1 in VALID_AA1 and r1 != a1:
            return r1, int(pos_s), a1
    return None


def resolve_protein_change_series(df: pd.DataFrame) -> pd.Series:
    """ClinMAVE stores HGVS in Identifier; some exports use Protein change."""
    if "Protein change" in df.columns and df["Protein change"].notna().any():
        return df["Protein change"].astype(str)
    if "Identifier" in df.columns:
        return df["Identifier"].astype(str)
    raise KeyError("No Protein change / Identifier column")


def qc_and_normalize_dataset(
    df_raw: pd.DataFrame,
    dataset_id: str,
    gene: str,
    uniprot_accession: str,
    canonical_seq: str,
    seq_sha256: str,
    score_col: str = "Score",
    conseq_col: str = "Molecular consequence",
    class_col: str = "Functional classification",
    pheno_col: str = "Phenotype",
    tech_col: str = "MAVE technique",
    allow_tier2_no_syn: bool = True,
    require_dms_only: bool = False,
) -> tuple[Optional[pd.DataFrame], dict]:
    """
    Tier-1 / Tier-2a controls from RAW rows BEFORE missense filtering.
    Quarantines pathway_marker & drug_sensitivity.
    Deduplicates passing missense to unique single-AA grain via median Δf.
    """
    df = df_raw.copy()
    df[score_col] = pd.to_numeric(df[score_col], errors="coerce")
    df = df.dropna(subset=[score_col])

    raw_pheno = (
        df[pheno_col].dropna().astype(str).mode().iloc[0]
        if pheno_col in df.columns and df[pheno_col].notna().any()
        else ""
    )
    raw_tech = (
        df[tech_col].dropna().astype(str).mode().iloc[0]
        if tech_col in df.columns and df[tech_col].notna().any()
        else ""
    )
    assay_phenotype = map_assay_phenotype(raw_pheno, raw_tech)
    head_pheno = PHENO_TO_HEAD.get(assay_phenotype, "other")

    conseq = df[conseq_col].astype(str).str.strip().str.lower()
    fclass = (
        df[class_col].astype(str).str.strip().str.lower()
        if class_col in df.columns
        else pd.Series("", index=df.index)
    )

    # Controls BEFORE missense regex filtering
    s_syn = df.loc[conseq == "synonymous", score_col].to_numpy(dtype=float)
    s_non = df.loc[conseq == "nonsense", score_col].to_numpy(dtype=float)
    is_missense = conseq == "missense"
    s_norm_mis = df.loc[
        is_missense & fclass.str.contains("normal", na=False), score_col
    ].to_numpy(dtype=float)
    s_lof_mis = df.loc[
        is_missense & fclass.str.contains("loss", na=False), score_col
    ].to_numpy(dtype=float)

    n_syn, n_non = len(s_syn), len(s_non)
    n_norm, n_lof = len(s_norm_mis), len(s_lof_mis)
    n_unique_scores = int(df.loc[is_missense, score_col].nunique()) if is_missense.any() else 0

    audit = {
        "dataset_id": dataset_id,
        "gene": gene,
        "mave_technique": raw_tech,
        "raw_phenotype": raw_pheno,
        "assay_phenotype": assay_phenotype,
        "head_phenotype": head_pheno,
        "n_raw_rows": int(len(df)),
        "n_missense_raw": int(is_missense.sum()),
        "n_unique_aa": 0,
        "n_syn": n_syn,
        "n_non": n_non,
        "n_normal": n_norm,
        "n_lof": n_lof,
        "n_unique_scores": n_unique_scores,
        "norm_tier": 3,
        "flipped": False,
        "auroc_ctrl": np.nan,
        "snr_ctrl": np.nan,
        "min_mad": np.nan,
        "m_syn": np.nan,
        "m_non": np.nan,
        "qc_pass": False,
        "reason": "",
    }

    if assay_phenotype in EXCLUDED_PHENOTYPES:
        audit["reason"] = f"excluded_phenotype:{assay_phenotype}"
        return None, audit
    if require_dms_only and "deep mutational scanning" not in raw_tech.lower():
        audit["reason"] = f"excluded_technique:{raw_tech}"
        return None, audit
    if n_unique_scores < 20:
        audit["reason"] = "discrete_scores_lt_20"
        return None, audit

    # Tier 1: Synonymous vs Nonsense
    # Tier 2a: Normal-missense vs Nonsense (NOT Normal vs LoF)
    if n_syn >= 10 and n_non >= 10:
        ctrl_high, ctrl_low = s_syn, s_non
        audit["norm_tier"] = 1
    elif allow_tier2_no_syn and n_norm >= 10 and n_non >= 10:
        ctrl_high, ctrl_low = s_norm_mis, s_non
        audit["norm_tier"] = 2
    else:
        audit["reason"] = "insufficient_non_tautological_controls"
        return None, audit

    m_hi_raw = float(np.median(ctrl_high))
    m_lo_raw = float(np.median(ctrl_low))
    if np.isclose(m_hi_raw, m_lo_raw):
        audit["reason"] = "zero_control_separation"
        return None, audit

    sign = -1.0 if m_hi_raw < m_lo_raw else 1.0
    audit["flipped"] = bool(sign < 0)

    c_hi = sign * ctrl_high
    c_lo = sign * ctrl_low
    m_hi, m_lo = float(np.median(c_hi)), float(np.median(c_lo))
    mad_hi, mad_lo = _mad(c_hi), _mad(c_lo)
    min_mad = min(mad_hi, mad_lo)
    max_mad = max(mad_hi, mad_lo)

    audit["m_syn"] = m_hi
    audit["m_non"] = m_lo
    audit["min_mad"] = min_mad

    if (not np.isfinite(max_mad)) or max_mad < 1e-4 or min_mad < 1e-4:
        audit["reason"] = "zero_or_degenerate_mad"
        return None, audit

    auroc_ctrl = _mw_auroc(c_hi, c_lo)
    snr_ctrl = (m_hi - m_lo) / max_mad
    audit["auroc_ctrl"] = auroc_ctrl
    audit["snr_ctrl"] = snr_ctrl

    if not np.isfinite(auroc_ctrl) or auroc_ctrl < 0.80:
        audit["reason"] = f"low_ctrl_auroc:{auroc_ctrl:.3f}"
        return None, audit
    if snr_ctrl < 2.0:
        audit["reason"] = f"low_ctrl_snr:{snr_ctrl:.3f}"
        return None, audit

    # Missense parse + UniProt ref check AFTER controls
    mis = df.loc[is_missense].copy()
    pchange = resolve_protein_change_series(mis)
    parsed = pchange.map(parse_single_aa_missense)
    keep = parsed.notna()
    mis = mis.loc[keep].copy()
    parsed = parsed.loc[keep]
    mis["ref_aa"] = [t[0] for t in parsed]
    mis["aa_pos"] = [t[1] for t in parsed]
    mis["alt_aa"] = [t[2] for t in parsed]

    L = len(canonical_seq)
    pos_arr = mis["aa_pos"].astype(int).to_numpy()
    ref_arr = mis["ref_aa"].astype(str).to_numpy()
    valid_ref = np.array(
        [
            (1 <= int(p) <= L) and (canonical_seq[int(p) - 1] == r)
            for p, r in zip(pos_arr, ref_arr)
        ],
        dtype=bool,
    )
    mis = mis.loc[valid_ref].copy()
    if len(mis) < 50:
        audit["reason"] = "too_few_validated_missense"
        return None, audit

    s_oriented = sign * mis[score_col].to_numpy(dtype=float)
    delta_f = (s_oriented - m_hi) / (m_hi - m_lo)
    mis["delta_f"] = np.clip(delta_f, -3.0, 3.0)

    mis["dataset_id"] = dataset_id
    mis["gene"] = gene
    mis["uniprot_accession"] = uniprot_accession
    mis["seq_sha256"] = seq_sha256
    mis["assay_phenotype"] = assay_phenotype
    mis["head_phenotype"] = head_pheno
    mis["mave_technique"] = raw_tech
    mis["norm_tier"] = audit["norm_tier"]
    mis["qc_pass"] = True
    mis["raw_phenotype"] = raw_pheno

    key_cols = [
        "dataset_id",
        "uniprot_accession",
        "seq_sha256",
        "aa_pos",
        "ref_aa",
        "alt_aa",
    ]
    if class_col not in mis.columns:
        mis[class_col] = ""
    dedup = (
        mis.groupby(key_cols, as_index=False)
        .agg(
            gene=("gene", "first"),
            assay_phenotype=("assay_phenotype", "first"),
            head_phenotype=("head_phenotype", "first"),
            mave_technique=("mave_technique", "first"),
            raw_phenotype=("raw_phenotype", "first"),
            norm_tier=("norm_tier", "first"),
            delta_f=("delta_f", "median"),
            n_codon_replicates=("delta_f", "size"),
            qc_pass=("qc_pass", "first"),
            raw_class=(
                class_col,
                lambda x: x.mode().iloc[0] if len(x.dropna()) else "",
            ),
        )
    )

    max_aa = 19 * L
    if len(dedup) > max_aa:
        audit["reason"] = f"exceeds_19L:{len(dedup)}>{max_aa}"
        audit["n_unique_aa"] = int(len(dedup))
        return None, audit

    audit["n_unique_aa"] = int(len(dedup))
    audit["qc_pass"] = True
    audit["reason"] = "ok"
    return dedup, audit
