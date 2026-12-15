"""
Phase 2 — ESM-2 650M micro-benchmark (RTX 5060, 8 GB).

Compute / memory / precision / caching pilot ONLY.
Not biological superiority proof. Not Ensemble v4 training.

Modes (protocol §7 Phase 2):
  M1 — WT-marginal LLR + wt_embed
  M2 — Masked-marginal LLR + masked_site_embed
  M3 — Mutant delta embedding (500-variant subset)

Pre-registered LLR (NEVER flip post-hoc):
  LLR = log P(mut) - log P(wt)   # more negative → more deleterious
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from transformers import EsmForMaskedLM, EsmTokenizer

ROOT = Path(__file__).resolve().parents[2]
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
CLINMAVE = ROOT / "data" / "clinmave"
CACHE_DIR = ROOT / "data" / "cache" / "esm650m_v1.2"
REPORT_CSV = ROOT / "reports" / "esm_microbench_rtx5060.csv"
PARITY_CSV = ROOT / "reports" / "esm_microbench_fp32_parity.csv"
SUMMARY_MD = ROOT / "reports" / "PHASE2_SUMMARY.md"

MODEL_ID = "facebook/esm2_t33_650M_UR50D"
WINDOW = 1022  # residues inside <cls> ... <eos>
MAX_SITES_TOTAL = 2000
M3_N_VARIANTS = 500
PARITY_N_PER_GENE = 25
SEED = 42

AA20 = list("ACDEFGHIKLMNPQRSTVWY")
GENES = [("PTEN", 403), ("BRCA1", 1863)]  # expected lengths


def seq_sha256(seq: str) -> str:
    return hashlib.sha256(seq.encode("utf-8")).hexdigest()


def load_genes() -> dict[str, dict]:
    m = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    out = {}
    for gene, _exp_L in GENES:
        if gene not in m:
            raise SystemExit(f"Missing {gene} in {GENE_MAP}")
        seq = m[gene]["seq"]
        acc = m[gene]["acc"]
        out[gene] = {
            "gene": gene,
            "acc": acc,
            "seq": seq,
            "L": len(seq),
            "seq_sha256": seq_sha256(seq),
        }
        print(f"  {gene}: {acc} L={len(seq)} sha={out[gene]['seq_sha256'][:12]}")
    return out


def choose_sites(genes: dict[str, dict]) -> dict[str, np.ndarray]:
    """≤2000 unique 1-indexed residue positions total."""
    rng = np.random.default_rng(SEED)
    # Prefer all of shorter gene, subsample longer.
    short = "PTEN"
    long = "BRCA1"
    L_short = genes[short]["L"]
    L_long = genes[long]["L"]
    n_long = min(L_long, MAX_SITES_TOTAL - L_short)
    sites_short = np.arange(1, L_short + 1, dtype=np.int32)
    if n_long >= L_long:
        sites_long = np.arange(1, L_long + 1, dtype=np.int32)
    else:
        sites_long = np.sort(rng.choice(np.arange(1, L_long + 1), size=n_long, replace=False).astype(np.int32))
    chosen = {short: sites_short, long: sites_long}
    total = sum(len(v) for v in chosen.values())
    print(f"Sites: {short}={len(sites_short)}, {long}={len(sites_long)}, total={total}")
    assert total <= MAX_SITES_TOTAL
    return chosen


def window_bounds(L: int, p: int) -> tuple[int, int, int]:
    """(start_1idx, end_excl for seq slice, p_local_1idx).
    Slice is always seq[start-1:end_excl] with length min(L, WINDOW).
    """
    if L <= WINDOW:
        return 1, L + 1, p
    # Protocol: start = max(1, min(p-511, L-1021)); L-1021 == L-WINDOW+1
    start = max(1, min(p - 511, L - WINDOW + 1))
    end_excl = start + WINDOW
    assert end_excl - start == WINDOW
    p_local = p - start + 1
    return start, end_excl, p_local


def make_tiles(L: int) -> list[tuple[int, int, int, int]]:
    """
    Overlapping 1022-aa tiles, stride 512.
    Returns list of (start_1idx, end_excl, keep_lo_1idx_global, keep_hi_1idx_global)
    keep range is inclusive 1-indexed positions whose logits come from this tile.
    """
    if L <= WINDOW:
        return [(1, L + 1, 1, L)]
    tiles = []
    start = 1
    while True:
        end_excl = start + WINDOW  # 1-based exclusive end for residue slice
        if end_excl - 1 > L:
            start = max(1, L - WINDOW + 1)
            end_excl = start + WINDOW
        # central 512 of interior; edges take remaining
        center_lo = start + (WINDOW - 512) // 2  # start+255
        center_hi = center_lo + 511  # inclusive
        if start == 1:
            keep_lo, keep_hi = 1, min(L, center_hi)
        elif end_excl - 1 >= L:
            keep_lo, keep_hi = max(1, center_lo), L
        else:
            keep_lo, keep_hi = center_lo, center_hi
        tiles.append((start, end_excl, keep_lo, keep_hi))
        if end_excl - 1 >= L:
            break
        start += 512
    # Deduplicate coverage: rebuild non-overlapping keep ranges greedily left-to-right
    covered = 0
    fixed = []
    for start, end_excl, keep_lo, keep_hi in tiles:
        keep_lo = max(keep_lo, covered + 1)
        if keep_lo <= keep_hi and keep_lo <= L:
            keep_hi = min(keep_hi, L)
            fixed.append((start, end_excl, keep_lo, keep_hi))
            covered = keep_hi
    if covered < L:
        # ensure last residues covered
        start = max(1, L - WINDOW + 1)
        end_excl = start + WINDOW
        fixed.append((start, end_excl, covered + 1, L))
    return fixed


def aa_token_ids(tokenizer) -> dict[str, int]:
    ids = {}
    for aa in AA20:
        tid = tokenizer.convert_tokens_to_ids(aa)
        if tid is None or tid == tokenizer.unk_token_id:
            raise RuntimeError(f"Bad token for {aa}")
        ids[aa] = tid
    return ids


def load_model(precision: str, device: torch.device):
    dtype = {"fp32": torch.float32, "fp16": torch.float16, "bf16": torch.bfloat16}[precision]
    tok = EsmTokenizer.from_pretrained(MODEL_ID)
    model = EsmForMaskedLM.from_pretrained(MODEL_ID, torch_dtype=dtype)
    model.eval()
    model.to(device)
    return tok, model, dtype


@torch.inference_mode()
def forward_logits(model, tokenizer, seq_slice: str, device, dtype):
    toks = tokenizer(seq_slice, return_tensors="pt", add_special_tokens=True)
    toks = {k: v.to(device) for k, v in toks.items()}
    # ESM expects input ids; cast not needed for ids
    out = model(**toks)
    # logits: [1, L+2, V] — strip cls/eos
    logits = out.logits[0, 1:-1, :].float()  # (L_slice, V) fp32 for numeric stability of log_softmax
    return logits


def log_softmax_aa(logits_row: torch.Tensor, aa_ids: dict[str, int]) -> dict[str, float]:
    # logits_row: (V,)
    logp = torch.log_softmax(logits_row, dim=-1)
    return {aa: float(logp[aa_ids[aa]].item()) for aa in AA20}


def vram_peaks_mb() -> tuple[float, float]:
    if not torch.cuda.is_available():
        return 0.0, 0.0
    alloc = torch.cuda.max_memory_allocated() / (1024 * 1024)
    reserved = torch.cuda.max_memory_reserved() / (1024 * 1024)
    return alloc, reserved


def reset_vram_peaks():
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()


# --------------- M1 ---------------
@torch.inference_mode()
def run_m1(gene_info, sites, tokenizer, model, device, dtype, aa_ids):
    seq = gene_info["seq"]
    L = gene_info["L"]
    logprobs = np.full((L, 20), np.nan, dtype=np.float32)
    embed = np.full((L, 1280), np.nan, dtype=np.float32)
    aa_index = {a: i for i, a in enumerate(AA20)}

    reset_vram_peaks()
    t0 = time.perf_counter()
    tiles = make_tiles(L)
    for start, end_excl, keep_lo, keep_hi in tiles:
        sl = seq[start - 1 : end_excl]
        toks = tokenizer(sl, return_tensors="pt", add_special_tokens=True)
        toks = {k: v.to(device) for k, v in toks.items()}
        out = model(**toks, output_hidden_states=True)
        logits = out.logits[0, 1:-1, :].float()  # (len(sl), V)
        h = out.hidden_states[-1][0, 1:-1, :].float()  # (len(sl), 1280)
        for p in range(keep_lo, keep_hi + 1):
            local = p - start  # 0-based in slice
            lp = torch.log_softmax(logits[local], dim=-1)
            for aa, i in aa_index.items():
                logprobs[p - 1, i] = float(lp[aa_ids[aa]].item())
            embed[p - 1] = h[local].cpu().numpy()
    elapsed = time.perf_counter() - t0
    alloc, reserved = vram_peaks_mb()

    # LLR for selected sites vs WT AA
    llrs = []
    for p in sites:
        wt = seq[p - 1]
        if wt not in aa_index:
            continue
        wt_lp = logprobs[p - 1, aa_index[wt]]
        for alt in AA20:
            if alt == wt:
                continue
            alt_lp = logprobs[p - 1, aa_index[alt]]
            llrs.append(alt_lp - wt_lp)

    return {
        "wt_aa_logprobs": logprobs,
        "wt_embed": embed,
        "elapsed_s": elapsed,
        "peak_allocated_vram_mb": alloc,
        "peak_reserved_vram_mb": reserved,
        "n_tiles": len(tiles),
        "n_sites": int(len(sites)),
        "mean_llr": float(np.mean(llrs)) if llrs else float("nan"),
    }


# --------------- M2 ---------------
@torch.inference_mode()
def run_m2(gene_info, sites, tokenizer, model, device, dtype, aa_ids, batch_size=2):
    seq = gene_info["seq"]
    L = gene_info["L"]
    logprobs = np.full((L, 20), np.nan, dtype=np.float32)
    embed = np.full((L, 1280), np.nan, dtype=np.float32)
    aa_index = {a: i for i, a in enumerate(AA20)}
    mask_id = tokenizer.mask_token_id

    reset_vram_peaks()
    t0 = time.perf_counter()
    sites_list = [int(p) for p in sites]
    i = 0
    bs = batch_size
    while i < len(sites_list):
        chunk = sites_list[i : i + bs]
        try:
            input_ids_list = []
            attn_list = []
            locals_p = []
            for p in chunk:
                start, end_excl, p_local = window_bounds(L, p)
                sl = seq[start - 1 : end_excl]
                if len(sl) != min(L, WINDOW):
                    # Force exact window length (guard against off-by-one)
                    if L > WINDOW:
                        start = max(1, min(p - 511, L - WINDOW + 1))
                        end_excl = start + WINDOW
                        sl = seq[start - 1 : end_excl]
                        p_local = p - start + 1
                toks = tokenizer(
                    sl,
                    return_tensors="pt",
                    add_special_tokens=True,
                    padding="max_length",
                    max_length=min(L, WINDOW) + 2,
                    truncation=True,
                )
                ids = toks["input_ids"].clone()
                # CLS at 0; residue p_local at index p_local
                ids[0, p_local] = mask_id
                input_ids_list.append(ids)
                attn_list.append(toks["attention_mask"])
                locals_p.append((p, p_local, start))
            input_ids = torch.cat(input_ids_list, dim=0).to(device)
            attn = torch.cat(attn_list, dim=0).to(device)
            out = model(input_ids=input_ids, attention_mask=attn, output_hidden_states=True)
            logits = out.logits[:, 1:-1, :].float()
            h = out.hidden_states[-1][:, 1:-1, :].float()
            for bi, (p, p_local, _start) in enumerate(locals_p):
                local0 = p_local - 1  # 0-based residue index in logits
                lp = torch.log_softmax(logits[bi, local0], dim=-1)
                for aa, ai in aa_index.items():
                    logprobs[p - 1, ai] = float(lp[aa_ids[aa]].item())
                embed[p - 1] = h[bi, local0].cpu().numpy()
            i += bs
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            if bs == 1:
                raise
            bs = max(1, bs // 2)
            print(f"    M2 OOM → retry batch_size={bs}")
    elapsed = time.perf_counter() - t0
    alloc, reserved = vram_peaks_mb()

    llrs = []
    for p in sites_list:
        wt = seq[p - 1]
        if wt not in aa_index:
            continue
        wt_lp = logprobs[p - 1, aa_index[wt]]
        for alt in AA20:
            if alt == wt:
                continue
            llrs.append(logprobs[p - 1, aa_index[alt]] - wt_lp)

    return {
        "masked_aa_logprobs": logprobs,
        "masked_site_embed": embed,
        "elapsed_s": elapsed,
        "peak_allocated_vram_mb": alloc,
        "peak_reserved_vram_mb": reserved,
        "batch_size_final": bs,
        "n_sites": len(sites_list),
        "mean_llr": float(np.mean(llrs)) if llrs else float("nan"),
    }


# --------------- M3 ---------------
@torch.inference_mode()
def run_m3(gene_info, variants, tokenizer, model, device, dtype):
    """variants: list of (pos_1idx, ref, alt). Returns deltas and telemetry."""
    seq = gene_info["seq"]
    L = gene_info["L"]
    # Precompute WT embeds at needed windows — reuse M1-style single WT pass tiles for base
    # Then one pass per mutant.
    reset_vram_peaks()
    t0 = time.perf_counter()

    # WT embeddings for all positions via tiles
    wt_embed = np.full((L, 1280), np.nan, dtype=np.float32)
    for start, end_excl, keep_lo, keep_hi in make_tiles(L):
        sl = seq[start - 1 : end_excl]
        toks = tokenizer(sl, return_tensors="pt", add_special_tokens=True)
        toks = {k: v.to(device) for k, v in toks.items()}
        out = model(**toks, output_hidden_states=True)
        h = out.hidden_states[-1][0, 1:-1, :].float()
        for p in range(keep_lo, keep_hi + 1):
            wt_embed[p - 1] = h[p - start].cpu().numpy()

    deltas = []
    for p, ref, alt in variants:
        if seq[p - 1] != ref:
            continue
        start, end_excl, p_local = window_bounds(L, p)
        sl_list = list(seq[start - 1 : end_excl])
        sl_list[p_local - 1] = alt
        mut_seq = "".join(sl_list)
        toks = tokenizer(mut_seq, return_tensors="pt", add_special_tokens=True)
        toks = {k: v.to(device) for k, v in toks.items()}
        out = model(**toks, output_hidden_states=True)
        # CLS at index 0 → residue p_local at index p_local
        h_mut = out.hidden_states[-1][0, p_local, :].float().cpu().numpy()
        delta = h_mut - wt_embed[p - 1]
        deltas.append(delta)

    elapsed = time.perf_counter() - t0
    alloc, reserved = vram_peaks_mb()
    deltas_arr = np.stack(deltas, axis=0) if deltas else np.zeros((0, 1280), dtype=np.float32)
    return {
        "deltas": deltas_arr,
        "elapsed_s": elapsed,
        "peak_allocated_vram_mb": alloc,
        "peak_reserved_vram_mb": reserved,
        "n_variants": len(deltas),
        "mean_delta_l2": float(np.linalg.norm(deltas_arr, axis=1).mean()) if len(deltas) else float("nan"),
    }


def sample_variants_for_parity_and_m3(genes, sites_map, n_parity_per=25, n_m3=500):
    rng = np.random.default_rng(SEED)
    parity = []
    m3 = []
    for gene, info in genes.items():
        seq = info["seq"]
        sites = sites_map[gene]
        # pick positions with standard AA
        valid = [int(p) for p in sites if seq[p - 1] in AA20]
        rng.shuffle(valid)
        for p in valid[:n_parity_per]:
            wt = seq[p - 1]
            alts = [a for a in AA20 if a != wt]
            alt = alts[int(rng.integers(0, len(alts)))]
            parity.append((gene, p, wt, alt))
        # M3 pool: more variants from this gene
        take = n_m3 // 2 if gene == "PTEN" else n_m3 - (n_m3 // 2)
        for p in valid[: max(take, n_parity_per)]:
            wt = seq[p - 1]
            alts = [a for a in AA20 if a != wt]
            alt = alts[int(rng.integers(0, len(alts)))]
            m3.append((gene, p, wt, alt))
    # trim m3
    rng.shuffle(m3)
    m3 = m3[:n_m3]
    return parity, m3


@torch.inference_mode()
def llr_one(model, tokenizer, seq, p, wt, alt, device, aa_ids, mode="M1"):
    L = len(seq)
    start, end_excl, p_local = window_bounds(L, p)
    sl = seq[start - 1 : end_excl]
    if mode == "M1":
        toks = tokenizer(sl, return_tensors="pt", add_special_tokens=True)
        toks = {k: v.to(device) for k, v in toks.items()}
        logits = model(**toks).logits[0, p_local, :].float()  # CLS at 0
        logp = torch.log_softmax(logits, dim=-1)
        return float((logp[aa_ids[alt]] - logp[aa_ids[wt]]).item())
    elif mode == "M2":
        toks = tokenizer(sl, return_tensors="pt", add_special_tokens=True)
        ids = toks["input_ids"].clone()
        ids[0, p_local] = tokenizer.mask_token_id
        attn = toks["attention_mask"].to(device)
        logits = model(input_ids=ids.to(device), attention_mask=attn).logits[0, p_local, :].float()
        logp = torch.log_softmax(logits, dim=-1)
        return float((logp[aa_ids[alt]] - logp[aa_ids[wt]]).item())
    else:
        raise ValueError(mode)


def run_fp32_parity(genes, parity_vars, device_gpu):
    """Compare bf16/fp16 vs fp32 on fixed 50 mutations (M1 + M2 LLR)."""
    rows = []
    # FP32 on GPU if possible else CPU
    device_fp32 = device_gpu
    try:
        tok, model_fp32, _ = load_model("fp32", device_fp32)
        # smoke
        _ = llr_one(model_fp32, tok, genes["PTEN"]["seq"], parity_vars[0][1], parity_vars[0][2], parity_vars[0][3], device_fp32, aa_token_ids(tok), "M1")
        print("  FP32 reference on GPU")
    except torch.cuda.OutOfMemoryError:
        torch.cuda.empty_cache()
        device_fp32 = torch.device("cpu")
        tok, model_fp32, _ = load_model("fp32", device_fp32)
        print("  FP32 reference on CPU (GPU OOM)")

    aa_ids = aa_token_ids(tok)
    ref = {"M1": [], "M2": []}
    for gene, p, wt, alt in parity_vars:
        seq = genes[gene]["seq"]
        for mode in ("M1", "M2"):
            ref[mode].append(llr_one(model_fp32, tok, seq, p, wt, alt, device_fp32, aa_ids, mode))
    del model_fp32
    torch.cuda.empty_cache()

    for prec in ("bf16", "fp16"):
        tok_p, model_p, _ = load_model(prec, device_gpu)
        aa_ids = aa_token_ids(tok_p)
        for mode in ("M1", "M2"):
            vals = []
            for gene, p, wt, alt in parity_vars:
                seq = genes[gene]["seq"]
                vals.append(llr_one(model_p, tok_p, seq, p, wt, alt, device_gpu, aa_ids, mode))
            ref_a = np.asarray(ref[mode], dtype=np.float64)
            tst_a = np.asarray(vals, dtype=np.float64)
            mad = float(np.max(np.abs(ref_a - tst_a)))
            mean_ad = float(np.mean(np.abs(ref_a - tst_a)))
            rho = float(spearmanr(ref_a, tst_a).correlation)
            ok = (rho >= 0.999) and (mean_ad < 0.02)
            rows.append(
                {
                    "precision": prec,
                    "mode": mode,
                    "n": len(vals),
                    "max_abs_diff": mad,
                    "mean_abs_diff": mean_ad,
                    "spearman_vs_fp32": rho,
                    "pass": ok,
                }
            )
            print(f"  {prec} {mode}: mean_abs={mean_ad:.6f} max_abs={mad:.6f} rho={rho:.6f} pass={ok}")
        del model_p
        torch.cuda.empty_cache()

    # free fp32 cpu if any
    return rows


def cache_path(acc: str, sha: str) -> Path:
    return CACHE_DIR / f"{acc}_{sha[:12]}.npz"


def write_cache(gene_info, m1, m2, precision, meta_extra=None):
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    path = cache_path(gene_info["acc"], gene_info["seq_sha256"])
    meta = {
        "model_id": MODEL_ID,
        "precision": precision,
        "window_len": WINDOW,
        "seq_sha256": gene_info["seq_sha256"],
        "gene": gene_info["gene"],
        "uniprot_accession": gene_info["acc"],
        "L": gene_info["L"],
        "esm_pkg": "transformers",
    }
    if meta_extra:
        meta.update(meta_extra)
    payload = {
        "wt_aa_logprobs": m1["wt_aa_logprobs"].astype(np.float16),
        "wt_embed": m1["wt_embed"].astype(np.float16),
        "masked_aa_logprobs": m2["masked_aa_logprobs"].astype(np.float16),
        "masked_site_embed": m2["masked_site_embed"].astype(np.float16),
        "cache_meta": np.asarray(json.dumps(meta)),
    }
    np.savez_compressed(path, **payload)
    kb = path.stat().st_size / 1024
    return path, kb


def parse_missense_from_clinmave(path: Path, seq: str, limit=2000):
    """Optional QC sanity: count missense that match UniProt ref."""
    df = pd.read_csv(path)
    miss = df[df["Molecular consequence"].astype(str).str.contains("Missense", case=False, na=False)].copy()
    # Identifier like NM_...(GENE):c.xxx (p.Arg130Gln) or p.Xxx
    import re

    pat = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*)")
    three = {
        "Ala": "A",
        "Arg": "R",
        "Asn": "N",
        "Asp": "D",
        "Cys": "C",
        "Gln": "Q",
        "Glu": "E",
        "Gly": "G",
        "His": "H",
        "Ile": "I",
        "Leu": "L",
        "Lys": "K",
        "Met": "M",
        "Phe": "F",
        "Pro": "P",
        "Ser": "S",
        "Thr": "T",
        "Trp": "W",
        "Tyr": "Y",
        "Val": "V",
    }
    ok = 0
    bad = 0
    for ident in miss["Identifier"].astype(str):
        m = pat.search(ident)
        if not m:
            continue
        ref3, pos, alt3 = m.group(1), int(m.group(2)), m.group(3)
        if alt3 == "*" or ref3 not in three:
            continue
        ref = three[ref3]
        if pos < 1 or pos > len(seq):
            bad += 1
            continue
        if seq[pos - 1] == ref:
            ok += 1
        else:
            bad += 1
        if ok + bad >= limit:
            break
    return {"n_missense_rows": int(len(miss)), "ref_match_ok": ok, "ref_match_bad": bad}


def main():
    print("=== Phase 2 ESM-2 650M micro-benchmark ===")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device} {torch.cuda.get_device_name(0) if device.type=='cuda' else ''}")

    genes = load_genes()
    sites_map = choose_sites(genes)

    # Prerequisite: ClinMAVE files exist
    for gene in genes:
        p = CLINMAVE / f"{gene}.csv"
        assert p.exists(), p
        chk = parse_missense_from_clinmave(p, genes[gene]["seq"])
        print(f"  ClinMAVE {gene}: {chk}")

    parity_vars, m3_vars = sample_variants_for_parity_and_m3(genes, sites_map)
    print(f"Parity mutations: {len(parity_vars)}; M3 variants: {len(m3_vars)}")

    # ---- FP32 parity ----
    print("\n[1/4] FP32 parity (bf16 & fp16)...")
    parity_rows = run_fp32_parity(genes, parity_vars, device)
    PARITY_CSV.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(parity_rows).to_csv(PARITY_CSV, index=False)
    parity_pass = all(r["pass"] for r in parity_rows)
    lock_prec = "bf16" if parity_pass else "fp32"
    # Prefer bf16 if both pass; else fp16 if it passes; else fp32
    bf_ok = all(r["pass"] for r in parity_rows if r["precision"] == "bf16")
    fp16_ok = all(r["pass"] for r in parity_rows if r["precision"] == "fp16")
    if bf_ok:
        lock_prec = "bf16"
    elif fp16_ok:
        lock_prec = "fp16"
    else:
        lock_prec = "fp32"
    print(f"Locked precision for cache: {lock_prec}")

    # ---- Load locked model ----
    print(f"\n[2/4] Load model ({lock_prec}) for M1/M2/M3...")
    tokenizer, model, dtype = load_model(lock_prec, device)
    aa_ids = aa_token_ids(tokenizer)

    tele_rows = []
    caches = {}

    for gene, info in genes.items():
        print(f"\n[3/4] Gene {gene} L={info['L']}")
        sites = sites_map[gene]

        print("  M1 WT-marginal...")
        m1 = run_m1(info, sites, tokenizer, model, device, dtype, aa_ids)
        print(
            f"    {m1['elapsed_s']:.2f}s  tiles={m1['n_tiles']}  "
            f"alloc={m1['peak_allocated_vram_mb']:.0f}MB reserved={m1['peak_reserved_vram_mb']:.0f}MB"
        )
        tele_rows.append(
            {
                "gene": gene,
                "uniprot": info["acc"],
                "L": info["L"],
                "mode": "M1",
                "n_sites": m1["n_sites"],
                "n_forward_passes": m1["n_tiles"],
                "wall_s_protein": m1["elapsed_s"],
                "ms_per_site": 1000.0 * m1["elapsed_s"] / max(m1["n_sites"], 1),
                "peak_allocated_vram_mb": m1["peak_allocated_vram_mb"],
                "peak_reserved_vram_mb": m1["peak_reserved_vram_mb"],
                "precision": lock_prec,
                "cache_kb": None,
                "mean_llr": m1["mean_llr"],
                "notes": f"tiles={m1['n_tiles']}",
            }
        )

        print("  M2 masked-marginal...")
        m2 = run_m2(info, sites, tokenizer, model, device, dtype, aa_ids, batch_size=2)
        print(
            f"    {m2['elapsed_s']:.2f}s  sites={m2['n_sites']} bs={m2['batch_size_final']}  "
            f"alloc={m2['peak_allocated_vram_mb']:.0f}MB reserved={m2['peak_reserved_vram_mb']:.0f}MB"
        )
        tele_rows.append(
            {
                "gene": gene,
                "uniprot": info["acc"],
                "L": info["L"],
                "mode": "M2",
                "n_sites": m2["n_sites"],
                "n_forward_passes": m2["n_sites"],
                "wall_s_protein": m2["elapsed_s"],
                "ms_per_site": 1000.0 * m2["elapsed_s"] / max(m2["n_sites"], 1),
                "peak_allocated_vram_mb": m2["peak_allocated_vram_mb"],
                "peak_reserved_vram_mb": m2["peak_reserved_vram_mb"],
                "precision": lock_prec,
                "cache_kb": None,
                "mean_llr": m2["mean_llr"],
                "notes": f"batch_size_final={m2['batch_size_final']}",
            }
        )

        path, kb = write_cache(info, m1, m2, lock_prec)
        caches[gene] = (path, kb)
        print(f"  Cache → {path.name} ({kb:.1f} KB)")
        # update cache_kb on both rows
        for row in tele_rows:
            if row["gene"] == gene and row["mode"] in ("M1", "M2"):
                row["cache_kb"] = kb

    # M3 across both genes
    print("\n[4/4] M3 mutant delta (500 variants)...")
    # split by gene
    for gene, info in genes.items():
        vars_g = [(p, r, a) for g, p, r, a in m3_vars if g == gene]
        if not vars_g:
            continue
        print(f"  M3 {gene}: {len(vars_g)} variants")
        m3 = run_m3(info, vars_g, tokenizer, model, device, dtype)
        print(
            f"    {m3['elapsed_s']:.2f}s  n={m3['n_variants']}  "
            f"alloc={m3['peak_allocated_vram_mb']:.0f}MB  mean||Δ||={m3['mean_delta_l2']:.3f}"
        )
        tele_rows.append(
            {
                "gene": gene,
                "uniprot": info["acc"],
                "L": info["L"],
                "mode": "M3",
                "n_sites": m3["n_variants"],
                "n_forward_passes": m3["n_variants"] + len(make_tiles(info["L"])),
                "wall_s_protein": m3["elapsed_s"],
                "ms_per_site": 1000.0 * m3["elapsed_s"] / max(m3["n_variants"], 1),
                "peak_allocated_vram_mb": m3["peak_allocated_vram_mb"],
                "peak_reserved_vram_mb": m3["peak_reserved_vram_mb"],
                "precision": lock_prec,
                "cache_kb": caches.get(gene, (None, None))[1],
                "mean_llr": m3["mean_delta_l2"],
                "notes": "mean_llr column holds mean_delta_l2 for M3",
            }
        )

    pd.DataFrame(tele_rows).to_csv(REPORT_CSV, index=False)
    print(f"\nWrote {REPORT_CSV}")

    # Decision note
    m2_rows = [r for r in tele_rows if r["mode"] == "M2"]
    m2_total_s = sum(r["wall_s_protein"] for r in m2_rows)
    m1_total_s = sum(r["wall_s_protein"] for r in tele_rows if r["mode"] == "M1")
    m2_affordable = m2_total_s < 3600  # heuristic: under 1h for 2-gene pilot sites
    decision = (
        "M2 compute-feasible on this 2-gene pilot; "
        "biological lock deferred to Phase 3 (≥10 assays M2 vs M1)."
        if m2_affordable
        else "M2 expensive on this hardware for scale; prefer M1 for Phase 5 unless Phase 3 justifies M2."
    )

    write_summary(tele_rows, parity_rows, lock_prec, caches, decision, parity_pass=bf_ok or fp16_ok)
    print(f"Wrote {SUMMARY_MD}")
    print("Decision:", decision)
    print("=== Phase 2 complete (no training) ===")


def write_summary(tele_rows, parity_rows, lock_prec, caches, decision, parity_pass):
    df = pd.DataFrame(tele_rows)
    lines = [
        "# Phase 2 Summary — ESM-2 650M Micro-Benchmark",
        "",
        "**Status:** Complete",
        "**Training?** **No.** Compute / VRAM / precision / caching pilot only.",
        f"**Device:** NVIDIA GeForce RTX 5060 Laptop GPU (8 GB)",
        f"**Model:** `{MODEL_ID}`",
        f"**Locked precision for cache:** `{lock_prec}`",
        "",
        "## Deliverables",
        "",
        "| Artifact | Status |",
        "|----------|--------|",
        f"| `reports/esm_microbench_rtx5060.csv` | Done |",
        f"| `reports/esm_microbench_fp32_parity.csv` | Done |",
        f"| `data/cache/esm650m_v1.2/*.npz` | Done ({len(caches)} proteins) |",
        f"| `reports/PHASE2_SUMMARY.md` | Done |",
        "",
        "## FP32 parity (50 mutations: 25 PTEN + 25 BRCA1)",
        "",
        "| Precision | Mode | mean_abs_diff | max_abs_diff | Spearman | Pass |",
        "|-----------|------|---------------|--------------|----------|------|",
    ]
    for r in parity_rows:
        lines.append(
            f"| {r['precision']} | {r['mode']} | {r['mean_abs_diff']:.6f} | {r['max_abs_diff']:.6f} | {r['spearman_vs_fp32']:.6f} | {r['pass']} |"
        )
    lines += [
        "",
        f"Gate: ρ ≥ 0.999 and mean_abs_diff < 0.02 → **{'PASS' if parity_pass else 'FAIL'}** for at least one low precision.",
        "",
        "## Telemetry",
        "",
        "| Gene | Mode | Sites | Wall (s) | ms/site | Alloc MB | Reserved MB | Cache KB |",
        "|------|------|------:|---------:|--------:|---------:|------------:|---------:|",
    ]
    for r in tele_rows:
        kb = f"{r['cache_kb']:.1f}" if r["cache_kb"] is not None else "—"
        lines.append(
            f"| {r['gene']} | {r['mode']} | {r['n_sites']} | {r['wall_s_protein']:.2f} | "
            f"{r['ms_per_site']:.1f} | {r['peak_allocated_vram_mb']:.0f} | {r['peak_reserved_vram_mb']:.0f} | {kb} |"
        )
    lines += [
        "",
        "## Windowing",
        "",
        f"- PTEN L=403 ≤ 1022 → full-length, no crop.",
        f"- BRCA1 L=1863 > 1022 → centered window / tiled WT-marginal (stride 512, keep central 512).",
        "",
        "## Pre-registered LLR sign",
        "",
        "`LLR = log P(mut) − log P(wt)` (more negative → more deleterious). Not flipped post-hoc.",
        "",
        "## Decision (protocol §2.3)",
        "",
        decision,
        "",
        "## Not done (by design)",
        "",
        "- Full ClinMAVE ESM cache",
        "- Ensemble v4 / Gate A/B training",
        "- Claiming M2 biological superiority from 2 genes",
        "",
    ]
    SUMMARY_MD.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
