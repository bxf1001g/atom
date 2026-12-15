"""
Phase 4B Step 1 — ProteinMPNN 3-gene micro-benchmark (PTEN, TP53, BRCA2).

STOP after this script. Do not start full 504-gene caching.
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
MPNN_ROOT = ROOT / "external" / "ProteinMPNN"
sys.path.insert(0, str(MPNN_ROOT))

from protein_mpnn_utils import ProteinMPNN, parse_PDB_biounits  # noqa: E402

REPORTS = ROOT / "reports"
PDB_DIR = ROOT / "data" / "cache" / "afdb_v1" / "pdbs"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
CLINVAR = ROOT / "data" / "clinvar" / "clinvar_missense_expanded.csv"
CKPT = MPNN_ROOT / "vanilla_model_weights" / "v_48_020.pt"

AA20 = "ACDEFGHIKLMNPQRSTVWY"
MPNN_ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"  # official ProteinMPNN (21); drop X
AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
PAT = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\b")
GENES = ["PTEN", "TP53", "BRCA2"]
K_ORDERS = 8


def verify_alphabet() -> dict:
    """Explicit alphabet verification — map by letter, never by assumed index order."""
    assert MPNN_ALPHABET == "ACDEFGHIKLMNPQRSTVWYX"
    assert AA20 == MPNN_ALPHABET[:20]
    assert MPNN_ALPHABET[20] == "X"
    # letter→index maps
    mpnn_idx = {a: i for i, a in enumerate(MPNN_ALPHABET)}
    aa20_idx = {a: i for i, a in enumerate(AA20)}
    # Critical: AA20 letters must match MPNN indices 0..19 exactly
    for a in AA20:
        assert mpnn_idx[a] == aa20_idx[a], f"index mismatch for {a}: MPNN={mpnn_idx[a]} AA20={aa20_idx[a]}"
    # ESM-style vs MPNN order differ (ESM often uses different ordering in some tools)
    # Document that we NEVER use raw index 0..19 without letter remapping from MPNN logits
    remap = [mpnn_idx[a] for a in AA20]  # should be identity 0..19
    assert remap == list(range(20))
    print("ALPHABET OK:")
    print(f"  ProteinMPNN alphabet = '{MPNN_ALPHABET}' (len={len(MPNN_ALPHABET)})")
    print(f"  AA20 (drop X)         = '{AA20}' (len={len(AA20)})")
    print(f"  letter→index map: " + ", ".join(f"{a}:{mpnn_idx[a]}" for a in AA20))
    print(f"  X index (dropped)     = {mpnn_idx['X']}")
    return {"mpnn_alphabet": MPNN_ALPHABET, "aa20": AA20, "x_index": 20, "remap_identity": True}


def load_model(device: torch.device) -> ProteinMPNN:
    ckpt = torch.load(CKPT, map_location=device, weights_only=False)
    model = ProteinMPNN(
        ca_only=False,
        num_letters=21,
        node_features=128,
        edge_features=128,
        hidden_dim=128,
        num_encoder_layers=3,
        num_decoder_layers=3,
        augment_eps=0.0,  # no noise at inference
        k_neighbors=ckpt["num_edges"],
    )
    model.to(device)
    model.load_state_dict(ckpt["model_state_dict"])
    model.eval()
    print(f"Loaded {CKPT.name} | noise_level={ckpt.get('noise_level')} | num_edges={ckpt['num_edges']} | device={device}")
    return model


def parse_backbone_pdb(pdb_path: Path) -> tuple[np.ndarray, str]:
    """Return (L,4,3) N/CA/C/O coords and 1-letter CA sequence string."""
    xyz, seqs = parse_PDB_biounits(str(pdb_path), atoms=["N", "CA", "C", "O"], chain=None)
    if xyz is None or (isinstance(xyz, float) and np.isnan(xyz)):
        raise RuntimeError(f"Failed to parse {pdb_path}")
    seq = seqs[0] if isinstance(seqs, (list, tuple, np.ndarray)) else seqs
    # parse_PDB may return '-' for gaps; strip trailing gaps but keep internal for alignment check
    return np.asarray(xyz, dtype=np.float32), str(seq)


def find_afdb_pdbs(uniprot: str) -> list[Path]:
    """Prefer canonical F1 (and Fk for long proteins); skip isoform -2/-3 variants when canonical exists."""
    # Long-protein fragments: AF-{acc}-F{k}-model_v6.pdb
    frags = sorted(PDB_DIR.glob(f"AF-{uniprot}-F*-model_v*.pdb"))
    if frags:
        # Sort by fragment number
        def frag_key(p: Path):
            m = re.search(r"-F(\d+)-", p.name)
            return int(m.group(1)) if m else 999
        return sorted(frags, key=frag_key)
    # Short proteins: AF-{acc}-F1.pdb preferred over isoform AF-{acc}-2-F1.pdb
    canon = PDB_DIR / f"AF-{uniprot}-F1.pdb"
    if canon.exists():
        return [canon]
    alts = sorted(PDB_DIR.glob(f"AF-{uniprot}-F1.pdb")) + sorted(PDB_DIR.glob(f"AF-{uniprot}-*-F1.pdb"))
    return alts


def stitch_backbone(uniprot: str, canonical_seq: str) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Stitch (N,CA,C,O) across AFDB fragments via exact CA-seq substring match.
    Overlaps: keep residue from fragment with largest margin from fragment ends.
    Returns coords (L,4,3), valid mask (L,), coverage float.
    """
    L = len(canonical_seq)
    coords = np.full((L, 4, 3), np.nan, dtype=np.float32)
    best_margin = np.full(L, -1, dtype=np.int32)
    pdbs = find_afdb_pdbs(uniprot)
    if not pdbs:
        raise FileNotFoundError(f"No AFDB PDBs for {uniprot} in {PDB_DIR}")
    for pdb in pdbs:
        xyz, frag_seq = parse_backbone_pdb(pdb)
        # Drop gap residues from frag_seq alignment if present
        if "-" in frag_seq:
            keep = [i for i, a in enumerate(frag_seq) if a != "-"]
            frag_seq_clean = "".join(frag_seq[i] for i in keep)
            xyz = xyz[keep]
        else:
            frag_seq_clean = frag_seq
        start0 = canonical_seq.find(frag_seq_clean)
        if start0 < 0 and len(frag_seq_clean) > 50:
            start0 = canonical_seq.find(frag_seq_clean[10:-10])
            if start0 >= 0:
                start0 -= 10
        if start0 < 0:
            print(f"  substring miss {pdb.name} len={len(frag_seq_clean)}")
            continue
        frag_start = start0 + 1
        frag_end = frag_start + len(frag_seq_clean) - 1
        for i, aa in enumerate(frag_seq_clean):
            abs_pos = frag_start + i
            if not (1 <= abs_pos <= L):
                continue
            if canonical_seq[abs_pos - 1] != aa:
                continue
            # Require finite backbone atoms
            if not np.isfinite(xyz[i]).all():
                continue
            margin = min(abs_pos - frag_start, frag_end - abs_pos)
            if margin >= best_margin[abs_pos - 1]:
                best_margin[abs_pos - 1] = margin
                coords[abs_pos - 1] = xyz[i]
    valid = np.isfinite(coords).all(axis=(1, 2))
    coverage = float(valid.mean())
    return coords, valid, coverage


def tied_batch(coords: np.ndarray, valid: np.ndarray, seq: str, device: torch.device):
    """Build ProteinMPNN batch for a single chain — full length, mask=0 on missing backbone."""
    L = len(seq)
    X = torch.tensor(coords, dtype=torch.float32, device=device).unsqueeze(0)  # (1,L,4,3)
    X = torch.nan_to_num(X, nan=0.0)
    mask = torch.tensor(valid.astype(np.float32), device=device).unsqueeze(0)
    # Score all positions that have backbone coords (chain_M ∩ mask)
    chain_M = mask.clone()
    residue_idx = torch.arange(L, dtype=torch.long, device=device).unsqueeze(0)
    chain_encoding_all = torch.ones((1, L), dtype=torch.long, device=device)
    S = torch.tensor(
        [MPNN_ALPHABET.index(a) if a in MPNN_ALPHABET else 20 for a in seq],
        dtype=torch.long,
        device=device,
    ).unsqueeze(0)
    abs_idx = np.where(valid)[0]
    return {"X": X, "S": S, "mask": mask, "chain_M": chain_M,
            "residue_idx": residue_idx, "chain_encoding_all": chain_encoding_all,
            "abs_idx": abs_idx}


@torch.inference_mode()
def run_uncond(model, batch) -> np.ndarray:
    logp = model.unconditional_probs(
        batch["X"], batch["mask"], batch["residue_idx"], batch["chain_encoding_all"]
    )  # (1,L,21)
    return logp[0].float().cpu().numpy()


@torch.inference_mode()
def run_cond_exact(model, batch, seed: int = 0, max_positions: int | None = None) -> tuple[np.ndarray, int]:
    """
    Exact conditional_probs. If max_positions is set, only score that many valid sites
    (for rate estimation on long proteins); remaining rows stay 0.
    Returns (logp[L,21], n_scored).
    """
    torch.manual_seed(seed)
    device = batch["X"].device
    X, S, mask = batch["X"], batch["S"], batch["mask"]
    chain_M = batch["chain_M"] * mask
    residue_idx = batch["residue_idx"]
    chain_encoding_all = batch["chain_encoding_all"]
    randn = torch.randn(chain_M.shape, device=device)

    from protein_mpnn_utils import gather_nodes, cat_neighbors_nodes

    E, E_idx = model.features(X, mask, residue_idx, chain_encoding_all)
    h_V_enc = torch.zeros((E.shape[0], E.shape[1], E.shape[-1]), device=device)
    h_E = model.W_e(E)
    mask_attend = gather_nodes(mask.unsqueeze(-1), E_idx).squeeze(-1)
    mask_attend = mask.unsqueeze(-1) * mask_attend
    for layer in model.encoder_layers:
        h_V_enc, h_E = layer(h_V_enc, h_E, E_idx, mask, mask_attend)

    h_S = model.W_s(S)
    h_ES = cat_neighbors_nodes(h_S, h_E, E_idx)
    h_EX_encoder = cat_neighbors_nodes(torch.zeros_like(h_S), h_E, E_idx)
    h_EXV_encoder = cat_neighbors_nodes(h_V_enc, h_EX_encoder, E_idx)

    idx_to_loop = torch.nonzero(chain_M[0] > 0.5, as_tuple=False).view(-1).tolist()
    if max_positions is not None:
        idx_to_loop = idx_to_loop[: int(max_positions)]
    log_conditional_probs = torch.zeros([X.shape[0], chain_M.shape[1], 21], device=device).float()
    scored = np.zeros(chain_M.shape[1], dtype=bool)
    mask_size = E_idx.shape[1]
    tri = (1 - torch.triu(torch.ones(mask_size, mask_size, device=device)))

    t_loop0 = time.perf_counter()
    for n, idx in enumerate(idx_to_loop):
        h_V = torch.clone(h_V_enc)
        order_mask = torch.zeros(chain_M.shape[1], device=device).float()
        order_mask[idx] = 1.0
        decoding_order = torch.argsort((order_mask[None, ] + 0.0001) * (torch.abs(randn)))
        permutation_matrix_reverse = F.one_hot(decoding_order, num_classes=mask_size).float()
        order_mask_backward = torch.einsum(
            "ij, biq, bjp->bqp", tri, permutation_matrix_reverse, permutation_matrix_reverse
        )
        mask_attend_d = torch.gather(order_mask_backward, 2, E_idx).unsqueeze(-1)
        mask_1D = mask.view([mask.size(0), mask.size(1), 1, 1])
        mask_bw = mask_1D * mask_attend_d
        mask_fw = mask_1D * (1.0 - mask_attend_d)
        h_EXV_encoder_fw = mask_fw * h_EXV_encoder
        for layer in model.decoder_layers:
            h_ESV = cat_neighbors_nodes(h_V, h_ES, E_idx)
            h_ESV = mask_bw * h_ESV + h_EXV_encoder_fw
            h_V = layer(h_V, h_ESV, mask)
        logits = model.W_out(h_V)
        log_probs = F.log_softmax(logits, dim=-1)
        log_conditional_probs[:, idx, :] = log_probs[:, idx, :]
        scored[idx] = True
        if (n + 1) % 50 == 0 or n == 0:
            elapsed = time.perf_counter() - t_loop0
            rate = elapsed / (n + 1)
            eta = rate * (len(idx_to_loop) - n - 1)
            print(f"    exact {n+1}/{len(idx_to_loop)}  elapsed={elapsed:.1f}s  ETA={eta:.1f}s", flush=True)

    return log_conditional_probs[0].float().cpu().numpy(), scored


@torch.inference_mode()
def run_cond_k_orders(model, batch, k: int = K_ORDERS) -> np.ndarray:
    """Average log_probs over K fixed-seed autoregressive decoding orders."""
    acc = None
    for seed in range(k):
        torch.manual_seed(seed)
        randn = torch.randn(batch["chain_M"].shape, device=batch["X"].device)
        logp = model(
            batch["X"], batch["S"], batch["mask"], batch["chain_M"],
            batch["residue_idx"], batch["chain_encoding_all"], randn,
        )  # (1,L,21)
        arr = logp[0].float().cpu().numpy()
        acc = arr if acc is None else acc + arr
    return acc / k


def to_aa20(logp: np.ndarray, abs_idx: np.ndarray) -> np.ndarray:
    """Map (L,21) MPNN logprobs → (L,20) AA20 table (drop X); NaN where backbone missing."""
    L = logp.shape[0]
    out = np.full((L, 20), np.nan, dtype=np.float32)
    cols = [MPNN_ALPHABET.index(a) for a in AA20]
    out[abs_idx] = logp[abs_idx][:, cols].astype(np.float32)
    return out


def parse_pchange(name: str):
    m = PAT.search(str(name))
    if not m:
        return None
    r, p, a = m.group(1), int(m.group(2)), m.group(3)
    r1, a1 = AA3.get(r), AA3.get(a)
    if r1 and a1 and r1 != a1:
        return r1, p, a1
    return None


def clinvar_auroc(gene: str, seq: str, cond_lp: np.ndarray, uncond_lp: np.ndarray) -> dict:
    cv = pd.read_csv(CLINVAR, usecols=["GeneSymbol", "Name", "label", "cohort_primary"])
    gdf = cv[cv["GeneSymbol"].astype(str).str.upper() == gene].copy()
    scores_cond, scores_uncond, labels = [], [], []
    for r in gdf.itertuples(index=False):
        pc = parse_pchange(r.Name)
        if pc is None:
            continue
        ref, pos, alt = pc
        if pos < 1 or pos > len(seq) or seq[pos - 1] != ref:
            continue
        if not np.isfinite(cond_lp[pos - 1]).all():
            continue
        ri, ai = AA20.index(ref), AA20.index(alt)
        # Pre-registered: MPNN_LLR = logP(mut) - logP(wt); clinical score = -LLR
        cond_llr = float(cond_lp[pos - 1, ai] - cond_lp[pos - 1, ri])
        uncond_llr = float(uncond_lp[pos - 1, ai] - uncond_lp[pos - 1, ri])
        scores_cond.append(-cond_llr)
        scores_uncond.append(-uncond_llr)
        labels.append(float(r.label))
    y = np.asarray(labels)
    out = {"gene": gene, "n": int(len(y)), "pi_plus": float(y.mean()) if len(y) else np.nan}
    if len(y) >= 20 and len(np.unique(y)) == 2:
        out["auroc_cond"] = float(roc_auc_score(y, scores_cond))
        out["auroc_uncond"] = float(roc_auc_score(y, scores_uncond))
    else:
        out["auroc_cond"] = np.nan
        out["auroc_uncond"] = np.nan
        out["note"] = "insufficient both-class variants"
    return out


def peak_vram_mb() -> float:
    if not torch.cuda.is_available():
        return 0.0
    return float(torch.cuda.max_memory_allocated() / (1024 ** 2))


def main():
    REPORTS.mkdir(parents=True, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print("=== Phase 4B Step 1 — ProteinMPNN Microbench ===")
    alpha_meta = verify_alphabet()

    model = load_model(device)
    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))

    rows = []
    for gene in GENES:
        print(f"\n--- {gene} ---")
        acc, seq = gene_map[gene]["acc"], gene_map[gene]["seq"]
        print(f"  UniProt={acc} L={len(seq)}")
        coords, valid, coverage = stitch_backbone(acc, seq)
        print(f"  backbone coverage={coverage:.4f} ({valid.sum()}/{len(seq)}) PDBs={len(find_afdb_pdbs(acc))}")
        batch = tied_batch(coords, valid, seq, device)
        n_valid = int(valid.sum())
        print(f"  MPNN input L={batch['X'].shape[1]} (masked valid={n_valid})")

        if torch.cuda.is_available():
            torch.cuda.reset_peak_memory_stats()
            torch.cuda.synchronize()

        # 1) Unconditional
        t0 = time.perf_counter()
        uncond_lp = run_uncond(model, batch)
        if torch.cuda.is_available():
            torch.cuda.synchronize()
        t_uncond = time.perf_counter() - t0
        vram_uncond = peak_vram_mb()

        # 2) Exact conditional_probs (O(L) decoder passes — may be slow)
        # For long proteins, first probe 40 positions to decide whether full exact is feasible.
        exact_extrapolated = False
        if torch.cuda.is_available():
            torch.cuda.reset_peak_memory_stats()
            torch.cuda.synchronize()
        if n_valid > 800:
            print(f"  probing exact rate on 40/{n_valid} positions...", flush=True)
            t0 = time.perf_counter()
            probe_lp, probe_scored = run_cond_exact(model, batch, seed=0, max_positions=40)
            if torch.cuda.is_available():
                torch.cuda.synchronize()
            t_probe = time.perf_counter() - t0
            n_probe = int(probe_scored.sum())
            s_per_1k_probe = t_probe / max(n_probe / 1000.0, 1e-9)
            t_exact_est = s_per_1k_probe * (n_valid / 1000.0)
            print(f"  probe: {t_probe:.2f}s for {n_probe} pos → {s_per_1k_probe:.1f} s/1000aa; "
                  f"full exact est={t_exact_est/60:.1f} min", flush=True)
            # Full exact only if estimated under ~12 min; else keep probe + extrapolate wall time
            if t_exact_est <= 720:
                print(f"  running full exact conditional_probs over {n_valid} positions...", flush=True)
                if torch.cuda.is_available():
                    torch.cuda.reset_peak_memory_stats()
                    torch.cuda.synchronize()
                t0 = time.perf_counter()
                cond_exact_lp, exact_scored = run_cond_exact(model, batch, seed=0, max_positions=None)
                if torch.cuda.is_available():
                    torch.cuda.synchronize()
                t_exact = time.perf_counter() - t0
                vram_exact = peak_vram_mb()
            else:
                cond_exact_lp = probe_lp
                exact_scored = probe_scored
                t_exact = t_exact_est  # report extrapolated full-protein wall time
                vram_exact = peak_vram_mb()
                exact_extrapolated = True
                print(f"  SKIP full exact (est {t_exact_est/60:.1f} min); "
                      f"report extrapolated wall time; Spearman on probe sites only", flush=True)
        else:
            print(f"  running exact conditional_probs over {n_valid} positions...", flush=True)
            t0 = time.perf_counter()
            cond_exact_lp, exact_scored = run_cond_exact(model, batch, seed=0, max_positions=None)
            if torch.cuda.is_available():
                torch.cuda.synchronize()
            t_exact = time.perf_counter() - t0
            vram_exact = peak_vram_mb()

        s_per_1k = t_exact / max(n_valid / 1000.0, 1e-9)
        use_exact = (s_per_1k < 3.0) and (not exact_extrapolated)
        print(f"  exact conditional_probs: {t_exact:.2f}s ({s_per_1k:.2f} s/1000aa)"
              f"{' [EXTRAPOLATED]' if exact_extrapolated else ''} → "
              f"{'USE exact' if use_exact else 'prefer K=8 (threshold 3s/1000aa)'}", flush=True)

        # 3) K=8 decoding-order average
        if torch.cuda.is_available():
            torch.cuda.reset_peak_memory_stats()
            torch.cuda.synchronize()
        t0 = time.perf_counter()
        cond_k_lp = run_cond_k_orders(model, batch, k=K_ORDERS)
        if torch.cuda.is_available():
            torch.cuda.synchronize()
        t_k = time.perf_counter() - t0
        vram_k = peak_vram_mb()

        # Agreement between exact and K=8 (Spearman on WT logprob at exact-scored sites)
        from scipy.stats import spearmanr
        ai = batch["abs_idx"]
        cmp_idx = np.where(exact_scored)[0]
        wt_idx = np.array(
            [MPNN_ALPHABET.index(seq[i]) if seq[i] in MPNN_ALPHABET else 20 for i in cmp_idx]
        )
        exact_wt = cond_exact_lp[cmp_idx, wt_idx]
        k_wt = cond_k_lp[cmp_idx, wt_idx]
        rho, _ = spearmanr(exact_wt, k_wt) if len(cmp_idx) >= 10 else (np.nan, None)
        print(f"  uncond={t_uncond:.3f}s VRAM={vram_uncond:.0f}MB | "
              f"exact={t_exact:.2f}s VRAM={vram_exact:.0f}MB | "
              f"K={K_ORDERS}={t_k:.3f}s VRAM={vram_k:.0f}MB | "
              f"Spearman(exact,K8 WT-lp)={rho:.4f} (n={len(cmp_idx)})")

        uncond_full = to_aa20(uncond_lp, ai)
        cond_exact_full = to_aa20(cond_exact_lp, ai)
        cond_k_full = to_aa20(cond_k_lp, ai)
        # Locked mode for clinical scoring: exact if fast enough else K8
        cond_locked = cond_exact_full if use_exact else cond_k_full
        locked_mode = "exact_conditional_probs" if use_exact else f"k{K_ORDERS}_order_avg"

        # ClinVar AUROC (PTEN, TP53 — and BRCA2 for completeness)
        auroc = clinvar_auroc(gene, seq, cond_locked, uncond_full)
        print(f"  ClinVar zero-shot: n={auroc['n']} π+={auroc['pi_plus']:.3f} | "
              f"-mpnn_cond AUROC={auroc['auroc_cond']} | -mpnn_uncond AUROC={auroc['auroc_uncond']}")

        rows.append({
            "gene": gene,
            "uniprot": acc,
            "L": len(seq),
            "n_valid": int(valid.sum()),
            "coverage": coverage,
            "t_uncond_s": t_uncond,
            "t_exact_cond_s": t_exact,
            "t_exact_per_1000aa_s": s_per_1k,
            "t_k8_s": t_k,
            "vram_uncond_mb": vram_uncond,
            "vram_exact_mb": vram_exact,
            "vram_k8_mb": vram_k,
            "spearman_exact_vs_k8_wt": float(rho) if rho == rho else np.nan,
            "exact_extrapolated": exact_extrapolated,
            "locked_cond_mode": locked_mode,
            "use_exact": use_exact,
            "clinvar_n": auroc["n"],
            "clinvar_pi_plus": auroc["pi_plus"],
            "auroc_neg_mpnn_cond": auroc["auroc_cond"],
            "auroc_neg_mpnn_uncond": auroc["auroc_uncond"],
            "alphabet": MPNN_ALPHABET,
            "aa20": AA20,
            "checkpoint": CKPT.name,
        })

    df = pd.DataFrame(rows)
    out = REPORTS / "phase4b_mpnn_microbench.csv"
    df.to_csv(out, index=False)
    print(f"\nWrote {out}")
    print("\n=== STEP 1 SUMMARY (STOP) ===")
    print(df.to_string(index=False))
    print("\nAlphabet verification:", alpha_meta)
    print("STOP — awaiting go for Steps 2–4.")


if __name__ == "__main__":
    main()
