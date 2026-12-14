"""
ProteinMPNN backbone log-prob cache (Phase 4B).

Writes data/cache/proteinmpnn_v1/{acc}_{sha12}.npz with:
  mpnn_uncond_aa_logprobs (L,20), mpnn_cond_aa_logprobs (L,20),
  coverage, k_orders, checkpoint, alphabet, seq_sha256, n_valid.
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F

ROOT = Path(__file__).resolve().parents[1]
MPNN_ROOT = ROOT / "external" / "ProteinMPNN"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(MPNN_ROOT))

from protein_mpnn_utils import ProteinMPNN, parse_PDB_biounits  # noqa: E402
from src.fetch_afdb_features import seq_sha256  # noqa: E402

CACHE_DIR = ROOT / "data" / "cache" / "proteinmpnn_v1"
PDB_DIR = ROOT / "data" / "cache" / "afdb_v1" / "pdbs"
CKPT = MPNN_ROOT / "vanilla_model_weights" / "v_48_020.pt"

MPNN_ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
AA20 = "ACDEFGHIKLMNPQRSTVWY"
K_ORDERS_DEFAULT = 16


def cache_path(acc: str, sha: str) -> Path:
    return CACHE_DIR / f"{acc}_{sha[:12]}.npz"


def find_afdb_pdbs(uniprot: str) -> list[Path]:
    frags = sorted(PDB_DIR.glob(f"AF-{uniprot}-F*-model_v*.pdb"))
    if frags:
        def frag_key(p: Path):
            m = re.search(r"-F(\d+)-", p.name)
            return int(m.group(1)) if m else 999
        return sorted(frags, key=frag_key)
    canon = PDB_DIR / f"AF-{uniprot}-F1.pdb"
    if canon.exists():
        return [canon]
    return sorted(PDB_DIR.glob(f"AF-{uniprot}-*-F1.pdb"))


def parse_backbone_pdb(pdb_path: Path) -> tuple[np.ndarray, str]:
    xyz, seqs = parse_PDB_biounits(str(pdb_path), atoms=["N", "CA", "C", "O"], chain=None)
    if xyz is None or (isinstance(xyz, float) and np.isnan(xyz)):
        raise RuntimeError(f"Failed to parse {pdb_path}")
    seq = seqs[0] if isinstance(seqs, (list, tuple, np.ndarray)) else seqs
    return np.asarray(xyz, dtype=np.float32), str(seq)


def stitch_backbone(uniprot: str, canonical_seq: str) -> tuple[np.ndarray, np.ndarray, float]:
    L = len(canonical_seq)
    coords = np.full((L, 4, 3), np.nan, dtype=np.float32)
    best_margin = np.full(L, -1, dtype=np.int32)
    pdbs = find_afdb_pdbs(uniprot)
    if not pdbs:
        return coords, np.zeros(L, dtype=bool), 0.0
    for pdb in pdbs:
        try:
            xyz, frag_seq = parse_backbone_pdb(pdb)
        except Exception as e:
            print(f"  [MPNN] parse fail {pdb.name}: {e}")
            continue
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
            continue
        frag_start = start0 + 1
        frag_end = frag_start + len(frag_seq_clean) - 1
        for i, aa in enumerate(frag_seq_clean):
            abs_pos = frag_start + i
            if not (1 <= abs_pos <= L):
                continue
            if canonical_seq[abs_pos - 1] != aa:
                continue
            if not np.isfinite(xyz[i]).all():
                continue
            margin = min(abs_pos - frag_start, frag_end - abs_pos)
            if margin >= best_margin[abs_pos - 1]:
                best_margin[abs_pos - 1] = margin
                coords[abs_pos - 1] = xyz[i]
    valid = np.isfinite(coords).all(axis=(1, 2))
    return coords, valid, float(valid.mean())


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
        augment_eps=0.0,
        k_neighbors=ckpt["num_edges"],
    )
    model.to(device)
    model.load_state_dict(ckpt["model_state_dict"])
    model.eval()
    return model


def _tied_batch(coords, valid, seq, device):
    L = len(seq)
    X = torch.tensor(coords, dtype=torch.float32, device=device).unsqueeze(0)
    X = torch.nan_to_num(X, nan=0.0)
    mask = torch.tensor(valid.astype(np.float32), device=device).unsqueeze(0)
    chain_M = mask.clone()
    residue_idx = torch.arange(L, dtype=torch.long, device=device).unsqueeze(0)
    chain_encoding_all = torch.ones((1, L), dtype=torch.long, device=device)
    S = torch.tensor(
        [MPNN_ALPHABET.index(a) if a in MPNN_ALPHABET else 20 for a in seq],
        dtype=torch.long,
        device=device,
    ).unsqueeze(0)
    return {
        "X": X, "S": S, "mask": mask, "chain_M": chain_M,
        "residue_idx": residue_idx, "chain_encoding_all": chain_encoding_all,
        "abs_idx": np.where(valid)[0],
    }


def _to_aa20(logp: np.ndarray, abs_idx: np.ndarray) -> np.ndarray:
    L = logp.shape[0]
    out = np.full((L, 20), np.nan, dtype=np.float32)
    cols = [MPNN_ALPHABET.index(a) for a in AA20]
    out[abs_idx] = logp[abs_idx][:, cols].astype(np.float32)
    return out


@torch.inference_mode()
def _run_uncond(model, batch) -> np.ndarray:
    logp = model.unconditional_probs(
        batch["X"], batch["mask"], batch["residue_idx"], batch["chain_encoding_all"]
    )
    return logp[0].float().cpu().numpy()


@torch.inference_mode()
def _run_cond_k_orders(model, batch, k: int) -> np.ndarray:
    acc = None
    for seed in range(k):
        torch.manual_seed(seed)
        randn = torch.randn(batch["chain_M"].shape, device=batch["X"].device)
        logp = model(
            batch["X"], batch["S"], batch["mask"], batch["chain_M"],
            batch["residue_idx"], batch["chain_encoding_all"], randn,
        )
        arr = logp[0].float().cpu().numpy()
        acc = arr if acc is None else acc + arr
    return acc / k


def _score_chain(model, coords, valid, seq, device, k_orders: int):
    """Score one contiguous chain; returns AA20 uncond/cond (L,20)."""
    if device.type == "cuda":
        torch.cuda.empty_cache()
    batch = _tied_batch(coords, valid, seq, device)
    try:
        uncond_lp = _run_uncond(model, batch)
        cond_lp = _run_cond_k_orders(model, batch, k=k_orders)
        if device.type == "cuda":
            torch.cuda.synchronize()
    except torch.cuda.OutOfMemoryError:
        torch.cuda.empty_cache()
        raise
    ai = batch["abs_idx"]
    return _to_aa20(uncond_lp, ai), _to_aa20(cond_lp, ai)


def _align_frag(canonical_seq: str, frag_seq: str) -> int | None:
    start0 = canonical_seq.find(frag_seq)
    if start0 >= 0:
        return start0
    if len(frag_seq) > 50:
        start0 = canonical_seq.find(frag_seq[10:-10])
        if start0 >= 0:
            return start0 - 10
    return None


def _score_by_fragments(
    uniprot: str,
    canonical_seq: str,
    model: ProteinMPNN,
    device: torch.device,
    k_orders: int,
) -> tuple[np.ndarray, np.ndarray, float, str]:
    """
    Run MPNN per AFDB fragment PDB and stitch logprobs onto the canonical sequence.
    Overlaps: keep residue from fragment with largest end-margin (same as backbone stitch).
    """
    L = len(canonical_seq)
    uncond = np.full((L, 20), np.nan, np.float32)
    cond = np.full((L, 20), np.nan, np.float32)
    best_margin = np.full(L, -1, dtype=np.int32)
    pdbs = find_afdb_pdbs(uniprot)
    mode = "fragments"
    n_ok = 0
    for pdb in pdbs:
        try:
            xyz, frag_seq = parse_backbone_pdb(pdb)
        except Exception as e:
            print(f"  [MPNN] parse fail {pdb.name}: {e}")
            continue
        if "-" in frag_seq:
            keep = [i for i, a in enumerate(frag_seq) if a != "-"]
            frag_seq_clean = "".join(frag_seq[i] for i in keep)
            xyz = xyz[keep]
        else:
            frag_seq_clean = frag_seq
        start0 = _align_frag(canonical_seq, frag_seq_clean)
        if start0 is None:
            continue
        # Only residues with finite backbone + matching AA
        Lf = len(frag_seq_clean)
        frag_coords = np.full((Lf, 4, 3), np.nan, np.float32)
        frag_valid = np.zeros(Lf, dtype=bool)
        for i, aa in enumerate(frag_seq_clean):
            abs_pos = start0 + i + 1
            if not (1 <= abs_pos <= L):
                continue
            if canonical_seq[abs_pos - 1] != aa:
                continue
            if not np.isfinite(xyz[i]).all():
                continue
            frag_coords[i] = xyz[i]
            frag_valid[i] = True
        if frag_valid.sum() < 10:
            continue
        # Compact to contiguous valid-only chain for MPNN (local geometry preserved)
        idx = np.where(frag_valid)[0]
        sub_coords = frag_coords[idx]
        sub_seq = "".join(frag_seq_clean[i] for i in idx)
        sub_valid = np.ones(len(idx), dtype=bool)
        try:
            u_sub, c_sub = _score_chain(model, sub_coords, sub_valid, sub_seq, device, k_orders)
        except torch.cuda.OutOfMemoryError:
            print(f"  [MPNN] OOM on {pdb.name} (L={len(idx)}) → CPU")
            cpu_model = load_model(torch.device("cpu"))
            u_sub, c_sub = _score_chain(
                cpu_model, sub_coords, sub_valid, sub_seq, torch.device("cpu"), k_orders
            )
            del cpu_model
        frag_start = start0 + 1
        frag_end = frag_start + Lf - 1
        for j, i in enumerate(idx):
            abs_i = start0 + i
            margin = min((start0 + i + 1) - frag_start, frag_end - (start0 + i + 1))
            if margin >= best_margin[abs_i]:
                best_margin[abs_i] = margin
                uncond[abs_i] = u_sub[j]
                cond[abs_i] = c_sub[j]
        n_ok += 1
        if device.type == "cuda":
            torch.cuda.empty_cache()
    coverage = float(np.isfinite(cond).all(axis=1).mean())
    print(f"  [MPNN] {uniprot}: fragment-mode scored {n_ok}/{len(pdbs)} PDBs, cov={coverage:.3f}")
    return uncond, cond, coverage, mode


def build_mpnn_cache_for_protein(
    uniprot: str,
    canonical_seq: str,
    model: ProteinMPNN | None = None,
    device: torch.device | None = None,
    k_orders: int = K_ORDERS_DEFAULT,
    force: bool = False,
) -> dict:
    """Compute + cache uncond/cond AA20 logprobs. Returns meta dict."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    sha = seq_sha256(canonical_seq)
    out = cache_path(uniprot, sha)
    if out.exists() and not force:
        z = np.load(out, allow_pickle=True)
        return {
            "uniprot": uniprot,
            "path": str(out),
            "coverage": float(z["coverage"]),
            "k_orders": int(z["k_orders"]),
            "cached": True,
            "L": int(z["mpnn_cond_aa_logprobs"].shape[0]),
            "n_valid": int(z["n_valid"]),
        }

    if device is None:
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if model is None:
        model = load_model(device)

    L = len(canonical_seq)
    # Full-chain MPNN builds O(L^2) masks — use fragment mode for long proteins
    FRAG_L = 2800
    t0 = time.perf_counter()
    mode = "full_chain"
    if L > FRAG_L:
        print(f"  [MPNN] {uniprot}: L={L} → fragment scoring")
        uncond, cond, coverage, mode = _score_by_fragments(
            uniprot, canonical_seq, model, device, k_orders
        )
        n_valid = int(np.isfinite(cond).all(axis=1).sum())
    else:
        coords, valid, coverage = stitch_backbone(uniprot, canonical_seq)
        n_valid = int(valid.sum())
        if n_valid < 10:
            uncond = np.full((L, 20), np.nan, np.float32)
            cond = np.full((L, 20), np.nan, np.float32)
        else:
            try:
                uncond, cond = _score_chain(model, coords, valid, canonical_seq, device, k_orders)
            except torch.cuda.OutOfMemoryError:
                print(f"  [MPNN] {uniprot}: CUDA OOM → fragment scoring")
                uncond, cond, coverage, mode = _score_by_fragments(
                    uniprot, canonical_seq, model, device, k_orders
                )
                n_valid = int(np.isfinite(cond).all(axis=1).sum())
    dt = time.perf_counter() - t0
    if device.type == "cuda":
        torch.cuda.empty_cache()

    np.savez_compressed(
        out,
        mpnn_uncond_aa_logprobs=uncond,
        mpnn_cond_aa_logprobs=cond,
        coverage=np.float32(coverage),
        k_orders=np.int32(k_orders),
        checkpoint=np.array(CKPT.name),
        alphabet=np.array(MPNN_ALPHABET),
        seq_sha256=np.array(sha),
        n_valid=np.int32(n_valid),
        wall_s=np.float32(dt),
        score_mode=np.array(mode),
    )
    return {
        "uniprot": uniprot,
        "path": str(out),
        "coverage": coverage,
        "k_orders": k_orders,
        "cached": False,
        "L": L,
        "n_valid": n_valid,
        "wall_s": dt,
        "score_mode": mode,
    }


def load_mpnn_arrays(uniprot: str, sha: str) -> dict | None:
    p = cache_path(uniprot, sha)
    if not p.exists():
        return None
    z = np.load(p, allow_pickle=True)
    return {k: z[k] for k in z.files}


def mpnn_llr_at(mpnn_z: dict, key: str, pos: int, ref: str, alt: str) -> float:
    """Return logP(alt)-logP(ref) from cached AA20 table; NaN if missing."""
    if mpnn_z is None or ref not in AA20 or alt not in AA20:
        return float("nan")
    tab = mpnn_z[key]
    if pos < 1 or pos > len(tab):
        return float("nan")
    row = tab[pos - 1]
    if not np.isfinite(row).all():
        return float("nan")
    ri, ai = AA20.index(ref), AA20.index(alt)
    return float(row[ai] - row[ri])
