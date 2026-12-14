"""
Universal non-human protein vulnerability scanner (atom vNext).

Physics layer only:
  ESM-2 650M M1 WT-marginal log-probs
  ProteinMPNN v_48_020 K=16 conditional + unconditional log-probs
  Chain RSA (Shrake-Rupley / Tien 2013 MaxASA) and CN8

Does not load ClinVar adapters and does not write Phase 3/4 caches.
"""
from __future__ import annotations

import argparse
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.fetch_afdb_features import AA3_TO_1, MAX_ASA  # noqa: E402
from src.fetch_proteinmpnn_features import (  # noqa: E402
    AA20,
    MPNN_ALPHABET,
    _run_cond_k_orders,
    _score_chain,
    load_model,
    parse_PDB_biounits,
)

AA20_LIST = list(AA20)
AA_INDEX = {a: i for i, a in enumerate(AA20_LIST)}
MODEL_ID = "facebook/esm2_t33_650M_UR50D"
K_ORDERS = 16

WSSV_FASTA_URL = "https://rest.uniprot.org/uniprotkb/Q9ICB7.fasta"
WSSV_PDB_URL = "https://files.rcsb.org/download/2ED6.pdb"
WSSV_FASTA = ROOT / "data" / "custom_targets" / "wssv_vp28" / "Q9ICB7.fasta"
WSSV_PDB = ROOT / "data" / "custom_targets" / "wssv_vp28" / "2ED6.pdb"
WSSV_OUT = ROOT / "reports" / "wssv_vp28_v2"


def _download(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return
    req = urllib.request.Request(url, headers={"User-Agent": "atom-universal-scanner/0.1"})
    dest.write_bytes(urllib.request.urlopen(req, timeout=120).read())


def read_fasta(path: Path) -> tuple[str, str]:
    header = ""
    parts: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            header = line[1:].strip()
        else:
            parts.append(line.strip())
    seq = "".join(parts).upper()
    if not seq or any(a not in AA_INDEX for a in seq):
        bad = sorted({a for a in seq if a not in AA_INDEX})
        raise ValueError(f"FASTA {path} has non-standard residues {bad}")
    return header, seq


def parse_chain_backbone(pdb_path: Path, chain_id: str) -> tuple[np.ndarray, str]:
    """Return (n,4,3) N/CA/C/O coords and 1-letter sequence for one chain, gaps dropped."""
    xyz, seqs = parse_PDB_biounits(str(pdb_path), atoms=["N", "CA", "C", "O"], chain=chain_id)
    if isinstance(xyz, str):
        raise RuntimeError(f"Chain {chain_id} not found in {pdb_path.name}")
    seq = seqs[0] if isinstance(seqs, (list, tuple, np.ndarray)) else str(seqs)
    xyz = np.asarray(xyz, dtype=np.float32)
    keep = []
    for i, aa in enumerate(seq):
        if aa == "-" or aa not in AA_INDEX:
            continue
        if not np.isfinite(xyz[i]).all():
            continue
        keep.append(i)
    if not keep:
        raise RuntimeError(f"Chain {chain_id} has no complete backbone residues")
    idx = np.asarray(keep, dtype=int)
    clean_seq = "".join(seq[i] for i in idx)
    return xyz[idx], clean_seq


def align_substring(canonical: str, pdb_seq: str) -> int:
    """Exact substring match. Returns 0-based start in the canonical sequence."""
    start = canonical.find(pdb_seq)
    if start < 0:
        raise RuntimeError(
            "PDB chain sequence is not an exact substring of the canonical FASTA. "
            f"pdb_len={len(pdb_seq)} canon_len={len(canonical)}"
        )
    return start


def chain_geometry(pdb_path: Path, chain_id: str, canonical: str, pdb_seq: str, start0: int):
    """RSA and CN8 for one chain, scattered onto canonical positions (1..L)."""
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley

    L = len(canonical)
    rsa = np.full(L, np.nan, np.float32)
    cn8 = np.full(L, np.nan, np.float32)
    has_3d = np.zeros(L, dtype=bool)

    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("target", str(pdb_path))
    model = struct[0]
    for ch in list(model):
        if ch.id != chain_id:
            model.detach_child(ch.id)
    if chain_id not in model:
        raise RuntimeError(f"Bio.PDB could not find chain {chain_id}")

    sr = ShrakeRupley()
    sr.compute(struct, level="R")

    residues = []
    for res in model[chain_id]:
        het, resseq, icode = res.id
        if het.strip():
            continue
        aa = AA3_TO_1.get(res.get_resname())
        if aa is None or "CA" not in res:
            continue
        ca = np.array(res["CA"].get_coord(), dtype=np.float32)
        cb = np.array(res["CB"].get_coord(), dtype=np.float32) if "CB" in res else ca
        sasa = float(getattr(res, "sasa", np.nan))
        residues.append({"aa": aa, "ca": ca, "cb": cb, "sasa": sasa, "resseq": int(resseq), "icode": icode})

    geo_seq = "".join(r["aa"] for r in residues)
    if geo_seq != pdb_seq:
        # Fall back to the same substring alignment if alt-loc ordering differs.
        gstart = canonical.find(geo_seq)
        if gstart < 0 or geo_seq != pdb_seq:
            raise RuntimeError(
                "Chain geometry sequence does not match ProteinMPNN backbone sequence "
                f"(geo={len(geo_seq)} mpnn={len(pdb_seq)})"
            )
    if geo_seq != canonical[start0 : start0 + len(geo_seq)]:
        raise RuntimeError("Geometry sequence failed canonical substring check")

    coords = np.stack([r["cb"] for r in residues]).astype(np.float32)
    diff = coords[:, None, :] - coords[None, :, :]
    dist = np.sqrt((diff ** 2).sum(axis=-1))
    # Sequence separation in canonical numbering (contiguous fragment => index separation).
    seq_sep = np.abs(np.arange(len(residues))[:, None] - np.arange(len(residues))[None, :])
    contacts = ((dist <= 8.0) & (seq_sep >= 1) & np.isfinite(dist)).sum(axis=1)

    for i, rec in enumerate(residues):
        pos0 = start0 + i
        has_3d[pos0] = True
        if np.isfinite(rec["sasa"]) and rec["aa"] in MAX_ASA:
            rsa[pos0] = np.float32(min(rec["sasa"] / MAX_ASA[rec["aa"]], 1.0))
        cn8[pos0] = np.float32(contacts[i])
    return rsa, cn8, has_3d


@torch.inference_mode()
def esm_wt_marginal(seq: str, device: torch.device) -> np.ndarray:
    """One WT-marginal forward pass. Returns (L, 20) log-probs in AA20 order."""
    from transformers import EsmForMaskedLM, EsmTokenizer

    tokenizer = EsmTokenizer.from_pretrained(MODEL_ID)
    model = EsmForMaskedLM.from_pretrained(MODEL_ID, torch_dtype=torch.float16 if device.type == "cuda" else torch.float32)
    model = model.eval().to(device)
    aa_ids = torch.tensor([tokenizer.convert_tokens_to_ids(a) for a in AA20_LIST], device=device)
    toks = tokenizer(seq, return_tensors="pt", add_special_tokens=True)
    toks = {k: v.to(device) for k, v in toks.items()}
    logits = model(**toks).logits[0, 1:-1, :].float()
    if logits.shape[0] != len(seq):
        raise RuntimeError(f"ESM length {logits.shape[0]} != sequence length {len(seq)}")
    logp = torch.log_softmax(logits, dim=-1)[:, aa_ids]
    return logp.cpu().numpy().astype(np.float32)


def mpnn_on_fragment(coords: np.ndarray, frag_seq: str, start0: int, L: int, device: torch.device):
    """K=16 conditional + unconditional AA20 log-probs scattered onto canonical length L."""
    model = load_model(device)
    valid = np.ones(len(frag_seq), dtype=bool)
    uncond_f, cond_f = _score_chain(model, coords, valid, frag_seq, device, K_ORDERS)
    uncond = np.full((L, 20), np.nan, np.float32)
    cond = np.full((L, 20), np.nan, np.float32)
    sl = slice(start0, start0 + len(frag_seq))
    uncond[sl] = uncond_f
    cond[sl] = cond_f
    del model
    if device.type == "cuda":
        torch.cuda.empty_cache()
    return uncond, cond


def llr_table(logp_row: np.ndarray, wt: str) -> np.ndarray:
    """19-length LLR vector over alt AAs (AA20 order with WT removed). NaN if row missing."""
    out = {}
    if logp_row is None or not np.isfinite(logp_row).all() or wt not in AA_INDEX:
        return {a: np.nan for a in AA20_LIST if a != wt}
    wi = AA_INDEX[wt]
    for alt, ai in AA_INDEX.items():
        if alt == wt:
            continue
        out[alt] = float(logp_row[ai] - logp_row[wi])
    return out


def build_mutation_table(seq, has_3d, rsa, cn8, esm, cond, uncond) -> pd.DataFrame:
    rows = []
    for pos0, wt in enumerate(seq):
        pos = pos0 + 1
        esm_alts = llr_table(esm[pos0], wt)
        cond_alts = llr_table(cond[pos0], wt)
        uncond_alts = llr_table(uncond[pos0], wt)
        for alt in AA20_LIST:
            if alt == wt:
                continue
            rows.append({
                "pos": pos,
                "wt_aa": wt,
                "alt_aa": alt,
                "mutation": f"{wt}{pos}{alt}",
                "has_3d": bool(has_3d[pos0]),
                "rsa": float(rsa[pos0]) if np.isfinite(rsa[pos0]) else np.nan,
                "cn8": float(cn8[pos0]) if np.isfinite(cn8[pos0]) else np.nan,
                "esm_llr": esm_alts[alt],
                "mpnn_cond_llr": cond_alts[alt],
                "mpnn_uncond_llr": uncond_alts[alt],
            })
    return pd.DataFrame(rows)


def _zscore(x: np.ndarray) -> np.ndarray:
    z = np.full_like(x, np.nan, dtype=np.float64)
    m = np.isfinite(x)
    if m.sum() < 2:
        return z
    mu = float(x[m].mean())
    sd = float(x[m].std())
    if sd < 1e-8:
        z[m] = 0.0
    else:
        z[m] = (x[m] - mu) / sd
    return z


def remark350_assemblies(pdb_path: Path) -> list[tuple[str, ...]]:
    text = pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    groups = []
    for i, line in enumerate(text):
        if not line.startswith("REMARK 350") or "BIOMOLECULE:" not in line:
            continue
        chains = None
        for nxt in text[i : i + 16]:
            match = re.search(r"APPLY THE FOLLOWING TO CHAINS:\s*([A-Za-z](?:\s*,\s*[A-Za-z])*)", nxt)
            if match:
                chains = tuple(part.strip() for part in match.group(1).split(","))
                break
        if chains:
            groups.append(chains)
    return groups


def ca_by_chain(pdb_path: Path) -> dict[str, np.ndarray]:
    coords: dict[str, list[np.ndarray]] = {}
    seen = set()
    with pdb_path.open(encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if not line.startswith("ATOM") or line[12:16].strip() != "CA":
                continue
            chain = line[21]
            key = (chain, line[22:27])
            if key in seen:
                continue
            seen.add(key)
            coords.setdefault(chain, []).append(
                np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], np.float32)
            )
    return {chain: np.stack(points) for chain, points in coords.items() if points}


def detect_assembly(pdb_path: Path, chain: str, explicit: str | None) -> tuple[list[str], str]:
    """Return partner-inclusive chain list and how it was chosen."""
    if explicit:
        chosen = [part.strip() for part in explicit.split(",") if part.strip()]
        if chain not in chosen:
            chosen = [chain] + chosen
        return chosen, "cli"
    for group in remark350_assemblies(pdb_path):
        if chain in group and len(group) > 1:
            ordered = [chain] + [item for item in group if item != chain]
            return ordered, "remark350"
    cas = ca_by_chain(pdb_path)
    partners = []
    if chain in cas:
        for other, xyz in cas.items():
            if other == chain:
                continue
            dist = np.linalg.norm(cas[chain][:, None, :] - xyz[None, :, :], axis=-1)
            if np.isfinite(dist).any() and float(np.nanmin(dist)) < 8.0:
                partners.append(other)
    if partners:
        return [chain] + sorted(partners), "ca_contact"
    return [chain], "monomer"


def assembly_metrics(pdb_path: Path, chains: list[str], canonical: str, frag_seq: str, start0: int, device):
    """RSA on the intact assembly, partner heavy-atom CN8, and assembly-context MPNN."""
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley

    target = chains[0]
    partners = chains[1:]
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("asm", str(pdb_path))
    model = struct[0]
    for child in list(model):
        if child.id not in chains:
            model.detach_child(child.id)
    residues = {cid: [] for cid in chains}
    for cid in chains:
        for res in model[cid]:
            het, _resseq, _icode = res.id
            if het.strip():
                continue
            aa = AA3_TO_1.get(res.get_resname())
            if aa is None or "CA" not in res:
                continue
            heavy = [np.array(atom.get_coord(), np.float32) for atom in res.get_atoms() if atom.element != "H"]
            residues[cid].append({
                "aa": aa,
                "res": res,
                "heavy": np.stack(heavy) if heavy else np.zeros((0, 3), np.float32),
            })
    geo_seq = "".join(rec["aa"] for rec in residues[target])
    if geo_seq != frag_seq:
        raise RuntimeError("Assembly chain sequence does not match the backbone fragment")
    sr = ShrakeRupley()
    sr.compute(struct, level="R")
    L = len(canonical)
    rsa_asm = np.full(L, np.nan, np.float32)
    for i, rec in enumerate(residues[target]):
        sasa = float(getattr(rec["res"], "sasa", np.nan))
        if np.isfinite(sasa) and rec["aa"] in MAX_ASA:
            rsa_asm[start0 + i] = np.float32(min(sasa / MAX_ASA[rec["aa"]], 1.0))

    partner_atoms = []
    partner_ids = []
    for cid in partners:
        for j, rec in enumerate(residues[cid]):
            for xyz in rec["heavy"]:
                partner_atoms.append(xyz)
                partner_ids.append((cid, j))
    counts = np.zeros(len(residues[target]), np.int32)
    if partner_atoms:
        partner_xyz = np.stack(partner_atoms)
        partner_ids = np.asarray(partner_ids, dtype=object)
        for i, rec in enumerate(residues[target]):
            if len(rec["heavy"]) == 0:
                continue
            dist = np.linalg.norm(rec["heavy"][:, None, :] - partner_xyz[None, :, :], axis=-1)
            hit = dist.min(axis=0) <= 8.0
            counts[i] = len({tuple(item) for item in partner_ids[hit]})
    partner = np.zeros(L, np.int32)
    partner[start0 : start0 + len(counts)] = counts

    backbones = [(cid, *parse_chain_backbone(pdb_path, cid)) for cid in chains]
    asm_logp = _mpnn_assembly_logp(backbones, device)
    return rsa_asm, partner, asm_logp


def _mpnn_assembly_logp(chains: list[tuple[str, np.ndarray, str]], device) -> np.ndarray:
    """K=16 conditional AA20 log-probs for the first chain, partners fixed (chain_M=0)."""
    model = load_model(device)
    xs, ms, encs, ridx, seqs = [], [], [], [], []
    c = 1
    l0 = 0
    for i, (_cid, coords, seq) in enumerate(chains):
        n = len(seq)
        xs.append(coords)
        ms.append(np.full(n, 1.0 if i == 0 else 0.0, np.float32))
        encs.append(np.full(n, c, np.int64))
        ridx.append((100 * (c - 1) + np.arange(l0, l0 + n)).astype(np.int64))
        seqs.append(seq)
        l0 += n
        c += 1
    seq = "".join(seqs)
    batch = {
        "X": torch.tensor(np.concatenate(xs, 0), dtype=torch.float32, device=device).unsqueeze(0),
        "S": torch.tensor([MPNN_ALPHABET.index(a) for a in seq], dtype=torch.long, device=device).unsqueeze(0),
        "mask": torch.ones((1, len(seq)), dtype=torch.float32, device=device),
        "chain_M": torch.tensor(np.concatenate(ms)[None, :], dtype=torch.float32, device=device),
        "residue_idx": torch.tensor(np.concatenate(ridx)[None, :], dtype=torch.long, device=device),
        "chain_encoding_all": torch.tensor(np.concatenate(encs)[None, :], dtype=torch.long, device=device),
    }
    logp = _run_cond_k_orders(model, batch, K_ORDERS)
    cols = [MPNN_ALPHABET.index(a) for a in AA20]
    n_target = len(chains[0][2])
    del model
    if device.type == "cuda":
        torch.cuda.empty_cache()
    return logp[:n_target][:, cols].astype(np.float32)


def _mean_llr_row(logp_row: np.ndarray, wt: str) -> float:
    if logp_row is None or not np.isfinite(logp_row).all() or wt not in AA_INDEX:
        return float("nan")
    wi = AA_INDEX[wt]
    return float(np.mean([logp_row[ai] - logp_row[wi] for alt, ai in AA_INDEX.items() if alt != wt]))


def classify_residues(
    seq: str,
    mut_df: pd.DataFrame,
    rsa_assembly: np.ndarray,
    partner_cn8: np.ndarray,
    asm_logp: np.ndarray | None,
    asm_start: int,
) -> pd.DataFrame:
    L = len(seq)
    rows = []
    for pos in range(1, L + 1):
        g = mut_df[mut_df["pos"] == pos]
        has = bool(g["has_3d"].iloc[0]) if len(g) else False
        rsa_mono = float(g["rsa"].iloc[0]) if has and np.isfinite(g["rsa"].iloc[0]) else np.nan
        rsa_asm = float(rsa_assembly[pos - 1]) if np.isfinite(rsa_assembly[pos - 1]) else np.nan
        mono_llr = float(g["mpnn_cond_llr"].mean()) if has else np.nan
        asm_llr = np.nan
        if asm_logp is not None and asm_start <= pos - 1 < asm_start + len(asm_logp):
            asm_llr = _mean_llr_row(asm_logp[pos - 1 - asm_start], seq[pos - 1])
        elif has:
            asm_llr = mono_llr
        rows.append({
            "pos": pos,
            "wt_aa": seq[pos - 1],
            "has_3d": has,
            "rsa": rsa_mono,
            "rsa_monomer": rsa_mono,
            "rsa_assembly": rsa_asm,
            "delta_rsa": (rsa_mono - rsa_asm) if np.isfinite(rsa_mono) and np.isfinite(rsa_asm) else np.nan,
            "partner_cn8": int(partner_cn8[pos - 1]),
            "cn8": float(g["cn8"].iloc[0]) if has and np.isfinite(g["cn8"].iloc[0]) else np.nan,
            "mean_esm_llr": float(g["esm_llr"].mean()),
            "mean_mpnn_cond_llr": mono_llr,
            "mean_mpnn_mono_llr": mono_llr,
            "mean_mpnn_assembly_llr": asm_llr,
            "delta_mpnn": (asm_llr - mono_llr) if np.isfinite(asm_llr) and np.isfinite(mono_llr) else np.nan,
            "mean_mpnn_uncond_llr": float(g["mpnn_uncond_llr"].mean()) if has else np.nan,
        })
    res = pd.DataFrame(rows)
    covered = (
        res["has_3d"].to_numpy()
        & np.isfinite(res["mean_esm_llr"])
        & np.isfinite(res["mean_mpnn_cond_llr"])
        & np.isfinite(res["rsa"])
    )
    z_esm = np.full(L, np.nan)
    z_mpnn = np.full(L, np.nan)
    if int(covered.sum()) >= 2:
        z_esm[np.where(covered)[0]] = _zscore(res.loc[covered, "mean_esm_llr"].to_numpy(np.float64))
        z_mpnn[np.where(covered)[0]] = _zscore(res.loc[covered, "mean_mpnn_cond_llr"].to_numpy(np.float64))
    res["z_esm"] = z_esm
    res["z_mpnn"] = z_mpnn
    res["evo_minus_pocket"] = res["z_esm"] - res["z_mpnn"]

    labels = []
    for r in res.itertuples(index=False):
        if not r.has_3d or not np.isfinite(r.z_esm) or not np.isfinite(r.rsa_monomer):
            labels.append("Uncovered")
            continue
        glue = r.rsa_monomer >= 0.25 and (
            (np.isfinite(r.delta_rsa) and r.delta_rsa >= 0.15) or r.partner_cn8 >= 3
        )
        outer = (
            np.isfinite(r.rsa_assembly)
            and r.rsa_assembly >= 0.25
            and np.isfinite(r.delta_rsa)
            and r.delta_rsa < 0.15
            and r.partner_cn8 < 3
            and r.z_esm <= -0.75
            and r.evo_minus_pocket <= -0.50
            and np.isfinite(r.delta_mpnn)
            and r.delta_mpnn > -1.0
        )
        if glue:
            labels.append("Oligomer_Interface_Glue")
        elif outer:
            labels.append("True_Outer_Receptor_Target")
        elif r.rsa_monomer < 0.25 and r.z_esm <= -0.50 and r.z_mpnn <= -0.50:
            labels.append("Core_Collapse_Hotspot")
        elif r.rsa_monomer >= 0.25 and r.z_mpnn <= -0.75:
            labels.append("Surface_Structural_Anchor")
        else:
            labels.append("Tolerant_or_Mixed")
    res["mechanism_label"] = labels

    # Lower score = more vulnerable. Uncovered residues sort last.
    score = np.full(L, 1e6, dtype=np.float64)
    for i, r in res.iterrows():
        lab = r.mechanism_label
        if lab == "True_Outer_Receptor_Target":
            score[i] = 0.0 + float(r.evo_minus_pocket)
        elif lab == "Oligomer_Interface_Glue":
            score[i] = 5.0 + float(r.delta_rsa) * -1.0
        elif lab == "Core_Collapse_Hotspot":
            score[i] = 10.0 + 0.5 * (float(r.z_esm) + float(r.z_mpnn))
        elif lab == "Surface_Structural_Anchor":
            score[i] = 20.0 + float(r.z_mpnn)
        elif lab == "Tolerant_or_Mixed":
            score[i] = 30.0 + float(r.mean_esm_llr)
    res["vulnerability_score"] = score
    order = np.argsort(score, kind="mergesort")
    rank = np.empty(L, dtype=int)
    rank[order] = np.arange(1, L + 1)
    res["vulnerability_rank"] = rank
    res = res.sort_values(["vulnerability_rank", "pos"]).reset_index(drop=True)
    return res


def plot_map(res: pd.DataFrame, out_png: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    seq_order = res.sort_values("pos")
    pos = seq_order["pos"].to_numpy()
    esm_danger = -seq_order["mean_esm_llr"].to_numpy()
    mpnn_danger = -seq_order["mean_mpnn_cond_llr"].to_numpy()
    surface = seq_order[seq_order["mechanism_label"] == "True_Outer_Receptor_Target"].sort_values("evo_minus_pocket")
    glue = seq_order[seq_order["mechanism_label"] == "Oligomer_Interface_Glue"].sort_values("delta_rsa", ascending=False)
    core = seq_order[seq_order["mechanism_label"] == "Core_Collapse_Hotspot"].sort_values(["z_esm", "z_mpnn"])
    top_ann = pd.concat([surface, glue.head(2)], ignore_index=True).head(8)

    colors = {
        "True_Outer_Receptor_Target": "#E4572E",
        "Oligomer_Interface_Glue": "#7B2D8E",
        "Core_Collapse_Hotspot": "#1F4E79",
        "Surface_Structural_Anchor": "#C48A00",
        "Tolerant_or_Mixed": "#B0B0B0",
    }

    fig, axes = plt.subplots(2, 1, figsize=(12.5, 9.5), dpi=200, gridspec_kw={"height_ratios": [1.0, 1.15]})

    ax = axes[0]
    ax.plot(pos, esm_danger, color="#1B4F72", lw=1.4, label="Evolutionary danger (−mean ESM LLR)")
    ax.plot(pos, mpnn_danger, color="#148F77", lw=1.4, label="3D pocket danger (−mean MPNN cond LLR)")
    if len(surface):
        ax.scatter(
            surface["pos"], -surface["mean_esm_llr"],
            s=36, c="#E4572E", zorder=4, label="True outer receptor target",
        )
    ax.set_xlim(1, int(pos.max()))
    ax.set_xlabel("Canonical position")
    ax.set_ylabel("Danger (−mean LLR)")
    ax.set_title("VP28 sequence track")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    covered = seq_order[seq_order["mechanism_label"] != "Uncovered"]
    for lab, color in colors.items():
        sub = covered[covered["mechanism_label"] == lab]
        if len(sub) == 0:
            continue
        ax.scatter(
            sub["mean_esm_llr"], sub["mean_mpnn_cond_llr"],
            s=28, c=color, alpha=0.9, label=lab.replace("_", " "), linewidths=0,
        )
    offsets = [(8, 10), (10, -14), (-34, 12), (-38, -10), (12, 18), (-42, 20), (16, -18), (-30, 24)]
    for i, r in enumerate(top_ann.itertuples(index=False)):
        dx, dy = offsets[i % len(offsets)]
        ax.annotate(
            f"{r.wt_aa}{int(r.pos)}",
            (r.mean_esm_llr, r.mean_mpnn_cond_llr),
            textcoords="offset points",
            xytext=(dx, dy),
            fontsize=8,
            color="#222222",
            arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.6},
        )
    ax.axvline(0, color="#dddddd", lw=0.8)
    ax.axhline(0, color="#dddddd", lw=0.8)
    ax.set_xlabel("mean ESM LLR (more negative = conserved)")
    ax.set_ylabel("mean MPNN cond LLR (more negative = fold-critical)")
    ax.set_title("Mechanism quadrant")
    ax.legend(frameon=False, fontsize=8, loc="best")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def write_report(path: Path, seq: str, n_struct: int, start0: int, frag_len: int, elapsed: float, device_name: str, res: pd.DataFrame, assembly: list[str], assembly_source: str) -> None:
    surface = res[res["mechanism_label"] == "True_Outer_Receptor_Target"].sort_values("evo_minus_pocket")
    glue = res[res["mechanism_label"] == "Oligomer_Interface_Glue"].sort_values("delta_rsa", ascending=False)
    core = res[res["mechanism_label"] == "Core_Collapse_Hotspot"].sort_values(["z_esm", "z_mpnn"])
    lines = [
        "# WSSV VP28 — assembly-aware vulnerability scan",
        "",
        "Physics layer only. Oligomer seams are labeled from the biological assembly before any residue is called an outer-surface target.",
        "",
        "## Coverage",
        "",
        f"- Canonical sequence: UniProt `Q9ICB7`, L = **{len(seq)}**",
        f"- Structure: RCSB `2ED6` chain A, exact substring match at canonical positions **{start0 + 1}–{start0 + frag_len}** ({frag_len} residues)",
        f"- Structural coverage: **{n_struct}/{len(seq)} = {n_struct / len(seq):.1%}**",
        f"- Assembly ({assembly_source}): **{', '.join(assembly)}**",
        f"- Device: {device_name}",
        f"- Wall time: **{elapsed:.1f} s**",
        "",
        "`delta_rsa = rsa_monomer - rsa_assembly`. `delta_mpnn = mean_mpnn_assembly_llr - mean_mpnn_mono_llr`.",
        "",
        "## True outer receptor targets",
        "",
        "Exposed on the intact assembly, conserved, and not made much more fold-critical by the partner chains (`delta_mpnn > -1`).",
        "",
        "| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN | evo − pocket |",
        "|-----:|:--------|---------:|-------------:|-----:|------------:|------:|-------------:|",
    ]
    if len(surface) == 0:
        lines.append("| — | none passed the threshold | | | | | | |")
    for i, r in enumerate(surface.head(15).itertuples(index=False), 1):
        lines.append(
            f"| {i} | {r.wt_aa}{int(r.pos)} | {r.rsa_monomer:.2f} | {r.rsa_assembly:.2f} | {r.delta_rsa:.2f} | {int(r.partner_cn8)} | {r.delta_mpnn:.2f} | {r.evo_minus_pocket:.2f} |"
        )
    lines += [
        "",
        "## Oligomer interface glue",
        "",
        "Exposed on one chain and buried, or packed, once the biological assembly is intact.",
        "",
        "| rank | residue | RSA mono | RSA assembly | ΔRSA | partner CN8 | ΔMPNN |",
        "|-----:|:--------|---------:|-------------:|-----:|------------:|------:|",
    ]
    for i, r in enumerate(glue.head(10).itertuples(index=False), 1):
        lines.append(
            f"| {i} | {r.wt_aa}{int(r.pos)} | {r.rsa_monomer:.2f} | {r.rsa_assembly:.2f} | {r.delta_rsa:.2f} | {int(r.partner_cn8)} | {r.delta_mpnn:.2f} |"
        )
    lines += [
        "",
        "## Top 10 Core_Collapse_Hotspot residues",
        "",
        "Buried sites that are conserved and that ProteinMPNN also penalizes. These are structural-shell weak points.",
        "",
        "| rank | residue | RSA | CN8 | mean ESM LLR | mean MPNN cond LLR | z_esm | z_mpnn | evo − pocket |",
        "|-----:|:--------|----:|----:|-------------:|-------------------:|------:|-------:|-------------:|",
    ]
    if len(core) == 0:
        lines.append("| — | none passed the threshold | | | | | | | |")
    for i, r in enumerate(core.head(10).itertuples(index=False), 1):
        lines.append(
            f"| {i} | {r.wt_aa}{int(r.pos)} | {r.rsa:.2f} | {r.cn8:.0f} | {r.mean_esm_llr:.3f} | {r.mean_mpnn_cond_llr:.3f} | {r.z_esm:.2f} | {r.z_mpnn:.2f} | {r.evo_minus_pocket:.2f} |"
        )
    counts = res["mechanism_label"].value_counts().to_dict()
    lines += [
        "",
        "## Class counts (covered residues use the four mechanism labels)",
        "",
    ]
    for lab in ["True_Outer_Receptor_Target", "Oligomer_Interface_Glue", "Core_Collapse_Hotspot", "Surface_Structural_Anchor", "Tolerant_or_Mixed", "Uncovered"]:
        lines.append(f"- {lab}: {counts.get(lab, 0)}")
    lines += [
        "",
        "Outputs: `vp28_all_mutations.csv`, `vp28_residue_hotspots.csv`, `vp28_vulnerability_map.png`.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def run_scan(fasta: Path, pdb: Path, chain: str, out_dir: Path, assembly_chains: str | None = None) -> pd.DataFrame:
    t0 = time.perf_counter()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    device_name = torch.cuda.get_device_name(0) if device.type == "cuda" else "cpu"
    header, seq = read_fasta(fasta)
    print(f"Sequence L={len(seq)} header={header[:80]}")
    coords, pdb_seq = parse_chain_backbone(pdb, chain)
    start0 = align_substring(seq, pdb_seq)
    print(
        f"Chain {chain}: fragment L={len(pdb_seq)} exact match at canonical "
        f"{start0 + 1}..{start0 + len(pdb_seq)} coverage={len(pdb_seq)}/{len(seq)}"
    )
    if seq[start0 : start0 + len(pdb_seq)] != pdb_seq:
        raise RuntimeError("Substring alignment check failed")

    print("ESM-2 650M WT-marginal...")
    esm = esm_wt_marginal(seq, device)
    print("ProteinMPNN K=16...")
    uncond, cond = mpnn_on_fragment(coords, pdb_seq, start0, len(seq), device)
    print("Chain geometry...")
    rsa, cn8, has_3d = chain_geometry(pdb, chain, seq, pdb_seq, start0)
    if int(has_3d.sum()) != len(pdb_seq):
        raise RuntimeError(f"Geometry coverage {has_3d.sum()} != backbone {len(pdb_seq)}")

    assembly, assembly_source = detect_assembly(pdb, chain, assembly_chains)
    print(f"Assembly via {assembly_source}: {','.join(assembly)}")
    if len(assembly) > 1:
        rsa_asm, partner, asm_logp = assembly_metrics(pdb, assembly, seq, pdb_seq, start0, device)
    else:
        rsa_asm = rsa.copy()
        partner = np.zeros(len(seq), np.int32)
        asm_logp = None

    mut = build_mutation_table(seq, has_3d, rsa, cn8, esm, cond, uncond)
    expected = len(seq) * 19
    if len(mut) != expected:
        raise RuntimeError(f"Mutation table {len(mut)} != L*19 ({expected})")
    res = classify_residues(seq, mut, rsa_asm, partner, asm_logp, start0)
    elapsed = time.perf_counter() - t0

    out_dir.mkdir(parents=True, exist_ok=True)
    mut.sort_values(["pos", "alt_aa"]).to_csv(out_dir / "vp28_all_mutations.csv", index=False)
    res.to_csv(out_dir / "vp28_residue_hotspots.csv", index=False)
    plot_map(res, out_dir / "vp28_vulnerability_map.png")
    write_report(out_dir / "WSSV_VP28_V2_REPORT.md", seq, int(has_3d.sum()), start0, len(pdb_seq), elapsed, device_name, res, assembly, assembly_source)

    print(f"\nL={len(seq)}  chain {chain} coverage={int(has_3d.sum())}/{len(seq)}  assembly={','.join(assembly)} ({assembly_source})  device={device_name}  time={elapsed:.1f}s")
    i44 = res[(res["pos"] == 44)]
    if len(i44):
        print(f"I44 label: {i44.iloc[0].mechanism_label}  ΔRSA={i44.iloc[0].delta_rsa:.2f}  partner_cn8={int(i44.iloc[0].partner_cn8)}")
    outer = res[res["mechanism_label"] == "True_Outer_Receptor_Target"].sort_values("pos")
    print("True outer targets: " + ", ".join(f"{r.wt_aa}{int(r.pos)}" for r in outer.itertuples(index=False)))
    surface = res[res["mechanism_label"] == "True_Outer_Receptor_Target"].sort_values("evo_minus_pocket")
    core = res[res["mechanism_label"] == "Core_Collapse_Hotspot"].sort_values(["z_esm", "z_mpnn"])
    print("\nTrue_Outer_Receptor_Target")
    if len(surface) == 0:
        print("  none")
    else:
        for i, r in enumerate(surface.head(10).itertuples(index=False), 1):
            print(
                f"  {i:2d}. {r.wt_aa}{int(r.pos)}  RSA={r.rsa:.2f}  CN8={r.cn8:.0f}  "
                f"ESM={r.mean_esm_llr:.3f}  MPNN={r.mean_mpnn_cond_llr:.3f}  evo-pocket={r.evo_minus_pocket:.2f}"
            )
    print("\nTop 10 Core_Collapse_Hotspot")
    if len(core) == 0:
        print("  none")
    else:
        for i, r in enumerate(core.head(10).itertuples(index=False), 1):
            print(
                f"  {i:2d}. {r.wt_aa}{int(r.pos)}  RSA={r.rsa:.2f}  CN8={r.cn8:.0f}  "
                f"ESM={r.mean_esm_llr:.3f}  MPNN={r.mean_mpnn_cond_llr:.3f}  z=({r.z_esm:.2f},{r.z_mpnn:.2f})"
            )
    print(f"\nWrote {out_dir}")
    return res


def main():
    p = argparse.ArgumentParser(description="Universal physics vulnerability scanner")
    p.add_argument("--fasta", type=Path, default=WSSV_FASTA)
    p.add_argument("--pdb", type=Path, default=WSSV_PDB)
    p.add_argument("--chain", type=str, default="A")
    p.add_argument("--out", type=Path, default=WSSV_OUT)
    p.add_argument("--assembly-chains", type=str, default=None, help="Comma-separated assembly, e.g. A,B,C. Default: REMARK 350, else Cα contacts.")
    p.add_argument("--download-wssv", action="store_true", default=True)
    args = p.parse_args()
    if args.fasta == WSSV_FASTA:
        _download(WSSV_FASTA_URL, WSSV_FASTA)
    if args.pdb == WSSV_PDB:
        _download(WSSV_PDB_URL, WSSV_PDB)
    run_scan(args.fasta, args.pdb, args.chain, args.out, args.assembly_chains)


if __name__ == "__main__":
    main()
