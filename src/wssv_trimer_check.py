"""
Phase 4C — WSSV VP28 monomer vs biological-trimer audit.

Reads the existing 2ED6 crystal and vp28_residue_hotspots.csv.
Does not rewrite Phase 3/4/4B artifacts or vp28_all_mutations.csv.
"""
from __future__ import annotations

import re
import sys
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
    load_model,
    parse_PDB_biounits,
)

PDB_PATH = ROOT / "data" / "custom_targets" / "wssv_vp28" / "2ED6.pdb"
FASTA_PATH = ROOT / "data" / "custom_targets" / "wssv_vp28" / "Q9ICB7.fasta"
HOTSPOTS = ROOT / "reports" / "wssv_vp28" / "vp28_residue_hotspots.csv"
OUT_CSV = ROOT / "reports" / "wssv_vp28" / "vp28_trimer_audit.csv"
OUT_MD = ROOT / "reports" / "wssv_vp28" / "WSSV_VP28_TRIMER_REPORT.md"
RAB7_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=protein&id=ABB70064.1&rettype=fasta&retmode=text"
)
RAB7_PATH = ROOT / "data" / "custom_targets" / "wssv_vp28" / "PmRab7_ABB70064.fasta"
AA_INDEX = {a: i for i, a in enumerate(AA20)}
K_ORDERS = 16
SURFACE_FOCUS = ["I44", "T135", "D164", "K131", "S129", "D166", "E38", "G113", "E167", "T170"]


def read_fasta(path: Path) -> str:
    lines = path.read_text(encoding="utf-8").splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">")).upper()


def remark350_trimers(pdb_path: Path) -> list[tuple[str, ...]]:
    """Biological units declared as TRIMERIC in REMARK 350."""
    text = pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    trimers = []
    i = 0
    while i < len(text):
        line = text[i]
        if line.startswith("REMARK 350") and "AUTHOR DETERMINED BIOLOGICAL UNIT: TRIMERIC" in line:
            chains = None
            for j in range(i, min(i + 12, len(text))):
                m = re.search(r"APPLY THE FOLLOWING TO CHAINS:\s*([A-Z](?:\s*,\s*[A-Z])*)", text[j])
                if m:
                    chains = tuple(c.strip() for c in m.group(1).split(","))
                    break
            if chains:
                trimers.append(chains)
        i += 1
    return trimers


def chain_ca(pdb_path: Path) -> dict[str, np.ndarray]:
    """Cα coordinates per chain, residue-number order, gaps omitted."""
    coords: dict[str, list[np.ndarray]] = {}
    seen: set[tuple] = set()
    with pdb_path.open(encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            if line[12:16].strip() != "CA":
                continue
            chain = line[21]
            resname = line[17:20].strip()
            if resname not in AA3_TO_1 and resname != "MSE":
                continue
            key = (chain, line[22:27])
            if key in seen:
                continue
            seen.add(key)
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], np.float32)
            coords.setdefault(chain, []).append(xyz)
    return {c: np.stack(v) for c, v in coords.items()}


def interchain_ca_contacts(ca: dict[str, np.ndarray], cutoff: float = 8.0) -> dict[tuple[str, str], int]:
    chains = sorted(ca)
    out = {}
    for i, a in enumerate(chains):
        for b in chains[i + 1 :]:
            d = np.linalg.norm(ca[a][:, None, :] - ca[b][None, :, :], axis=-1)
            out[(a, b)] = int((d < cutoff).sum())
    return out


def parse_backbone(pdb_path: Path, chain_id: str) -> tuple[np.ndarray, str]:
    xyz, seqs = parse_PDB_biounits(str(pdb_path), atoms=["N", "CA", "C", "O"], chain=chain_id)
    if isinstance(xyz, str):
        raise RuntimeError(f"Chain {chain_id} missing")
    seq = seqs[0]
    xyz = np.asarray(xyz, dtype=np.float32)
    keep = [i for i, aa in enumerate(seq) if aa in AA_INDEX and np.isfinite(xyz[i]).all()]
    idx = np.asarray(keep, dtype=int)
    return xyz[idx], "".join(seq[i] for i in idx)


def chain_residues(pdb_path: Path, chain_ids: list[str]):
    from Bio.PDB import PDBParser

    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("vp28", str(pdb_path))
    model = struct[0]
    for ch in list(model):
        if ch.id not in chain_ids:
            model.detach_child(ch.id)
    residues = {cid: [] for cid in chain_ids}
    for cid in chain_ids:
        for res in model[cid]:
            het, _resseq, _icode = res.id
            if het.strip():
                continue
            aa = AA3_TO_1.get(res.get_resname())
            if aa is None or "CA" not in res:
                continue
            heavy = []
            for atom in res.get_atoms():
                if atom.element == "H":
                    continue
                heavy.append(np.array(atom.get_coord(), dtype=np.float32))
            cb = np.array(res["CB"].get_coord(), dtype=np.float32) if "CB" in res else np.array(res["CA"].get_coord(), dtype=np.float32)
            residues[cid].append({
                "aa": aa,
                "cb": cb,
                "heavy": np.stack(heavy) if heavy else np.zeros((0, 3), np.float32),
                "res": res,
            })
    return struct, residues


def rsa_for_chain(struct, residues_a: list[dict], canonical: str, frag_seq: str) -> np.ndarray:
    from Bio.PDB.SASA import ShrakeRupley

    start = canonical.find(frag_seq)
    if start < 0:
        raise RuntimeError("Chain A sequence is not an exact substring of Q9ICB7")
    geo_seq = "".join(r["aa"] for r in residues_a)
    if geo_seq != frag_seq:
        raise RuntimeError("Bio.PDB chain A sequence does not match the backbone sequence")
    sr = ShrakeRupley()
    sr.compute(struct, level="R")
    L = len(canonical)
    rsa = np.full(L, np.nan, np.float32)
    for i, rec in enumerate(residues_a):
        sasa = float(getattr(rec["res"], "sasa", np.nan))
        if np.isfinite(sasa) and rec["aa"] in MAX_ASA:
            rsa[start + i] = np.float32(min(sasa / MAX_ASA[rec["aa"]], 1.0))
    return rsa


def partner_cn8(residues: dict, chain_a: str, partners: list[str]) -> tuple[np.ndarray, int]:
    """Partner residues on B/C with any heavy atom within 8 Å of a chain-A heavy atom."""
    query = residues[chain_a]
    partner_atoms = []
    partner_res_index = []
    for cid in partners:
        for j, rec in enumerate(residues[cid]):
            for atom in rec["heavy"]:
                partner_atoms.append(atom)
                partner_res_index.append((cid, j))
    partner_atoms = np.stack(partner_atoms)
    partner_res_index = np.asarray(partner_res_index, dtype=object)
    counts = np.zeros(len(query), np.int32)
    for i, rec in enumerate(query):
        if len(rec["heavy"]) == 0:
            continue
        d = np.linalg.norm(rec["heavy"][:, None, :] - partner_atoms[None, :, :], axis=-1)
        hit = d.min(axis=0) <= 8.0
        counts[i] = len({tuple(x) for x in partner_res_index[hit]})
    return counts, int((counts > 0).sum())


def score_chain_a_in_trimer(chains: list[tuple[str, np.ndarray, str]], device) -> np.ndarray:
    """
    ProteinMPNN K=16 conditional log-probs for chain A.
    chain_M = 1 on A (scored) and 0 on B/C (fixed context), matching tied_featurize.
    Returns (L_A, 20) AA20 log-probs.
    """
    model = load_model(device)
    # masked chain first, then fixed partners (official all_chains = masked + visible)
    order = [chains[0], chains[1], chains[2]]
    flags = [1.0, 0.0, 0.0]
    xs, ms, encs, ridx, seqs = [], [], [], [], []
    c = 1
    l0 = 0
    for (cid, coords, seq), flag in zip(order, flags):
        n = len(seq)
        xs.append(coords)
        ms.append(np.full(n, flag, np.float32))
        encs.append(np.full(n, c, np.int64))
        ridx.append((100 * (c - 1) + np.arange(l0, l0 + n)).astype(np.int64))
        seqs.append(seq)
        l0 += n
        c += 1
    seq = "".join(seqs)
    X = torch.tensor(np.concatenate(xs, 0), dtype=torch.float32, device=device).unsqueeze(0)
    batch = {
        "X": X,
        "S": torch.tensor([MPNN_ALPHABET.index(a) for a in seq], dtype=torch.long, device=device).unsqueeze(0),
        "mask": torch.ones((1, len(seq)), dtype=torch.float32, device=device),
        "chain_M": torch.tensor(np.concatenate(ms)[None, :], dtype=torch.float32, device=device),
        "residue_idx": torch.tensor(np.concatenate(ridx)[None, :], dtype=torch.long, device=device),
        "chain_encoding_all": torch.tensor(np.concatenate(encs)[None, :], dtype=torch.long, device=device),
    }
    logp = _run_cond_k_orders(model, batch, K_ORDERS)
    n_a = len(chains[0][2])
    cols = [MPNN_ALPHABET.index(a) for a in AA20]
    del model
    if device.type == "cuda":
        torch.cuda.empty_cache()
    return logp[:n_a][:, cols].astype(np.float32)


def mean_llr(logp_row: np.ndarray, wt: str) -> float:
    if not np.isfinite(logp_row).all() or wt not in AA_INDEX:
        return float("nan")
    wi = AA_INDEX[wt]
    vals = [float(logp_row[ai] - logp_row[wi]) for alt, ai in AA_INDEX.items() if alt != wt]
    return float(np.mean(vals))


def bucket_row(r) -> str:
    if not bool(r.has_3d) or not np.isfinite(r.rsa_monomer) or not np.isfinite(r.rsa_trimer):
        return "Uncovered"
    glue = (r.rsa_monomer >= 0.25) and (r.delta_rsa >= 0.15 or r.partner_cn8 >= 3)
    outer = (
        r.mechanism_label == "Surface_Binding_Hotspot"
        and r.rsa_trimer >= 0.25
        and r.delta_rsa < 0.15
        and r.partner_cn8 < 3
    )
    if glue:
        return "Trimer_Interface_Glue"
    if outer:
        return "True_Outer_Receptor_Target"
    return "Other_Covered"


def download_rab7() -> str:
    req = urllib.request.Request(RAB7_URL, headers={"User-Agent": "atom-universal-scanner/0.1"})
    raw = urllib.request.urlopen(req, timeout=60).read().decode("utf-8")
    RAB7_PATH.parent.mkdir(parents=True, exist_ok=True)
    RAB7_PATH.write_text(raw, encoding="utf-8")
    seq = "".join(l.strip() for l in raw.splitlines() if not l.startswith(">")).upper()
    bad = sorted({a for a in seq if a not in AA_INDEX})
    if bad:
        raise RuntimeError(f"PmRab7 has non-AA20 letters: {bad}")
    return seq


def write_report(path: Path, trimers, contacts, pair_counts, audit: pd.DataFrame, show: pd.DataFrame) -> None:
    abc = contacts.get(("A", "B"), 0) + contacts.get(("A", "C"), 0) + contacts.get(("B", "C"), 0)
    lines = [
        "# WSSV VP28 trimer audit",
        "",
        "Monomer RSA and monomer ProteinMPNN scores are the Phase 4C scan already stored in `vp28_residue_hotspots.csv`. This file does not replace that scan.",
        "",
        "## Biological trimer",
        "",
        "REMARK 350 author/PISA biological units:",
        "",
    ]
    for i, chains in enumerate(trimers, 1):
        lines.append(f"- Biomolecule {i}: {', '.join(chains)}")
    lines += [
        "",
        f"Verified trimer used for the audit: **A, B, C**.",
        f"Cα pairs closer than 8 Å: A–B = {contacts.get(('A','B'), 0)}, A–C = {contacts.get(('A','C'), 0)}, B–C = {contacts.get(('B','C'), 0)} (total {abc}).",
        f"Chain A residues with at least one heavy-atom neighbor on B or C: {pair_counts}.",
        "",
        "`partner_cn8` counts partner residues on chains B and C that place any heavy atom within 8 Å of the chain A residue.",
        "`delta_rsa = rsa_monomer - rsa_trimer`. `delta_mpnn = mean_mpnn_trimer_llr - mean_mpnn_mono_llr`.",
        "",
        "## Surface hotspots and strongly buried sites",
        "",
        "All 11 `Surface_Binding_Hotspot` residues, plus any other residue with `delta_rsa >= 0.25`.",
        "",
        "| residue | prior label | RSA mono | RSA trimer | ΔRSA | partner CN8 | MPNN mono | MPNN trimer | ΔMPNN | bucket |",
        "|:--------|:------------|---------:|-----------:|-----:|------------:|----------:|------------:|------:|:-------|",
    ]
    for r in show.itertuples(index=False):
        lines.append(
            f"| {r.wt_aa}{int(r.pos)} | {r.mechanism_label} | {r.rsa_monomer:.2f} | {r.rsa_trimer:.2f} | {r.delta_rsa:.2f} | {int(r.partner_cn8)} | {r.mean_mpnn_mono_llr:.3f} | {r.mean_mpnn_trimer_llr:.3f} | {r.delta_mpnn:.3f} | {r.trimer_bucket} |"
        )
    counts = audit["trimer_bucket"].value_counts().to_dict()
    lines += ["", "## Bucket counts", ""]
    for lab in ["Trimer_Interface_Glue", "True_Outer_Receptor_Target", "Other_Covered", "Uncovered"]:
        lines.append(f"- {lab}: {counts.get(lab, 0)}")
    focus = audit[audit["mechanism_label"] == "Surface_Binding_Hotspot"]
    lines += ["", "### The 11 surface hotspots", ""]
    for lab in ["True_Outer_Receptor_Target", "Trimer_Interface_Glue"]:
        hit = focus[focus["trimer_bucket"] == lab]
        names = ", ".join(f"{a}{int(p)}" for a, p in zip(hit.wt_aa, hit.pos)) or "none"
        lines.append(f"- {lab}: {names}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    canonical = read_fasta(FASTA_PATH)
    trimers = remark350_trimers(PDB_PATH)
    ca = chain_ca(PDB_PATH)
    contacts = interchain_ca_contacts(ca)
    print("REMARK 350 trimers:", ["".join(t) for t in trimers])
    abc_contacts = {k: contacts[k] for k in (("A", "B"), ("A", "C"), ("B", "C"))}
    print("A/B/C Cα pairs < 8 Å:", abc_contacts, "total", sum(abc_contacts.values()))
    if ("A", "B", "C") not in trimers and ("A", "B", "C") not in [tuple(t) for t in trimers]:
        # tuples are already ordered as written
        if not any(tuple(t) == ("A", "B", "C") for t in trimers):
            raise RuntimeError(f"A,B,C is not a REMARK 350 trimer: {trimers}")
    if min(abc_contacts.values()) <= 0:
        raise RuntimeError(f"A/B/C lack inter-chain Cα contacts: {abc_contacts}")

    backbones = {cid: parse_backbone(PDB_PATH, cid) for cid in ("A", "B", "C")}
    seq_a = backbones["A"][1]
    start = canonical.find(seq_a)
    if start < 0:
        raise RuntimeError("Chain A is not an exact substring of Q9ICB7")
    print(f"Chain A maps to canonical {start + 1}..{start + len(seq_a)} (L={len(seq_a)})")
    for cid in ("B", "C"):
        if backbones[cid][1] != seq_a:
            raise RuntimeError(f"Chain {cid} sequence does not match chain A")

    struct, residues = chain_residues(PDB_PATH, ["A", "B", "C"])
    rsa_tri = rsa_for_chain(struct, residues["A"], canonical, seq_a)
    pcn8, n_interface = partner_cn8(residues, "A", ["B", "C"])
    print(f"Chain A residues touching B/C: {n_interface}")

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"ProteinMPNN trimer context on {device}...")
    logp_a = score_chain_a_in_trimer(
        [("A", *backbones["A"]), ("B", *backbones["B"]), ("C", *backbones["C"])],
        device,
    )

    hot = pd.read_csv(HOTSPOTS)
    rows = []
    for r in hot.itertuples(index=False):
        pos0 = int(r.pos) - 1
        tri = mean_llr(logp_a[pos0 - start], r.wt_aa) if start <= pos0 < start + len(seq_a) else float("nan")
        rsa_m = float(r.rsa) if np.isfinite(r.rsa) else float("nan")
        rsa_t = float(rsa_tri[pos0]) if np.isfinite(rsa_tri[pos0]) else float("nan")
        rows.append({
            "pos": int(r.pos),
            "wt_aa": r.wt_aa,
            "has_3d": bool(r.has_3d),
            "mechanism_label": r.mechanism_label,
            "rsa_monomer": rsa_m,
            "rsa_trimer": rsa_t,
            "delta_rsa": (rsa_m - rsa_t) if np.isfinite(rsa_m) and np.isfinite(rsa_t) else np.nan,
            "partner_cn8": int(pcn8[pos0 - start]) if start <= pos0 < start + len(seq_a) else 0,
            "cn8_monomer": float(r.cn8) if np.isfinite(r.cn8) else np.nan,
            "mean_esm_llr": float(r.mean_esm_llr),
            "mean_mpnn_mono_llr": float(r.mean_mpnn_cond_llr) if np.isfinite(r.mean_mpnn_cond_llr) else np.nan,
            "mean_mpnn_trimer_llr": tri,
            "evo_minus_pocket": float(r.evo_minus_pocket) if np.isfinite(r.evo_minus_pocket) else np.nan,
        })
    audit = pd.DataFrame(rows)
    audit["delta_mpnn"] = audit["mean_mpnn_trimer_llr"] - audit["mean_mpnn_mono_llr"]
    audit["trimer_bucket"] = [bucket_row(r) for r in audit.itertuples(index=False)]
    audit.to_csv(OUT_CSV, index=False)

    surface = audit[audit["mechanism_label"] == "Surface_Binding_Hotspot"].sort_values("evo_minus_pocket")
    extra = audit[(audit["delta_rsa"] >= 0.25) & (audit["mechanism_label"] != "Surface_Binding_Hotspot")]
    extra = extra.sort_values("delta_rsa", ascending=False)
    show = pd.concat([surface, extra], ignore_index=True)
    write_report(OUT_MD, trimers, contacts, n_interface, audit, show)

    print("\nMonomer vs trimer — 11 surface hotspots and delta_rsa >= 0.25")
    cols = ["pos", "wt_aa", "mechanism_label", "rsa_monomer", "rsa_trimer", "delta_rsa", "partner_cn8", "mean_mpnn_mono_llr", "mean_mpnn_trimer_llr", "delta_mpnn", "trimer_bucket"]
    with pd.option_context("display.max_rows", 80, "display.width", 180, "display.float_format", lambda v: f"{v:.3f}"):
        print(show[cols].to_string(index=False))
    print("\nBucket counts:")
    print(audit["trimer_bucket"].value_counts().to_string())

    rab7 = download_rab7()
    ecto = canonical[31:201]
    if len(ecto) != 170 or ecto != seq_a:
        raise RuntimeError("Ectodomain slice 32-201 does not match chain A")
    print(f"\nPmRab7 ABB70064.1 length={len(rab7)} saved={RAB7_PATH}")
    print("\nVP28_ECTODOMAIN_32_201")
    print(ecto)
    print("\nPMRAB7_ABB70064")
    print(rab7)
    print(f"\nWrote {OUT_CSV}")
    print(f"Wrote {OUT_MD}")


if __name__ == "__main__":
    main()
