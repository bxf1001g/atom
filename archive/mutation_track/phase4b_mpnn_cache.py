"""
Phase 4B Step 2 — Cache ProteinMPNN uncond + K=16 cond logprobs for all
504 ClinVar fold genes (+ Layer F union; currently ⊆ 504).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
from src.fetch_afdb_features import seq_sha256  # noqa: E402
from src.fetch_proteinmpnn_features import (  # noqa: E402
    CACHE_DIR,
    K_ORDERS_DEFAULT,
    build_mpnn_cache_for_protein,
    load_model,
)

FOLDS = ROOT / "reports" / "splits" / "homology_folds_v1.2.csv"
LAYER_F = ROOT / "data" / "clinmave" / "layer_f_pilot.csv"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
K_ORDERS = 16
assert K_ORDERS == K_ORDERS_DEFAULT


def main():
    t0 = time.time()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"=== Phase 4B Step 2 — MPNN cache K={K_ORDERS} | device={device} ===")

    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    folds = pd.read_csv(FOLDS)
    lf_genes = set(pd.read_csv(LAYER_F, usecols=["gene"])["gene"].astype(str).str.upper())
    genes = sorted(set(folds["gene"].astype(str)) | lf_genes)
    print(f"Genes to cache: {len(genes)} (folds={folds.gene.nunique()}, layer_f={len(lf_genes)})")

    model = load_model(device)
    rows = []
    for i, gene in enumerate(genes, 1):
        acc, seq = gene_map[gene]["acc"], gene_map[gene]["seq"]
        try:
            if device.type == "cuda":
                torch.cuda.empty_cache()
            meta = build_mpnn_cache_for_protein(
                acc, seq, model=model, device=device, k_orders=K_ORDERS, force=False
            )
        except Exception as e:
            print(f"[{i}/{len(genes)}] {gene} {acc} FAILED: {e}", flush=True)
            meta = {
                "gene": gene, "uniprot": acc, "L": len(seq), "coverage": 0.0,
                "n_valid": 0, "cached": False, "k_orders": K_ORDERS, "error": str(e),
            }
            rows.append(meta)
            continue
        meta["gene"] = gene
        rows.append(meta)
        flag = "HIT" if meta.get("cached") else "NEW"
        wall = meta.get("wall_s", 0.0)
        mode = meta.get("score_mode", "")
        print(
            f"[{i}/{len(genes)}] {gene} {acc} L={meta['L']} cov={meta['coverage']:.3f} "
            f"n_valid={meta['n_valid']} {flag} {wall:.2f}s {mode}",
            flush=True,
        )

    df = pd.DataFrame(rows)
    summary = {
        "k_orders": K_ORDERS,
        "checkpoint": "v_48_020.pt",
        "alphabet": "ACDEFGHIKLMNPQRSTVWYX",
        "aa20": "ACDEFGHIKLMNPQRSTVWY",
        "n_genes": int(len(df)),
        "n_cached_hits": int(df["cached"].sum()) if "cached" in df else 0,
        "n_new": int((~df["cached"]).sum()) if "cached" in df else len(df),
        "mean_coverage": float(df["coverage"].mean()),
        "min_coverage": float(df["coverage"].min()),
        "n_cov_lt_0_9": int((df["coverage"] < 0.9).sum()),
        "wall_total_s": float(time.time() - t0),
        "cache_dir": str(CACHE_DIR),
    }
    (CACHE_DIR / "cache_meta.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    df.to_csv(CACHE_DIR / "cache_index.csv", index=False)
    print("\n=== Step 2 cache_meta ===")
    print(json.dumps(summary, indent=2))
    print(f"Wrote {CACHE_DIR / 'cache_meta.json'}")
    print(f"Low coverage genes (<0.9):")
    print(df.loc[df["coverage"] < 0.9, ["gene", "uniprot", "L", "coverage", "n_valid"]].to_string(index=False))


if __name__ == "__main__":
    main()
