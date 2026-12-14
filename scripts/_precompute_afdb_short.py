"""Build AFDB caches for all fold/Layer-F genes with L<=2700 (API works)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from src.fetch_afdb_features import build_afdb_cache_for_protein, load_afdb_arrays, seq_sha256  # noqa: E402

FOLDS = ROOT / "reports" / "splits" / "homology_folds_v1.2.csv"
LAYER_F = ROOT / "data" / "clinmave" / "layer_f_pilot.csv"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"


def main() -> None:
    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    genes = set(pd.read_csv(FOLDS)["gene"].astype(str))
    genes |= set(pd.read_csv(LAYER_F, usecols=["gene"])["gene"].astype(str))
    genes = sorted(g for g in genes if g in gene_map)
    n_ok = n_skip = n_low = 0
    for i, g in enumerate(genes, 1):
        acc, seq = gene_map[g]["acc"], gene_map[g]["seq"]
        if len(seq) > 2700:
            n_skip += 1
            print(f"  [{i}/{len(genes)}] SKIP long {g} L={len(seq)}")
            continue
        build_afdb_cache_for_protein(acc, seq, force=False)
        z = load_afdb_arrays(acc, seq_sha256(seq))
        cov = float(z["coverage"]) if z else 0.0
        if cov < 0.5:
            n_low += 1
            print(f"  [{i}/{len(genes)}] LOW {g} cov={cov:.2f}")
        else:
            n_ok += 1
            if i % 20 == 0:
                print(f"  [{i}/{len(genes)}] ok {g} cov={cov:.2f}")
    print(f"Done ok={n_ok} low={n_low} skipped_long={n_skip}")


if __name__ == "__main__":
    main()
