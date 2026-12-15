"""Precompute M1 ESM caches for Layer C fold genes (GPU) while AFDB tar downloads."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import torch
from transformers import EsmForMaskedLM, EsmTokenizer

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "archive" / "mutation_track"))
from phase4_hard_transfer import ensure_m1, cache_path, MODEL_ID  # noqa: E402
from src.fetch_afdb_features import seq_sha256  # noqa: E402

FOLDS = ROOT / "reports" / "splits" / "homology_folds_v1.2.csv"
LAYER_F = ROOT / "data" / "clinmave" / "layer_f_pilot.csv"
GENE_MAP = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"


def main() -> None:
    gene_map = json.loads(GENE_MAP.read_text(encoding="utf-8"))
    genes = set(pd.read_csv(FOLDS)["gene"].astype(str))
    genes |= set(pd.read_csv(LAYER_F, usecols=["gene"])["gene"].astype(str))
    genes = sorted(g for g in genes if g in gene_map)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"device={device} genes={len(genes)}")
    tok = EsmTokenizer.from_pretrained(MODEL_ID)
    model = EsmForMaskedLM.from_pretrained(MODEL_ID, torch_dtype=torch.float16).eval().to(device)
    n_new = 0
    for i, g in enumerate(genes, 1):
        acc, seq = gene_map[g]["acc"], gene_map[g]["seq"]
        sha = seq_sha256(seq)
        p = cache_path(acc, sha)
        existed = p.exists()
        ensure_m1(seq, acc, sha, tok, model, device)
        if not existed and p.exists():
            n_new += 1
            print(f"  [{i}/{len(genes)}] NEW {g} L={len(seq)}")
        elif i % 25 == 0:
            print(f"  [{i}/{len(genes)}] ok {g}")
    print(f"Done. new_caches={n_new}")


if __name__ == "__main__":
    main()
