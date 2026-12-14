"""Extract long-protein AFDB fragments from the local HUMAN proteome tar."""
from __future__ import annotations

import gzip
import json
import tarfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PDB_DIR = ROOT / "data" / "cache" / "afdb_v1" / "pdbs"
TAR_CANDIDATES = [
    ROOT / "data" / "cache" / "afdb_v1" / "tar" / "UP000005640_9606_HUMAN_v6.tar",
    ROOT / "data" / "cache" / "afdb_v1" / "tar" / "UP000005640_9606_HUMAN_v6.1.tar",
]
MAP_PATH = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
FOLDS = ROOT / "reports" / "splits" / "homology_folds_v1.2.csv"
LAYER_F = ROOT / "data" / "clinmave" / "layer_f_pilot.csv"


def main() -> None:
    tar_path = next((p for p in TAR_CANDIDATES if p.exists() and p.stat().st_size > 4_000_000_000), None)
    if tar_path is None:
        sizes = [(p, p.stat().st_size if p.exists() else 0) for p in TAR_CANDIDATES]
        raise SystemExit(f"HUMAN tar not ready yet: {sizes}")

    gene_map = json.loads(MAP_PATH.read_text(encoding="utf-8"))
    genes = set(pd.read_csv(FOLDS)["gene"].astype(str))
    genes |= set(pd.read_csv(LAYER_F, usecols=["gene"])["gene"].astype(str))
    targets = {
        gene_map[g]["acc"]: g
        for g in genes
        if g in gene_map and len(gene_map[g]["seq"]) > 2700
    }
    print(f"Using {tar_path} ({tar_path.stat().st_size/1e9:.2f} GB)")
    print(f"Targets: {len(targets)}")
    prefixes = tuple(f"AF-{acc}-F" for acc in targets)
    PDB_DIR.mkdir(parents=True, exist_ok=True)

    kept = 0
    with tarfile.open(tar_path, "r:*") as tf:
        for member in tf:
            base = member.name.split("/")[-1]
            if not any(base.startswith(p) for p in prefixes):
                continue
            if not (base.endswith(".pdb.gz") or base.endswith(".cif.gz") or base.endswith(".pdb") or base.endswith(".cif")):
                continue
            f = tf.extractfile(member)
            if f is None:
                continue
            raw = f.read()
            if base.endswith(".gz"):
                raw = gzip.decompress(raw)
                out_name = base[:-3]
            else:
                out_name = base
            (PDB_DIR / out_name).write_bytes(raw)
            kept += 1
            print(f"  extracted {out_name} ({len(raw):,})")
    print(f"Done kept={kept}")
    print("BRCA2:", sorted(p.name for p in PDB_DIR.glob("AF-P51587-F*")))


if __name__ == "__main__":
    main()
