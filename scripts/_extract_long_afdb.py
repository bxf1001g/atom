"""
Stream UP000005640_9606_HUMAN_v6.tar from EBI FTP and extract only
AFDB fragment PDBs for long proteins (L>2700) needed by Layer C/F.
"""
from __future__ import annotations

import gzip
import io
import json
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PDB_DIR = ROOT / "data" / "cache" / "afdb_v1" / "pdbs"
MAP_PATH = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
TAR_URL = "https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/UP000005640_9606_HUMAN_v6.tar"

LONG_GENES = ["BRCA2", "ATM", "APC", "NF1", "RYR1", "MTOR", "DMD", "TTN", "SYNE1", "NEB"]


def main() -> None:
    gene_map = json.loads(MAP_PATH.read_text(encoding="utf-8"))
    targets: dict[str, str] = {}
    for g in LONG_GENES:
        if g in gene_map and len(gene_map[g]["seq"]) > 2700:
            targets[gene_map[g]["acc"]] = g
    # also any mapped gene >2700
    for g, rec in gene_map.items():
        if len(rec["seq"]) > 2700:
            targets[rec["acc"]] = g

    print(f"Target long UniProts ({len(targets)}): {sorted(targets)}")
    prefixes = tuple(f"AF-{acc}-F" for acc in targets)
    PDB_DIR.mkdir(parents=True, exist_ok=True)

    req = urllib.request.Request(TAR_URL, headers={"User-Agent": "atom-research/1.2"})
    print(f"Streaming {TAR_URL} ...")
    with urllib.request.urlopen(req, timeout=600) as resp:
        # stream tar
        with tarfile.open(fileobj=resp, mode="r|*") as tf:
            n_seen = 0
            n_kept = 0
            for member in tf:
                n_seen += 1
                name = member.name
                base = name.split("/")[-1]
                if not any(base.startswith(p) for p in prefixes):
                    continue
                if not (base.endswith(".pdb.gz") or base.endswith(".pdb")):
                    continue
                f = tf.extractfile(member)
                if f is None:
                    continue
                raw = f.read()
                if base.endswith(".pdb.gz"):
                    pdb_bytes = gzip.decompress(raw)
                    out_name = base[:-3]  # drop .gz
                else:
                    pdb_bytes = raw
                    out_name = base
                out = PDB_DIR / out_name
                out.write_bytes(pdb_bytes)
                n_kept += 1
                print(f"  extracted {out_name} ({len(pdb_bytes):,} bytes) [{n_kept} kept / {n_seen} seen]")
            print(f"Done. seen={n_seen} kept={n_kept}")


if __name__ == "__main__":
    main()
