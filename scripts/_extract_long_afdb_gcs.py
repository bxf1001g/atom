"""
Download human AFDB proteome shards from GCS and extract fragment PDBs/CIFs
for Layer C/F genes with L>2700 (e.g. BRCA2).
"""
from __future__ import annotations

import gzip
import io
import json
import subprocess
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PDB_DIR = ROOT / "data" / "cache" / "afdb_v1" / "pdbs"
MAP_PATH = ROOT / "data" / "clinvar" / "uniprot_gene_map.json"
FOLDS = ROOT / "reports" / "splits" / "homology_folds_v1.2.csv"
LAYER_F = ROOT / "data" / "clinmave" / "layer_f_pilot.csv"

BUCKET = "gs://public-datasets-deepmind-alphafold-v4/proteomes"
SHARDS = list(range(19))  # tax_id 9606 shards 0..18


def _gsutil_bin() -> str:
    candidates = [
        r"C:\Users\Axonyx\AppData\Local\Google\Cloud SDK\google-cloud-sdk\bin\gsutil.cmd",
        r"C:\Program Files (x86)\Google\Cloud SDK\google-cloud-sdk\bin\gsutil.cmd",
        "gsutil",
    ]
    for c in candidates:
        if c == "gsutil" or Path(c).exists():
            return c
    return "gsutil"


def gsutil_cat_to_file(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = [_gsutil_bin(), "-q", "cp", url, str(dest)]
    print(f"  gsutil cp {url} -> {dest.name}")
    subprocess.check_call(cmd, shell=True)


def main() -> None:
    gene_map = json.loads(MAP_PATH.read_text(encoding="utf-8"))
    genes = set()
    if FOLDS.exists():
        genes |= set(__import__("pandas").read_csv(FOLDS)["gene"].astype(str))
    if LAYER_F.exists():
        genes |= set(__import__("pandas").read_csv(LAYER_F, usecols=["gene"])["gene"].astype(str))

    targets = {}
    for g in genes:
        if g not in gene_map:
            continue
        if len(gene_map[g]["seq"]) > 2700:
            targets[gene_map[g]["acc"]] = g
    # Always include BRCA2 family of interest
    for g in ("BRCA2", "ATM", "APC", "NF1", "RYR1", "MTOR"):
        if g in gene_map and len(gene_map[g]["seq"]) > 2700:
            targets[gene_map[g]["acc"]] = g

    print(f"Long-protein targets ({len(targets)}): {sorted(targets.items())[:20]}...")
    prefixes = tuple(f"AF-{acc}-F" for acc in targets)
    PDB_DIR.mkdir(parents=True, exist_ok=True)

    # Skip if BRCA2 already has fragments
    existing = list(PDB_DIR.glob("AF-P51587-F*.pdb")) + list(PDB_DIR.glob("AF-P51587-F*.cif"))
    if len(existing) >= 2:
        print(f"Already have {len(existing)} BRCA2 fragments — skip download")
        return

    kept_total = 0
    with tempfile.TemporaryDirectory(prefix="afdb_shard_") as td:
        td_path = Path(td)
        for i in SHARDS:
            url = f"{BUCKET}/proteome-tax_id-9606-{i}_v4.tar"
            local = td_path / f"shard_{i}.tar"
            try:
                gsutil_cat_to_file(url, local)
            except subprocess.CalledProcessError as e:
                print(f"  shard {i} download failed: {e}")
                continue
            n_kept = 0
            with tarfile.open(local, "r:*") as tf:
                for member in tf:
                    base = member.name.split("/")[-1]
                    if not any(base.startswith(p) for p in prefixes):
                        continue
                    if not (
                        base.endswith(".pdb.gz")
                        or base.endswith(".cif.gz")
                        or base.endswith(".pdb")
                        or base.endswith(".cif")
                    ):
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
                    # Prefer PDB; if only CIF, keep CIF (parser extended separately)
                    out = PDB_DIR / out_name
                    out.write_bytes(raw)
                    n_kept += 1
                    kept_total += 1
                    print(f"  extracted {out_name} ({len(raw):,} bytes)")
            print(f"  shard {i}: kept {n_kept}")
            local.unlink(missing_ok=True)
            # Early exit once BRCA2 fragments found
            brca = list(PDB_DIR.glob("AF-P51587-F*"))
            if len(brca) >= 2 and kept_total >= 10:
                # still finish remaining shards for other long genes — optional early stop after all targets
                pass
    print(f"Done. total extracted={kept_total}")
    print("BRCA2 files:", sorted(p.name for p in PDB_DIR.glob('AF-P51587-F*')))


if __name__ == "__main__":
    main()
