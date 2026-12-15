"""Resume Phase 1c from cached UniProt map — MMseqs2 + folds only."""
from pathlib import Path
import hashlib
import json

import pandas as pd

import phase1_homology_splits as p

clin = pd.read_csv(p.CLINVAR, low_memory=False)
cache = json.loads(Path("data/clinvar/uniprot_gene_map.json").read_text(encoding="utf-8"))
rows = []
for g, v in cache.items():
    if not v.get("seq"):
        continue
    sha = hashlib.sha256(v["seq"].encode()).hexdigest()
    rows.append(
        {
            "gene": g,
            "uniprot": v["acc"],
            "seq_sha256": sha,
            "length": len(v["seq"]),
            "seq": v["seq"],
        }
    )
print("cached seqs", len(rows))
lines = []
for r in rows:
    lines.append(f">{r['uniprot']}|{r['gene']}|{r['seq_sha256'][:12]}")
    lines.append(r["seq"])
p.FASTA.write_text("\n".join(lines) + "\n", encoding="utf-8")
tsv = p.run_mmseqs()
clust = p.parse_clusters(tsv, pd.DataFrame(rows))
p.SPLIT_DIR.mkdir(parents=True, exist_ok=True)
clust.to_csv(p.SPLIT_DIR / "gene_homology_clusters_v1.2.csv", index=False)
p.freeze_folds(clin, clust)
