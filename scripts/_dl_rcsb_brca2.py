import urllib.request
from pathlib import Path

OUT = Path(r"D:\Git\atom\data\cache\afdb_v1\pdbs")
OUT.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "Mozilla/5.0 atom-research/1.2"}

ids = [f"AF_AFP51587F{k}" for k in range(1, 13)]
url_templates = [
    "https://models.rcsb.org/v1/{id}/full?encoding=cif",
    "https://models.rcsb.org/v1/{id}/download?encoding=cif&copy_all_categories=false",
    "https://files.rcsb.org/download/{id}.cif",
    "https://files.rcsb.org/ligands/download/{id}.cif",
    "https://www.rcsb.org/pdb/files/{id}.cif",
    "https://csm.rcsb.org/download/{id}.cif",
    "https://csm-api.rcsb.org/v1/{id}/download?format=cif",
    "https://files.wwpdb.org/pub/pdb_mmcsm/cif/{id}.cif.gz",
    "https://files.wwpdb.org/pub/pdb_mmcsm/models/{id}.cif.gz",
]

ok = []
for tid in ids[:1]:  # probe on F1 first
    print("=== probe", tid)
    for tmpl in url_templates:
        u = tmpl.format(id=tid)
        try:
            req = urllib.request.Request(u, headers=UA)
            with urllib.request.urlopen(req, timeout=25) as r:
                data = r.read(120)
                ctype = r.headers.get("Content-Type", "")
                print("OK", r.status, ctype, len(data), u)
                print(data[:80])
                ok.append(u)
        except Exception as e:
            print("FAIL", type(e).__name__, str(e)[:80], u)

print("working templates:", ok)
