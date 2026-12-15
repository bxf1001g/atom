"""
Phase 3a — Download ClinMAVE CSVs for functional pilot genes (20–30).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pandas as pd
import requests

BASE = "https://ngdc.cncb.ac.cn/clinmave/api"
OUT = Path("data/clinmave")
REPORT = Path("reports/phase3_pilot_downloads.csv")
SESSION = requests.Session()
SESSION.headers.update(
    {"User-Agent": "Mozilla/5.0 (academic Phase3 pilot)", "Accept": "*/*"}
)

# Prefer overlap with homology folds + multi-dataset genes; include BRCA1/2 (download-by-name).
PILOT_GENES = [
    "PTEN",
    "TP53",
    "BRCA1",
    "BRCA2",
    "MSH2",
    "LDLR",
    "SMARCA4",
    "NF1",
    "MET",
    "MED12",
    "F9",
    "MTOR",
    "VHL",
    "HNF1A",
    "PTPN11",
    "FOXP1",
    "SOS1",
    "STAT3",
    "RUNX1",
    "TGFBR2",
    "SMAD4",
    "MLH1",
    "GCK",
    "TSC2",
    "SCN5A",
    "CHEK2",
    "IL2RG",
    "VKORC1",  # may fail; ok
    "PAH",
    "CDH1",
]


def api_get(path: str, params=None, timeout=180):
    r = SESSION.get(BASE + path, params=params, timeout=timeout)
    r.raise_for_status()
    return r


def download_gene(gene: str) -> dict:
    dest = OUT / f"{gene}.csv"
    info = {"gene": gene, "download_ok": "n", "n_bytes": 0, "n_rows": 0, "error": ""}
    if dest.exists() and dest.stat().st_size > 1000:
        n = sum(1 for _ in open(dest, encoding="utf-8", errors="replace")) - 1
        info.update(download_ok="y", n_bytes=dest.stat().st_size, n_rows=max(n, 0), error="cache_hit")
        print(f"  {gene}: cache hit ({info['n_rows']} rows)")
        return info
    try:
        tid = api_get("/download", {"geneName": gene}).text.strip().strip('"')
        print(f"  {gene}: task {tid}")
        for i in range(240):
            prog = int(api_get("/download/progress", {"taskId": tid}).text.strip())
            if i % 10 == 0:
                print(f"    {gene} progress {prog}%")
            if prog >= 100:
                break
            time.sleep(2)
        else:
            info["error"] = "progress_timeout"
            print(f"  {gene}: TIMEOUT")
            return info
        f = api_get("/download/file", {"taskId": tid}, timeout=600)
        dest.write_bytes(f.content)
        n = 0
        if dest.stat().st_size > 100:
            n = sum(1 for _ in open(dest, encoding="utf-8", errors="replace")) - 1
        ok = dest.stat().st_size > 1000 and n > 50
        info.update(
            download_ok="y" if ok else "n",
            n_bytes=dest.stat().st_size,
            n_rows=max(n, 0),
            error="" if ok else "empty_or_tiny",
        )
        print(f"  {gene}: saved {info['n_rows']} rows ({info['n_bytes']} bytes) ok={ok}")
    except Exception as e:
        info["error"] = str(e)[:200]
        print(f"  {gene}: ERROR {info['error']}")
    return info


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for g in PILOT_GENES:
        rows.append(download_gene(g))
        time.sleep(0.3)
    df = pd.DataFrame(rows)
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(REPORT, index=False)
    ok = df[df["download_ok"] == "y"]
    print(f"\nDownloaded OK: {len(ok)} / {len(df)}")
    print(ok[["gene", "n_rows"]].to_string(index=False))
    print(f"Wrote {REPORT}")


if __name__ == "__main__":
    main()
