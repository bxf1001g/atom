"""Download additional DMS ClinMAVE genes to reach ≥20 clean homology clusters."""
from __future__ import annotations

import time
from pathlib import Path

import pandas as pd
import requests

BASE = "https://ngdc.cncb.ac.cn/clinmave/api"
OUT = Path("data/clinmave")
REPORT = Path("reports/phase3_expand_downloads.csv")
SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Mozilla/5.0 (academic Phase3 expand)", "Accept": "*/*"})

# Prefer known DMS / manageable length; skip giant NEB/KMT2A/CHD7 for first pass
EXPAND = [
    "MECP2", "EP300", "FLNB", "GLI3", "JAG1", "SETD2", "PAX6", "SATB2",
    "SPTAN1", "CHD3", "FBXO11", "KDM5C", "TP63", "UBE3A", "SOX11", "RAG2",
    "CBS", "HBB", "GLA", "SRC", "KRAS", "HRAS", "MAP2K1", "CALM1",
    "NUDT15", "TPMT", "CYP2C9", "DDX3X", "SPTA1", "RERE",
]


def api_get(path, params=None, timeout=180):
    r = SESSION.get(BASE + path, params=params, timeout=timeout)
    r.raise_for_status()
    return r


def download_gene(gene: str) -> dict:
    dest = OUT / f"{gene}.csv"
    info = {"gene": gene, "download_ok": "n", "n_rows": 0, "error": ""}
    if dest.exists() and dest.stat().st_size > 1000:
        n = sum(1 for _ in open(dest, encoding="utf-8", errors="replace")) - 1
        info.update(download_ok="y", n_rows=max(n, 0), error="cache_hit")
        print(f"  {gene}: cache ({n})")
        return info
    try:
        tid = api_get("/download", {"geneName": gene}).text.strip().strip('"')
        print(f"  {gene}: task {tid}")
        for i in range(200):
            prog = int(api_get("/download/progress", {"taskId": tid}).text.strip())
            if i % 15 == 0:
                print(f"    {gene} {prog}%")
            if prog >= 100:
                break
            time.sleep(2)
        else:
            info["error"] = "timeout"
            print(f"  {gene}: TIMEOUT")
            return info
        f = api_get("/download/file", {"taskId": tid}, timeout=600)
        dest.write_bytes(f.content)
        n = sum(1 for _ in open(dest, encoding="utf-8", errors="replace")) - 1 if dest.stat().st_size > 100 else 0
        ok = dest.stat().st_size > 1000 and n > 50
        info.update(download_ok="y" if ok else "n", n_rows=max(n, 0), error="" if ok else "tiny")
        print(f"  {gene}: {n} rows ok={ok}")
    except Exception as e:
        info["error"] = str(e)[:180]
        print(f"  {gene}: ERR {info['error']}")
    return info


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = [download_gene(g) for g in EXPAND]
    # merge into pilot download report
    new = pd.DataFrame(rows)
    new.to_csv(REPORT, index=False)
    pilot = Path("reports/phase3_pilot_downloads.csv")
    if pilot.exists():
        old = pd.read_csv(pilot)
        merged = pd.concat([old, new], ignore_index=True).drop_duplicates("gene", keep="last")
        merged.to_csv(pilot, index=False)
    print(new[new.download_ok == "y"][["gene", "n_rows"]].to_string(index=False))


if __name__ == "__main__":
    main()
