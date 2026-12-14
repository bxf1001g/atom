"""
Phase 1a — ClinMAVE gene/dataset inventory (no model training).
Protocol v1.2 §7 Phase 1.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pandas as pd
import requests

BASE = "https://ngdc.cncb.ac.cn/clinmave/api"
OUT = Path("data/clinmave")
REPORT = Path("reports")
SESSION = requests.Session()
SESSION.headers.update(
    {"User-Agent": "Mozilla/5.0 (academic Phase1 inventory)", "Accept": "*/*"}
)

SPOT_CHECK = ["BRCA1", "CDH1", "PAH", "PTEN", "TP53", "LDLR", "PTEN", "MSH2", "BRCA2", "CFTR"]


def api_get(path: str, params=None, timeout=180):
    r = SESSION.get(BASE + path, params=params, timeout=timeout)
    r.raise_for_status()
    return r


def fetch_paginated(table: str, page_size: int = 100) -> list[dict]:
    rows, page = [], 1
    while True:
        payload = api_get(
            f"/fetch/table/{table}", {"page": page, "size": page_size}
        ).json()
        chunk = payload.get("data", [])
        rows.extend(chunk)
        total_pages = int(payload.get("totalPages", page))
        total_rows = payload.get("totalRows")
        print(f"  {table} page {page}/{total_pages} (+{len(chunk)}) totalRows={total_rows}")
        if page >= total_pages or not chunk:
            break
        page += 1
        time.sleep(0.05)
    return rows


def try_download(gene: str, dest: Path) -> dict:
    """Start download task; poll; save if non-empty. Returns status dict."""
    info = {
        "gene": gene,
        "download_ok": "n",
        "n_bytes": 0,
        "n_rows": 0,
        "error": "",
        "path": "",
    }
    if dest.exists() and dest.stat().st_size > 1000:
        try:
            n = sum(1 for _ in open(dest, encoding="utf-8", errors="replace")) - 1
        except Exception:
            n = -1
        info.update(
            download_ok="y",
            n_bytes=dest.stat().st_size,
            n_rows=max(n, 0),
            path=str(dest),
            error="cache_hit",
        )
        return info
    try:
        tid = api_get("/download", {"geneName": gene}).text.strip().strip('"')
        for _ in range(180):
            prog = int(api_get("/download/progress", {"taskId": tid}).text.strip())
            if prog >= 100:
                break
            time.sleep(2)
        else:
            info["error"] = "progress_timeout"
            return info
        f = api_get("/download/file", {"taskId": tid}, timeout=600)
        dest.write_bytes(f.content)
        n = 0
        if dest.stat().st_size > 100:
            try:
                n = sum(1 for _ in open(dest, encoding="utf-8", errors="replace")) - 1
            except Exception:
                n = -1
        ok = dest.stat().st_size > 1000 and n > 0
        info.update(
            download_ok="y" if ok else "n",
            n_bytes=dest.stat().st_size,
            n_rows=max(n, 0),
            path=str(dest) if ok else "",
            error="" if ok else "empty_or_tiny",
        )
    except Exception as e:
        info["error"] = str(e)[:200]
    return info


def summarize_gene_csv(path: Path) -> dict:
    out = {"n_variants": 0, "n_datasets": 0, "n_syn": 0, "n_non": 0, "n_missense": 0}
    if not path.exists():
        return out
    try:
        df = pd.read_csv(path, low_memory=False)
    except Exception:
        return out
    out["n_variants"] = len(df)
    if "Dataset ID" in df.columns:
        out["n_datasets"] = df["Dataset ID"].nunique()
    if "Molecular consequence" in df.columns:
        mc = df["Molecular consequence"].astype(str)
        out["n_missense"] = int(mc.str.contains("Missense", case=False, na=False).sum())
        out["n_syn"] = int(mc.str.contains("Synonymous", case=False, na=False).sum())
        out["n_non"] = int(mc.str.contains("Nonsense", case=False, na=False).sum())
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)

    print("homestat", api_get("/stat/homestat").json())

    print("\nFetching genesummary...")
    genes = fetch_paginated("genesummary")
    (OUT / "genesummary_full.json").write_text(json.dumps(genes), encoding="utf-8")

    print("\nFetching datasets...")
    datasets = fetch_paginated("dataset")
    (OUT / "datasets_full.json").write_text(json.dumps(datasets), encoding="utf-8")

    # Build gene list from summary + dataset table gene fields
    summary_names = {g.get("geneName") for g in genes if g.get("geneName")}
    ds_names = set()
    for row in datasets:
        for k, v in row.items():
            if "gene" in k.lower() and isinstance(v, str):
                for part in v.replace("|", ";").split(";"):
                    part = part.strip()
                    if part and not part.startswith("ENSG") and " " not in part:
                        ds_names.add(part)

    all_genes = sorted(summary_names | ds_names)
    print(f"summary genes: {len(summary_names)}  dataset-derived: {len(ds_names)}  union: {len(all_genes)}")

    # Dataset counts per gene from summary if present
    ds_count = {}
    for g in genes:
        name = g.get("geneName")
        if name:
            ds_count[name] = int(g.get("totalDatasets") or 0)

    # Spot-check downloads
    print("\nSpot-check downloads...")
    spot = []
    seen = set()
    for g in SPOT_CHECK:
        if g in seen:
            continue
        seen.add(g)
        dest = OUT / f"{g}.csv"
        print(f"  {g}...")
        info = try_download(g, dest)
        stats = summarize_gene_csv(dest) if info["download_ok"] == "y" else {}
        info.update(stats)
        spot.append(info)
        print(f"    ok={info['download_ok']} rows={info.get('n_rows')} err={info['error']}")

    spot_df = pd.DataFrame(spot)
    spot_df.to_csv(REPORT / "phase1_spotcheck_downloads.csv", index=False)

    # Inventory table (all known genes; download_ok only for spot-checked unless cached csv exists)
    rows = []
    existing_csvs = {p.stem: p for p in OUT.glob("*.csv") if p.stem not in {"pilot_raw_concat", "pilot_parsed", "pilot_scored", "gene_inventory"}}
    for name in all_genes:
        in_sum = "y" if name in summary_names else "n"
        path = existing_csvs.get(name)
        if path and path.stat().st_size > 1000:
            st = summarize_gene_csv(path)
            download_ok = "y"
        else:
            st = {"n_variants": 0, "n_datasets": ds_count.get(name, 0), "n_syn": 0, "n_non": 0, "n_missense": 0}
            download_ok = "unknown"
        # override from spot check
        hit = spot_df[spot_df["gene"] == name]
        if len(hit):
            download_ok = hit.iloc[0]["download_ok"]
            for k in ("n_variants", "n_datasets", "n_syn", "n_non", "n_missense"):
                if k in hit.columns and pd.notna(hit.iloc[0].get(k)):
                    st[k] = int(hit.iloc[0][k]) if hit.iloc[0][k] == hit.iloc[0][k] else st.get(k, 0)
        rows.append(
            {
                "gene": name,
                "in_summary": in_sum,
                "download_ok": download_ok,
                "n_variants": st.get("n_variants", 0),
                "n_datasets": st.get("n_datasets", ds_count.get(name, 0)),
                "n_syn": st.get("n_syn", 0),
                "n_non": st.get("n_non", 0),
                "n_missense": st.get("n_missense", 0),
            }
        )

    inv = pd.DataFrame(rows).sort_values(["download_ok", "n_variants"], ascending=[True, False])
    inv_path = OUT / "gene_inventory.csv"
    inv.to_csv(inv_path, index=False)
    print(f"\nSaved {inv_path} ({len(inv)} genes)")
    print(inv["download_ok"].value_counts().to_string())
    print("\nPhase2 candidates (PTEN/BRCA1):")
    print(inv[inv["gene"].isin(["PTEN", "BRCA1", "TP53", "LDLR"])].to_string(index=False))


if __name__ == "__main__":
    main()
