"""Brief a curated post-2022 candidate list. Metadata only."""

from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

CACHE = Path(__file__).with_name("rcsb_cache_curated.json")
IDS = [
    "8K80", "8WJB", "8TVI", "8FDW", "7ZNY", "8YBF", "8ZQ6", "8ZQ7", "9DEZ",
    "26NN", "43HQ", "7QRJ", "7QRR", "9EDM", "8CI3", "9UMI", "8VAO", "8U1G",
    "9DVD", "8DNR", "9SF4", "8JZB", "8VWP", "9LEO", "8X5O", "9NXY", "8JR5",
    "9OW3", "8YZI", "8Z27", "9UEP", "9DAZ", "9JMF", "22DX", "8P61", "9HGN",
    "9BJM", "7ZM5", "9E0L", "8Y48", "9BCY", "9EFH", "8PHI", "7TN1", "9OAL",
    "9B2X", "11HL", "11HN", "9QD1", "9Z3K",
]


def load() -> dict:
    if CACHE.exists():
        return json.loads(CACHE.read_text(encoding="utf-8"))
    return {}


def save(cache: dict) -> None:
    CACHE.write_text(json.dumps(cache), encoding="utf-8")


def get(url: str, cache: dict) -> dict:
    if url in cache:
        return cache[url]
    last = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "atom-v4/0.1"})
            with urllib.request.urlopen(req, timeout=40) as resp:
                payload = json.loads(resp.read().decode())
            cache[url] = payload
            return payload
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.2 * (i + 1))
    raise RuntimeError(str(last))


def brief(pdb: str, cache: dict) -> str:
    entry = get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", cache)
    rel = (entry.get("rcsb_accession_info") or {}).get("initial_release_date", "")[:10]
    res = (entry.get("rcsb_entry_info") or {}).get("resolution_combined")
    method = ((entry.get("exptl") or [{}])[0]).get("method")
    try:
        asm = get(f"https://data.rcsb.org/rest/v1/core/assembly/{pdb}/1", cache)
        info = asm.get("rcsb_assembly_info") or {}
        entn = info.get("polymer_entity_count")
        inst = info.get("polymer_entity_instance_count")
        olig = info.get("oligomeric_details")
    except Exception as exc:  # noqa: BLE001
        entn = inst = olig = f"ASMERR {exc}"
    bits = []
    for eid in (entry.get("rcsb_entry_container_identifiers") or {}).get("polymer_entity_ids", [])[:5]:
        ent = get(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{eid}", cache)
        poly = ent.get("entity_poly") or {}
        src = ((ent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name")
        desc = ((ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "")[:48]
        bits.append(f"L{poly.get('rcsb_sample_sequence_length')} {desc} | {src}")
    title = ((entry.get("struct") or {}).get("title") or "")[:140]
    return f"{pdb} {rel} {method} {res} ent {entn} inst {inst} {olig}\n  {title}\n  " + "\n  ".join(bits)


def main() -> None:
    cache = load()
    for pdb in IDS:
        try:
            print(brief(pdb, cache), flush=True)
        except Exception as exc:  # noqa: BLE001
            print("FAIL", pdb, type(exc).__name__, exc, flush=True)
        save(cache)


if __name__ == "__main__":
    main()
