"""Sequence-match curated apo oligomers to post-2022 receptor complexes."""

from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

CACHE = Path(__file__).with_name("rcsb_cache_seq.json")
APOS = ["8K80", "8WJB", "8TVI", "7ZNY", "8YBF", "43HQ", "8JR5", "26NN", "8DNR", "8X5O"]


def load() -> dict:
    if CACHE.exists():
        return json.loads(CACHE.read_text(encoding="utf-8"))
    return {}


def save(cache: dict) -> None:
    CACHE.write_text(json.dumps(cache), encoding="utf-8")


def request(url: str, cache: dict, body: dict | None = None):
    key = url if body is None else url + " " + json.dumps(body, sort_keys=True)
    if key in cache:
        return cache[key]
    data = None if body is None else json.dumps(body).encode()
    headers = {"User-Agent": "atom-v4/0.1"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    last = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=60) as resp:
                payload = json.loads(resp.read().decode())
            cache[key] = payload
            return payload
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.2 * (i + 1))
    raise RuntimeError(str(last))


def entity(pdb: str, eid: str, cache: dict) -> dict:
    ent = request(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{eid}", cache)
    poly = ent.get("entity_poly") or {}
    src = ((ent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name")
    desc = (ent.get("rcsb_polymer_entity") or {}).get("pdbx_description")
    return {
        "description": desc,
        "organism": src,
        "length": poly.get("rcsb_sample_sequence_length"),
        "sequence": (poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", ""),
    }


def hits_for(seq: str, cache: dict) -> list[str]:
    body = {
        "query": {"type": "terminal", "service": "sequence", "parameters": {
            "evalue_cutoff": 1.0, "identity_cutoff": 0.9, "sequence_type": "protein", "value": seq}},
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 40}, "scoring_strategy": "sequence"},
    }
    out = request("https://search.rcsb.org/rcsbsearch/v2/query", cache, body)
    found = []
    for hit in out.get("result_set", []):
        pdb = hit.get("identifier", "").split("_")[0].upper()
        if pdb and pdb not in found:
            found.append(pdb)
    return found


def one_line(pdb: str, cache: dict) -> str:
    entry = request(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", cache)
    rel = ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
    res = (entry.get("rcsb_entry_info") or {}).get("resolution_combined")
    title = ((entry.get("struct") or {}).get("title") or "")[:110]
    try:
        asm = request(f"https://data.rcsb.org/rest/v1/core/assembly/{pdb}/1", cache)
        info = asm.get("rcsb_assembly_info") or {}
        olig = f"e{info.get('polymer_entity_count')}/i{info.get('polymer_entity_instance_count')}"
    except Exception:  # noqa: BLE001
        olig = "asm?"
    bits = []
    for eid in (entry.get("rcsb_entry_container_identifiers") or {}).get("polymer_entity_ids", [])[:4]:
        ent = entity(pdb, str(eid), cache)
        bits.append(f"L{ent['length']} {(ent['description'] or '')[:32]} | {ent['organism']}")
    return f"  {pdb} {rel} {res} {olig} {title}\n    " + " || ".join(bits)


def main() -> None:
    cache = load()
    for pdb in APOS:
        try:
            ent = entity(pdb, "1", cache)
            found = hits_for(ent["sequence"], cache)
        except Exception as exc:  # noqa: BLE001
            print("FAIL", pdb, type(exc).__name__, exc, flush=True)
            continue
        print(f"\n== {pdb} L{ent['length']} {(ent['description'] or '')[:40]} hits {len(found)}", flush=True)
        for hit in found:
            if hit == pdb:
                continue
            try:
                print(one_line(hit, cache), flush=True)
            except Exception as exc:  # noqa: BLE001
                print("  FAIL", hit, type(exc).__name__, flush=True)
        save(cache)


if __name__ == "__main__":
    main()
