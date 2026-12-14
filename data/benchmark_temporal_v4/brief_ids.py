"""One-line RCSB briefs for IDs not yet rejected."""

from __future__ import annotations

import json
import time
import urllib.request

IDS = [
    "28NV", "9TAA", "9TAB", "28NU", "9TAC", "9FAE", "9FAG", "9FAF", "9FAH",
    "9UN1", "9UMY", "9VH4", "9YWT", "9RBR", "9RBQ", "8IHP", "9UIH", "9W89", "9W8A",
    "8TXQ", "9EDO", "9QVG", "9SIM", "9OLU", "9SIN", "9SIL", "9SIJ", "8FMX", "9T5K",
    "9VY0", "9VY1", "8XPV", "9P4F", "9XVR", "47SS", "24KR", "9CU7",
]


def get(url):
    last = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "atom-v4/0.1"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                raw = resp.read().decode()
            if not raw.strip():
                raise RuntimeError("empty")
            return json.loads(raw)
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.0 * (i + 1))
    raise RuntimeError(str(last))


def main():
    for pdb in IDS:
        try:
            entry = get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}")
            asm = get(f"https://data.rcsb.org/rest/v1/core/assembly/{pdb}/1")
        except Exception as exc:  # noqa: BLE001
            print(pdb, "FAIL", type(exc).__name__, flush=True)
            continue
        rel = ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
        res = (entry.get("rcsb_entry_info") or {}).get("resolution_combined")
        title = ((entry.get("struct") or {}).get("title") or "")[:120]
        info = asm.get("rcsb_assembly_info") or {}
        bits = []
        for eid in entry["rcsb_entry_container_identifiers"]["polymer_entity_ids"]:
            ent = get(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{eid}")
            poly = ent.get("entity_poly") or {}
            seq = (poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", "")
            desc = ((ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "")[:40]
            org = ((ent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name") or ""
            bits.append(f"L{len(seq)} {desc} | {org}")
        print(
            f"{pdb} {rel} {res} e{info.get('polymer_entity_count')}/i{info.get('polymer_entity_instance_count')} {title}",
            flush=True,
        )
        for bit in bits:
            print("   ", bit, flush=True)


if __name__ == "__main__":
    main()
