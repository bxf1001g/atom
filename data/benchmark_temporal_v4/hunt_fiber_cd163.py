"""Last-pass search for fiber/CD163/ephrin homo-oligomer pairs."""

from __future__ import annotations

import json
import time
import urllib.request

from Bio.Align import PairwiseAligner

TERMS = [
    "adenovirus fiber CD46",
    "adenovirus fiber desmoglein",
    "adenovirus fiber CAR",
    "HAdV-11 fiber",
    "simian adenovirus fiber",
    "bovine adenovirus fiber",
    "porcine adenovirus fiber",
    "CD163 virus",
    "PRRSV glycoprotein",
    "neuropilin virus spike",
    "ephrin glycoprotein complex",
    "SLAM morbillivirus",
    "nectin-4 virus",
    "Rc-o319 RBD",
    "HKU5 RBD crystal",
]


def request(url, body=None):
    data = None if body is None else json.dumps(body).encode()
    headers = {"User-Agent": "atom-v4/0.1"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    last = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=40) as resp:
                raw = resp.read().decode()
            if not raw.strip():
                raise RuntimeError("empty")
            return json.loads(raw)
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.2 * (i + 1))
    raise RuntimeError(str(last))


def search(text):
    nodes = [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_accession_info.initial_release_date", "operator": "greater", "value": "2022-12-31"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 3.5}},
        {"type": "terminal", "service": "full_text", "parameters": {"value": text}},
    ]
    body = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
            "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 8}}}
    try:
        out = request("https://search.rcsb.org/rcsbsearch/v2/query", body)
    except Exception as exc:  # noqa: BLE001
        print("FAIL", text, type(exc).__name__, flush=True)
        return []
    return [h["identifier"] for h in out.get("result_set", [])]


def brief(ids):
    if not ids:
        return
    quoted = ", ".join(f'"{pdb}"' for pdb in ids)
    query = """
    { entries(entry_ids: [%s]) {
        rcsb_id struct { title }
        rcsb_accession_info { initial_release_date }
        rcsb_entry_info { resolution_combined }
        polymer_entities {
          rcsb_polymer_entity { pdbx_description }
          entity_poly { rcsb_sample_sequence_length }
          rcsb_entity_source_organism { ncbi_scientific_name }
        }
        assemblies { rcsb_id rcsb_assembly_info { polymer_entity_count polymer_entity_instance_count } }
      } }
    """ % quoted
    payload = request("https://data.rcsb.org/graphql", {"query": query})
    for entry in payload.get("data", {}).get("entries") or []:
        if not entry:
            continue
        asm = {}
        for item in entry.get("assemblies") or []:
            if str(item.get("rcsb_id", "")).endswith("-1"):
                asm = item.get("rcsb_assembly_info") or {}
        ents = []
        for ent in (entry.get("polymer_entities") or [])[:4]:
            desc = ((ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "")[:36]
            length = (ent.get("entity_poly") or {}).get("rcsb_sample_sequence_length")
            org = ((ent.get("rcsb_entity_source_organism") or [{}])[0] or {}).get("ncbi_scientific_name")
            ents.append(f"L{length} {desc} | {org}")
        rel = ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
        res = (entry.get("rcsb_entry_info") or {}).get("resolution_combined")
        title = ((entry.get("struct") or {}).get("title") or "")[:100]
        print(f"  {entry['rcsb_id']} {rel} {res} e{asm.get('polymer_entity_count')}/i{asm.get('polymer_entity_instance_count')} {title}")
        for bit in ents:
            print("   ", bit)


def main():
    for text in TERMS:
        ids = search(text)
        print(f"\n## {text} {ids}", flush=True)
        try:
            brief(ids)
        except Exception as exc:  # noqa: BLE001
            print(" brief", exc, flush=True)
        time.sleep(0.3)


if __name__ == "__main__":
    main()
