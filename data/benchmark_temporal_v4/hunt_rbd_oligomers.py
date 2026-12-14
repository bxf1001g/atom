"""Find post-2022 homo-oligomeric viral RBDs and Lujo/arenavirus spikes."""

from __future__ import annotations

import json
import time
import urllib.request

TERMS = [
    "receptor-binding domain spike",
    "RBD apo trimer",
    "Lujo virus",
    "neuropilin arenavirus",
    "Lassa glycoprotein complex",
    "classical swine fever E2",
    "Machupo transferrin",
    "Junin transferrin receptor",
    "TMPRSS2 coronavirus",
    "fiber knob trimer",
    "sigma C avian reovirus",
    "porcine sapovirus protruding",
    "vesivirus protruding",
    "lagovirus protruding",
    "Cedar virus glycoprotein",
    "Ghana virus ephrin",
    "Sosuga glycoprotein",
    "porcine rubulavirus",
    "bovine coronavirus hemagglutinin-esterase",
    "murine coronavirus hemagglutinin-esterase",
]


def request(url: str, body: dict | None = None):
    data = None if body is None else json.dumps(body).encode()
    headers = {"User-Agent": "atom-v4/0.1"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    last = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=45) as resp:
                raw = resp.read().decode()
            if not raw.strip():
                raise RuntimeError("empty")
            return json.loads(raw)
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.2 * (i + 1))
    raise RuntimeError(str(last))


def search(text: str) -> list[str]:
    nodes = [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_accession_info.initial_release_date", "operator": "greater", "value": "2022-12-31"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 3.5}},
        {"type": "terminal", "service": "full_text", "parameters": {"value": text}},
    ]
    body = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
            "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 25}}}
    try:
        out = request("https://search.rcsb.org/rcsbsearch/v2/query", body)
    except Exception as exc:  # noqa: BLE001
        print("FAIL", text, exc, flush=True)
        return []
    return [h["identifier"] for h in out.get("result_set", [])]


def brief(ids: list[str]) -> None:
    for start in range(0, len(ids), 12):
        chunk = ids[start:start + 12]
        quoted = ", ".join(f'"{pdb}"' for pdb in chunk)
        query = """
        { entries(entry_ids: [%s]) {
            rcsb_id
            struct { title }
            rcsb_accession_info { initial_release_date }
            rcsb_entry_info { resolution_combined }
            polymer_entities {
              rcsb_polymer_entity { pdbx_description }
              entity_poly { rcsb_sample_sequence_length }
              rcsb_entity_source_organism { ncbi_scientific_name }
            }
            assemblies {
              rcsb_id
              rcsb_assembly_info { polymer_entity_count polymer_entity_instance_count }
            }
          } }
        """ % quoted
        payload = request("https://data.rcsb.org/graphql", {"query": query})
        for entry in payload.get("data", {}).get("entries") or []:
            if not entry:
                continue
            asm = {}
            for item in entry.get("assemblies") or []:
                rid = str(item.get("rcsb_id"))
                if rid.endswith("-1"):
                    asm = item.get("rcsb_assembly_info") or {}
            if not asm and entry.get("assemblies"):
                asm = entry["assemblies"][0].get("rcsb_assembly_info") or {}
            ents = []
            for ent in (entry.get("polymer_entities") or [])[:4]:
                desc = ((ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "")[:34]
                length = (ent.get("entity_poly") or {}).get("rcsb_sample_sequence_length")
                org = ((ent.get("rcsb_entity_source_organism") or [{}])[0] or {}).get("ncbi_scientific_name")
                ents.append(f"L{length} {desc} | {org}")
            rel = ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
            res = (entry.get("rcsb_entry_info") or {}).get("resolution_combined")
            title = ((entry.get("struct") or {}).get("title") or "")[:110]
            entn = asm.get("polymer_entity_count")
            inst = asm.get("polymer_entity_instance_count")
            flag = ""
            if entn == 1 and inst and 2 <= inst <= 4:
                flag = " HOMO"
            print(f"{entry['rcsb_id']} {rel} {res} e{entn}/i{inst}{flag} {title}")
            for bit in ents:
                print("   ", bit)
        time.sleep(0.2)


def main() -> None:
    seen = []
    for text in TERMS:
        ids = search(text)
        print(f"\n## {text} n={len(ids)}", flush=True)
        new = [pdb for pdb in ids if pdb not in seen]
        seen.extend(new)
        if new:
            try:
                brief(new)
            except Exception as exc:  # noqa: BLE001
                print("brief fail", exc, flush=True)


if __name__ == "__main__":
    main()
