"""Metadata-only search for post-2022 viral homo-oligomer / receptor pairs.

Does not download coordinates and does not compute contact distances.
"""

from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "data" / "benchmark_temporal_v4" / "rcsb_cache.json"
OUT = ROOT / "reports" / "benchmark_v4_testb" / "_pair_shortlist.json"
EXCLUDED = {
    "2J2J", "2J1K", "1KKE", "3EOY", "3LQ6", "6C6Q", "5I2S", "5OYL",
    "2X9M", "2VSK", "4XC5", "4ODB", "2ED6",
}
ANTIBODY = (
    "fab", "antibody", "nanobody", "immunoglobulin", "scfv", "vhh",
    "heavy chain", "light chain", "igg",
)


def load_cache() -> dict:
    if CACHE.exists():
        return json.loads(CACHE.read_text(encoding="utf-8"))
    return {}


def save_cache(cache: dict) -> None:
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(cache), encoding="utf-8")


def get(url: str, cache: dict, retries: int = 4) -> dict:
    if url in cache:
        return cache[url]
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "atom-v4/0.1"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
            cache[url] = payload
            return payload
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.5 * (i + 1))
    raise RuntimeError(f"{url} {type(last).__name__}: {last}")


def post(url: str, body: dict, cache: dict, retries: int = 4) -> dict:
    key = url + " " + json.dumps(body, sort_keys=True)
    if key in cache:
        return cache[key]
    data = json.dumps(body).encode()
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(
                url, data=data, headers={"Content-Type": "application/json", "User-Agent": "atom-v4/0.1"}
            )
            with urllib.request.urlopen(req, timeout=90) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
            cache[key] = payload
            return payload
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.5 * (i + 1))
    raise RuntimeError(f"POST {type(last).__name__}: {last}")


def search_ids(text: str, cache: dict, rows: int = 25) -> list[str]:
    nodes = [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_accession_info.initial_release_date", "operator": "greater", "value": "2022-12-31"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 3.5}},
        {"type": "terminal", "service": "full_text", "parameters": {"value": text}},
    ]
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
         "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": rows}}}
    out = post("https://search.rcsb.org/rcsbsearch/v2/query", q, cache)
    return [h["identifier"] for h in out.get("result_set", [])]


def entry_brief(pdb: str, cache: dict) -> dict:
    entry = get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", cache)
    info = entry.get("rcsb_entry_info", {})
    rel = (entry.get("rcsb_accession_info") or {}).get("initial_release_date")
    try:
        assembly = get(f"https://data.rcsb.org/rest/v1/core/assembly/{pdb}/1", cache)
        ainfo = assembly.get("rcsb_assembly_info", {})
    except Exception as exc:  # noqa: BLE001
        ainfo = {"error": str(exc)}
    entities = []
    for eid in entry.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", []):
        ent = get(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{eid}", cache)
        poly = ent.get("entity_poly") or {}
        src = (ent.get("rcsb_entity_source_organism") or [{}])[0]
        desc = (ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or ""
        seq = poly.get("pdbx_seq_one_letter_code_can") or ""
        entities.append({
            "entity_id": str(eid),
            "description": desc,
            "length": poly.get("rcsb_sample_sequence_length"),
            "organism": src.get("ncbi_scientific_name"),
            "taxonomy_id": src.get("ncbi_taxonomy_id"),
            "sequence": seq.replace("\n", ""),
        })
    return {
        "pdb": pdb,
        "title": (entry.get("struct") or {}).get("title"),
        "release": rel,
        "method": (entry.get("exptl") or [{}])[0].get("method") if entry.get("exptl") else None,
        "resolution": info.get("resolution_combined"),
        "polymer_entity_count": ainfo.get("polymer_entity_count"),
        "polymer_entity_instance_count": ainfo.get("polymer_entity_instance_count"),
        "oligomeric_details": ainfo.get("oligomeric_details"),
        "entities": entities,
    }


def is_virus(name: str | None) -> bool:
    text = (name or "").lower()
    return any(tok in text for tok in ("virus", "phage", "viridae", "virales"))


def is_antibody(desc: str | None) -> bool:
    text = (desc or "").lower()
    return any(tok in text for tok in ANTIBODY)


def sequence_hits(seq: str, cache: dict) -> list[str]:
    if not seq or len(seq) < 30:
        return []
    body = {
        "query": {"type": "terminal", "service": "sequence", "parameters": {
            "evalue_cutoff": 1.0, "identity_cutoff": 0.9, "sequence_type": "protein", "value": seq}},
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 25}, "scoring_strategy": "sequence"},
    }
    out = post("https://search.rcsb.org/rcsbsearch/v2/query", body, cache)
    pdbs = []
    for hit in out.get("result_set", []):
        ident = hit.get("identifier", "")
        pdb = ident.split("_")[0].upper()
        if pdb and pdb not in pdbs:
            pdbs.append(pdb)
    return pdbs


def main() -> None:
    cache = load_cache()
    queries = [
        "attachment glycoprotein",
        "hemagglutinin virus",
        "envelope glycoprotein E2",
        "spike glycoprotein trimer",
        "fiber knob",
        "ephrin virus",
        "SLAM virus",
        "nectin virus",
        "CD46 virus",
        "aminopeptidase spike",
        "DPP4 spike",
        "JAM-A virus",
        "coxsackievirus adenovirus receptor",
        "protruding domain",
        "Langya",
        "Hendra glycoprotein",
        "Nipah glycoprotein",
        "canine distemper hemagglutinin",
        "peste des petits ruminants",
        "porcine deltacoronavirus spike",
    ]
    ids: list[str] = []
    query_hits = {}
    for text in queries:
        try:
            found = search_ids(text, cache, rows=20)
        except Exception as exc:  # noqa: BLE001
            found = [f"ERROR {type(exc).__name__}"]
        query_hits[text] = found
        for pdb in found:
            if len(pdb) == 4 and pdb not in ids:
                ids.append(pdb)
        save_cache(cache)
        print(text, len(found), flush=True)
    briefs = {}
    for i, pdb in enumerate(ids):
        try:
            briefs[pdb] = entry_brief(pdb, cache)
        except Exception as exc:  # noqa: BLE001
            briefs[pdb] = {"pdb": pdb, "error": f"{type(exc).__name__}: {exc}"}
        if i % 10 == 0:
            save_cache(cache)
            print(f"brief {i}/{len(ids)} {pdb}", flush=True)
    save_cache(cache)
    homomers = []
    for pdb, brief in briefs.items():
        if brief.get("error"):
            continue
        if pdb in EXCLUDED:
            continue
        inst = brief.get("polymer_entity_instance_count") or 0
        entn = brief.get("polymer_entity_count") or 0
        entities = brief["entities"]
        viral = [e for e in entities if is_virus(e.get("organism")) and 120 <= (e.get("length") or 0) <= 900]
        if entn == 1 and inst >= 2 and viral and not any(is_antibody(e.get("description")) for e in entities):
            homomers.append(pdb)
    print("homomers", len(homomers), " ".join(homomers), flush=True)
    pairs = []
    for pdb in homomers:
        brief = briefs[pdb]
        viral = [e for e in brief["entities"] if is_virus(e.get("organism"))][0]
        try:
            hits = sequence_hits(viral["sequence"], cache)
        except Exception as exc:  # noqa: BLE001
            hits = []
            print("seq fail", pdb, type(exc).__name__, flush=True)
        for hit in hits:
            if hit == pdb or hit in EXCLUDED:
                continue
            if hit not in briefs:
                try:
                    briefs[hit] = entry_brief(hit, cache)
                except Exception as exc:  # noqa: BLE001
                    briefs[hit] = {"pdb": hit, "error": str(exc)}
            other = briefs[hit]
            if other.get("error"):
                continue
            rel = other.get("release") or ""
            res = other.get("resolution") or [99]
            resv = res[0] if isinstance(res, list) and res else 99
            if rel < "2023" or (resv or 99) > 3.5:
                continue
            hosts = []
            viruses = []
            antibodies = []
            for ent in other["entities"]:
                if is_antibody(ent.get("description")):
                    antibodies.append(ent["description"])
                elif is_virus(ent.get("organism")):
                    viruses.append(ent)
                elif (ent.get("length") or 0) >= 50:
                    hosts.append({"description": ent["description"], "organism": ent["organism"], "length": ent["length"], "entity_id": ent["entity_id"]})
            if hosts and viruses and not antibodies:
                pairs.append({
                    "apo": pdb,
                    "complex": hit,
                    "apo_title": brief.get("title"),
                    "complex_title": other.get("title"),
                    "apo_release": brief.get("release"),
                    "complex_release": rel,
                    "apo_resolution": brief.get("resolution"),
                    "complex_resolution": other.get("resolution"),
                    "apo_instances": brief.get("polymer_entity_instance_count"),
                    "apo_organism": viral.get("organism"),
                    "apo_desc": viral.get("description"),
                    "apo_length": viral.get("length"),
                    "hosts": hosts,
                    "complex_viral": [{"description": v["description"], "organism": v["organism"], "length": v["length"], "entity_id": v["entity_id"]} for v in viruses],
                })
        save_cache(cache)
        print("searched", pdb, "pairs", len(pairs), flush=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({"queries": query_hits, "homomers": homomers, "pairs": pairs}, indent=2), encoding="utf-8")
    print("WROTE", OUT, "pairs", len(pairs))


if __name__ == "__main__":
    main()
