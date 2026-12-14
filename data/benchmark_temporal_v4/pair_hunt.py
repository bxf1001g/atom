"""Find post-2022 homo-oligomer apo plus host-receptor complex pairs."""

from __future__ import annotations

import json
import time
import urllib.request

from Bio.Align import PairwiseAligner

EXCLUDED = {
    "2J2J", "2J1K", "1KKE", "3EOY", "3LQ6", "6C6Q", "5I2S", "5OYL",
    "2X9M", "2VSK", "4XC5", "4ODB", "2ED6",
}
EXTRA = [
    "9OW3", "9OW4", "9OW5", "9OW6", "8YZI", "8Z27", "9UEP", "9DAZ",
    "9JMF", "9JMG", "9JMH", "9JMI", "22DX", "9V2L", "9K9N", "43HQ",
    "26NN", "9DVD", "8VF1", "7ZM5", "9QD1", "8PAG", "8OFN", "9MV0",
    "9EA0", "9D4T", "8YBF", "7ZNY", "8K80", "8JR5",
]
TERMS = [
    "feline calicivirus",
    "fowl adenovirus fiber",
    "ephrin-B2",
    "aminopeptidase spike",
    "nectin-4",
    "transferrin receptor virus",
    "bat ACE2 spike",
    "hemagglutinin-esterase",
    "protruding domain capsid",
    "envelope glycoprotein dimer",
    "CD46 adenovirus",
    "JAM feline",
    "coxsackievirus adenovirus receptor fiber",
    "hedgehog coronavirus",
    "Norway rat pestivirus",
    "classical swine fever E2",
    "duck tembusu",
    "japanese encephalitis envelope",
    "west nile envelope dimer",
    "louping ill",
]
ANTIBODY = ("fab", "antibody", "nanobody", "immunoglobulin", "scfv", "vhh", "heavy chain", "light chain")
HUMAN_VIRUS = (
    "sars-cov-2", "severe acute respiratory syndrome coronavirus 2", "hiv",
    "human immunodeficiency", "influenza a virus", "hepatitis", "herpes simplex",
    "epstein-barr", "human respirovirus", "human respiratory syncytial",
    "human metapneumovirus", "yellow fever", "human alphaherpesvirus",
    "human gammaherpesvirus", "human parvovirus", "human adenovirus",
    "human coronavirus",
)


def request(url: str, body: dict | None = None, retries: int = 4):
    data = None if body is None else json.dumps(body).encode()
    headers = {"User-Agent": "atom-v4/0.1"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=45) as resp:
                raw = resp.read().decode()
            if not raw.strip():
                raise RuntimeError("empty")
            return json.loads(raw)
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.5 * (i + 1))
    raise RuntimeError(str(last))


def search_ids(text: str) -> list[str]:
    nodes = [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_accession_info.initial_release_date", "operator": "greater", "value": "2022-12-31"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 3.5}},
        {"type": "terminal", "service": "full_text", "parameters": {"value": text}},
    ]
    body = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
            "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 12}}}
    try:
        out = request("https://search.rcsb.org/rcsbsearch/v2/query", body)
    except Exception as exc:  # noqa: BLE001
        print("search fail", text, exc, flush=True)
        return []
    return [h["identifier"] for h in out.get("result_set", [])]


def graphql(ids: list[str]) -> list[dict]:
    rows = []
    for start in range(0, len(ids), 15):
        chunk = ids[start:start + 15]
        quoted = ", ".join(f'"{pdb}"' for pdb in chunk)
        query = """
        { entries(entry_ids: [%s]) {
            rcsb_id
            struct { title }
            rcsb_accession_info { initial_release_date }
            rcsb_entry_info { resolution_combined }
            polymer_entities {
              rcsb_polymer_entity { pdbx_description }
              entity_poly { rcsb_sample_sequence_length pdbx_seq_one_letter_code_can }
              rcsb_entity_source_organism { ncbi_scientific_name }
            }
            assemblies {
              rcsb_id
              rcsb_assembly_info { polymer_entity_count polymer_entity_instance_count }
            }
          } }
        """ % quoted
        payload = request("https://data.rcsb.org/graphql", {"query": query})
        if payload.get("errors"):
            print("gql error", str(payload["errors"])[:300], flush=True)
        for entry in payload.get("data", {}).get("entries") or []:
            if entry:
                rows.append(entry)
        time.sleep(0.3)
    return rows


def parse(entry: dict) -> dict:
    asm = {}
    for item in entry.get("assemblies") or []:
        if str(item.get("rcsb_id", "")).endswith("-1") or item.get("rcsb_id") in (1, "1"):
            asm = item.get("rcsb_assembly_info") or {}
            break
    if not asm and entry.get("assemblies"):
        asm = (entry["assemblies"][0] or {}).get("rcsb_assembly_info") or {}
    entities = []
    for ent in entry.get("polymer_entities") or []:
        poly = ent.get("entity_poly") or {}
        desc = (ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or ""
        org = ((ent.get("rcsb_entity_source_organism") or [{}])[0] or {}).get("ncbi_scientific_name")
        seq = (poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", "")
        entities.append({
            "description": desc,
            "organism": org,
            "length": poly.get("rcsb_sample_sequence_length") or len(seq),
            "sequence": seq,
        })
    res = (entry.get("rcsb_entry_info") or {}).get("resolution_combined")
    resv = res[0] if isinstance(res, list) and res else res
    return {
        "pdb": entry.get("rcsb_id"),
        "title": (entry.get("struct") or {}).get("title") or "",
        "release": ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10],
        "resolution": resv,
        "entities_n": asm.get("polymer_entity_count"),
        "instances_n": asm.get("polymer_entity_instance_count"),
        "entities": entities,
    }


def is_virus(name: str | None) -> bool:
    text = (name or "").lower()
    return any(tok in text for tok in ("virus", "phage", "viridae", "coronavirus", "pestivirus", "adenovirus", "paramyxovirus", "narmovirus", "henipavirus", "morbillivirus", "calicivirus", "rotavirus", "flavivirus"))


def is_antibody(desc: str) -> bool:
    text = (desc or "").lower()
    return any(tok in text for tok in ANTIBODY)


def human_virus(name: str | None) -> bool:
    text = (name or "").lower()
    return any(tok in text for tok in HUMAN_VIRUS)


def aligner() -> PairwiseAligner:
    tool = PairwiseAligner()
    tool.mode = "global"
    tool.match_score = 1
    tool.mismatch_score = -1
    tool.open_gap_score = -2
    tool.extend_gap_score = -0.5
    return tool


def stats(a: str, b: str, tool: PairwiseAligner):
    if not a or not b:
        return 0.0, 0.0, 0.0
    aln = tool.align(a, b)[0]
    identical = compared = 0
    for i, j in aln.indices.T:
        if i < 0 or j < 0:
            continue
        compared += 1
        if a[int(i)] == b[int(j)]:
            identical += 1
    if not compared:
        return 0.0, 0.0, 0.0
    return identical / compared, identical / len(a), identical / len(b)


def seq_hits(seq: str) -> list[str]:
    body = {
        "query": {"type": "terminal", "service": "sequence", "parameters": {
            "evalue_cutoff": 1.0, "identity_cutoff": 0.9, "sequence_type": "protein", "value": seq}},
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 20}, "scoring_strategy": "sequence"},
    }
    out = request("https://search.rcsb.org/rcsbsearch/v2/query", body)
    found = []
    for hit in out.get("result_set", []):
        pdb = hit.get("identifier", "").split("_")[0].upper()
        if pdb and pdb not in found:
            found.append(pdb)
    return found


def main() -> None:
    ids = list(EXTRA)
    for text in TERMS:
        found = search_ids(text)
        print(f"q {text} {len(found)}", flush=True)
        for pdb in found:
            if pdb not in ids:
                ids.append(pdb)
        time.sleep(0.4)
    print("brief", len(ids), flush=True)
    packs = [parse(entry) for entry in graphql(ids)]
    by_id = {row["pdb"]: row for row in packs}
    tool = aligner()
    complexes = []
    apos = []
    for row in packs:
        if row["pdb"] in EXCLUDED:
            continue
        if not row["release"] or row["release"] < "2023":
            continue
        if row["resolution"] is None or row["resolution"] > 3.5:
            continue
        viral = [e for e in row["entities"] if is_virus(e["organism"]) and e["sequence"]]
        hosts = [e for e in row["entities"] if e["sequence"] and not is_virus(e["organism"]) and (e["length"] or 0) >= 50 and not is_antibody(e["description"])]
        antibodies = [e for e in row["entities"] if is_antibody(e["description"])]
        viral_ok = [e for e in viral if 120 <= (e["length"] or 0) <= 900 and not human_virus(e["organism"])]
        homo = (
            row["entities_n"] == 1
            and (row["instances_n"] or 0) >= 2
            and (row["instances_n"] or 0) <= 4
            and viral_ok
            and not antibodies
            and not hosts
        )
        if homo:
            apos.append(row)
        if viral_ok and hosts and not antibodies:
            complexes.append(row)
    print(f"apos {len(apos)} complexes {len(complexes)}", flush=True)
    for row in apos:
        ent = [e for e in row["entities"] if is_virus(e["organism"])][0]
        print(f"APO {row['pdb']} {row['release']} {row['resolution']} i{row['instances_n']} L{ent['length']} {ent['organism']} | {row['title'][:100]}", flush=True)
    for row in complexes:
        ent = [e for e in row["entities"] if is_virus(e["organism"]) and 120 <= (e["length"] or 0) <= 900][0]
        host = [e for e in row["entities"] if not is_virus(e["organism"]) and not is_antibody(e["description"])][0]
        print(f"CX {row['pdb']} {row['release']} {row['resolution']} L{ent['length']} {ent['organism']} + L{host['length']} {host['description'][:32]} | {row['title'][:90]}", flush=True)
    print("--- matching ---", flush=True)
    for row in complexes:
        ent = [e for e in row["entities"] if is_virus(e["organism"]) and 120 <= (e["length"] or 0) <= 900 and not human_virus(e["organism"])][0]
        try:
            hits = seq_hits(ent["sequence"])
        except Exception as exc:  # noqa: BLE001
            print("seq fail", row["pdb"], exc, flush=True)
            continue
        missing = [pdb for pdb in hits if pdb not in by_id]
        if missing:
            for extra in graphql(missing):
                parsed = parse(extra)
                by_id[parsed["pdb"]] = parsed
        for hit in hits:
            if hit == row["pdb"] or hit in EXCLUDED:
                continue
            other = by_id.get(hit)
            if not other:
                continue
            best = (0.0, 0.0, 0.0, None)
            for cand in other["entities"]:
                ident, cov_a, cov_b = stats(ent["sequence"], cand["sequence"], tool)
                if ident > best[0]:
                    best = (ident, cov_a, cov_b, cand)
            ident, cov_a, cov_b, cand = best
            if ident < 0.9 or cov_a < 0.8 or cov_b < 0.8:
                continue
            homo = other["entities_n"] == 1 and (other["instances_n"] or 0) >= 2 and other["release"] >= "2023" and (other["resolution"] or 99) <= 3.5
            print(
                f"MATCH {row['pdb']} -> {hit} id {ident:.3f} covA {cov_a:.2f} covB {cov_b:.2f} "
                f"homo {homo} {other['release']} res {other['resolution']} e{other['entities_n']}/i{other['instances_n']} "
                f"{(other['title'] or '')[:90]}",
                flush=True,
            )


if __name__ == "__main__":
    main()
