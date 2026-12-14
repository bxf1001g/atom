"""Verify identity and host-receptor status for lead apo oligomers."""

from __future__ import annotations

import json
import time
import urllib.request

from Bio.Align import PairwiseAligner

LEADS = ["7ZM5", "9QD1", "8PAG", "8PAE", "43HQ", "8X5O", "9WP8", "9ZT8", "8VQ9", "8YDL", "9I8Q", "8YE3", "9QD0"]
EXCLUDED = {
    "2J2J", "2J1K", "1KKE", "3EOY", "3LQ6", "6C6Q", "5I2S", "5OYL",
    "2X9M", "2VSK", "4XC5", "4ODB", "2ED6",
}
ANTIBODY = ("fab", "antibody", "nanobody", "immunoglobulin", "scfv", "vhh", "heavy chain", "light chain")


def request(url: str, body: dict | None = None, retries: int = 5):
    data = None if body is None else json.dumps(body).encode()
    headers = {"User-Agent": "atom-v4/0.1"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=60) as resp:
                raw = resp.read().decode()
            if not raw.strip():
                raise RuntimeError("empty body")
            return json.loads(raw)
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(2.0 * (i + 1))
    raise RuntimeError(f"{type(last).__name__}: {last}")


def aligner() -> PairwiseAligner:
    tool = PairwiseAligner()
    tool.mode = "global"
    tool.match_score = 1
    tool.mismatch_score = -1
    tool.open_gap_score = -2
    tool.extend_gap_score = -0.5
    return tool


def identity(a: str, b: str, tool: PairwiseAligner) -> tuple[float, float, float, int]:
    if not a or not b:
        return 0.0, 0.0, 0.0, 0
    aln = tool.align(a, b)[0]
    identical = compared = 0
    for i, j in aln.indices.T:
        if i < 0 or j < 0:
            continue
        compared += 1
        if a[int(i)] == b[int(j)]:
            identical += 1
    ident = identical / compared if compared else 0.0
    return ident, identical / len(a), identical / len(b), identical


def entry_pack(pdb: str) -> dict:
    entry = request(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}")
    asm = request(f"https://data.rcsb.org/rest/v1/core/assembly/{pdb}/1")
    info = asm.get("rcsb_assembly_info") or {}
    entities = []
    for eid in (entry.get("rcsb_entry_container_identifiers") or {}).get("polymer_entity_ids", []):
        ent = request(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{eid}")
        poly = ent.get("entity_poly") or {}
        src = ((ent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name")
        desc = (ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or ""
        entities.append({
            "entity_id": str(eid),
            "description": desc,
            "organism": src,
            "length": poly.get("rcsb_sample_sequence_length"),
            "sequence": (poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", ""),
        })
    return {
        "pdb": pdb,
        "title": (entry.get("struct") or {}).get("title"),
        "release": ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10],
        "method": ((entry.get("exptl") or [{}])[0]).get("method"),
        "resolution": (entry.get("rcsb_entry_info") or {}).get("resolution_combined"),
        "entities_n": info.get("polymer_entity_count"),
        "instances_n": info.get("polymer_entity_instance_count"),
        "entities": entities,
    }


def is_virus(name: str | None) -> bool:
    text = (name or "").lower()
    return any(tok in text for tok in ("virus", "phage", "viridae", "virales", "narmovirus", "paramyxovirus", "pestivirus"))


def is_antibody(desc: str) -> bool:
    text = desc.lower()
    return any(tok in text for tok in ANTIBODY)


def seq_hits(seq: str) -> list[str]:
    body = {
        "query": {"type": "terminal", "service": "sequence", "parameters": {
            "evalue_cutoff": 10.0, "identity_cutoff": 0.4, "sequence_type": "protein", "value": seq[:1200]}},
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 30}, "scoring_strategy": "sequence"},
    }
    out = request("https://search.rcsb.org/rcsbsearch/v2/query", body)
    found = []
    for hit in out.get("result_set", []):
        pdb = hit.get("identifier", "").split("_")[0].upper()
        if pdb and pdb not in found:
            found.append(pdb)
    return found


def main() -> None:
    tool = aligner()
    for pdb in LEADS:
        print("fetch", pdb, flush=True)
        try:
            pack = entry_pack(pdb)
        except Exception as exc:  # noqa: BLE001
            print("LEAD FAIL", pdb, exc, flush=True)
            continue
        viral = [e for e in pack["entities"] if e["sequence"]]
        if not viral:
            print("NOSEQ", pdb)
            continue
        src = viral[0]
        print(f"\n== {pdb} {pack['release']} {pack['resolution']} e{pack['entities_n']}/i{pack['instances_n']} L{src['length']} {src['description'][:50]}")
        print("  ", (pack["title"] or "")[:140])
        try:
            hits = seq_hits(src["sequence"])
        except Exception as exc:  # noqa: BLE001
            print("  SEQ FAIL", exc)
            continue
        print("  raw hits", len(hits))
        for hit in hits:
            if hit == pdb or hit in EXCLUDED:
                continue
            try:
                other = entry_pack(hit)
            except Exception as exc:  # noqa: BLE001
                print("  skip", hit, type(exc).__name__)
                continue
            best = None
            for ent in other["entities"]:
                ident, cov_a, cov_b, nident = identity(src["sequence"], ent["sequence"], tool)
                if best is None or ident > best[0]:
                    best = (ident, cov_a, cov_b, nident, ent)
            if best is None:
                continue
            ident, cov_a, cov_b, nident, ent = best
            if ident < 0.5 and cov_a < 0.5:
                continue
            hosts = [e for e in other["entities"] if not is_virus(e["organism"]) and (e["length"] or 0) >= 50 and not is_antibody(e["description"])]
            abs_ = [e["description"][:24] for e in other["entities"] if is_antibody(e["description"])]
            flag = "PAIR?" if ident >= 0.9 and cov_a >= 0.8 and cov_b >= 0.8 and hosts and not abs_ and (other["release"] >= "2023") else "no"
            res = other["resolution"]
            resv = res[0] if isinstance(res, list) and res else res
            print(
                f"  {flag} {hit} {other['release']} res {resv} id {ident:.3f} covA {cov_a:.2f} covB {cov_b:.2f} "
                f"L{ent['length']} {(ent['description'] or '')[:32]} hosts {len(hosts)} ab {len(abs_)}"
            )
            if flag == "PAIR?" or (ident >= 0.9 and cov_a >= 0.8):
                print("    ", (other["title"] or "")[:140])
                for host in hosts:
                    print("     host", host["description"][:40], host["organism"], "L", host["length"])


if __name__ == "__main__":
    main()
