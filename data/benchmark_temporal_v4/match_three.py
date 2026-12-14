"""Sequence-match a few real receptor complexes to unbound oligomers."""

from __future__ import annotations

import json
import time
import urllib.request

from Bio.Align import PairwiseAligner

# pdb, entity id of the viral polymer (1-based as stored by RCSB)
SEEDS = [
    ("8QK3", None),
    ("9W78", None),
    ("9OW4", None),
    ("8YZI", None),
    ("43HQ", None),
    ("26NN", None),
    ("9UEP", None),
    ("8Z27", None),
]


def request(url, body=None):
    data = None if body is None else json.dumps(body).encode()
    headers = {"User-Agent": "atom-v4/0.1"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    last = None
    for i in range(5):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=40) as resp:
                raw = resp.read().decode()
            if not raw.strip():
                raise RuntimeError("empty")
            return json.loads(raw)
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.5 * (i + 1))
    raise RuntimeError(str(last))


def entities(pdb):
    entry = request(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}")
    out = []
    for eid in entry["rcsb_entry_container_identifiers"]["polymer_entity_ids"]:
        ent = request(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{eid}")
        poly = ent.get("entity_poly") or {}
        src = ((ent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name") or ""
        desc = (ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or ""
        seq = (poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", "")
        out.append({"id": str(eid), "desc": desc, "org": src, "seq": seq, "length": len(seq)})
    return out


def viral_entity(rows):
    for row in rows:
        org = row["org"].lower()
        if any(tok in org for tok in ("virus", "adenovirus", "coronavirus", "sarbecovirus", "pestivirus", "calicivirus")):
            if 100 <= row["length"] <= 900:
                return row
    return None


def hits(seq):
    body = {
        "query": {"type": "terminal", "service": "sequence", "parameters": {
            "evalue_cutoff": 0.1, "identity_cutoff": 0.9, "sequence_type": "protein", "value": seq}},
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 15}, "scoring_strategy": "sequence"},
    }
    out = request("https://search.rcsb.org/rcsbsearch/v2/query", body)
    found = []
    for hit in out.get("result_set", []):
        pdb = hit["identifier"].split("_")[0].upper()
        if pdb not in found:
            found.append(pdb)
    return found


def assembly(pdb):
    asm = request(f"https://data.rcsb.org/rest/v1/core/assembly/{pdb}/1")
    info = asm.get("rcsb_assembly_info") or {}
    entry = request(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}")
    rel = ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
    res = (entry.get("rcsb_entry_info") or {}).get("resolution_combined")
    title = ((entry.get("struct") or {}).get("title") or "")[:110]
    return rel, res, info.get("polymer_entity_count"), info.get("polymer_entity_instance_count"), title


def align(a, b):
    tool = PairwiseAligner()
    tool.mode = "global"
    tool.match_score = 1
    tool.mismatch_score = -1
    tool.open_gap_score = -2
    tool.extend_gap_score = -0.5
    aln = tool.align(a, b)[0]
    identical = compared = 0
    for i, j in aln.indices.T:
        if i < 0 or j < 0:
            continue
        compared += 1
        if a[int(i)] == b[int(j)]:
            identical += 1
    if not compared:
        return 0, 0, 0
    return identical / compared, identical / len(a), identical / len(b)


def main():
    for pdb, _eid in SEEDS:
        print(f"\n== {pdb}", flush=True)
        try:
            rows = entities(pdb)
            src = viral_entity(rows)
        except Exception as exc:  # noqa: BLE001
            print(" entity fail", exc, flush=True)
            continue
        if not src:
            print(" no viral entity in range", flush=True)
            continue
        print(f" viral L{src['length']} {src['desc'][:40]} | {src['org']}", flush=True)
        try:
            found = hits(src["seq"])
        except Exception as exc:  # noqa: BLE001
            print(" search fail", exc, flush=True)
            continue
        print(" hits", found, flush=True)
        for hit in found:
            if hit == pdb:
                continue
            try:
                other_rows = entities(hit)
                rel, res, entn, inst, title = assembly(hit)
            except Exception as exc:  # noqa: BLE001
                print(" ", hit, "fail", type(exc).__name__, flush=True)
                continue
            best = (0, 0, 0, None)
            for row in other_rows:
                ident, cova, covb = align(src["seq"], row["seq"])
                if ident > best[0]:
                    best = (ident, cova, covb, row)
            ident, cova, covb, row = best
            if ident < 0.85:
                continue
            homo = entn == 1 and inst and inst >= 2
            print(
                f"  {hit} {rel} {res} e{entn}/i{inst} homo {homo} id {ident:.3f} cov {cova:.2f}/{covb:.2f} {title}",
                flush=True,
            )


if __name__ == "__main__":
    main()
