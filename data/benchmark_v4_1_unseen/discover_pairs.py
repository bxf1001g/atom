"""Discover and verify unseen homo-oligomer + post-2021-09-07 hetero-complex pairs via RCSB API."""

from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

from Bio.Align import PairwiseAligner

EXCLUDED = {
    "2J2J", "2J1K", "1KKE", "3EOY", "3LQ6", "6C6Q",
    "5I2S", "5OYL", "2X9M", "2VSK", "4XC5", "4ODB", "2ED6",
}

ANTIBODY_WORDS = (
    "antibody", "fab", "nanobody", "vhh", "scfv", "immunoglobulin",
    "heavy chain", "light chain", "camelid", "sybody", "monobody",
    "darpin", "affibody", "minibinder", "designed binder", "de novo",
    "f(ab)", "fv ", "ig gamma", "igg", "igm", "iga", "bcr", "tcr",
    "t-cell receptor", "antigen-binding", "single-domain", "single domain",
)

DANGEROUS_WORDS = (
    "ebola", "marburg", "lassa", "nipah", "hendra", "variola", "monkeypox",
    "smallpox", "sars-cov", "mers-cov", "anthracis", "botulinum", "pestis",
    "tularensis", "ricin", "foot-and-mouth", "african swine fever", "rinderpest",
    "h5n1", "avian influenza", "influenza a virus", "hiv-1", "hiv-2",
)


def req_json(url: str, body: dict | None = None) -> dict:
    data = None if body is None else json.dumps(body).encode("utf-8")
    headers = {"User-Agent": "atom-v4.1-benchmark/0.1"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    last = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=45) as resp:
                raw = resp.read().decode("utf-8")
            if not raw.strip():
                raise RuntimeError("empty response")
            return json.loads(raw)
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.0 * (i + 1))
    raise RuntimeError(f"RCSB failed for {url}: {last}")


def graphql_entries(pdb_ids: list[str]) -> list[dict]:
    if not pdb_ids:
        return []
    query = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        struct { title }
        exptl { method }
        rcsb_accession_info {
          deposit_date
          initial_release_date
        }
        rcsb_entry_info {
          resolution_combined
          polymer_entity_count
          polymer_entity_count_protein
          deposited_polymer_monomer_count
          deposited_modeled_polymer_monomer_count
        }
        assemblies {
          rcsb_id
          rcsb_assembly_info {
            polymer_entity_count
            polymer_entity_count_protein
            polymer_entity_instance_count
            polymer_entity_instance_count_protein
            modeled_polymer_monomer_count
          }
          rcsb_struct_symmetry {
            kind
            oligomeric_state
            stoichiometry
            symbol
          }
        }
        polymer_entities {
          rcsb_id
          rcsb_polymer_entity { pdbx_description }
          rcsb_polymer_entity_container_identifiers {
            entity_id
            auth_asym_ids
            uniprot_ids
          }
          entity_poly {
            type
            pdbx_seq_one_letter_code_can
            rcsb_sample_sequence_length
          }
          rcsb_entity_source_organism {
            ncbi_scientific_name
            ncbi_taxonomy_id
          }
        }
      }
    }
    """
    out = []
    for i in range(0, len(pdb_ids), 25):
        chunk = pdb_ids[i : i + 25]
        res = req_json("https://data.rcsb.org/graphql", {"query": query, "variables": {"ids": chunk}})
        out.extend(res.get("data", {}).get("entries") or [])
        time.sleep(0.3)
    return out


def align_pair(a: str, b: str) -> tuple[float, float, float]:
    tool = PairwiseAligner()
    tool.mode = "global"
    tool.match_score = 1.0
    tool.mismatch_score = -1.0
    tool.open_gap_score = -2.0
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
        return 0.0, 0.0, 0.0
    return identical / compared, compared / len(a), compared / len(b)


def search_binary_complexes(organism: str | None = None, text: str | None = None, rows: int = 35) -> list[str]:
    nodes = [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_accession_info.deposit_date", "operator": "greater", "value": "2021-09-07"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 3.6}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.polymer_entity_count_protein", "operator": "equals", "value": 2}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.polymer_entity_count_nucleic_acid", "operator": "equals", "value": 0}},
    ]
    if organism:
        nodes.append({"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entity_source_organism.ncbi_scientific_name", "operator": "exact_match", "value": organism}})
    if text:
        nodes.append({"type": "terminal", "service": "full_text", "parameters": {"value": text}})
    body = {
        "query": {"type": "group", "logical_operator": "and", "nodes": nodes},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": rows}},
    }
    try:
        res = req_json("https://search.rcsb.org/rcsbsearch/v2/query", body)
        return [h["identifier"].upper() for h in res.get("result_set", [])]
    except Exception as exc:  # noqa: BLE001
        print(f"search failed ({organism}, {text}): {exc}", flush=True)
        return []


def search_seq_hits(seq: str, rows: int = 15) -> list[str]:
    body = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "evalue_cutoff": 0.01,
                "identity_cutoff": 0.90,
                "sequence_type": "protein",
                "value": seq,
            },
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": rows}, "scoring_strategy": "sequence"},
    }
    try:
        res = req_json("https://search.rcsb.org/rcsbsearch/v2/query", body)
        return [h["identifier"].upper() for h in res.get("result_set", [])]
    except Exception as exc:  # noqa: BLE001
        print(f"seq search failed: {exc}", flush=True)
        return []


def get_ba1(entry: dict) -> dict | None:
    for asm in entry.get("assemblies") or []:
        if str(asm.get("rcsb_id", "")).endswith("-1"):
            return asm
    return (entry.get("assemblies") or [None])[0]


def has_banned(text: str) -> bool:
    low = text.lower()
    return any(w in low for w in ANTIBODY_WORDS) or any(w in low for w in DANGEROUS_WORDS)


def check_4ild_26nn():
    print("=== CHECKING PAIR #1: 4ILD / 26NN ===", flush=True)
    entries = {e["rcsb_id"]: e for e in graphql_entries(["4ILD", "26NN"])}
    for pid in ("4ILD", "26NN"):
        e = entries[pid]
        info = e["rcsb_entry_info"]
        acc = e["rcsb_accession_info"]
        ba1 = get_ba1(e)
        print(pid, "dep", acc["deposit_date"][:10], "rel", acc["initial_release_date"][:10],
              "res", info["resolution_combined"], "ba1", ba1["rcsb_assembly_info"],
              "sym", ba1.get("rcsb_struct_symmetry"), flush=True)
        for ent in e["polymer_entities"]:
            seq = (ent["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "")
            org = ((ent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name")
            print("  ent", ent["rcsb_polymer_entity_container_identifiers"]["entity_id"],
                  "L", len(seq), "chains", ent["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"],
                  "|", ent["rcsb_polymer_entity"]["pdbx_description"], "|", org, flush=True)
    s_apo = entries["4ILD"]["polymer_entities"][0]["entity_poly"]["pdbx_seq_one_letter_code_can"].replace("\n", "")
    s_cpx = None
    for ent in entries["26NN"]["polymer_entities"]:
        desc = (ent["rcsb_polymer_entity"]["pdbx_description"] or "").lower()
        if "e2" in desc or "envelope" in desc:
            s_cpx = ent["entity_poly"]["pdbx_seq_one_letter_code_can"].replace("\n", "")
    ident, cova, covb = align_pair(s_apo, s_cpx)
    print(f"4ILD vs 26NN alignment: id={ident:.4f}, cov_apo={cova:.4f}, cov_cpx={covb:.4f}", flush=True)


def main():
    check_4ild_26nn()

    queries = [
        ("Bos taurus", None),
        ("Sus scrofa", None),
        ("Gallus gallus", None),
        ("Oryza sativa", None),
        ("Oryza sativa Japonica Group", None),
        ("Zea mays", None),
        ("Glycine max", None),
        ("Arabidopsis thaliana", "homodimer complex"),
        ("Arabidopsis thaliana", "receptor complex"),
        ("Danio rerio", None),
        (None, "bovine receptor complex"),
        (None, "porcine receptor complex"),
        (None, "plant homodimer complex"),
    ]
    cpx_ids = []
    for org, txt in queries:
        hits = search_binary_complexes(org, txt, rows=30)
        print(f"Query ({org}, {txt}) -> {len(hits)} hits", flush=True)
        for h in hits:
            if h not in EXCLUDED and h not in cpx_ids:
                cpx_ids.append(h)
        time.sleep(0.3)

    print(f"Total unique candidate complexes: {len(cpx_ids)}", flush=True)
    entries = graphql_entries(cpx_ids)
    good_complexes = []
    for e in entries:
        pid = e["rcsb_id"]
        title = (e.get("struct") or {}).get("title") or ""
        if has_banned(title):
            continue
        acc = e.get("rcsb_accession_info") or {}
        dep = (acc.get("deposit_date") or "")[:10]
        if dep <= "2021-09-07":
            continue
        info = e.get("rcsb_entry_info") or {}
        res = info.get("resolution_combined")
        if not res or min(res) > 3.6:
            continue
        ba1 = get_ba1(e)
        if not ba1:
            continue
        binfo = ba1.get("rcsb_assembly_info") or {}
        if binfo.get("polymer_entity_count_protein") != 2:
            continue
        # Require at least one entity in BA1 to have >= 2 instances (or total protein instances >= 3)
        # so the target is actually oligomeric in the complex or check both entities!
        pents = [p for p in (e.get("polymer_entities") or []) if "polypeptide" in (p.get("entity_poly", {}).get("type") or "")]
        if len(pents) != 2:
            continue
        if any(has_banned((p.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "") for p in pents):
            continue
        if any(has_banned((((p.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name") or "")) for p in pents):
            continue
        lens = [len((p["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "")) for p in pents]
        # Require partner protein >= 50 aa (physiological protein partner, not a short peptide)
        if min(lens) < 50:
            continue
        if not any(100 <= L <= 1022 for L in lens):
            continue
        # Prioritize entries where BA1 has >= 3 protein chains (e.g. A2B1, A2B2, A3B3, A4B2)
        if (binfo.get("polymer_entity_instance_count_protein") or 0) < 3:
            continue
        good_complexes.append(e)

    print(f"Filtered physiological binary hetero-oligomeric complexes (inst>=3): {len(good_complexes)}", flush=True)
    candidates = []
    seen_families = set()
    for idx, e in enumerate(good_complexes):
        pid = e["rcsb_id"]
        pents = [p for p in e["polymer_entities"] if "polypeptide" in (p["entity_poly"]["type"] or "")]
        for ent in pents:
            seq = (ent["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "")
            if not (100 <= len(seq) <= 1022):
                continue
            uniprots = ent["rcsb_polymer_entity_container_identifiers"].get("uniprot_ids") or []
            fam_key = uniprots[0] if uniprots else seq[:40]
            if fam_key in seen_families:
                continue
            hits = [h for h in search_seq_hits(seq, rows=15) if h != pid and h not in EXCLUDED]
            if not hits:
                continue
            apo_entries = graphql_entries(hits)
            for ae in apo_entries:
                apid = ae["rcsb_id"]
                atitle = (ae.get("struct") or {}).get("title") or ""
                if has_banned(atitle):
                    continue
                ainfo = ae.get("rcsb_entry_info") or {}
                ares = ainfo.get("resolution_combined")
                if not ares or min(ares) > 3.6:
                    continue
                if ainfo.get("polymer_entity_count") != 1:
                    continue
                aba1 = get_ba1(ae)
                if not aba1:
                    continue
                abinfo = aba1.get("rcsb_assembly_info") or {}
                if abinfo.get("polymer_entity_count") != 1:
                    continue
                inst = abinfo.get("polymer_entity_instance_count") or 0
                if not (2 <= inst <= 6):
                    continue
                aent = ae["polymer_entities"][0]
                aseq = (aent["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "")
                if not (100 <= len(aseq) <= 1022):
                    continue
                # Check modeled monomer coverage at entry level
                dep_m = ainfo.get("deposited_polymer_monomer_count") or 0
                mod_m = ainfo.get("deposited_modeled_polymer_monomer_count") or 0
                mod_cov = mod_m / dep_m if dep_m else 0.0
                if mod_cov < 0.80:
                    continue
                ident, cova, covb = align_pair(aseq, seq)
                if ident >= 0.90 and cova >= 0.80 and covb >= 0.80:
                    other = [p for p in pents if p is not ent][0]
                    org_a = ((aent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name")
                    org_p = ((other.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name")
                    rec = {
                        "apo": apid,
                        "apo_dep": (ae["rcsb_accession_info"]["deposit_date"] or "")[:10],
                        "apo_rel": (ae["rcsb_accession_info"]["initial_release_date"] or "")[:10],
                        "apo_res": min(ares),
                        "apo_inst": inst,
                        "apo_len": len(aseq),
                        "apo_mod_cov": round(mod_cov, 4),
                        "apo_desc": aent["rcsb_polymer_entity"]["pdbx_description"],
                        "apo_org": org_a,
                        "apo_title": atitle,
                        "cpx": pid,
                        "cpx_dep": (e["rcsb_accession_info"]["deposit_date"] or "")[:10],
                        "cpx_rel": (e["rcsb_accession_info"]["initial_release_date"] or "")[:10],
                        "cpx_res": min(e["rcsb_entry_info"]["resolution_combined"]),
                        "cpx_inst": get_ba1(e)["rcsb_assembly_info"]["polymer_entity_instance_count_protein"],
                        "cpx_title": e["struct"]["title"],
                        "partner_desc": other["rcsb_polymer_entity"]["pdbx_description"],
                        "partner_len": len((other["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "")),
                        "partner_org": org_p,
                        "identity": round(ident, 4),
                        "cov_apo": round(cova, 4),
                        "cov_cpx": round(covb, 4),
                        "uniprot": uniprots,
                    }
                    candidates.append(rec)
                    seen_families.add(fam_key)
                    print(
                        f"FOUND {apid} (i{inst}, L{len(aseq)}, res {min(ares):.2f}, mod {mod_cov:.2f}, {org_a}) "
                        f"-> {pid} (dep {rec['cpx_dep']}, res {rec['cpx_res']:.2f}) | "
                        f"{rec['apo_desc'][:35]} + {rec['partner_desc'][:35]} | id {ident:.3f} cov {cova:.2f}/{covb:.2f}",
                        flush=True,
                    )
                    break
        if len(candidates) >= 12:
            break

    out = Path(__file__).parent / "candidates_v4_1.json"
    out.write_text(json.dumps(candidates, indent=2), encoding="utf-8")
    print(f"Saved {len(candidates)} candidate pairs to {out}", flush=True)


if __name__ == "__main__":
    main()
