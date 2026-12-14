"""Verify RCSB assembly, stoichiometry, and modeled coverage metadata for v4.1 shortlist (no coordinates/contacts)."""

from __future__ import annotations

import json
import time
import urllib.request

PAIRS = [
    ("4ILD", "26NN"),
    ("5LDS", "7VPP"),
    ("6VX6", "8ECY"),
    ("9JQS", "9KAG"),
    ("8WFO", "8WK1"),
    ("9J60", "9J6X"),
]


def req_json(url: str, body: dict | None = None) -> dict:
    data = None if body is None else json.dumps(body).encode("utf-8")
    headers = {"User-Agent": "atom-v4.1-benchmark/0.1"}
    if body is not None:
        headers["Content-Type"] = "application/json"
    for i in range(4):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=45) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception:  # noqa: BLE001
            time.sleep(1.0 * (i + 1))
    raise RuntimeError(f"failed {url}")


def main():
    ids = [p for pair in PAIRS for p in pair]
    query = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        struct { title }
        exptl { method }
        rcsb_accession_info { deposit_date initial_release_date }
        rcsb_entry_info {
          resolution_combined
          polymer_entity_count
          polymer_entity_count_protein
          deposited_polymer_monomer_count
          deposited_modeled_polymer_monomer_count
        }
        assemblies {
          rcsb_id
          pdbx_struct_assembly { details oligomeric_details oligomeric_count }
          pdbx_struct_assembly_gen { asym_id_list oper_expression }
          rcsb_assembly_info {
            polymer_entity_count
            polymer_entity_instance_count
            modeled_polymer_monomer_count
          }
          rcsb_struct_symmetry {
            kind oligomeric_state stoichiometry symbol
          }
        }
        polymer_entities {
          rcsb_id
          rcsb_polymer_entity { pdbx_description }
          rcsb_polymer_entity_container_identifiers { entity_id auth_asym_ids asym_ids uniprot_ids }
          entity_poly {
            type
            pdbx_seq_one_letter_code_can
            rcsb_sample_sequence_length
          }
          rcsb_entity_source_organism { ncbi_scientific_name }
        }
      }
    }
    """
    res = req_json("https://data.rcsb.org/graphql", {"query": query, "variables": {"ids": ids}})
    by_id = {e["rcsb_id"]: e for e in res["data"]["entries"]}

    for apo, cpx in PAIRS:
        print(f"\n=== PAIR {apo} -> {cpx} ===", flush=True)
        for role, pid in (("APO", apo), ("CPX", cpx)):
            e = by_id[pid]
            ba1 = [a for a in e["assemblies"] if a["rcsb_id"].endswith("-1")][0]
            print(
                f"  {role} {pid}: dep={e['rcsb_accession_info']['deposit_date'][:10]} "
                f"rel={e['rcsb_accession_info']['initial_release_date'][:10]} "
                f"res={e['rcsb_entry_info']['resolution_combined']} "
                f"method={e['exptl'][0]['method']}",
                flush=True,
            )
            print(f"    title: {e['struct']['title']}", flush=True)
            print(f"    ba1: {ba1['pdbx_struct_assembly']} gen={ba1['pdbx_struct_assembly_gen']}", flush=True)
            print(f"    sym: {ba1['rcsb_struct_symmetry']}", flush=True)
            for ent in e["polymer_entities"]:
                cid = ent["rcsb_polymer_entity_container_identifiers"]
                seq = (ent["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "")
                org = ((ent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name")
                print(
                    f"    ent {cid['entity_id']}: L={len(seq)} auth={cid['auth_asym_ids']} "
                    f"asym={cid['asym_ids']} uniprot={cid['uniprot_ids']} | "
                    f"{ent['rcsb_polymer_entity']['pdbx_description']} | {org}",
                    flush=True,
                )
        # Check PDBe polymer_coverage for apo
        try:
            cov = req_json(f"https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage/{apo.lower()}")
            mols = cov[apo.lower()]["molecules"]
            for m in mols:
                for ch in m["chains"][:4]:
                    obs = ch["observed"]
                    n_obs = sum(r["end"]["residue_number"] - r["start"]["residue_number"] + 1 for r in obs)
                    spans = [(r["start"]["residue_number"], r["end"]["residue_number"]) for r in obs]
                    print(f"    PDBe {apo} chain {ch['chain_id']}: obs={n_obs} spans={spans}", flush=True)
        except Exception as exc:  # noqa: BLE001
            print(f"    PDBe coverage unavailable for {apo}: {exc}", flush=True)


if __name__ == "__main__":
    main()
