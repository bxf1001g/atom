"""Fast RCSB keyword search plus GraphQL briefs. Metadata only."""

from __future__ import annotations

import json
import urllib.request

QUERIES = [
    "Nipah attachment glycoprotein",
    "Nipah ephrin",
    "pestivirus E2",
    "classical swine fever glycoprotein",
    "fowl adenovirus fiber",
    "infectious bursal disease VP2",
    "newcastle disease hemagglutinin",
    "bat influenza MHC",
    "hemagglutinin-esterase coronavirus",
    "sapovirus capsid",
    "feline calicivirus",
    "African swine fever CD2",
    "metapneumovirus fusion",
    "infectious salmon anemia",
    "betanodavirus capsid",
    "rotavirus VP8",
    "bluetongue VP2",
    "canine adenovirus fiber",
    "porcine adenovirus fiber",
    "bovine adenovirus fiber",
    "rinderpest hemagglutinin",
    "phocine distemper",
    "Sendai hemagglutinin",
    "parainfluenza HN",
    "murine coronavirus hemagglutinin",
    "porcine epidemic diarrhea spike",
    "transmissible gastroenteritis spike trimer",
    "infectious bronchitis spike",
    "snakehead rhabdovirus glycoprotein",
    "viral hemorrhagic septicemia glycoprotein",
    "spring viremia of carp",
    "tilapia lake virus",
    "yellow head virus",
    "nervous necrosis virus",
    "koi herpesvirus",
    "cyprinid herpesvirus",
    "equine arteritis glycoprotein",
    "bovine respiratory syncytial",
    "avian metapneumovirus",
    "Ghana virus glycoprotein",
    "Cedar virus glycoprotein",
    "Sosuga virus",
    "Mojiang virus",
    "porcine rubulavirus",
    "mumps hemagglutinin",
    "border disease virus E2",
    "Bungowannah",
    "atypical porcine pestivirus",
    "rodent protoparvovirus",
    "minute virus of mice",
    "canine parvovirus capsid",
    "feline panleukopenia",
    "Aleutian mink disease",
    "porcine parvovirus capsid",
    "goose parvovirus",
    "Muscovy duck parvovirus",
    "simian adenovirus fiber",
    "turkey adenovirus",
    "egg drop syndrome fiber",
    "reovirus sigma C",
    "avian reovirus fiber",
    "baboon reovirus",
    "Nelson Bay reovirus",
    "rotavirus VP4",
    "coronavirus spike trimer prefusion",
    "HKU4 spike",
    "HKU5 spike",
    "MERS spike",
    "OC43 spike",
    "HKU1 spike",
    "229E spike",
    "NL63 spike",
    "pedacovirus spike",
    "Erinaceus coronavirus",
    "hedgehog coronavirus spike",
    "SW1 coronavirus",
    "beluga coronavirus",
    "murine hepatitis spike",
    "sialodacryoadenitis",
    "lactate dehydrogenase elevating",
    "equine coronavirus",
    "canine coronavirus spike",
    "feline coronavirus spike trimer",
    "infectious laryngotracheitis",
    "gallid herpesvirus glycoprotein",
    "Marek disease glycoprotein",
    "varicellovirus glycoprotein",
    "bovine herpesvirus glycoprotein",
    "equine herpesvirus glycoprotein",
    "pseudorabies glycoprotein",
    "suid herpesvirus glycoprotein",
    "felid herpesvirus",
    "canid herpesvirus",
    "koi herpesvirus ORF",
    "white bream virus",
    "fathead minnow",
    "infectious pancreatic necrosis",
    "infectious hematopoietic necrosis",
    "viral hemorrhagic septicemia",
    "hirame rhabdovirus",
    "snakehead novirhabdovirus",
    "pike fry rhabdovirus",
    "spring viremia",
    "carp edema",
    "salmonid alphavirus",
    "sleeping disease virus",
    "pancreas disease virus",
    "betanodavirus",
    "macrobrachium rosenbergii",
    "taura syndrome",
    "yellow head",
    "gill-associated virus",
    "infectious hypodermal",
    "white spot syndrome",
    "abalone herpesvirus",
    "ostreid herpesvirus",
    "African swine fever p72",
    "African swine fever CD2v",
    "classical swine fever E2",
    "bovine viral diarrhea E2",
    "appivirus",
    "pegivirus",
]


def post(url: str, body: dict) -> dict:
    data = json.dumps(body).encode()
    req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json", "User-Agent": "atom-v4/0.1"})
    with urllib.request.urlopen(req, timeout=90) as resp:
        return json.loads(resp.read().decode())


def search(text: str) -> list[str]:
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
        out = post("https://search.rcsb.org/rcsbsearch/v2/query", body)
    except Exception as exc:  # noqa: BLE001
        print("SEARCH FAIL", text, type(exc).__name__)
        return []
    return [h["identifier"] for h in out.get("result_set", [])]


def brief(ids: list[str]) -> None:
    if not ids:
        return
    quoted = ", ".join(f'"{pdb}"' for pdb in ids)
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
    payload = post("https://data.rcsb.org/graphql", {"query": query})
    if payload.get("errors"):
        print("GQL", payload["errors"][:1])
    for entry in payload.get("data", {}).get("entries") or []:
        if entry is None:
            continue
        asm = (entry.get("assemblies") or [{}])[0].get("rcsb_assembly_info") or {}
        ents = []
        for ent in entry.get("polymer_entities") or []:
            desc = ((ent.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "")[:36]
            length = (ent.get("entity_poly") or {}).get("rcsb_sample_sequence_length")
            org = ((ent.get("rcsb_entity_source_organism") or [{}])[0] or {}).get("ncbi_scientific_name")
            ents.append(f"L{length} {desc} | {org}")
        rel = ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
        res = (entry.get("rcsb_entry_info") or {}).get("resolution_combined")
        title = ((entry.get("struct") or {}).get("title") or "")[:120]
        print(f"{entry.get('rcsb_id')} {rel} {res} e{asm.get('polymer_entity_count')}/i{asm.get('polymer_entity_instance_count')} {title}")
        for bit in ents[:4]:
            print("   ", bit)


def main() -> None:
    seen = set()
    for text in QUERIES:
        ids = [pdb for pdb in search(text) if pdb not in seen]
        if not ids:
            continue
        seen.update(ids)
        print(f"\n## {text} ({len(ids)})")
        try:
            brief(ids)
        except Exception as exc:  # noqa: BLE001
            print("BRIEF FAIL", type(exc).__name__, exc)


if __name__ == "__main__":
    main()
