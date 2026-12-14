"""atom v4.1 unseen homo-oligomer benchmark with gap-tolerant mapping and spatial-patch permutation.

Strict guardrails:
  - Does not modify src/atom_universal_scanner.py, src/atom_v4_testb.py, or prior report folders.
  - Keeps both frozen v4 scorers completely unchanged (zero parameter fitting):
      1. v4_atom_viral_patch: s_viral = z_esm + z_mpnn_assembly, 10.0 A outer-neighbor mean, Top-10.
      2. v4_atom_pesto: PeSTo i_pp (channel 0) on intact biological assembly, structural outer mask, Top-10.
  - Locks candidate pairs, RCSB metadata, and statistical rules in manifest_v4_1.json (with SHA-256)
    before running ESM-2, ProteinMPNN, PeSTo, or complex contact calculations on unseen pairs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

import gemmi
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.stats import fisher_exact
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.atom_universal_scanner import (  # noqa: E402
    AA20_LIST,
    AA_INDEX,
    K_ORDERS,
    _mean_llr_row,
    _mpnn_assembly_logp,
    _zscore,
    detect_assembly,
    esm_wt_marginal,
    read_fasta,
)
from src.atom_v4_pesto import predict_i_pp  # noqa: E402
from src.fetch_afdb_features import AA3_TO_1, MAX_ASA  # noqa: E402
from src.fetch_proteinmpnn_features import _score_chain, load_model  # noqa: E402

DATA = ROOT / "data" / "benchmark_v4_1_unseen"
OUT = ROOT / "reports" / "benchmark_v4_1_unseen"
MANIFEST = OUT / "manifest_v4_1.json"
LOCK_FILE = OUT / "manifest_v4_1.sha256"

RADIUS = 10.0
PESTO_CUTOFF = 0.50
PERM_REPS = 1000
PERM_SEED = 20261214

EXCLUDED_PDBS = [
    "2J2J", "2J1K", "1KKE", "3EOY", "3LQ6", "6C6Q",
    "5I2S", "5OYL", "2X9M", "2VSK", "4XC5", "4ODB", "2ED6",
]

SELECTED_PAIRS = [
    {
        "key": "bvdv_e2_4ild",
        "name": "BVDV-1 E2",
        "family": "Pestivirus envelope glycoprotein E2",
        "domain": "veterinary / livestock virus + bovine host receptor",
        "apo_id": "4ILD",
        "apo_chains": ["A", "B"],
        "apo_oligomer": "dimer",
        "cpx_id": "26NN",
        "partner_name": "Bovine CD46 SCR1-2",
    },
    {
        "key": "porcine_apn_5lds",
        "name": "Porcine APN",
        "family": "M1 aminopeptidase N ectodomain",
        "domain": "livestock (Sus scrofa) receptor + porcine coronavirus RBD",
        "apo_id": "5LDS",
        "apo_chains": ["A", "B"],
        "apo_oligomer": "dimer",
        "cpx_id": "7VPP",
        "partner_name": "PDCoV Spike RBD",
    },
    {
        "key": "bovine_best2_6vx6",
        "name": "Bovine Bestrophin-2",
        "family": "Bestrophin anion channel",
        "domain": "livestock (Bos taurus) channel + bovine glutamine synthetase",
        "apo_id": "6VX6",
        "apo_chains": ["A", "B", "C", "D", "E"],
        "apo_oligomer": "pentamer",
        "cpx_id": "8ECY",
        "partner_name": "Bovine Glutamine synthetase",
    },
    {
        "key": "rice_sps3_9jqs",
        "name": "Rice SPS3",
        "family": "Trans-prenyltransferase (solanesyl-diphosphate synthase)",
        "domain": "agricultural crop (Oryza sativa) plastid enzyme + fibrillin-5",
        "apo_id": "9JQS",
        "apo_chains": ["A", "B"],
        "apo_oligomer": "dimer",
        "cpx_id": "9KAG",
        "partner_name": "Rice Fibrillin-5 homolog",
    },
    {
        "key": "durian_dzti4_8wfo",
        "name": "Durian DzTI-4",
        "family": "Kunitz-type seed trypsin inhibitor",
        "domain": "agricultural crop (Durio zibethinus) inhibitor + bovine trypsin",
        "apo_id": "8WFO",
        "apo_chains": ["A", "B"],
        "apo_oligomer": "dimer",
        "cpx_id": "8WK1",
        "partner_name": "Bovine cationic trypsin",
    },
]

REJECTED_CANDIDATES = [
    {
        "apo": "8CI3", "cpx": "26NN",
        "reason": "Reciprocal Bos taurus CD46 side of 26NN; excluded to keep zero PDB overlap across pairs.",
    },
    {
        "apo": "8OFK", "cpx": "8OIH",
        "reason": "Gallus gallus uricase + uricase (same protein split into two entities by oxidation state, not a distinct partner).",
    },
    {
        "apo": "10LU", "cpx": "8VO5",
        "reason": "F-actin filament window polymerized with chiral V10 nanoclusters; open polymer filament rather than discrete homo-oligomer.",
    },
    {
        "apo": "9J60", "cpx": "9J6X",
        "reason": "Rice ISA1 homodimer vs ISA1-ISA2 paralogous pseudo-homotrimer (A2B1); excluded in favor of 5 non-paralogous distinct-family pairs.",
    },
    {
        "apo": "1YP2", "cpx": "9XUS",
        "reason": "Potato AGPase small-subunit homotetramer (A4) vs Arabidopsis A2B2 heterotetramer where large subunit replaces oligomer subunits across species.",
    },
    {
        "apo": "1GCD", "cpx": "9H6O",
        "reason": "1GCD is an organophosphoryl-inhibited bovine gamma-chymotrypsin conjugate, not an unbound apo oligomer.",
    },
    {
        "apo": "1F88", "cpx": "9NYX",
        "reason": "Complex partner Mb7 is a camelid megabody (nanobody-scaffold binder); excluded by antibody/nanobody rule.",
    },
]


def req_json(url: str, body: dict | None = None) -> dict:
    data = None if body is None else json.dumps(body).encode("utf-8")
    headers = {"User-Agent": "atom-v4.1-unseen/0.1"}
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
            time.sleep(1.2 * (i + 1))
    raise RuntimeError(f"RCSB request failed for {url}: {last}")


def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    last = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "atom-v4.1-unseen/0.1"})
            dest.write_bytes(urllib.request.urlopen(req, timeout=90).read())
            return dest
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.5 * (i + 1))
    raise RuntimeError(f"Download failed for {url}: {last}")


def make_aligner(semi_global: bool = False) -> PairwiseAligner:
    tool = PairwiseAligner()
    tool.mode = "global"
    tool.match_score = 1.0
    tool.mismatch_score = -1.0
    tool.open_gap_score = -2.0
    tool.extend_gap_score = -0.5
    if semi_global:
        tool.target_end_gap_score = 0.0
        tool.query_end_gap_score = 0.0
    return tool


def align_sequences(seq_a: str, seq_b: str, semi_global: bool = False) -> tuple[float, float, float, list[tuple[int, int]]]:
    tool = make_aligner(semi_global=semi_global)
    aln = tool.align(seq_a, seq_b)[0]
    identical = compared = 0
    pairs: list[tuple[int, int]] = []
    for i, j in aln.indices.T:
        ii, jj = int(i), int(j)
        if ii < 0 or jj < 0:
            continue
        compared += 1
        if seq_a[ii] == seq_b[jj]:
            identical += 1
            pairs.append((ii, jj))
    if not compared:
        return 0.0, 0.0, 0.0, []
    return identical / compared, compared / len(seq_a), compared / len(seq_b), pairs


def align_obs_to_canonical(canonical: str, obs_seq: str) -> list[int]:
    """Gap-tolerant global alignment mapping every observed residue i -> canonical 0-based pos0."""
    exact = canonical.find(obs_seq)
    if exact >= 0 and canonical.find(obs_seq, exact + 1) < 0:
        return list(range(exact, exact + len(obs_seq)))
    tool = make_aligner(semi_global=True)
    aln = tool.align(canonical, obs_seq)[0]
    mapping: list[int] = [-1] * len(obs_seq)
    for i, j in aln.indices.T:
        ii, jj = int(i), int(j)
        if ii >= 0 and jj >= 0:
            if canonical[ii] != obs_seq[jj]:
                raise RuntimeError(
                    f"Observed residue {jj} ({obs_seq[jj]}) aligned to mismatched canonical {ii} ({canonical[ii]})"
                )
            mapping[jj] = ii
    if any(m < 0 for m in mapping):
        missing = [idx for idx, m in enumerate(mapping) if m < 0]
        raise RuntimeError(f"Unmapped observed residues in gap-tolerant alignment: {missing[:10]}")
    if any(mapping[k] >= mapping[k + 1] for k in range(len(mapping) - 1)):
        raise RuntimeError("Non-monotonic canonical mapping")
    return mapping


def graphql_entries(pdb_ids: list[str]) -> dict[str, dict]:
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
            polymer_entity_count_protein
            polymer_entity_instance_count
            polymer_entity_instance_count_protein
            modeled_polymer_monomer_count
          }
          rcsb_struct_symmetry { kind oligomeric_state stoichiometry symbol }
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
          rcsb_entity_source_organism { ncbi_scientific_name ncbi_taxonomy_id }
        }
      }
    }
    """
    res = req_json("https://data.rcsb.org/graphql", {"query": query, "variables": {"ids": pdb_ids}})
    return {e["rcsb_id"].upper(): e for e in res["data"]["entries"]}


def fetch_pdbe_coverage(pdb_id: str, chain_id: str) -> dict:
    cov = req_json(f"https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage/{pdb_id.lower()}")
    mols = cov[pdb_id.lower()]["molecules"]
    for mol in mols:
        for ch in mol["chains"]:
            if ch["chain_id"] == chain_id:
                spans = [(int(r["start"]["residue_number"]), int(r["end"]["residue_number"])) for r in ch["observed"]]
                n_obs = sum(b - a + 1 for a, b in spans)
                return {"observed_count": n_obs, "spans": spans, "n_segments": len(spans)}
    raise RuntimeError(f"PDBe coverage missing for {pdb_id} chain {chain_id}")


def lock_manifest() -> dict:
    """Query RCSB metadata only, verify all acceptance rules, and lock manifest_v4_1.json + SHA-256."""
    OUT.mkdir(parents=True, exist_ok=True)
    if MANIFEST.exists() and LOCK_FILE.exists():
        digest = hashlib.sha256(MANIFEST.read_bytes()).hexdigest()
        locked = LOCK_FILE.read_text(encoding="utf-8").strip().split()[0]
        if digest != locked:
            raise RuntimeError(f"Manifest hash mismatch! disk={digest} lock={locked}")
        print(f"Manifest already locked. SHA-256: {digest}", flush=True)
        return json.loads(MANIFEST.read_text(encoding="utf-8"))

    all_ids = [p["apo_id"] for p in SELECTED_PAIRS] + [p["cpx_id"] for p in SELECTED_PAIRS]
    if len(set(all_ids)) != len(all_ids):
        raise RuntimeError("Duplicate PDB IDs in selected pairs")
    overlap = set(all_ids) & set(EXCLUDED_PDBS)
    if overlap:
        raise RuntimeError(f"Selected PDBs overlap excluded set: {overlap}")

    entries = graphql_entries(all_ids)
    locked_pairs = []
    for spec in SELECTED_PAIRS:
        ae = entries[spec["apo_id"]]
        ce = entries[spec["cpx_id"]]
        aba1 = [a for a in ae["assemblies"] if a["rcsb_id"].endswith("-1")][0]
        cba1 = [a for a in ce["assemblies"] if a["rcsb_id"].endswith("-1")][0]

        aent = ae["polymer_entities"][0]
        aseq = (aent["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "").strip().upper()
        bad_aa = sorted({c for c in aseq if c not in AA_INDEX})
        if bad_aa:
            raise RuntimeError(f"Apo {spec['apo_id']} has non-standard amino acids: {bad_aa}")
        if not (100 <= len(aseq) <= 1022):
            raise RuntimeError(f"Apo {spec['apo_id']} length {len(aseq)} out of [100, 1022]")

        ares = float(min(ae["rcsb_entry_info"]["resolution_combined"]))
        cres = float(min(ce["rcsb_entry_info"]["resolution_combined"]))
        cdep = (ce["rcsb_accession_info"]["deposit_date"] or "")[:10]
        if ares > 3.6 or cres > 3.6:
            raise RuntimeError(f"Resolution > 3.6 A for {spec['apo_id']}/{spec['cpx_id']}")
        if cdep <= "2021-09-07":
            raise RuntimeError(f"Complex {spec['cpx_id']} deposited {cdep} <= 2021-09-07")
        if aba1["rcsb_assembly_info"]["polymer_entity_count"] != 1:
            raise RuntimeError(f"Apo {spec['apo_id']} BA1 is not a single-entity homo-oligomer")
        if aba1["rcsb_assembly_info"]["polymer_entity_instance_count"] < 2:
            raise RuntimeError(f"Apo {spec['apo_id']} BA1 has < 2 instances")

        pdbe = fetch_pdbe_coverage(spec["apo_id"], spec["apo_chains"][0])
        mod_cov = pdbe["observed_count"] / len(aseq)
        if mod_cov < 0.80:
            raise RuntimeError(f"Apo {spec['apo_id']} chain {spec['apo_chains'][0]} modeled coverage {mod_cov:.3f} < 0.80")

        # Match apo sequence against bound complex entities
        best = None
        partner_ent = None
        for cent in ce["polymer_entities"]:
            cseq = (cent["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "").strip().upper()
            ident, cov_a, cov_c, _ = align_sequences(aseq, cseq, semi_global=False)
            if best is None or ident > best[0]:
                best = (ident, cov_a, cov_c, cent, cseq)
        ident, cov_a, cov_c, target_cent, _ = best
        if ident < 0.90 or cov_a < 0.80 or cov_c < 0.80:
            raise RuntimeError(
                f"Pair {spec['apo_id']}/{spec['cpx_id']} failed alignment: id={ident:.3f} cov={cov_a:.3f}/{cov_c:.3f}"
            )
        partner_ents = [p for p in ce["polymer_entities"] if p is not target_cent]
        if not partner_ents:
            raise RuntimeError(f"Complex {spec['cpx_id']} has no distinct partner entity")
        partner_ent = partner_ents[0]
        pseq = (partner_ent["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").replace("\n", "").strip().upper()

        locked_pairs.append({
            **spec,
            "apo_meta": {
                "title": ae["struct"]["title"],
                "method": ae["exptl"][0]["method"],
                "deposit_date": (ae["rcsb_accession_info"]["deposit_date"] or "")[:10],
                "release_date": (ae["rcsb_accession_info"]["initial_release_date"] or "")[:10],
                "resolution": ares,
                "ba1_instances": aba1["rcsb_assembly_info"]["polymer_entity_instance_count"],
                "symmetry": aba1.get("rcsb_struct_symmetry"),
                "entity_id": aent["rcsb_polymer_entity_container_identifiers"]["entity_id"],
                "uniprot_ids": aent["rcsb_polymer_entity_container_identifiers"].get("uniprot_ids") or [],
                "organism": ((aent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name"),
                "description": aent["rcsb_polymer_entity"]["pdbx_description"],
                "entity_length": len(aseq),
                "chainA_modeled_count": pdbe["observed_count"],
                "chainA_modeled_coverage": round(mod_cov, 4),
                "chainA_observed_spans": pdbe["spans"],
                "entity_sequence": aseq,
            },
            "cpx_meta": {
                "title": ce["struct"]["title"],
                "method": ce["exptl"][0]["method"],
                "deposit_date": cdep,
                "release_date": (ce["rcsb_accession_info"]["initial_release_date"] or "")[:10],
                "resolution": cres,
                "ba1_instances": cba1["rcsb_assembly_info"]["polymer_entity_instance_count"],
                "symmetry": cba1.get("rcsb_struct_symmetry"),
                "target_entity_id": target_cent["rcsb_polymer_entity_container_identifiers"]["entity_id"],
                "target_auth_chains": target_cent["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"],
                "partner_entity_id": partner_ent["rcsb_polymer_entity_container_identifiers"]["entity_id"],
                "partner_auth_chains": partner_ent["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"],
                "partner_description": partner_ent["rcsb_polymer_entity"]["pdbx_description"],
                "partner_organism": ((partner_ent.get("rcsb_entity_source_organism") or [{}])[0]).get("ncbi_scientific_name"),
                "partner_length": len(pseq),
            },
            "alignment": {
                "identity": round(ident, 4),
                "coverage_apo": round(cov_a, 4),
                "coverage_cpx": round(cov_c, 4),
            },
        })

    manifest = {
        "name": "atom v4.1 unseen homo-oligomer vs hetero-complex benchmark",
        "locked_before_scoring": True,
        "locked_on": "2026-12-14",
        "scores": None,
        "excluded_pdb_ids": EXCLUDED_PDBS,
        "acceptance_rules": {
            "complex_deposit_date": "> 2021-09-07 (post-PeSTo training cutoff)",
            "resolution": "<= 3.6 A for both apo and bound complex",
            "apo_oligomer": "intact homo-oligomer (>= 2 identical polymer chains in Biological Assembly 1)",
            "entity_length": "100-1022 aa",
            "modeled_coverage": ">= 80% on target chain A (minor internal gaps allowed via global alignment)",
            "partner": "distinct physiological protein partner (no antibody/Fab/nanobody/megabody or small-ligand-only)",
            "sequence_match": "global identity >= 90% and coverage >= 80% of both sequences",
        },
        "frozen_v4_methods": {
            "structural_outer_mask": "has_3d AND mapped AND rsa_assembly >= 0.25 AND delta_rsa < 0.15 AND partner_cn8 < 3",
            "glue_geometry": "has_3d AND rsa_monomer >= 0.25 AND (delta_rsa >= 0.15 OR partner_cn8 >= 3)",
            "buried_seam": "glue_geometry AND finite(z_esm) AND rsa_assembly < 0.25",
            "v4_atom_viral_patch": "s_viral = z_esm + z_mpnn_assembly (zero fitted weights); smoothed by mean over mapped structural outer neighbors within 10.0 A CA radius (including self); Top 10 per target (pos ascending on ties).",
            "v4_atom_pesto": "PeSTo i_v4_1 channel 0 (i_pp) on intact biological assembly restricted to mapped structural outer mask; Top 10 per target (pos ascending on ties). Seam leakage measured with monomer-only p_pesto >= 0.50.",
        },
        "statistical_rules": {
            "contact_cutoffs_A": [4.5, 8.0],
            "contact_definition": "heavy atoms only (no H/D, altloc blank or A, standard amino acid residues only), union across symmetric oligomer copies in bound complex",
            "fisher_test": "scipy.stats.fisher_exact([[tp, fp], [fn, tn]], alternative='greater') on pooled mapped structural outer residues",
            "spatial_patch_permutation": {
                "replicates": PERM_REPS,
                "seed": PERM_SEED,
                "patch_radius_A": RADIUS,
                "procedure": (
                    "For each replicate, independently on each target sample a random seed outer residue s and form a "
                    "contiguous 10.0 A CA patch of exact size k = min(10, n_outer): if >= k outer residues lie within "
                    "10.0 A CA of s (including s), select s plus k-1 sampled uniformly without replacement from its "
                    "10.0 A neighborhood; otherwise take the entire 10.0 A neighborhood and iteratively add a uniform "
                    "random outer residue within 10.0 A of the current patch (falling back to nearest outer residue "
                    "only if the 10.0 A connected component has < k residues). Pool TP across targets and compute "
                    "empirical one-sided p_patch = (1 + count(TP_perm >= TP_obs)) / (1 + 1000)."
                ),
            },
            "verdict_bar": {
                "INCONCLUSIVE": "fewer than 2 targets qualify",
                "PASS": (
                    "at least one frozen v4 Top-10 method achieves pooled enrichment > 1.0 at BOTH 4.5 A and 8.0 A, "
                    "recall > 0, one-sided Fisher p < 0.05 at 8.0 A, spatial-patch permutation p_patch_8p0 < 0.05, "
                    "AND mean per-protein outer-surface AUROC (8.0 A) > 0.60"
                ),
                "PARTIAL": "enriched (> 1.0 at 8.0 A) with recall > 0 and clears only one significance test (or misses 4.5 A enrichment / mean AUROC > 0.60)",
                "FAIL": "neither method achieves enrichment > 1.0 at 8.0 A with recall > 0",
            },
        },
        "accepted_pairs": locked_pairs,
        "rejected_candidates": REJECTED_CANDIDATES,
    }

    payload = json.dumps(manifest, indent=2) + "\n"
    MANIFEST.write_text(payload, encoding="utf-8")
    digest = hashlib.sha256(MANIFEST.read_bytes()).hexdigest()
    LOCK_FILE.write_text(f"{digest}  manifest_v4_1.json\n", encoding="utf-8")
    print(f"LOCKED {len(locked_pairs)} unseen pairs in {MANIFEST}", flush=True)
    print(f"MANIFEST SHA-256: {digest}", flush=True)
    for pair in locked_pairs:
        am = pair["apo_meta"]
        cm = pair["cpx_meta"]
        al = pair["alignment"]
        print(
            f"  {pair['key']}: {pair['apo_id']} (i{am['ba1_instances']}, L{am['entity_length']}, "
            f"mod {am['chainA_modeled_coverage']:.1%}, res {am['resolution']:.2f}A) -> "
            f"{pair['cpx_id']} (dep {cm['deposit_date']}, res {cm['resolution']:.2f}A) | "
            f"id {al['identity']:.3f} cov {al['coverage_apo']:.2f}/{al['coverage_cpx']:.2f}",
            flush=True,
        )
    return manifest


def load_verified_manifest() -> tuple[dict, str]:
    if not MANIFEST.exists() or not LOCK_FILE.exists():
        raise RuntimeError("manifest_v4_1.json or its SHA-256 lock file is missing; run --lock first")
    digest = hashlib.sha256(MANIFEST.read_bytes()).hexdigest()
    locked = LOCK_FILE.read_text(encoding="utf-8").strip().split()[0]
    if digest != locked:
        raise RuntimeError(f"Manifest tampered! current={digest} locked={locked}")
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    if manifest.get("scores") is not None:
        raise RuntimeError("Manifest scores must stay null")
    return manifest, digest


def clean_apo_from_cif(cif_path: Path, src_chains: list[str], dest_pdb: Path, pdb_id: str) -> Path:
    """Clean biological assembly 1 from mmCIF identically to v4: standard ATOM only, no H/water/altlocs, REMARK 350."""
    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    dest_chains = [chr(ord("A") + i) for i in range(len(src_chains))]
    lines = [
        f"HEADER    ATOM V4.1 APO {pdb_id}",
        "REMARK   1 Clean biological assembly 1 for atom v4.1 gap-tolerant benchmark.",
        f"REMARK   1 Source {cif_path.name}. HETATM, water, hydrogens, and non-A altlocs removed.",
        "REMARK 350 BIOMOLECULE: 1",
        f"REMARK 350 APPLY THE FOLLOWING TO CHAINS: {', '.join(dest_chains)}",
        "REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000",
        "REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000",
        "REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000",
    ]
    serial = 0
    chain_cas: dict[str, list[np.ndarray]] = {}
    for src_cid, dst_cid in zip(src_chains, dest_chains):
        ch = model[src_cid]
        if ch is None:
            raise RuntimeError(f"Chain {src_cid} missing in {cif_path.name}")
        seen_res = set()
        chain_cas[dst_cid] = []
        for res in ch:
            if res.het_flag == "H":
                continue
            resname = res.name.strip().upper()
            if resname not in AA3_TO_1:
                continue
            rkey = (int(res.seqid.num), str(res.seqid.icode).strip())
            if rkey in seen_res:
                continue
            # Check complete backbone N/CA/C/O with valid altloc
            atoms_kept = []
            seen_anames = set()
            for atom in res:
                elem = atom.element.name.strip().upper()
                if elem in ("H", "D"):
                    continue
                alt = atom.altloc
                if alt not in ("\x00", " ", "", "A"):
                    continue
                aname = atom.name.strip()
                if aname in seen_anames:
                    continue
                seen_anames.add(aname)
                atoms_kept.append((aname, elem, atom.pos, float(atom.occ), float(atom.b_iso)))
            if not all(bb in seen_anames for bb in ("N", "CA", "C", "O")):
                continue
            seen_res.add(rkey)
            resseq = int(res.seqid.num)
            icode = str(res.seqid.icode).strip() or " "
            for aname, elem, pos, occ, bfac in atoms_kept:
                serial += 1
                if aname == "CA":
                    chain_cas[dst_cid].append(np.array([pos.x, pos.y, pos.z], dtype=np.float64))
                if len(elem) == 1 and len(aname) < 4:
                    atom_field = f" {aname:<3s}"[:4]
                else:
                    atom_field = f"{aname:<4s}"[:4]
                lines.append(
                    f"ATOM  {serial:5d} {atom_field} {resname:>3s} {dst_cid}{resseq:4d}{icode}   "
                    f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}{occ:6.2f}{bfac:6.2f}          {elem:>2s}"
                )
    lines.append("END")
    dest_pdb.parent.mkdir(parents=True, exist_ok=True)
    dest_pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Sanity check: chains are non-stacked and physically in contact
    ca_a = np.stack(chain_cas["A"])
    min_inter = min(
        float(np.linalg.norm(ca_a[:, None, :] - np.stack(chain_cas[cid])[None, :, :], axis=-1).min())
        for cid in dest_chains[1:]
    )
    if min_inter < 2.0 or min_inter > 12.0:
        raise RuntimeError(f"{pdb_id} cleaned assembly inter-chain CA min dist suspicious: {min_inter:.2f} A")
    return dest_pdb


def extract_chain_a_pdb(src_pdb: Path, dest_pdb: Path, chain: str = "A") -> Path:
    dest_pdb.parent.mkdir(parents=True, exist_ok=True)
    kept = [
        line for line in src_pdb.read_text(encoding="utf-8", errors="ignore").splitlines()
        if line.startswith("ATOM") and len(line) > 21 and line[21] == chain
    ]
    text = "\n".join([
        f"HEADER    CHAIN {chain} EXTRACT",
        f"REMARK   1 Chain {chain} of {src_pdb.name} for PeSTo monomer mode.",
        *kept,
        "END",
        "",
    ])
    dest_pdb.write_text(text, encoding="utf-8")
    return dest_pdb


def parse_observed_chain(pdb_path: Path, chain_id: str) -> list[dict]:
    """Parse standard complete-backbone (N, CA, C, O) residues from a cleaned PDB chain."""
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("p", str(pdb_path))
    model = struct[0]
    if chain_id not in model:
        raise RuntimeError(f"Chain {chain_id} missing in {pdb_path.name}")
    rows = []
    for res in model[chain_id]:
        het, resseq, icode = res.id
        if het.strip():
            continue
        aa = AA3_TO_1.get(res.get_resname().strip().upper())
        if aa is None:
            continue
        if not all(bb in res for bb in ("N", "CA", "C", "O")):
            continue
        bb = np.stack([np.array(res[a].get_coord(), dtype=np.float32) for a in ("N", "CA", "C", "O")])
        if not np.isfinite(bb).all():
            continue
        ca = np.array(res["CA"].get_coord(), dtype=np.float32)
        cb = np.array(res["CB"].get_coord(), dtype=np.float32) if "CB" in res else ca
        heavy = [
            np.array(atom.get_coord(), dtype=np.float32)
            for atom in res.get_atoms()
            if (atom.element or "").strip().upper() not in ("H", "D")
        ]
        rows.append({
            "aa": aa,
            "resseq": int(resseq),
            "icode": str(icode),
            "bb": bb,
            "ca": ca,
            "cb": cb,
            "heavy": np.stack(heavy) if heavy else np.zeros((0, 3), dtype=np.float32),
        })
    if not rows:
        raise RuntimeError(f"No complete backbone residues in {pdb_path.name} chain {chain_id}")
    return rows


def run_pesto_cached(pdb_path: Path, cache_dir: Path) -> list[dict]:
    cache = cache_dir / f"{pdb_path.stem}.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    cache.parent.mkdir(parents=True, exist_ok=True)
    print(f"  PeSTo {pdb_path.name}...", flush=True)
    try:
        rows = predict_i_pp(pdb_path)
    except RuntimeError as exc:
        if "out of memory" not in str(exc).lower():
            raise
        print(f"  CUDA OOM on {pdb_path.name}; retrying on CPU", flush=True)
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        import src.atom_v4_pesto as pesto_mod

        pesto_mod._MODEL = None
        pesto_mod._DEVICE = None
        rows = predict_i_pp(pdb_path, device="cpu")
    probs = np.array([r["p_pp"] for r in rows], dtype=np.float64)
    if len(probs) == 0 or probs.min() < -1e-5 or probs.max() > 1.0 + 1e-5:
        raise RuntimeError(f"PeSTo probabilities outside [0, 1] for {pdb_path.name}")
    cache.write_text(json.dumps(rows), encoding="utf-8")
    return rows


def run_gap_tolerant_features(
    canonical: str,
    apo_pdb: Path,
    chain_id: str,
    cache_dir: Path,
    device: torch.device,
) -> tuple[pd.DataFrame, dict[int, np.ndarray]]:
    """Run ESM-2, ProteinMPNN (K=16 mono + assembly), RSA (mono + assembly), CN8, partner_cn8, and PeSTo."""
    L = len(canonical)
    if L > 1022:
        raise RuntimeError(f"Canonical length {L} exceeds ESM-2 1022 cap")

    obs_a = parse_observed_chain(apo_pdb, chain_id)
    obs_seq = "".join(r["aa"] for r in obs_a)
    obs_to_canon = align_obs_to_canonical(canonical, obs_seq)
    ca_by_pos = {obs_to_canon[i] + 1: obs_a[i]["ca"].astype(np.float64) for i in range(len(obs_a))}
    resseq_to_pos = {(obs_a[i]["resseq"], obs_a[i]["icode"].strip()): obs_to_canon[i] + 1 for i in range(len(obs_a))}

    # 1. ESM-2 WT-marginal on full polymer entity FASTA
    esm_logp = esm_wt_marginal(canonical, device)
    if device.type == "cuda":
        torch.cuda.empty_cache()

    # 2. Monomer ProteinMPNN (K=16)
    coords_a = np.stack([r["bb"] for r in obs_a]).astype(np.float32)
    mpnn_model = load_model(device)
    uncond_f, cond_f = _score_chain(mpnn_model, coords_a, np.ones(len(obs_seq), dtype=bool), obs_seq, device, K_ORDERS)
    del mpnn_model
    if device.type == "cuda":
        torch.cuda.empty_cache()

    # 3. Monomer RSA and CN8
    parser = PDBParser(QUIET=True)
    struct_m = parser.get_structure("mono", str(apo_pdb))
    model_m = struct_m[0]
    for ch in list(model_m):
        if ch.id != chain_id:
            model_m.detach_child(ch.id)
    ShrakeRupley().compute(struct_m, level="R")
    sasa_mono_by_key = {}
    for res in model_m[chain_id]:
        het, resseq, icode = res.id
        if het.strip():
            continue
        sasa_mono_by_key[(int(resseq), str(icode).strip())] = float(getattr(res, "sasa", np.nan))

    cb_coords = np.stack([r["cb"] for r in obs_a]).astype(np.float32)
    diff = cb_coords[:, None, :] - cb_coords[None, :, :]
    dist_cb = np.sqrt((diff ** 2).sum(axis=-1))
    canon_idx = np.asarray(obs_to_canon, dtype=int)
    seq_sep = np.abs(canon_idx[:, None] - canon_idx[None, :])
    cn8_obs = ((dist_cb <= 8.0) & (seq_sep >= 1) & np.isfinite(dist_cb)).sum(axis=1)

    # 4. Assembly detection, Assembly RSA, partner_cn8, Assembly ProteinMPNN (K=16)
    assembly, asm_source = detect_assembly(apo_pdb, chain_id, None)
    if len(assembly) < 2:
        raise RuntimeError(f"Expected homo-oligomer assembly for {apo_pdb.name}, got {assembly}")
    print(f"  Assembly ({asm_source}): {','.join(assembly)} | chain A obs {len(obs_a)}/{L}", flush=True)

    struct_a = parser.get_structure("asm", str(apo_pdb))
    model_a = struct_a[0]
    for ch in list(model_a):
        if ch.id not in assembly:
            model_a.detach_child(ch.id)
    ShrakeRupley().compute(struct_a, level="R")
    sasa_asm_by_key = {}
    for res in model_a[chain_id]:
        het, resseq, icode = res.id
        if het.strip():
            continue
        sasa_asm_by_key[(int(resseq), str(icode).strip())] = float(getattr(res, "sasa", np.nan))

    partner_atoms = []
    partner_ids = []
    backbones = [(chain_id, coords_a, obs_seq)]
    for cid in assembly[1:]:
        obs_c = parse_observed_chain(apo_pdb, cid)
        backbones.append((cid, np.stack([r["bb"] for r in obs_c]).astype(np.float32), "".join(r["aa"] for r in obs_c)))
        for j, rec in enumerate(obs_c):
            for xyz in rec["heavy"]:
                partner_atoms.append(xyz)
                partner_ids.append((cid, j))

    partner_cn8_obs = np.zeros(len(obs_a), dtype=np.int32)
    if partner_atoms:
        partner_xyz = np.stack(partner_atoms)
        partner_ids_arr = np.asarray(partner_ids, dtype=object)
        for i, rec in enumerate(obs_a):
            if len(rec["heavy"]) == 0:
                continue
            dmat = np.linalg.norm(rec["heavy"][:, None, :] - partner_xyz[None, :, :], axis=-1)
            hit = dmat.min(axis=0) <= 8.0
            partner_cn8_obs[i] = len({tuple(item) for item in partner_ids_arr[hit]})

    try:
        asm_logp = _mpnn_assembly_logp(backbones, device)
    except torch.cuda.OutOfMemoryError:
        print(f"  MPNN assembly CUDA OOM on {apo_pdb.name}; retrying on CPU", flush=True)
        torch.cuda.empty_cache()
        asm_logp = _mpnn_assembly_logp(backbones, torch.device("cpu"))

    # 5. PeSTo on intact assembly and on extracted chain A
    monomer_pdb = cache_dir / "monomers" / f"{apo_pdb.stem}_chainA.pdb"
    extract_chain_a_pdb(apo_pdb, monomer_pdb, chain=chain_id)
    pesto_asm_rows = run_pesto_cached(apo_pdb, cache_dir / "pesto")
    pesto_mono_rows = run_pesto_cached(monomer_pdb, cache_dir / "pesto")
    p_asm_by_resseq = {int(r["resid"]): float(r["p_pp"]) for r in pesto_asm_rows if str(r["chain"]).strip() == chain_id}
    p_mono_by_resseq = {int(r["resid"]): float(r["p_pp"]) for r in pesto_mono_rows if str(r["chain"]).strip() == chain_id}

    # Scatter onto canonical positions 1..L
    has_3d = np.zeros(L, dtype=bool)
    rsa_mono = np.full(L, np.nan, dtype=np.float64)
    rsa_asm = np.full(L, np.nan, dtype=np.float64)
    cn8 = np.full(L, np.nan, dtype=np.float64)
    partner_cn8 = np.zeros(L, dtype=np.int32)
    mean_esm = np.array([_mean_llr_row(esm_logp[p], canonical[p]) for p in range(L)], dtype=np.float64)
    mean_mpnn_mono = np.full(L, np.nan, dtype=np.float64)
    mean_mpnn_uncond = np.full(L, np.nan, dtype=np.float64)
    mean_mpnn_asm = np.full(L, np.nan, dtype=np.float64)
    p_pesto_asm = np.full(L, np.nan, dtype=np.float64)
    p_pesto_mono = np.full(L, np.nan, dtype=np.float64)

    for i, rec in enumerate(obs_a):
        pos0 = obs_to_canon[i]
        key = (rec["resseq"], rec["icode"].strip())
        aa = rec["aa"]
        has_3d[pos0] = True
        sm = sasa_mono_by_key.get(key, np.nan)
        sa = sasa_asm_by_key.get(key, np.nan)
        if np.isfinite(sm) and aa in MAX_ASA:
            rsa_mono[pos0] = min(sm / MAX_ASA[aa], 1.0)
        if np.isfinite(sa) and aa in MAX_ASA:
            rsa_asm[pos0] = min(sa / MAX_ASA[aa], 1.0)
        cn8[pos0] = float(cn8_obs[i])
        partner_cn8[pos0] = int(partner_cn8_obs[i])
        mean_mpnn_mono[pos0] = _mean_llr_row(cond_f[i], aa)
        mean_mpnn_uncond[pos0] = _mean_llr_row(uncond_f[i], aa)
        mean_mpnn_asm[pos0] = _mean_llr_row(asm_logp[i], aa)
        if rec["resseq"] in p_asm_by_resseq:
            p_pesto_asm[pos0] = p_asm_by_resseq[rec["resseq"]]
        if rec["resseq"] in p_mono_by_resseq:
            p_pesto_mono[pos0] = p_mono_by_resseq[rec["resseq"]]

    if int(np.isfinite(p_pesto_asm[has_3d]).sum()) != len(obs_a):
        raise RuntimeError(f"PeSTo assembly join mismatch on {apo_pdb.name}")
    if int(np.isfinite(p_pesto_mono[has_3d]).sum()) != len(obs_a):
        raise RuntimeError(f"PeSTo monomer join mismatch on {apo_pdb.name}")

    delta_rsa = rsa_mono - rsa_asm
    delta_mpnn = mean_mpnn_asm - mean_mpnn_mono

    covered = has_3d & np.isfinite(mean_esm) & np.isfinite(mean_mpnn_mono) & np.isfinite(rsa_mono)
    z_esm = np.full(L, np.nan, dtype=np.float64)
    z_mpnn = np.full(L, np.nan, dtype=np.float64)
    if int(covered.sum()) >= 2:
        z_esm[covered] = _zscore(mean_esm[covered])
        z_mpnn[covered] = _zscore(mean_mpnn_mono[covered])
    covered_asm = has_3d & np.isfinite(mean_mpnn_asm)
    z_mpnn_asm = np.full(L, np.nan, dtype=np.float64)
    if int(covered_asm.sum()) >= 2:
        z_mpnn_asm[covered_asm] = _zscore(mean_mpnn_asm[covered_asm])
    evo_minus_pocket = z_esm - z_mpnn

    labels = []
    for p in range(L):
        if not has_3d[p] or not np.isfinite(z_esm[p]) or not np.isfinite(rsa_mono[p]):
            labels.append("Uncovered")
            continue
        glue = rsa_mono[p] >= 0.25 and (
            (np.isfinite(delta_rsa[p]) and delta_rsa[p] >= 0.15) or partner_cn8[p] >= 3
        )
        outer = (
            np.isfinite(rsa_asm[p])
            and rsa_asm[p] >= 0.25
            and np.isfinite(delta_rsa[p])
            and delta_rsa[p] < 0.15
            and partner_cn8[p] < 3
            and z_esm[p] <= -0.75
            and evo_minus_pocket[p] <= -0.50
            and np.isfinite(delta_mpnn[p])
            and delta_mpnn[p] > -1.0
        )
        if glue:
            labels.append("Oligomer_Interface_Glue")
        elif outer:
            labels.append("True_Outer_Receptor_Target")
        elif rsa_mono[p] < 0.25 and z_esm[p] <= -0.50 and z_mpnn[p] <= -0.50:
            labels.append("Core_Collapse_Hotspot")
        elif rsa_mono[p] >= 0.25 and z_mpnn[p] <= -0.75:
            labels.append("Surface_Structural_Anchor")
        else:
            labels.append("Tolerant_or_Mixed")

    s_viral = np.where(np.isfinite(z_esm) & np.isfinite(z_mpnn_asm), z_esm + z_mpnn_asm, np.nan)
    frame = pd.DataFrame({
        "pos": np.arange(1, L + 1, dtype=int),
        "wt_aa": list(canonical),
        "has_3d": has_3d,
        "rsa_monomer": rsa_mono,
        "rsa_assembly": rsa_asm,
        "delta_rsa": delta_rsa,
        "partner_cn8": partner_cn8,
        "cn8": cn8,
        "mean_esm_llr": mean_esm,
        "mean_mpnn_cond_llr": mean_mpnn_mono,
        "mean_mpnn_assembly_llr": mean_mpnn_asm,
        "mean_mpnn_uncond_llr": mean_mpnn_uncond,
        "delta_mpnn": delta_mpnn,
        "z_esm": z_esm,
        "z_mpnn": z_mpnn,
        "z_mpnn_assembly": z_mpnn_asm,
        "evo_minus_pocket": evo_minus_pocket,
        "mechanism_label": labels,
        "p_pesto_assembly": p_pesto_asm,
        "p_pesto_monomer": p_pesto_mono,
        "s_viral": s_viral,
    })
    return frame, ca_by_pos


def add_viral_patch(frame: pd.DataFrame, ca_by_pos: dict[int, np.ndarray], mask_col: str) -> pd.DataFrame:
    """Frozen v4 spatial patch smoothing: mean of s_viral over outer neighbors within 10.0 A CA radius."""
    frame = frame.copy()
    outer_pos = frame.loc[frame[mask_col], "pos"].astype(int).tolist()
    coords = []
    used = []
    for pos in outer_pos:
        if pos in ca_by_pos:
            coords.append(ca_by_pos[pos])
            used.append(pos)
    patch = np.full(len(frame), np.nan, dtype=np.float64)
    if coords:
        xyz = np.asarray(coords, dtype=np.float64)
        dist = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
        viral_by_pos = dict(zip(frame["pos"].astype(int), frame["s_viral"].to_numpy(np.float64)))
        values = np.array([viral_by_pos[pos] for pos in used], dtype=np.float64)
        patch_by_pos = {}
        for i, pos in enumerate(used):
            neigh = values[dist[i] <= RADIUS]
            neigh = neigh[np.isfinite(neigh)]
            if len(neigh):
                patch_by_pos[pos] = float(neigh.mean())
        patch = frame["pos"].astype(int).map(patch_by_pos).to_numpy(np.float64)
    frame["s_viral_patch"] = patch
    return frame


def compute_ground_truth(
    cpx_cif: Path,
    canonical: str,
    target_chains: list[str],
    partner_chains: list[str],
    frame: pd.DataFrame,
) -> tuple[pd.DataFrame, dict]:
    """Compute heavy-atom partner contacts (<= 4.5 A and <= 8.0 A, union across symmetric copies)."""
    st = gemmi.read_structure(str(cpx_cif))
    model = st[0]

    def parse_cif_chain(cid: str) -> list[dict]:
        ch = model[cid]
        if ch is None:
            raise RuntimeError(f"Chain {cid} missing in complex {cpx_cif.name}")
        out = []
        seen = set()
        for res in ch:
            if res.het_flag == "H":
                continue
            resname = res.name.strip().upper()
            if resname not in AA3_TO_1:
                continue
            rkey = (int(res.seqid.num), str(res.seqid.icode).strip())
            if rkey in seen:
                continue
            heavy = []
            seen_an = set()
            for atom in res:
                elem = atom.element.name.strip().upper()
                if elem in ("H", "D"):
                    continue
                if atom.altloc not in ("\x00", " ", "", "A"):
                    continue
                an = atom.name.strip()
                if an in seen_an:
                    continue
                seen_an.add(an)
                heavy.append([atom.pos.x, atom.pos.y, atom.pos.z])
            if not heavy:
                continue
            seen.add(rkey)
            out.append({
                "aa": AA3_TO_1[resname],
                "resseq": int(res.seqid.num),
                "heavy": np.asarray(heavy, dtype=np.float64),
            })
        return out

    # Collect all heavy atoms of partner protein chains
    partner_xyz_list = []
    partner_res_counts = {}
    for pcid in partner_chains:
        pres = parse_cif_chain(pcid)
        partner_res_counts[pcid] = len(pres)
        for r in pres:
            partner_xyz_list.append(r["heavy"])
    if not partner_xyz_list:
        raise RuntimeError(f"No partner heavy atoms in {cpx_cif.name} chains {partner_chains}")
    partner_xyz = np.concatenate(partner_xyz_list, axis=0)

    # Map each target copy onto canonical sequence with exact residue identity
    L = len(canonical)
    mapped = np.zeros(L, dtype=bool)
    min_dist = np.full(L, np.inf, dtype=np.float64)
    mismatches = []
    copy_stats = []

    for tcid in target_chains:
        tres = parse_cif_chain(tcid)
        tseq = "".join(r["aa"] for r in tres)
        ident, cov_a, cov_t, _ = align_sequences(canonical, tseq, semi_global=False)
        if ident < 0.90:
            raise RuntimeError(f"Complex {cpx_cif.name} target chain {tcid} identity {ident:.3f} < 0.90")
        tool = make_aligner(semi_global=True)
        aln = tool.align(canonical, tseq)[0]
        n_exact = 0
        for i, j in aln.indices.T:
            ii, jj = int(i), int(j)
            if ii < 0 or jj < 0:
                continue
            if canonical[ii] != tseq[jj]:
                mismatches.append((ii + 1, canonical[ii], tcid, tres[jj]["resseq"], tseq[jj]))
                continue
            mapped[ii] = True
            n_exact += 1
            r_heavy = tres[jj]["heavy"]
            d = float(np.linalg.norm(r_heavy[:, None, :] - partner_xyz[None, :, :], axis=-1).min())
            if d < min_dist[ii]:
                min_dist[ii] = d
        copy_stats.append({"chain": tcid, "obs_len": len(tres), "exact_mapped": n_exact, "identity": round(ident, 4)})

    frame = frame.copy()
    frame["mapped"] = mapped
    frame["min_partner_dist"] = np.where(np.isfinite(min_dist), min_dist, np.nan)
    frame["gt_receptor_4p5A"] = mapped & (min_dist <= 4.5)
    frame["gt_receptor_8p0A"] = mapped & (min_dist <= 8.0)

    meta = {
        "target_copies": copy_stats,
        "partner_chains": partner_res_counts,
        "mapped_n": int((frame["has_3d"] & frame["mapped"]).sum()),
        "mismatches": mismatches[:20],
        "n_mismatches": len(mismatches),
    }
    return frame, meta


def top10_mask(outer: pd.DataFrame, column: str, k: int = 10) -> np.ndarray:
    mask = np.zeros(len(outer), dtype=bool)
    vals = outer[column].to_numpy(np.float64)
    finite = np.isfinite(vals)
    order = outer.loc[finite].sort_values([column, "pos"], ascending=[False, True])
    keep = set(int(i) for i in order.head(k).index.to_numpy())
    for i in range(len(outer)):
        if i in keep:
            mask[i] = True
    return mask


def fisher_row(called: np.ndarray, truth: np.ndarray) -> dict:
    called = np.asarray(called, dtype=bool)
    truth = np.asarray(truth, dtype=bool)
    tp = int((called & truth).sum())
    fp = int((called & ~truth).sum())
    fn = int((~called & truth).sum())
    tn = int((~called & ~truth).sum())
    precision = tp / (tp + fp) if tp + fp else float("nan")
    recall = tp / (tp + fn) if tp + fn else float("nan")
    prevalence = (tp + fn) / max(tp + fp + fn + tn, 1)
    enrichment = precision / prevalence if prevalence > 0 and np.isfinite(precision) else float("nan")
    if (tp + fp) == 0 or (tp + fn) == 0 or (fp + tn) == 0:
        p_value = float("nan")
    else:
        p_value = float(fisher_exact([[tp, fp], [fn, tn]], alternative="greater")[1])
    return {
        "tp": tp, "fp": fp, "fn": fn, "tn": tn,
        "precision": precision, "recall": recall, "prevalence": prevalence,
        "enrichment": enrichment, "p": p_value,
        "n": int(len(called)), "contacts": int(truth.sum()), "called": int(called.sum()),
    }


def safe_auroc(score: np.ndarray, truth: np.ndarray) -> float:
    ok = np.isfinite(score)
    score = np.asarray(score, dtype=np.float64)[ok]
    truth = np.asarray(truth)[ok]
    if len(truth) < 2 or int(truth.sum()) == 0 or int(truth.sum()) == len(truth):
        return float("nan")
    return float(roc_auc_score(truth.astype(int), score))


def sample_contiguous_patch(dist: np.ndarray, k: int, rng: np.random.Generator) -> np.ndarray:
    """Sample a contiguous 10.0 A CA patch of exact size k on one target's outer surface."""
    n = dist.shape[0]
    if k >= n:
        return np.arange(n, dtype=int)
    seed = int(rng.integers(0, n))
    nbrs = np.where((dist[seed] <= RADIUS) & (np.arange(n) != seed))[0]
    if len(nbrs) >= k - 1:
        chosen = rng.choice(nbrs, size=k - 1, replace=False)
        return np.concatenate(([seed], chosen))
    patch = [seed] + nbrs.tolist()
    in_patch = np.zeros(n, dtype=bool)
    in_patch[patch] = True
    while len(patch) < k:
        # Outer residues not yet in patch within 10.0 A of any residue in patch
        d_to_patch = dist[patch][:, ~in_patch].min(axis=0)
        rem = np.where(~in_patch)[0]
        frontier = rem[d_to_patch <= RADIUS]
        if len(frontier) > 0:
            nxt = int(rng.choice(frontier))
        else:
            # Connected component smaller than k; add nearest remaining outer residue
            nxt = int(rem[int(np.argmin(d_to_patch))])
        patch.append(nxt)
        in_patch[nxt] = True
    return np.asarray(patch, dtype=int)


def spatial_patch_permutation(
    targets_outer: list[dict],
    obs_tp_4p5: dict[str, int],
    obs_tp_8p0: dict[str, int],
    reps: int = PERM_REPS,
    seed: int = PERM_SEED,
) -> dict:
    """1,000-replicate contiguous 10.0 A CA spatial-patch permutation test across all targets."""
    rng = np.random.default_rng(seed)
    null_4p5 = np.zeros(reps, dtype=int)
    null_8p0 = np.zeros(reps, dtype=int)

    precomp = []
    for item in targets_outer:
        outer = item["outer"]
        ca_by_pos = item["ca_by_pos"]
        xyz = np.asarray([ca_by_pos[int(p)] for p in outer["pos"].astype(int)], dtype=np.float64)
        dist = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
        t45 = outer["gt_receptor_4p5A"].to_numpy(dtype=bool)
        t80 = outer["gt_receptor_8p0A"].to_numpy(dtype=bool)
        k = min(10, len(outer))
        precomp.append((dist, t45, t80, k))

    for r in range(reps):
        tp4 = tp8 = 0
        for dist, t45, t80, k in precomp:
            idx = sample_contiguous_patch(dist, k, rng)
            tp4 += int(t45[idx].sum())
            tp8 += int(t80[idx].sum())
        null_4p5[r] = tp4
        null_8p0[r] = tp8

    out = {
        "replicates": reps,
        "seed": seed,
        "null_mean_tp_4p5": float(null_4p5.mean()),
        "null_mean_tp_8p0": float(null_8p0.mean()),
        "methods": {},
    }
    for m in obs_tp_4p5:
        tp4 = obs_tp_4p5[m]
        tp8 = obs_tp_8p0[m]
        p4 = float((1 + int((null_4p5 >= tp4).sum())) / (1 + reps))
        p8 = float((1 + int((null_8p0 >= tp8).sum())) / (1 + reps))
        out["methods"][m] = {
            "obs_tp_4p5": int(tp4),
            "obs_tp_8p0": int(tp8),
            "p_patch_4p5": p4,
            "p_patch_8p0": p8,
        }
    return out


def method_verdict(pooled_4p5: dict, pooled_8p0: dict, p_patch_8p0: float, mean_auroc_8p0: float) -> str:
    enr8 = np.isfinite(pooled_8p0["enrichment"]) and pooled_8p0["enrichment"] > 1.0 and pooled_8p0["recall"] > 0
    if not enr8:
        return "FAIL"
    enr4 = np.isfinite(pooled_4p5["enrichment"]) and pooled_4p5["enrichment"] > 1.0 and pooled_4p5["recall"] > 0
    sig_fisher = np.isfinite(pooled_8p0["p"]) and pooled_8p0["p"] < 0.05
    sig_patch = np.isfinite(p_patch_8p0) and p_patch_8p0 < 0.05
    auroc_ok = np.isfinite(mean_auroc_8p0) and mean_auroc_8p0 > 0.60
    if enr4 and sig_fisher and sig_patch and auroc_ok:
        return "PASS"
    if sig_fisher or sig_patch:
        return "PARTIAL"
    return "FAIL"


def sanity_check_2j2j() -> dict:
    """Verify gap-tolerant wrapper reproduces existing v4 scores on data/benchmark_known_interfaces/2J2J."""
    print("=== STEP 1 SANITY CHECK ON 2J2J ===", flush=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    apo = ROOT / "data" / "benchmark_known_interfaces" / "apo" / "2J2J_trimer.pdb"
    fasta = ROOT / "data" / "benchmark_known_interfaces" / "Q65914.fasta"
    ref_csv = ROOT / "reports" / "benchmark_v4_testb" / "cav2_2j2j_v4_residues.csv"

    _, canonical = read_fasta(fasta)
    sanity_dir = OUT / "sanity_2J2J"
    frame, ca_by_pos = run_gap_tolerant_features(canonical, apo, "A", sanity_dir, device)

    ref = pd.read_csv(ref_csv).sort_values("pos").reset_index(drop=True)
    frame = frame.sort_values("pos").reset_index(drop=True)
    frame["mapped"] = ref["mapped"].astype(str).str.lower().isin(["1", "true", "t"])
    frame["testb_outer"] = (
        frame["has_3d"]
        & frame["mapped"]
        & np.isfinite(frame["rsa_assembly"])
        & (frame["rsa_assembly"] >= 0.25)
        & np.isfinite(frame["delta_rsa"])
        & (frame["delta_rsa"] < 0.15)
        & (frame["partner_cn8"] < 3)
    )
    frame = add_viral_patch(frame, ca_by_pos, "testb_outer")

    diffs = {}
    for col in ("rsa_monomer", "rsa_assembly", "delta_rsa", "partner_cn8", "z_esm", "z_mpnn_assembly", "s_viral", "s_viral_patch", "p_pesto_assembly", "p_pesto_monomer"):
        a = frame[col].to_numpy(np.float64)
        b = ref[col].to_numpy(np.float64)
        both = np.isfinite(a) & np.isfinite(b)
        max_abs = float(np.abs(a[both] - b[both]).max()) if both.any() else float("nan")
        diffs[col] = max_abs
        print(f"  2J2J max |diff| {col:18s}: {max_abs:.6e}", flush=True)

    label_match = bool((frame["mechanism_label"].astype(str) == ref["mechanism_label"].astype(str)).all())
    print(f"  2J2J mechanism_label exact match: {label_match}", flush=True)
    if diffs["s_viral_patch"] > 1e-2 or diffs["p_pesto_assembly"] > 1e-4 or not label_match:
        raise RuntimeError(f"2J2J sanity check diverged: diffs={diffs} label_match={label_match}")
    sanity_out = {"max_abs_diff": diffs, "mechanism_label_exact_match": label_match, "passed": True}
    (OUT / "sanity_2J2J.json").write_text(json.dumps(sanity_out, indent=2) + "\n", encoding="utf-8")
    return sanity_out


def jsonable(value):
    if isinstance(value, dict):
        return {k: jsonable(v) for k, v in value.items()}
    if isinstance(value, list):
        return [jsonable(v) for v in value]
    if isinstance(value, (np.floating, float)):
        f = float(value)
        return f if np.isfinite(f) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def fmt(value, digits=2) -> str:
    if value is None or not np.isfinite(value):
        return "NA"
    return f"{value:.{digits}f}"


def fmt_p(value) -> str:
    if value is None or not np.isfinite(value):
        return "NA"
    if value < 1e-4:
        return f"{value:.2e}"
    return f"{value:.4f}"


def run_benchmark() -> None:
    manifest, digest = load_verified_manifest()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"=== RUNNING ATOM V4.1 UNSEEN BENCHMARK (device={device}, sha256={digest[:12]}...) ===", flush=True)

    raw_dir = DATA / "raw"
    apo_dir = DATA / "apo"
    fasta_dir = DATA / "fasta"
    raw_dir.mkdir(parents=True, exist_ok=True)
    apo_dir.mkdir(parents=True, exist_ok=True)
    fasta_dir.mkdir(parents=True, exist_ok=True)

    target_rows = []
    targets_outer = []
    outers_all = []

    for pair in manifest["accepted_pairs"]:
        key = pair["key"]
        apo_id = pair["apo_id"]
        cpx_id = pair["cpx_id"]
        canonical = pair["apo_meta"]["entity_sequence"]
        print(f"\n--- {key}: {apo_id} -> {cpx_id} (L={len(canonical)}) ---", flush=True)

        # Save canonical FASTA
        fasta_path = fasta_dir / f"{key}.fasta"
        fasta_path.write_text(f">{apo_id}_entity1 {pair['name']}\n{canonical}\n", encoding="utf-8")

        # Download raw mmCIFs
        apo_cif = download_file(f"https://files.rcsb.org/download/{apo_id}.cif", raw_dir / f"{apo_id}.cif")
        cpx_cif = download_file(f"https://files.rcsb.org/download/{cpx_id}.cif", raw_dir / f"{cpx_id}.cif")

        # Clean apo biological assembly 1
        apo_pdb = clean_apo_from_cif(
            apo_cif, pair["apo_chains"], apo_dir / f"{apo_id}_{pair['apo_oligomer']}.pdb", apo_id
        )

        # Blind feature extraction (ESM-2, ProteinMPNN K=16 mono+asm, RSA mono+asm, PeSTo)
        cache_dir = OUT / "cache" / key
        frame, ca_by_pos = run_gap_tolerant_features(canonical, apo_pdb, "A", cache_dir, device)

        # Ground-truth complex contacts
        frame, gt_meta = compute_ground_truth(
            cpx_cif,
            canonical,
            pair["cpx_meta"]["target_auth_chains"],
            pair["cpx_meta"]["partner_auth_chains"],
            frame,
        )

        # Masks & frozen v4 scores
        geom_outer = (
            frame["has_3d"]
            & np.isfinite(frame["rsa_assembly"])
            & (frame["rsa_assembly"] >= 0.25)
            & np.isfinite(frame["delta_rsa"])
            & (frame["delta_rsa"] < 0.15)
            & (frame["partner_cn8"] < 3)
        )
        glue_geom = (
            frame["has_3d"]
            & np.isfinite(frame["rsa_monomer"])
            & (frame["rsa_monomer"] >= 0.25)
            & ((np.isfinite(frame["delta_rsa"]) & (frame["delta_rsa"] >= 0.15)) | (frame["partner_cn8"] >= 3))
        )
        buried_seam = (
            glue_geom
            & np.isfinite(frame["z_esm"])
            & np.isfinite(frame["rsa_assembly"])
            & (frame["rsa_assembly"] < 0.25)
        )
        frame["geometric_outer"] = geom_outer
        frame["glue_geometry"] = glue_geom
        frame["buried_seam"] = buried_seam
        frame["testb_outer"] = geom_outer & frame["mapped"]

        frame = add_viral_patch(frame, ca_by_pos, "testb_outer")

        outer = frame.loc[frame["testb_outer"]].copy().reset_index(drop=True)
        outer["viral_patch_top10"] = top10_mask(outer, "s_viral_patch", k=10)
        outer["pesto_top10"] = top10_mask(outer, "p_pesto_assembly", k=10)

        # Test A stats
        buried_n = int(buried_seam.sum())
        buried_caught = int((buried_seam & (frame["mechanism_label"] == "Oligomer_Interface_Glue")).sum())
        glue_n = int(glue_geom.sum())
        glue_leaked = int((glue_geom & frame["testb_outer"]).sum())
        p_mono = frame["p_pesto_monomer"].to_numpy(np.float64)
        p_asm = frame["p_pesto_assembly"].to_numpy(np.float64)
        mono_seam_fp = glue_geom.to_numpy() & np.isfinite(p_mono) & (p_mono >= PESTO_CUTOFF)
        asm_seam_hit = glue_geom.to_numpy() & np.isfinite(p_asm) & (p_asm >= PESTO_CUTOFF)
        seam_removed = int((mono_seam_fp & ~geom_outer.to_numpy()).sum())

        test_a = {
            "buried_seam": buried_n,
            "buried_caught": buried_caught,
            "buried_pct": (100.0 * buried_caught / buried_n) if buried_n else 100.0,
            "glue_n": glue_n,
            "glue_leaked_to_outer": glue_leaked,
            "monomer_pesto_seam_fp": int(mono_seam_fp.sum()),
            "assembly_pesto_on_glue": int(asm_seam_hit.sum()),
            "pesto_seam_fp_removed": seam_removed,
            "geometric_outer_n": int(geom_outer.sum()),
            "mapped_outer_n": int(len(outer)),
        }

        # Test B per-target stats
        t45 = outer["gt_receptor_4p5A"].to_numpy(dtype=bool)
        t80 = outer["gt_receptor_8p0A"].to_numpy(dtype=bool)
        methods = {
            "v4_atom_viral_patch": {
                "4.5": fisher_row(outer["viral_patch_top10"].to_numpy(), t45),
                "8.0": fisher_row(outer["viral_patch_top10"].to_numpy(), t80),
            },
            "v4_atom_pesto": {
                "4.5": fisher_row(outer["pesto_top10"].to_numpy(), t45),
                "8.0": fisher_row(outer["pesto_top10"].to_numpy(), t80),
            },
        }
        auroc = {
            "s_viral_patch": {
                "4.5": safe_auroc(outer["s_viral_patch"].to_numpy(np.float64), t45),
                "8.0": safe_auroc(outer["s_viral_patch"].to_numpy(np.float64), t80),
            },
            "p_pesto_assembly": {
                "4.5": safe_auroc(outer["p_pesto_assembly"].to_numpy(np.float64), t45),
                "8.0": safe_auroc(outer["p_pesto_assembly"].to_numpy(np.float64), t80),
            },
            "s_viral_unsmoothed": {
                "4.5": safe_auroc(outer["s_viral"].to_numpy(np.float64), t45),
                "8.0": safe_auroc(outer["s_viral"].to_numpy(np.float64), t80),
            },
            "p_pesto_monomer": {
                "4.5": safe_auroc(outer["p_pesto_monomer"].to_numpy(np.float64), t45),
                "8.0": safe_auroc(outer["p_pesto_monomer"].to_numpy(np.float64), t80),
            },
        }

        frame.to_csv(OUT / f"{key}_residues.csv", index=False)
        outer.to_csv(OUT / f"{key}_outer.csv", index=False)

        target_rows.append({
            "key": key,
            "name": pair["name"],
            "apo_id": apo_id,
            "cpx_id": cpx_id,
            "partner_name": pair["partner_name"],
            "cpx_deposit_date": pair["cpx_meta"]["deposit_date"],
            "gt_meta": gt_meta,
            "test_a": test_a,
            "methods": methods,
            "auroc": auroc,
        })
        targets_outer.append({"key": key, "outer": outer, "ca_by_pos": ca_by_pos})
        outers_all.append(outer)

        print(
            f"  Test A: buried {buried_caught}/{buried_n} ({test_a['buried_pct']:.1f}%), "
            f"leaked {glue_leaked}, PeSTo seam FPs removed {seam_removed}/{test_a['monomer_pesto_seam_fp']}",
            flush=True,
        )
        print(
            f"  Test B (outer={len(outer)}, c4.5={int(t45.sum())}, c8.0={int(t80.sum())}): "
            f"patch AUROC={fmt(auroc['s_viral_patch']['4.5'],3)}/{fmt(auroc['s_viral_patch']['8.0'],3)} "
            f"enr8={fmt(methods['v4_atom_viral_patch']['8.0']['enrichment'])} | "
            f"pesto AUROC={fmt(auroc['p_pesto_assembly']['4.5'],3)}/{fmt(auroc['p_pesto_assembly']['8.0'],3)} "
            f"enr8={fmt(methods['v4_atom_pesto']['8.0']['enrichment'])}",
            flush=True,
        )

    # Pooled Test B
    pooled_df = pd.concat(outers_all, ignore_index=True)
    p_t45 = pooled_df["gt_receptor_4p5A"].to_numpy(dtype=bool)
    p_t80 = pooled_df["gt_receptor_8p0A"].to_numpy(dtype=bool)
    pooled_methods = {
        "v4_atom_viral_patch": {
            "4.5": fisher_row(pooled_df["viral_patch_top10"].to_numpy(), p_t45),
            "8.0": fisher_row(pooled_df["viral_patch_top10"].to_numpy(), p_t80),
        },
        "v4_atom_pesto": {
            "4.5": fisher_row(pooled_df["pesto_top10"].to_numpy(), p_t45),
            "8.0": fisher_row(pooled_df["pesto_top10"].to_numpy(), p_t80),
        },
    }
    pooled_auroc = {
        "s_viral_patch": {
            "4.5": safe_auroc(pooled_df["s_viral_patch"].to_numpy(np.float64), p_t45),
            "8.0": safe_auroc(pooled_df["s_viral_patch"].to_numpy(np.float64), p_t80),
        },
        "p_pesto_assembly": {
            "4.5": safe_auroc(pooled_df["p_pesto_assembly"].to_numpy(np.float64), p_t45),
            "8.0": safe_auroc(pooled_df["p_pesto_assembly"].to_numpy(np.float64), p_t80),
        },
    }
    mean_auroc = {
        "v4_atom_viral_patch": {
            "4.5": float(np.nanmean([r["auroc"]["s_viral_patch"]["4.5"] for r in target_rows])),
            "8.0": float(np.nanmean([r["auroc"]["s_viral_patch"]["8.0"] for r in target_rows])),
        },
        "v4_atom_pesto": {
            "4.5": float(np.nanmean([r["auroc"]["p_pesto_assembly"]["4.5"] for r in target_rows])),
            "8.0": float(np.nanmean([r["auroc"]["p_pesto_assembly"]["8.0"] for r in target_rows])),
        },
    }

    # 1,000-replicate contiguous 10.0 A CA spatial-patch permutation test
    perm = spatial_patch_permutation(
        targets_outer,
        obs_tp_4p5={m: pooled_methods[m]["4.5"]["tp"] for m in pooled_methods},
        obs_tp_8p0={m: pooled_methods[m]["8.0"]["tp"] for m in pooled_methods},
    )

    method_verdicts = {}
    for m in ("v4_atom_viral_patch", "v4_atom_pesto"):
        method_verdicts[m] = method_verdict(
            pooled_methods[m]["4.5"],
            pooled_methods[m]["8.0"],
            perm["methods"][m]["p_patch_8p0"],
            mean_auroc[m]["8.0"],
        )

    if len(target_rows) < 2:
        final_verdict = "INCONCLUSIVE"
    elif "PASS" in method_verdicts.values():
        final_verdict = "PASS"
    elif "PARTIAL" in method_verdicts.values():
        final_verdict = "PARTIAL"
    else:
        final_verdict = "FAIL"

    # Pooled Test A
    tot_buried = sum(r["test_a"]["buried_seam"] for r in target_rows)
    tot_caught = sum(r["test_a"]["buried_caught"] for r in target_rows)
    pooled_a = {
        "buried_seam": tot_buried,
        "buried_caught": tot_caught,
        "buried_pct": (100.0 * tot_caught / tot_buried) if tot_buried else 100.0,
        "glue_n": sum(r["test_a"]["glue_n"] for r in target_rows),
        "glue_leaked_to_outer": sum(r["test_a"]["glue_leaked_to_outer"] for r in target_rows),
        "monomer_pesto_seam_fp": sum(r["test_a"]["monomer_pesto_seam_fp"] for r in target_rows),
        "assembly_pesto_on_glue": sum(r["test_a"]["assembly_pesto_on_glue"] for r in target_rows),
        "pesto_seam_fp_removed": sum(r["test_a"]["pesto_seam_fp_removed"] for r in target_rows),
        "geometric_outer_n": sum(r["test_a"]["geometric_outer_n"] for r in target_rows),
        "mapped_outer_n": sum(r["test_a"]["mapped_outer_n"] for r in target_rows),
    }

    summary = {
        "manifest_sha256": digest,
        "n_targets": len(target_rows),
        "targets": target_rows,
        "pooled_test_a": pooled_a,
        "pooled_test_b": pooled_methods,
        "pooled_auroc": pooled_auroc,
        "mean_per_protein_auroc": mean_auroc,
        "spatial_patch_permutation": perm,
        "method_verdicts": method_verdicts,
        "final_verdict": final_verdict,
    }
    (OUT / "v4_1_results.json").write_text(json.dumps(jsonable(summary), indent=2) + "\n", encoding="utf-8")
    write_report(manifest, summary)
    write_figure(summary)
    print(f"\n=== FINAL TEST B VERDICT: {final_verdict} ===", flush=True)
    for m, v in method_verdicts.items():
        pm = pooled_methods[m]
        pp = perm["methods"][m]
        print(
            f"  {m:22s}: {v:8s} | enr4.5={fmt(pm['4.5']['enrichment'])} (p={fmt_p(pm['4.5']['p'])}, p_patch={fmt_p(pp['p_patch_4p5'])}) | "
            f"enr8.0={fmt(pm['8.0']['enrichment'])} (p={fmt_p(pm['8.0']['p'])}, p_patch={fmt_p(pp['p_patch_8p0'])}) | "
            f"mean AUROC={fmt(mean_auroc[m]['4.5'],3)}/{fmt(mean_auroc[m]['8.0'],3)}",
            flush=True,
        )


def write_report(manifest: dict, summary: dict) -> None:
    lines = [
        "# atom v4.1 — Unseen Homo-Oligomer vs. Hetero-Complex Benchmark",
        "",
        f"- **Manifest:** `reports/benchmark_v4_1_unseen/manifest_v4_1.json` (locked before running any models or ground-truth contacts)",
        f"- **Manifest SHA-256:** `{summary['manifest_sha256']}`",
        f"- **Targets:** {summary['n_targets']} distinct veterinary / livestock / agricultural protein families, zero overlap with prior benchmarks",
        "- **Frozen v4 methods (zero parameter fitting):** `v4_atom_viral_patch` (`s_viral = z_esm + z_mpnn_assembly`, `10.0 Å` Cα outer mean, Top-10) and `v4_atom_pesto` (`PeSTo i_v4_1` channel 0 on intact biological assembly, structural outer mask, Top-10).",
        "",
        "## 1. Locked Unseen PDB Pairs",
        "",
        "| # | Target | Apo PDB (BA1) | Modeled A | Bound Complex (Deposition) | Partner | Identity / Cov |",
        "|--:|:-------|:--------------|----------:|:---------------------------|:--------|---------------:|",
    ]
    for i, pair in enumerate(manifest["accepted_pairs"], 1):
        am = pair["apo_meta"]
        cm = pair["cpx_meta"]
        al = pair["alignment"]
        lines.append(
            f"| {i} | {pair['name']} ({am['organism']}) | `{pair['apo_id']}` ({am['ba1_instances']}-mer, L={am['entity_length']}, {am['resolution']:.2f} Å) | "
            f"{am['chainA_modeled_coverage']:.1%} | `{pair['cpx_id']}` ({cm['deposit_date']}, {cm['resolution']:.2f} Å) | "
            f"{pair['partner_name']} | {al['identity']:.1%} / {min(al['coverage_apo'], al['coverage_cpx']):.1%} |"
        )
    lines += [
        "",
        "## 2. Test A — Oligomer-Seam Masking & PeSTo Seam Leakage",
        "",
        "| Target | Buried Seam Caught | Seam Leaked to Outer | Monomer PeSTo (≥0.50) Seam FPs | Assembly PeSTo on Glue | Seam FPs Removed | Mapped Outer n |",
        "|:-------|-------------------:|---------------------:|-------------------------------:|-----------------------:|-----------------:|---------------:|",
    ]
    for row in summary["targets"]:
        a = row["test_a"]
        lines.append(
            f"| {row['name']} (`{row['apo_id']}`) | {a['buried_caught']}/{a['buried_seam']} ({a['buried_pct']:.1f}%) | "
            f"{a['glue_leaked_to_outer']} | {a['monomer_pesto_seam_fp']} | {a['assembly_pesto_on_glue']} | "
            f"{a['pesto_seam_fp_removed']} | {a['mapped_outer_n']} |"
        )
    pa = summary["pooled_test_a"]
    lines.append(
        f"| **Pooled** | **{pa['buried_caught']}/{pa['buried_seam']} ({pa['buried_pct']:.1f}%)** | "
        f"**{pa['glue_leaked_to_outer']}** | **{pa['monomer_pesto_seam_fp']}** | **{pa['assembly_pesto_on_glue']}** | "
        f"**{pa['pesto_seam_fp_removed']}** | **{pa['mapped_outer_n']}** |"
    )

    lines += [
        "",
        "## 3. Test B — Outer Interface Recovery (Pooled Top-10, Fisher & 1,000-Replicate Spatial Patch Permutation)",
        "",
        f"Spatial-patch permutation test: `{summary['spatial_patch_permutation']['replicates']}` replicates (`seed={summary['spatial_patch_permutation']['seed']}`), contiguous `10.0 Å` Cα patches matching Top-10 call size per target.",
        "",
        "| Method | Calls | P/R 4.5 Å | Enr 4.5 Å | Fisher p 4.5 Å | Patch p 4.5 Å | P/R 8.0 Å | Enr 8.0 Å | Fisher p 8.0 Å | Patch p 8.0 Å | Mean AUROC 4.5/8.0 | Method Status |",
        "|:-------|------:|:----------|----------:|---------------:|--------------:|:----------|----------:|---------------:|--------------:|-------------------:|:--------------|",
    ]
    for m in ("v4_atom_viral_patch", "v4_atom_pesto"):
        r4 = summary["pooled_test_b"][m]["4.5"]
        r8 = summary["pooled_test_b"][m]["8.0"]
        pp = summary["spatial_patch_permutation"]["methods"][m]
        ma = summary["mean_per_protein_auroc"][m]
        lines.append(
            f"| `{m}` | {r8['called']} | {fmt(r4['precision'])} / {fmt(r4['recall'])} | {fmt(r4['enrichment'])} | "
            f"{fmt_p(r4['p'])} | {fmt_p(pp['p_patch_4p5'])} | "
            f"{fmt(r8['precision'])} / {fmt(r8['recall'])} | {fmt(r8['enrichment'])} | "
            f"{fmt_p(r8['p'])} | {fmt_p(pp['p_patch_8p0'])} | "
            f"{fmt(ma['4.5'], 3)} / {fmt(ma['8.0'], 3)} | **{summary['method_verdicts'][m]}** |"
        )

    lines += [
        "",
        "## 4. Per-Protein Outer-Surface AUROCs & Top-10 Breakdown",
        "",
        "| Target | Outer n | Contacts 4.5/8.0 | `s_viral_patch` AUROC 4.5/8.0 | `s_viral_patch` Enr 8.0 | `p_pesto_assembly` AUROC 4.5/8.0 | `p_pesto_assembly` Enr 8.0 |",
        "|:-------|--------:|-----------------:|------------------------------:|------------------------:|---------------------------------:|---------------------------:|",
    ]
    for row in summary["targets"]:
        r4 = row["methods"]["v4_atom_viral_patch"]["4.5"]
        r8_vp = row["methods"]["v4_atom_viral_patch"]["8.0"]
        r8_pe = row["methods"]["v4_atom_pesto"]["8.0"]
        au = row["auroc"]
        lines.append(
            f"| {row['name']} (`{row['apo_id']}`→`{row['cpx_id']}`) | {r4['n']} | {r4['contacts']} / {r8_vp['contacts']} | "
            f"{fmt(au['s_viral_patch']['4.5'], 3)} / {fmt(au['s_viral_patch']['8.0'], 3)} | {fmt(r8_vp['enrichment'])} | "
            f"{fmt(au['p_pesto_assembly']['4.5'], 3)} / {fmt(au['p_pesto_assembly']['8.0'], 3)} | {fmt(r8_pe['enrichment'])} |"
        )
    lines.append(
        f"| **Mean / Pooled** | **{pa['mapped_outer_n']}** | **{summary['pooled_test_b']['v4_atom_viral_patch']['4.5']['contacts']} / {summary['pooled_test_b']['v4_atom_viral_patch']['8.0']['contacts']}** | "
        f"**{fmt(summary['mean_per_protein_auroc']['v4_atom_viral_patch']['4.5'], 3)} / {fmt(summary['mean_per_protein_auroc']['v4_atom_viral_patch']['8.0'], 3)}** | "
        f"**{fmt(summary['pooled_test_b']['v4_atom_viral_patch']['8.0']['enrichment'])}** | "
        f"**{fmt(summary['mean_per_protein_auroc']['v4_atom_pesto']['4.5'], 3)} / {fmt(summary['mean_per_protein_auroc']['v4_atom_pesto']['8.0'], 3)}** | "
        f"**{fmt(summary['pooled_test_b']['v4_atom_pesto']['8.0']['enrichment'])}** |"
    )

    lines += [
        "",
        f"## 5. Final Verdict: **{summary['final_verdict']}**",
        "",
    ]
    (OUT / "V4_1_UNSEEN_REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_figure(summary: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    labels = [r["apo_id"] for r in summary["targets"]]
    x = np.arange(len(labels))

    ax = axes[0]
    w = 0.36
    ax.bar(x - w / 2, [r["test_a"]["monomer_pesto_seam_fp"] for r in summary["targets"]], w, color="#C44536", label="Monomer PeSTo ≥0.50 on glue")
    ax.bar(x + w / 2, [r["test_a"]["pesto_seam_fp_removed"] for r in summary["targets"]], w, color="#1B4F72", label="Removed by assembly mask")
    ax.set_xticks(x, labels)
    ax.set_ylabel("Residues")
    ax.set_title("Test A — PeSTo seam FPs removed")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    ax.bar(x - w / 2, [r["auroc"]["s_viral_patch"]["8.0"] for r in summary["targets"]], w, color="#B9770E", label="s_viral_patch AUROC (8 Å)")
    ax.bar(x + w / 2, [r["auroc"]["p_pesto_assembly"]["8.0"] for r in summary["targets"]], w, color="#148F77", label="p_pesto_assembly AUROC (8 Å)")
    ax.axhline(0.50, color="#666666", lw=0.8, ls="--")
    ax.axhline(0.60, color="#1B4F72", lw=0.8, ls=":")
    ax.set_xticks(x, labels)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Outer-surface AUROC (8.0 Å)")
    ax.set_title("Test B — Per-protein outer AUROC")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(OUT / "v4_1_unseen_summary.png", dpi=200)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="atom v4.1 unseen homo-oligomer benchmark")
    ap.add_argument("--lock", action="store_true", help="Query RCSB metadata and lock manifest_v4_1.json + SHA-256")
    ap.add_argument("--sanity", action="store_true", help="Run 2J2J gap-tolerant wrapper sanity check")
    ap.add_argument("--run", action="store_true", help="Run blind benchmark on locked unseen pairs")
    args = ap.parse_args()
    if not (args.lock or args.sanity or args.run):
        args.lock = args.sanity = args.run = True
    if args.lock:
        lock_manifest()
    if args.sanity:
        sanity_check_2j2j()
    if args.run:
        run_benchmark()


if __name__ == "__main__":
    main()
