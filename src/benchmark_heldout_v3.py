"""Blind held-out v3 ablation. Does not modify the frozen v2 scanner.

Targets and PASS/FAIL bars are locked in
reports/benchmark_heldout_v3/heldout_manifest.json before this script
reads co-crystal distances or the caller runs ESM-2 / ProteinMPNN.
"""
from __future__ import annotations

import json
import sys
import urllib.request
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from scipy.stats import fisher_exact
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.atom_universal_scanner import _zscore, detect_assembly  # noqa: E402

DATA = ROOT / "data" / "benchmark_heldout_v3"
RAW = DATA / "raw"
OUT = ROOT / "reports" / "benchmark_heldout_v3"
DEV = ROOT / "reports" / "benchmark_known_interfaces"
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}
TARGETS = (
    {
        "key": "vsv_5i2s",
        "name": "VSV G",
        "apo_id": "5I2S",
        "apo_file": "5I2S.pdb1",
        "chain_map": ((1, "A", "A"), (2, "A", "B"), (3, "A", "C")),
        "fasta_mode": "entity",
        "entity_pdb": "5I2S",
        "crystal_id": "5OYL",
        "crystal_file": "5OYL.pdb",
        "oligomer": "trimer",
        "organism": "Vesicular stomatitis Indiana virus",
        "receptor": "human LDLR CR2",
    },
    {
        "key": "hev_2x9m",
        "name": "Hendra G",
        "apo_id": "2X9M",
        "apo_file": "2X9M.pdb",
        "chain_map": ((1, "B", "A"), (1, "D", "B")),
        "fasta_mode": "uniprot",
        "uniprot_file": "O89343.fasta",
        "crystal_id": "2VSK",
        "crystal_file": "2VSK.pdb",
        "oligomer": "dimer",
        "organism": "Henipavirus hendraense",
        "receptor": "human ephrin-B2",
    },
    {
        "key": "t1l_4xc5",
        "name": "MRV-1 Lang sigma1",
        "apo_id": "4XC5",
        "apo_file": "4XC5.pdb",
        "chain_map": ((1, "A", "A"), (1, "B", "B"), (1, "C", "C")),
        "fasta_mode": "entity",
        "entity_pdb": "4XC5",
        "crystal_id": "4ODB",
        "crystal_file": "4ODB.pdb",
        "oligomer": "trimer",
        "organism": "Mammalian orthoreovirus 1 Lang",
        "receptor": "human JAM-A",
    },
)
DEV_TABLES = (
    ("cav2_2j2j_residues.csv", "CAV-2 2J2J"),
    ("reovirus_1kke_residues.csv", "Reovirus T3D 1KKE"),
    ("mnov_3lq6_residues.csv", "MNoV 3LQ6"),
)


def read_fasta(path: Path) -> str:
    return "".join(
        line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line and not line.startswith(">")
    )


def fetch_entity_sequence(pdb: str) -> str:
    cache = RAW / f"{pdb}_entity.fasta"
    if cache.exists():
        return read_fasta(cache)
    url = f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/1"
    req = urllib.request.Request(url, headers={"User-Agent": "atom-heldout/0.1"})
    with urllib.request.urlopen(req, timeout=60) as response:
        payload = json.load(response)
    seq = "".join((payload.get("entity_poly", {}).get("pdbx_seq_one_letter_code_can") or "").split())
    cache.write_text(f">{pdb} polymer entity 1\n{seq}\n", encoding="utf-8")
    return seq


def iter_atoms(path: Path):
    model = 1
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL"):
            parts = line.split()
            model = int(parts[-1]) if parts[-1].isdigit() else model
            continue
        if not line.startswith("ATOM"):
            continue
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not element:
            element = "".join(ch for ch in line[12:16] if ch.isalpha())[:1]
        if element == "H":
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        resname = line[17:20].strip()
        if resname not in AA3:
            continue
        yield {
            "model": model,
            "atom": line[12:16],
            "alt": alt,
            "resname": resname,
            "aa": AA3[resname],
            "chain": line[21],
            "resseq": int(line[22:26]),
            "icode": line[26],
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64),
            "occ": line[54:60] if len(line) >= 60 else "  1.00",
            "bfac": line[60:66] if len(line) >= 66 else "  0.00",
            "element": element if element in {"C", "N", "O", "S"} else "C",
        }


def residues_of(path: Path, chain: str, model: int = 1):
    grouped: dict[tuple, dict] = {}
    order: list[tuple] = []
    for atom in iter_atoms(path):
        if atom["model"] != model or atom["chain"] != chain:
            continue
        key = (atom["resseq"], atom["icode"])
        if key not in grouped:
            grouped[key] = {"key": key, "aa": atom["aa"], "atoms": []}
            order.append(key)
        bucket = grouped[key]
        if any(item["atom"] == atom["atom"] and item["alt"] == " " for item in bucket["atoms"]) and atom["alt"] != " ":
            continue
        kept = [item for item in bucket["atoms"] if item["atom"] != atom["atom"] or item["alt"] == " "]
        bucket["atoms"] = kept + [atom]
    return [grouped[key] for key in order]


def write_apo(spec: dict) -> Path:
    src = RAW / spec["apo_file"]
    dest = DATA / "apo" / f"{spec['apo_id']}_{spec['oligomer']}.pdb"
    dest.parent.mkdir(parents=True, exist_ok=True)
    chains = ", ".join(dest_id for _model, _src, dest_id in spec["chain_map"])
    lines = [
        f"HEADER    ATOM HELDOUT APO {spec['apo_id']}",
        "REMARK   1 Clean biological assembly 1 for the frozen v2 scanner.",
        f"REMARK   1 Source {spec['apo_file']}. HETATM, water, hydrogens, and non-A altlocs removed.",
        "REMARK 350 BIOMOLECULE: 1",
        f"REMARK 350 APPLY THE FOLLOWING TO CHAINS: {chains}",
        "REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000",
        "REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000",
        "REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000",
    ]
    serial = 0
    for src_model, src_chain, dest_chain in spec["chain_map"]:
        for residue in residues_of(src, src_chain, src_model):
            for atom in residue["atoms"]:
                serial += 1
                atom_field = atom["atom"]
                if len(atom_field) < 4:
                    atom_field = atom_field.rjust(4)
                try:
                    occ = float(atom["occ"])
                    bfac = float(atom["bfac"])
                except ValueError:
                    occ, bfac = 1.0, 0.0
                x, y, z = atom["xyz"]
                lines.append(
                    f"ATOM  {serial:5d} {atom_field} {atom['resname']:>3s} {dest_chain}{atom['resseq']:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bfac:6.2f}          {atom['element']:>2s}"
                )
    lines.append("END")
    dest.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return dest


def choose_fasta(spec: dict, apo_seq: str) -> Path:
    dest = DATA / f"{spec['key']}.fasta"
    if spec["fasta_mode"] == "uniprot":
        text = (RAW / spec["uniprot_file"]).read_text(encoding="utf-8")
        seq = "".join(line.strip() for line in text.splitlines() if line and not line.startswith(">"))
        if apo_seq not in seq:
            raise RuntimeError(f"{spec['apo_id']} chain A is not an exact UniProt substring")
        dest.write_text(text if text.endswith("\n") else text + "\n", encoding="utf-8")
        return dest
    seq = fetch_entity_sequence(spec["entity_pdb"])
    if apo_seq not in seq:
        raise RuntimeError(f"{spec['apo_id']} chain A is not an exact RCSB entity substring")
    dest.write_text(f">{spec['entity_pdb']} polymer entity 1\n{seq}\n", encoding="utf-8")
    return dest


def prepare() -> None:
    for spec in TARGETS:
        dest = write_apo(spec)
        assembly, source = detect_assembly(dest, "A", None)
        expected = [dest_id for _model, _src, dest_id in spec["chain_map"]]
        if source != "remark350" or assembly != expected:
            raise RuntimeError(f"{spec['apo_id']} assembly {assembly} via {source}, expected {expected}")
        residues = {chain: residues_of(dest, chain) for chain in assembly}
        seq_a = "".join(row["aa"] for row in residues["A"])
        fasta = choose_fasta(spec, seq_a)
        print(
            f"{spec['apo_id']} chains {assembly} via {source} "
            f"lengths {{ {', '.join(f'{c}:{len(rows)}' for c, rows in residues.items())} }} "
            f"fasta {fasta.name}"
        )


def aligner() -> PairwiseAligner:
    tool = PairwiseAligner()
    tool.mode = "global"
    tool.match_score = 1
    tool.mismatch_score = -1
    tool.open_gap_score = -2
    tool.extend_gap_score = -0.5
    return tool


def chain_sequence(path: Path) -> dict[str, list[dict]]:
    chains = sorted({atom["chain"] for atom in iter_atoms(path)})
    return {chain: residues_of(path, chain) for chain in chains}


def min_distance(residue_atoms: np.ndarray, receptor: np.ndarray) -> float:
    if len(residue_atoms) == 0 or len(receptor) == 0:
        return float("inf")
    diff = residue_atoms[:, None, :] - receptor[None, :, :]
    return float(np.sqrt((diff * diff).sum(axis=-1).min()))


def ground_truth(spec: dict, scan: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    fasta = read_fasta(DATA / f"{spec['key']}.fasta")
    apo_path = DATA / "apo" / f"{spec['apo_id']}_{spec['oligomer']}.pdb"
    apo_rows = residues_of(apo_path, "A")
    apo_seq = "".join(row["aa"] for row in apo_rows)
    start0 = fasta.find(apo_seq)
    if start0 < 0:
        raise RuntimeError(f"{spec['apo_id']} chain A sequence is not in its FASTA")
    by_chain = chain_sequence(RAW / spec["crystal_file"])
    tool = aligner()
    pathogen = []
    receptor_chains = []
    for chain, rows in by_chain.items():
        seq = "".join(row["aa"] for row in rows)
        if not seq:
            continue
        alignment = tool.align(apo_seq, seq)[0]
        identical = 0
        compared = 0
        for apo_i, cry_i in alignment.indices.T:
            if apo_i < 0 or cry_i < 0:
                continue
            compared += 1
            if apo_seq[int(apo_i)] == seq[int(cry_i)]:
                identical += 1
        identity = identical / compared if compared else 0.0
        if identity >= 0.9 and compared >= 0.8 * len(seq):
            pathogen.append((chain, rows, seq, alignment))
        else:
            receptor_chains.append(chain)
    if not pathogen or not receptor_chains:
        raise RuntimeError(f"{spec['crystal_id']} pathogen/receptor split failed")
    receptor_xyz = [
        atom["xyz"]
        for chain in receptor_chains
        for row in by_chain[chain]
        for atom in row["atoms"]
    ]
    receptor = np.vstack(receptor_xyz)
    flags = {
        pos: {"mapped": False, "d4": False, "d8": False}
        for pos in range(start0 + 1, start0 + len(apo_seq) + 1)
    }
    mismatches = []
    for chain, rows, seq, alignment in pathogen:
        for apo_i, cry_i in alignment.indices.T:
            if apo_i < 0 or cry_i < 0:
                continue
            apo_i = int(apo_i)
            cry_i = int(cry_i)
            pos = start0 + apo_i + 1
            if apo_seq[apo_i] != seq[cry_i]:
                mismatches.append((pos, apo_seq[apo_i], chain, rows[cry_i]["key"][0], seq[cry_i]))
                continue
            xyz = np.vstack([atom["xyz"] for atom in rows[cry_i]["atoms"]])
            dist = min_distance(xyz, receptor)
            flags[pos]["mapped"] = True
            flags[pos]["d4"] = flags[pos]["d4"] or dist <= 4.5
            flags[pos]["d8"] = flags[pos]["d8"] or dist <= 8.0
    out = scan.copy()
    out["mapped"] = False
    out["gt_receptor_4p5A"] = False
    out["gt_receptor_8p0A"] = False
    for pos, item in flags.items():
        mask = out["pos"] == pos
        out.loc[mask, "mapped"] = item["mapped"]
        out.loc[mask, "gt_receptor_4p5A"] = item["d4"]
        out.loc[mask, "gt_receptor_8p0A"] = item["d8"]
    glue = (
        out["has_3d"]
        & np.isfinite(out["rsa_monomer"])
        & (out["rsa_monomer"] >= 0.25)
        & (
            (np.isfinite(out["delta_rsa"]) & (out["delta_rsa"] >= 0.15))
            | (out["partner_cn8"] >= 3)
        )
    )
    out["gt_oligomer_glue"] = glue
    meta = {
        "pathogen_chains": [chain for chain, *_rest in pathogen],
        "receptor_chains": receptor_chains,
        "mismatches": mismatches,
        "mapped_n": int(out["mapped"].sum()),
        "apo_span": (start0 + 1, start0 + len(apo_seq)),
    }
    return out, meta


def as_bool(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series
    return series.astype(str).str.lower().isin(["1", "true", "t"])


def add_assembly_z(frame: pd.DataFrame) -> pd.DataFrame:
    frame = frame.copy()
    if "z_mpnn_assembly" in frame.columns and frame["z_mpnn_assembly"].notna().any():
        return frame
    covered = frame["has_3d"].to_numpy() & np.isfinite(frame["mean_mpnn_assembly_llr"].to_numpy(np.float64))
    z = np.full(len(frame), np.nan)
    if int(covered.sum()) >= 2:
        z[covered] = _zscore(frame.loc[covered, "mean_mpnn_assembly_llr"].to_numpy(np.float64))
    frame["z_mpnn_assembly"] = z
    return frame


def monomer_outer(frame: pd.DataFrame) -> pd.Series:
    return (
        frame["has_3d"]
        & np.isfinite(frame["rsa_monomer"])
        & (frame["rsa_monomer"] >= 0.25)
        & np.isfinite(frame["z_esm"])
        & (frame["z_esm"] <= -0.75)
        & np.isfinite(frame["evo_minus_pocket"])
        & (frame["evo_minus_pocket"] <= -0.50)
    )


def structural_outer(frame: pd.DataFrame) -> pd.Series:
    return (
        frame["has_3d"]
        & frame["mapped"]
        & np.isfinite(frame["rsa_assembly"])
        & (frame["rsa_assembly"] >= 0.25)
        & np.isfinite(frame["delta_rsa"])
        & (frame["delta_rsa"] < 0.15)
        & (frame["partner_cn8"] < 3)
    )


def v2_call(frame: pd.DataFrame) -> pd.Series:
    return (
        structural_outer(frame)
        & np.isfinite(frame["z_esm"])
        & (frame["z_esm"] <= -0.75)
        & np.isfinite(frame["evo_minus_pocket"])
        & (frame["evo_minus_pocket"] <= -0.50)
        & np.isfinite(frame["delta_mpnn"])
        & (frame["delta_mpnn"] > -1.0)
    )


def v3_call(frame: pd.DataFrame) -> pd.Series:
    return (
        structural_outer(frame)
        & np.isfinite(frame["evo_minus_pocket"])
        & (frame["evo_minus_pocket"] <= -0.50)
        & np.isfinite(frame["delta_mpnn"])
        & (frame["delta_mpnn"] > -1.0)
    )


def fisher_row(called: np.ndarray, truth: np.ndarray) -> dict:
    called = called.astype(bool)
    truth = truth.astype(bool)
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
        "precision": precision, "recall": recall,
        "prevalence": prevalence, "enrichment": enrichment,
        "p": p_value, "n": int(len(called)), "contacts": int(truth.sum()),
        "called": int(called.sum()),
    }


def safe_auroc(score: np.ndarray, truth: np.ndarray) -> float:
    ok = np.isfinite(score)
    score = score[ok]
    truth = np.asarray(truth)[ok]
    if len(truth) < 2 or int(truth.sum()) == 0 or int(truth.sum()) == len(truth):
        return float("nan")
    return float(roc_auc_score(truth.astype(int), score))


def fmt(value, digits=2) -> str:
    if value is None or not np.isfinite(value):
        return "NA"
    return f"{value:.{digits}f}"


def pr(row: dict) -> str:
    return f"{fmt(row['precision'])} / {fmt(row['recall'])}"


def top10_mask(outer: pd.DataFrame) -> np.ndarray:
    mask = np.zeros(len(outer), dtype=bool)
    ranked = outer.reset_index(drop=True)
    finite = np.isfinite(ranked["evo_minus_pocket"].to_numpy(np.float64))
    order = ranked.loc[finite].sort_values(["evo_minus_pocket", "pos"], ascending=[True, True])
    keep = order.head(10).index.to_numpy()
    mask[keep] = True
    return mask


def diagnose_a(rows: list[dict]) -> str:
    pooled = rows[-1]
    contributors = sum(row["eliminated"] > 0 for row in rows[:-1])
    if (
        pooled["buried_seam"] > 0
        and pooled["buried_caught"] == pooled["buried_seam"]
        and pooled["glue_called_true_outer"] == 0
        and contributors >= 2
    ):
        return "PASS"
    return "FAIL"


def call_status(row8: dict, row4: dict) -> str:
    enriched_8 = np.isfinite(row8["enrichment"]) and row8["enrichment"] > 1.0 and np.isfinite(row8["recall"]) and row8["recall"] > 0
    if not enriched_8:
        return "FAIL"
    enriched_4 = np.isfinite(row4["enrichment"]) and row4["enrichment"] > 1.0
    significant = np.isfinite(row8["p"]) and row8["p"] < 0.05
    if enriched_4 and significant:
        return "PASS"
    return "MIXED"


def diagnose_b(status_gate: str, status_top: str) -> str:
    if "PASS" in (status_gate, status_top):
        return "PASS"
    if "MIXED" in (status_gate, status_top):
        return "MIXED"
    return "FAIL"


def auroc_block(frame: pd.DataFrame) -> dict:
    truth4 = frame["gt_receptor_4p5A"].to_numpy()
    truth8 = frame["gt_receptor_8p0A"].to_numpy()
    z_esm = frame["z_esm"].to_numpy(np.float64)
    evo = frame["evo_minus_pocket"].to_numpy(np.float64)
    z_asm = frame["z_mpnn_assembly"].to_numpy(np.float64)
    scores = {
        "-z_esm": -z_esm,
        "+z_esm": z_esm,
        "-evo_minus_pocket": -evo,
        "-z_mpnn_assembly": -z_asm,
        "+z_mpnn_assembly": z_asm,
    }
    out = {}
    for name, score in scores.items():
        out[name] = {"4.5": safe_auroc(score, truth4), "8.0": safe_auroc(score, truth8)}
    return out


def score_target(spec: dict) -> tuple[dict, pd.DataFrame]:
    scan_path = OUT / spec["key"] / "vp28_residue_hotspots.csv"
    if not scan_path.exists():
        raise RuntimeError(f"Missing scanner output {scan_path}")
    scan = pd.read_csv(scan_path)
    frame, meta = ground_truth(spec, scan)
    frame = add_assembly_z(frame)
    frame["has_3d"] = as_bool(frame["has_3d"])
    frame["monomer_outer"] = monomer_outer(frame)
    frame["structural_outer"] = structural_outer(frame)
    frame["v2_outer"] = v2_call(frame)
    frame["v3_no_esm_gate"] = v3_call(frame)
    frame["v3_top10"] = False
    outer_idx = frame.index[frame["structural_outer"]]
    if len(outer_idx):
        mask = top10_mask(frame.loc[outer_idx])
        frame.loc[outer_idx[mask], "v3_top10"] = True
    frame["target"] = spec["key"]
    keep = [
        "pos", "wt_aa", "has_3d", "rsa_monomer", "rsa_assembly", "delta_rsa", "partner_cn8",
        "z_esm", "z_mpnn", "z_mpnn_assembly", "delta_mpnn", "evo_minus_pocket", "mechanism_label",
        "monomer_outer", "structural_outer", "v2_outer", "v3_no_esm_gate", "v3_top10",
        "gt_oligomer_glue", "gt_receptor_4p5A", "gt_receptor_8p0A", "mapped",
    ]
    frame[keep].to_csv(OUT / f"{spec['key']}_residues.csv", index=False)
    buried = (
        frame["gt_oligomer_glue"]
        & frame["has_3d"]
        & np.isfinite(frame["z_esm"])
        & np.isfinite(frame["rsa_assembly"])
        & (frame["rsa_assembly"] < 0.25)
    )
    caught = buried & (frame["mechanism_label"] == "Oligomer_Interface_Glue")
    eliminated = frame["monomer_outer"] & frame["gt_oligomer_glue"] & (frame["mechanism_label"] != "True_Outer_Receptor_Target")
    glue_called_outer = frame["gt_oligomer_glue"] & (frame["mechanism_label"] == "True_Outer_Receptor_Target")
    outer = frame[frame["structural_outer"]].copy()
    stats = {
        "spec": spec,
        "meta": meta,
        "buried_seam": int(buried.sum()),
        "buried_caught": int(caught.sum()),
        "glue_all": int(frame["gt_oligomer_glue"].sum()),
        "glue_label": int((frame["mechanism_label"] == "Oligomer_Interface_Glue").sum()),
        "monomer_outer_n": int(frame["monomer_outer"].sum()),
        "eliminated": int(eliminated.sum()),
        "glue_called_true_outer": int(glue_called_outer.sum()),
        "outer_n": int(len(outer)),
        "v2": {
            "4.5": fisher_row(outer["v2_outer"].to_numpy(), outer["gt_receptor_4p5A"].to_numpy()),
            "8.0": fisher_row(outer["v2_outer"].to_numpy(), outer["gt_receptor_8p0A"].to_numpy()),
        },
        "v3_no_esm_gate": {
            "4.5": fisher_row(outer["v3_no_esm_gate"].to_numpy(), outer["gt_receptor_4p5A"].to_numpy()),
            "8.0": fisher_row(outer["v3_no_esm_gate"].to_numpy(), outer["gt_receptor_8p0A"].to_numpy()),
        },
        "v3_top10": {
            "4.5": fisher_row(outer["v3_top10"].to_numpy(), outer["gt_receptor_4p5A"].to_numpy()),
            "8.0": fisher_row(outer["v3_top10"].to_numpy(), outer["gt_receptor_8p0A"].to_numpy()),
        },
        "auroc": auroc_block(outer) if len(outer) else {},
        "contact_where": {
            "4.5_mapped": int((frame["mapped"] & frame["gt_receptor_4p5A"]).sum()),
            "4.5_outer": int((frame["structural_outer"] & frame["gt_receptor_4p5A"]).sum()),
            "4.5_glue": int((frame["gt_oligomer_glue"] & frame["gt_receptor_4p5A"]).sum()),
            "8_mapped": int((frame["mapped"] & frame["gt_receptor_8p0A"]).sum()),
            "8_outer": int((frame["structural_outer"] & frame["gt_receptor_8p0A"]).sum()),
            "8_glue": int((frame["gt_oligomer_glue"] & frame["gt_receptor_8p0A"]).sum()),
        },
    }
    return stats, outer


def pooled_method(frames: list[pd.DataFrame], column: str) -> dict:
    outer = pd.concat(frames, ignore_index=True)
    return {
        "4.5": fisher_row(outer[column].to_numpy(), outer["gt_receptor_4p5A"].to_numpy()),
        "8.0": fisher_row(outer[column].to_numpy(), outer["gt_receptor_8p0A"].to_numpy()),
        "auroc": auroc_block(outer),
        "n": int(len(outer)),
    }


def dev_check() -> list[dict]:
    rows = []
    frames = []
    for filename, name in DEV_TABLES:
        frame = pd.read_csv(DEV / filename)
        for col in ("has_3d", "mapped", "structural_outer", "gt_receptor_4p5A", "gt_receptor_8p0A"):
            frame[col] = as_bool(frame[col])
        outer = frame[frame["structural_outer"]].copy()
        outer["v2_outer"] = (
            np.isfinite(outer["z_esm"])
            & (outer["z_esm"] <= -0.75)
            & np.isfinite(outer["evo_minus_pocket"])
            & (outer["evo_minus_pocket"] <= -0.50)
            & np.isfinite(outer["delta_mpnn"])
            & (outer["delta_mpnn"] > -1.0)
        )
        outer["v3_no_esm_gate"] = (
            np.isfinite(outer["evo_minus_pocket"])
            & (outer["evo_minus_pocket"] <= -0.50)
            & np.isfinite(outer["delta_mpnn"])
            & (outer["delta_mpnn"] > -1.0)
        )
        rows.append({
            "name": name,
            "outer_n": int(len(outer)),
            "v2": {
                "4.5": fisher_row(outer["v2_outer"].to_numpy(), outer["gt_receptor_4p5A"].to_numpy()),
                "8.0": fisher_row(outer["v2_outer"].to_numpy(), outer["gt_receptor_8p0A"].to_numpy()),
            },
            "v3_no_esm_gate": {
                "4.5": fisher_row(outer["v3_no_esm_gate"].to_numpy(), outer["gt_receptor_4p5A"].to_numpy()),
                "8.0": fisher_row(outer["v3_no_esm_gate"].to_numpy(), outer["gt_receptor_8p0A"].to_numpy()),
            },
        })
        frames.append(outer)
    pooled = pd.concat(frames, ignore_index=True)
    rows.append({
        "name": "Dev pooled (not in held-out score)",
        "outer_n": int(len(pooled)),
        "v2": {
            "4.5": fisher_row(pooled["v2_outer"].to_numpy(), pooled["gt_receptor_4p5A"].to_numpy()),
            "8.0": fisher_row(pooled["v2_outer"].to_numpy(), pooled["gt_receptor_8p0A"].to_numpy()),
        },
        "v3_no_esm_gate": {
            "4.5": fisher_row(pooled["v3_no_esm_gate"].to_numpy(), pooled["gt_receptor_4p5A"].to_numpy()),
            "8.0": fisher_row(pooled["v3_no_esm_gate"].to_numpy(), pooled["gt_receptor_8p0A"].to_numpy()),
        },
    })
    return rows


def method_cells(block: dict) -> str:
    a, b = block["4.5"], block["8.0"]
    return (
        f"{a['called']} | {pr(a)} | {fmt(a['enrichment'])} | {fmt(a['p'], 3)} | "
        f"{pr(b)} | {fmt(b['enrichment'])} | {fmt(b['p'], 3)}"
    )


def write_report(rows: list[dict], pooled: dict, verdict_a: str, verdict_b: str, dev_rows: list[dict]) -> None:
    gate_status = call_status(pooled["v3_no_esm_gate"]["8.0"], pooled["v3_no_esm_gate"]["4.5"])
    top_status = call_status(pooled["v3_top10"]["8.0"], pooled["v3_top10"]["4.5"])
    lines = [
        "# Held-out v3 ablation",
        "",
        "Targets and the PASS / MIXED / FAIL bars were locked in `heldout_manifest.json` before ESM-2, ProteinMPNN, or co-crystal distances. `src/atom_universal_scanner.py` was not modified. The held-out pool does not include `2J2J`, `1KKE`, or `3LQ6`.",
        "",
        "Test A PASS requires every buried seam residue to be labeled glue, no glue residue to be called outer, and monomer-only seam false positives removed on at least two targets. Otherwise Test A is FAIL.",
        "",
        "Test B PASS requires either `v3_no_esm_gate` or `v3_top10` to be enriched above 1 at both 4.5 A and 8.0 A, with recall above 0 and one-sided Fisher p below 0.05 at 8.0 A. MIXED means 8.0 A enrichment with recall above 0, while significance or the 4.5 A enrichment is missed. FAIL means neither call set is enriched at 8.0 A.",
        "",
        "`v3_no_esm_gate` is the frozen v2 outer rule with only `z_esm <= -0.75` removed. `evo_minus_pocket <= -0.50` and `delta_mpnn > -1` stay. `v3_top10` is the top 10 structural outer residues per target by `-evo_minus_pocket`.",
        "",
        "## Locked pairs",
        "",
    ]
    for row in rows:
        spec = row["spec"]
        meta = row["meta"]
        mismatch = ", ".join(
            f"{wt}{pos} crystal {chain}:{cry}{resseq}"
            for pos, wt, chain, resseq, cry in meta["mismatches"]
        ) or "none"
        lines.append(
            f"- **{spec['name']}** (`{spec['organism']}`) — apo `{spec['apo_id']}` {spec['oligomer']}, "
            f"canonical {meta['apo_span'][0]}–{meta['apo_span'][1]}, "
            f"co-crystal `{spec['crystal_id']}` pathogen {', '.join(meta['pathogen_chains'])} "
            f"vs {spec['receptor']} chains {', '.join(meta['receptor_chains'])}. "
            f"Mapped residues {meta['mapped_n']}. Identity mismatches: {mismatch}."
        )
    lines += [
        "",
        "FCV, CDV, and BVDV NADL were checked against the RCSB assembly, resolution, length, and protein-receptor rules and were not locked. The replacement third target is mammalian orthoreovirus serotype 1 Lang (`4XC5` / `4ODB`, UniProt `P04506`). It shares no PDB ID with dev-set T3D (`1KKE` / `3EOY`, UniProt `P03528`). It is the same protein family as that dev-set target.",
        "",
        "## Test A — oligomer-glue filtering",
        "",
        "| target | buried seam | caught as glue | glue rule / labeled glue | monomer outer | seam FPs removed | glue still called outer |",
        "|:-------|------------:|---------------:|-------------------------:|--------------:|-----------------:|------------------------:|",
    ]
    for row in rows + [{
        "spec": {"name": "Pooled"},
        "buried_seam": sum(item["buried_seam"] for item in rows),
        "buried_caught": sum(item["buried_caught"] for item in rows),
        "glue_all": sum(item["glue_all"] for item in rows),
        "glue_label": sum(item["glue_label"] for item in rows),
        "monomer_outer_n": sum(item["monomer_outer_n"] for item in rows),
        "eliminated": sum(item["eliminated"] for item in rows),
        "glue_called_true_outer": sum(item["glue_called_true_outer"] for item in rows),
    }]:
        lines.append(
            f"| {row['spec']['name']} | {row['buried_seam']} | {row['buried_caught']} | "
            f"{row['glue_all']} / {row['glue_label']} | {row['monomer_outer_n']} | "
            f"{row['eliminated']} | {row['glue_called_true_outer']} |"
        )
    lines += [
        "",
        f"Test A verdict: **{verdict_a}**",
        "",
        "## Test B — held-out receptor recovery",
        "",
        "The denominator is structural outer residues that map to the co-crystal (`rsa_assembly >= 0.25`, `delta_rsa < 0.15`, `partner_cn8 < 3`). Enrichment is precision divided by the contact rate in that set.",
        "",
        "| target | outer n | 4.5 outer/mapped/glue | 8.0 outer/mapped/glue | rule | calls | P/R 4.5 | enrich 4.5 | p 4.5 | P/R 8.0 | enrich 8.0 | p 8.0 |",
        "|:-------|--------:|:----------------------|:----------------------|:-----|------:|:--------|----------:|------:|:--------|----------:|------:|",
    ]
    display = rows + [{
        "spec": {"name": "Pooled"},
        "outer_n": pooled["v2"]["4.5"]["n"],
        "contact_where": {
            key: sum(item["contact_where"][key] for item in rows)
            for key in rows[0]["contact_where"]
        },
        "v2": pooled["v2"],
        "v3_no_esm_gate": pooled["v3_no_esm_gate"],
        "v3_top10": pooled["v3_top10"],
    }]
    for row in display:
        where = row["contact_where"]
        c4 = f"{where['4.5_outer']} / {where['4.5_mapped']} / {where['4.5_glue']}"
        c8 = f"{where['8_outer']} / {where['8_mapped']} / {where['8_glue']}"
        for label, title in (("v2", "frozen v2"), ("v3_no_esm_gate", "v3_no_esm_gate"), ("v3_top10", "v3_top10")):
            block = row[label]
            lines.append(
                f"| {row['spec']['name']} | {row['outer_n']} | {c4} | {c8} | {title} | {method_cells(block)} |"
            )
    lines += [
        "",
        f"`v3_no_esm_gate` pooled status: **{gate_status}**. `v3_top10` pooled status: **{top_status}**.",
        "",
        f"Test B verdict: **{verdict_b}**",
        "",
        "## Diagnostic AUROC (not part of PASS/FAIL)",
        "",
        "A value above 0.5 means the named direction ranks receptor contacts ahead of other structural outer residues. `+z_esm` and `+z_mpnn_assembly` point the opposite way from the usual conserved / fold-critical tail.",
        "",
        "| target | -z_esm 4.5 | -z_esm 8.0 | +z_esm 4.5 | +z_esm 8.0 | -evo-pocket 4.5 | -evo-pocket 8.0 | -z_mpnn asm 4.5 | -z_mpnn asm 8.0 | +z_mpnn asm 4.5 | +z_mpnn asm 8.0 |",
        "|:-------|----------:|----------:|----------:|----------:|----------------:|----------------:|----------------:|----------------:|----------------:|----------------:|",
    ]
    auc_rows = list(rows)
    pooled_auc_row = {"spec": {"name": "Pooled"}, "auroc": pooled["auroc"]}
    for row in auc_rows + [pooled_auc_row]:
        auc = row["auroc"]
        lines.append(
            f"| {row['spec']['name']} | "
            f"{fmt(auc['-z_esm']['4.5'], 3)} | {fmt(auc['-z_esm']['8.0'], 3)} | "
            f"{fmt(auc['+z_esm']['4.5'], 3)} | {fmt(auc['+z_esm']['8.0'], 3)} | "
            f"{fmt(auc['-evo_minus_pocket']['4.5'], 3)} | {fmt(auc['-evo_minus_pocket']['8.0'], 3)} | "
            f"{fmt(auc['-z_mpnn_assembly']['4.5'], 3)} | {fmt(auc['-z_mpnn_assembly']['8.0'], 3)} | "
            f"{fmt(auc['+z_mpnn_assembly']['4.5'], 3)} | {fmt(auc['+z_mpnn_assembly']['8.0'], 3)} |"
        )
    lines += [
        "",
        "## Dev-set check (not in the held-out score)",
        "",
        "Same structural-outer universe as the original benchmark, rescored from the existing residue tables. No new ESM-2 or ProteinMPNN run. These numbers are not pooled with the held-out targets.",
        "",
        "| target | outer n | rule | calls | P/R 4.5 | enrich 4.5 | p 4.5 | P/R 8.0 | enrich 8.0 | p 8.0 |",
        "|:-------|--------:|:-----|------:|:--------|----------:|------:|:--------|----------:|------:|",
    ]
    for row in dev_rows:
        for label, title in (("v2", "frozen v2"), ("v3_no_esm_gate", "v3_no_esm_gate")):
            lines.append(f"| {row['name']} | {row['outer_n']} | {title} | {method_cells(row[label])} |")
    lines += [
        "",
        "## Verdict",
        "",
        f"- Test A, oligomer-glue filtering: **{verdict_a}**",
        f"- Test B, v3 ablation on the held-out pool: **{verdict_b}**",
        "",
    ]
    (OUT / "HELDOUT_V3_REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_figure(rows: list[dict], pooled: dict) -> None:
    names = [row["spec"]["apo_id"] for row in rows]
    x = np.arange(len(names))
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.3))
    ax = axes[0]
    width = 0.36
    ax.bar(x - width / 2, [row["monomer_outer_n"] for row in rows], width, color="#8D99AE", label="Monomer-only outer")
    ax.bar(x + width / 2, [row["eliminated"] for row in rows], width, color="#C44536", label="Seam FPs removed")
    ax.set_xticks(x, names)
    ax.set_ylabel("Residues")
    ax.set_title("Test A — seam false outers")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    width = 0.24
    series = (
        ("v2", "8.0", "#1B4F72", "frozen v2 ≤ 8 Å"),
        ("v3_no_esm_gate", "8.0", "#148F77", "v3 gate ≤ 8 Å"),
        ("v3_top10", "8.0", "#B9770E", "v3 top 10 ≤ 8 Å"),
    )
    for offset, (key, cutoff, color, label) in zip((-width, 0, width), series):
        vals = [row[key][cutoff]["tp"] for row in rows]
        ax.bar(x + offset, vals, width, color=color, label=label)
    ax.set_xticks(x, names)
    ax.set_ylabel("Receptor contacts recovered")
    ax.set_title("Test B — 8 Å true positives")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "heldout_v3_summary.png", dpi=200)
    plt.close(fig)
    del pooled


def score() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    frames = []
    for spec in TARGETS:
        stats, outer = score_target(spec)
        rows.append(stats)
        frames.append(outer)
        print(
            f"{spec['key']} buried {stats['buried_caught']}/{stats['buried_seam']} "
            f"eliminated {stats['eliminated']} outer {stats['outer_n']} "
            f"mapped {stats['meta']['mapped_n']} mismatches {len(stats['meta']['mismatches'])}"
        )
    pooled = {
        "v2": pooled_method(frames, "v2_outer"),
        "v3_no_esm_gate": pooled_method(frames, "v3_no_esm_gate"),
        "v3_top10": pooled_method(frames, "v3_top10"),
    }
    pooled["auroc"] = pooled["v2"]["auroc"]
    summary_a = rows + [{
        "buried_seam": sum(row["buried_seam"] for row in rows),
        "buried_caught": sum(row["buried_caught"] for row in rows),
        "glue_called_true_outer": sum(row["glue_called_true_outer"] for row in rows),
        "eliminated": sum(row["eliminated"] for row in rows),
    }]
    verdict_a = diagnose_a(summary_a)
    verdict_b = diagnose_b(
        call_status(pooled["v3_no_esm_gate"]["8.0"], pooled["v3_no_esm_gate"]["4.5"]),
        call_status(pooled["v3_top10"]["8.0"], pooled["v3_top10"]["4.5"]),
    )
    dev_rows = dev_check()
    write_report(rows, pooled, verdict_a, verdict_b, dev_rows)
    write_figure(rows, pooled)
    print(f"Test A {verdict_a}  Test B {verdict_b}")
    print(f"Wrote {OUT / 'HELDOUT_V3_REPORT.md'}")


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description="Prepare or score the held-out v3 ablation")
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--score", action="store_true")
    args = parser.parse_args()
    if args.prepare:
        prepare()
    if args.score:
        score()


if __name__ == "__main__":
    main()
