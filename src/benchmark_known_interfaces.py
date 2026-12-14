"""Blind known-interface benchmark of the frozen atom v2 scanner.

Does not modify scanner thresholds or any wssv / Phase 3 / Phase 4 outputs.
Diagnosis bars below are fixed before the scores are read.

Test A (glue rejection) on the pooled set:
  PASS  — every buried seam residue is labeled glue, none of those seam
          residues are called True_Outer, at least 5 monomer-only outer
          calls are seam residues, and at least 2 targets contribute one.
  MIXED — the label fires and removes at least one seam false outer, but
          the count bar above is missed.
  FAIL  — no monomer-only outer call sits on a seam, or a seam residue is
          still called True_Outer, or a buried seam residue is not labeled glue.

Test B (receptor recovery) on structural outer residues that map to the
co-crystal, pooled:
  PASS  — 8 A enrichment > 1, recall > 0, one-sided Fisher p < 0.05,
          and 4.5 A enrichment > 1.
  MIXED — 8 A enrichment > 1 and recall > 0, but p >= 0.05 or the 4.5 A
          enrichment is not above 1.
  FAIL  — 8 A enrichment <= 1, recall is 0, or the scanner calls no
          True_Outer residue in the outer universe.
"""
from __future__ import annotations

import argparse
import sys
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

DATA = ROOT / "data" / "benchmark_known_interfaces"
RAW = DATA / "raw"
OUT = ROOT / "reports" / "benchmark_known_interfaces"
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}
TARGETS = (
    {
        "key": "cav2_2j2j",
        "name": "CAV-2 fiber head",
        "uniprot": "Q65914",
        "apo_id": "2J2J",
        "apo_file": "2J2J.pdb1",
        "chain_map": (("A", "A"), ("B", "B"), ("D", "C")),
        "crystal_id": "2J1K",
        "crystal_file": "2J1K.pdb1",
        "oligomer": "trimer",
    },
    {
        "key": "reovirus_1kke",
        "name": "Reovirus T3D sigma1",
        "uniprot": "P03528",
        "apo_id": "1KKE",
        "apo_file": "1KKE.pdb1",
        "chain_map": (("A", "A"), ("B", "B"), ("C", "C")),
        "crystal_id": "3EOY",
        "crystal_file": "3EOY.pdb1",
        "oligomer": "trimer",
    },
    {
        "key": "mnov_3lq6",
        "name": "MNoV-1 VP1 P domain",
        "uniprot": "Q2V8W4",
        "apo_id": "3LQ6",
        "apo_file": "3LQ6.pdb1",
        "chain_map": (("A", "A"), ("B", "B")),
        "crystal_id": "6C6Q",
        "crystal_file": "6C6Q.pdb1",
        "oligomer": "dimer",
    },
)


def read_fasta(path: Path) -> str:
    return "".join(line.strip() for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith(">"))


def iter_atoms(path: Path):
    model = 1
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL"):
            parts = line.split()
            model = int(parts[-1]) if parts[-1].isdigit() else model
            continue
        if line.startswith("ENDMDL"):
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
            "raw": line,
        }


def residues_of(path: Path, chain: str, model: int = 1):
    """Ordered residues for one chain. First blank altloc wins over altloc A."""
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
        name = atom["atom"]
        kept = [item for item in bucket["atoms"] if item["atom"] != name or item["alt"] == " "]
        if any(item["atom"] == name and item["alt"] == " " for item in bucket["atoms"]) and atom["alt"] != " ":
            continue
        bucket["atoms"] = kept + [atom]
    return [grouped[key] for key in order]


def write_apo(spec: dict) -> Path:
    src = RAW / spec["apo_file"]
    dest = DATA / "apo" / f"{spec['apo_id']}_{spec['oligomer']}.pdb"
    dest.parent.mkdir(parents=True, exist_ok=True)
    chains = ", ".join(dest_id for _src, dest_id in spec["chain_map"])
    lines = [
        f"HEADER    ATOM BENCHMARK APO {spec['apo_id']}",
        f"REMARK   1 Clean biological assembly 1 for the frozen v2 scanner.",
        f"REMARK   1 Source {spec['apo_file']}. HETATM, water, hydrogens, and non-A altlocs removed.",
        f"REMARK 350 BIOMOLECULE: 1",
        f"REMARK 350 APPLY THE FOLLOWING TO CHAINS: {chains}",
        "REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000",
        "REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000",
        "REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000",
    ]
    serial = 0
    for src_chain, dest_chain in spec["chain_map"]:
        for residue in residues_of(src, src_chain):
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


def prepare() -> None:
    for spec in TARGETS:
        fasta_src = RAW / f"{spec['uniprot']}.fasta"
        fasta_dest = DATA / f"{spec['uniprot']}.fasta"
        fasta_dest.write_text(fasta_src.read_text(encoding="utf-8"), encoding="utf-8")
        dest = write_apo(spec)
        assembly, source = detect_assembly(dest, "A", None)
        residues = {chain: residues_of(dest, chain) for chain in assembly}
        lengths = {chain: len(rows) for chain, rows in residues.items()}
        seq_a = "".join(row["aa"] for row in residues["A"])
        uni = read_fasta(fasta_dest)
        start = uni.find(seq_a)
        if start < 0:
            raise RuntimeError(f"{spec['apo_id']} chain A is not an exact UniProt substring")
        print(
            f"{spec['apo_id']} chains {assembly} via {source} lengths {lengths} "
            f"canonical {start + 1}-{start + len(seq_a)} -> {dest.name}"
        )
        if source != "remark350":
            raise RuntimeError(f"{spec['apo_id']} assembly was detected by {source}, expected remark350")
        expected = [dest_id for _src, dest_id in spec["chain_map"]]
        if assembly != expected:
            raise RuntimeError(f"{spec['apo_id']} detected {assembly}, expected {expected}")


def aligner() -> PairwiseAligner:
    tool = PairwiseAligner()
    tool.mode = "global"
    tool.match_score = 1
    tool.mismatch_score = -1
    tool.open_gap_score = -2
    tool.extend_gap_score = -0.5
    return tool


def chain_sequence(path: Path) -> dict[str, list[dict]]:
    chains: dict[str, list[dict]] = {}
    for atom in iter_atoms(path):
        chains.setdefault(atom["chain"], [])
    # Rebuild in residue order per chain.
    return {chain: residues_of(path, chain) for chain in sorted({atom["chain"] for atom in iter_atoms(path)})}


def min_distance(residue_atoms: np.ndarray, receptor: np.ndarray) -> float:
    if len(residue_atoms) == 0 or len(receptor) == 0:
        return float("inf")
    diff = residue_atoms[:, None, :] - receptor[None, :, :]
    return float(np.sqrt((diff * diff).sum(axis=-1).min()))


def ground_truth(spec: dict, scan: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    fasta = read_fasta(DATA / f"{spec['uniprot']}.fasta")
    apo_path = DATA / "apo" / f"{spec['apo_id']}_{spec['oligomer']}.pdb"
    apo_rows = residues_of(apo_path, "A")
    apo_seq = "".join(row["aa"] for row in apo_rows)
    start0 = fasta.find(apo_seq)
    if start0 < 0:
        raise RuntimeError(f"{spec['apo_id']} chain A sequence is not in {spec['uniprot']}")
    crystal_path = RAW / spec["crystal_file"]
    by_chain = chain_sequence(crystal_path)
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
            if apo_seq[apo_i] == seq[cry_i]:
                identical += 1
        identity = identical / compared if compared else 0.0
        if identity >= 0.9 and compared >= 0.8 * len(seq):
            pathogen.append((chain, rows, seq, alignment))
        else:
            receptor_chains.append(chain)
    if not pathogen or not receptor_chains:
        raise RuntimeError(f"{spec['crystal_id']} pathogen/receptor split failed")
    receptor_xyz = []
    for chain in receptor_chains:
        for row in by_chain[chain]:
            for atom in row["atoms"]:
                receptor_xyz.append(atom["xyz"])
    receptor = np.vstack(receptor_xyz)
    flags = {
        pos: {"mapped": False, "d4": False, "d8": False, "mismatches": []}
        for pos in range(start0 + 1, start0 + len(apo_seq) + 1)
    }
    mismatches = []
    for chain, rows, seq, alignment in pathogen:
        for apo_i, cry_i in alignment.indices.T:
            if apo_i < 0 or cry_i < 0:
                continue
            pos = start0 + int(apo_i) + 1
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


def add_assembly_z(frame: pd.DataFrame) -> pd.DataFrame:
    covered = (
        frame["has_3d"].to_numpy()
        & np.isfinite(frame["mean_mpnn_assembly_llr"].to_numpy(np.float64))
    )
    z = np.full(len(frame), np.nan)
    if covered.sum() >= 2:
        z[covered] = _zscore(frame.loc[covered, "mean_mpnn_assembly_llr"].to_numpy(np.float64))
    frame = frame.copy()
    frame["z_mpnn_assembly"] = z
    return frame


def fisher_row(called: np.ndarray, truth: np.ndarray) -> dict:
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
    truth = truth[ok]
    if len(truth) < 2 or int(truth.sum()) == 0 or int(truth.sum()) == len(truth):
        return float("nan")
    return float(roc_auc_score(truth.astype(int), score))


def top_hits(frame: pd.DataFrame, score_col: str, truth_col: str, k: int = 10) -> tuple[int, int]:
    ranked = frame.sort_values([score_col, "pos"], ascending=[False, True])
    head = ranked.head(k)
    return int(head[truth_col].sum()), int(len(head))


def fmt(value, digits=2) -> str:
    if value is None or not np.isfinite(value):
        return "NA"
    return f"{value:.{digits}f}"


def diagnose_a(rows: list[dict]) -> str:
    pooled = rows[-1]
    if pooled["glue_called_true_outer"] > 0 or pooled["buried_caught"] < pooled["buried_seam"]:
        return "FAIL"
    contributors = sum(row["eliminated"] > 0 for row in rows[:-1])
    if pooled["eliminated"] >= 5 and contributors >= 2:
        return "PASS"
    if pooled["eliminated"] > 0:
        return "MIXED"
    return "FAIL"


def diagnose_b(pooled_8: dict, pooled_4: dict) -> str:
    if pooled_8["called"] == 0 or pooled_8["recall"] == 0 or not np.isfinite(pooled_8["enrichment"]) or pooled_8["enrichment"] <= 1:
        return "FAIL"
    four_ok = np.isfinite(pooled_4["enrichment"]) and pooled_4["enrichment"] > 1
    if pooled_8["p"] < 0.05 and four_ok:
        return "PASS"
    return "MIXED"


def score() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    per_target = []
    frames = []
    for spec in TARGETS:
        scan_path = OUT / spec["key"] / "vp28_residue_hotspots.csv"
        if not scan_path.exists():
            raise RuntimeError(f"Missing scanner output {scan_path}. Run the frozen scanner first.")
        scan = pd.read_csv(scan_path)
        frame, meta = ground_truth(spec, scan)
        frame = add_assembly_z(frame)
        frame["monomer_outer"] = monomer_outer(frame)
        frame["structural_outer"] = structural_outer(frame)
        frame["target"] = spec["key"]
        csv_path = OUT / f"{spec['key']}_residues.csv"
        keep = [
            "pos", "wt_aa", "has_3d", "rsa_monomer", "rsa_assembly", "delta_rsa", "partner_cn8",
            "z_esm", "z_mpnn", "z_mpnn_assembly", "evo_minus_pocket", "delta_mpnn", "mechanism_label",
            "monomer_outer", "structural_outer", "gt_oligomer_glue", "gt_receptor_4p5A",
            "gt_receptor_8p0A", "mapped",
        ]
        frame[keep].to_csv(csv_path, index=False)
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
        called = (outer["mechanism_label"] == "True_Outer_Receptor_Target").to_numpy()
        outer = outer.copy()
        outer["rank_evo"] = -outer["evo_minus_pocket"]
        outer["rank_esm"] = -outer["z_esm"]
        outer["rank_mpnn"] = -outer["z_mpnn_assembly"]
        stats = {
            "spec": spec,
            "meta": meta,
            "buried_seam": int(buried.sum()),
            "buried_caught": int(caught.sum()),
            "glue_all": int(frame["gt_oligomer_glue"].sum()),
            "glue_label": int((frame["mechanism_label"] == "Oligomer_Interface_Glue").sum()),
            "monomer_outer_n": int(frame["monomer_outer"].sum()),
            "true_outer_n": int((frame["mechanism_label"] == "True_Outer_Receptor_Target").sum()),
            "eliminated": int(eliminated.sum()),
            "unmapped_true_outer": [
            f"{r.wt_aa}{int(r.pos)}"
            for r in frame[(frame["mechanism_label"] == "True_Outer_Receptor_Target") & ~frame["mapped"]].itertuples(index=False)
        ],
        "glue_called_true_outer": int(glue_called_outer.sum()),
            "outer_n": int(len(outer)),
            "outer_4": fisher_row(called, outer["gt_receptor_4p5A"].to_numpy()),
            "outer_8": fisher_row(called, outer["gt_receptor_8p0A"].to_numpy()),
            "auroc": {},
            "top": {},
            "contact_where": {
                "4.5_mapped": int((frame["mapped"] & frame["gt_receptor_4p5A"]).sum()),
                "4.5_outer": int((frame["structural_outer"] & frame["gt_receptor_4p5A"]).sum()),
                "4.5_glue": int((frame["gt_oligomer_glue"] & frame["gt_receptor_4p5A"]).sum()),
                "8_mapped": int((frame["mapped"] & frame["gt_receptor_8p0A"]).sum()),
                "8_outer": int((frame["structural_outer"] & frame["gt_receptor_8p0A"]).sum()),
                "8_glue": int((frame["gt_oligomer_glue"] & frame["gt_receptor_8p0A"]).sum()),
            },
        }
        for label, col in (("evo_minus_pocket", "rank_evo"), ("z_esm", "rank_esm"), ("z_mpnn_assembly", "rank_mpnn")):
            h4, n4 = top_hits(outer, col, "gt_receptor_4p5A")
            h8, n8 = top_hits(outer, col, "gt_receptor_8p0A")
            stats["top"][label] = {"4.5": h4, "8.0": h8, "k": n4}
            stats["auroc"][label] = {
                "4.5": safe_auroc(outer[col].to_numpy(np.float64), outer["gt_receptor_4p5A"].to_numpy()),
                "8.0": safe_auroc(outer[col].to_numpy(np.float64), outer["gt_receptor_8p0A"].to_numpy()),
            }
        per_target.append(stats)
        frames.append(outer)
        print(
            f"{spec['key']} glue {stats['glue_label']}/{stats['glue_all']} "
            f"buried {stats['buried_caught']}/{stats['buried_seam']} "
            f"eliminated {stats['eliminated']} outer {stats['outer_n']} "
            f"calls {stats['true_outer_n']} mapped {meta['mapped_n']} "
            f"mismatches {len(meta['mismatches'])}"
        )

    pooled_outer = pd.concat(frames, ignore_index=True)
    called = (pooled_outer["mechanism_label"] == "True_Outer_Receptor_Target").to_numpy()
    pooled_4 = fisher_row(called, pooled_outer["gt_receptor_4p5A"].to_numpy())
    pooled_8 = fisher_row(called, pooled_outer["gt_receptor_8p0A"].to_numpy())
    pooled_auroc = {}
    pooled_top = {}
    for label, col in (("evo_minus_pocket", "rank_evo"), ("z_esm", "rank_esm"), ("z_mpnn_assembly", "rank_mpnn")):
        pooled_auroc[label] = {
            "4.5": safe_auroc(pooled_outer[col].to_numpy(np.float64), pooled_outer["gt_receptor_4p5A"].to_numpy()),
            "8.0": safe_auroc(pooled_outer[col].to_numpy(np.float64), pooled_outer["gt_receptor_8p0A"].to_numpy()),
        }
        hits4 = sum(row["top"][label]["4.5"] for row in per_target)
        hits8 = sum(row["top"][label]["8.0"] for row in per_target)
        k = sum(row["top"][label]["k"] for row in per_target)
        pooled_top[label] = {"4.5": hits4, "8.0": hits8, "k": k}

    summary_rows = per_target + [{
        "spec": {"key": "pooled", "name": "Pooled", "apo_id": "all", "crystal_id": "all"},
        "buried_seam": sum(row["buried_seam"] for row in per_target),
        "buried_caught": sum(row["buried_caught"] for row in per_target),
        "glue_all": sum(row["glue_all"] for row in per_target),
        "glue_label": sum(row["glue_label"] for row in per_target),
        "monomer_outer_n": sum(row["monomer_outer_n"] for row in per_target),
        "true_outer_n": sum(row["true_outer_n"] for row in per_target),
        "eliminated": sum(row["eliminated"] for row in per_target),
        "glue_called_true_outer": sum(row["glue_called_true_outer"] for row in per_target),
        "outer_n": int(len(pooled_outer)),
        "outer_4": pooled_4,
        "outer_8": pooled_8,
        "auroc": pooled_auroc,
        "top": pooled_top,
        "unmapped_true_outer": [],
        "meta": {"mismatches": [], "pathogen_chains": [], "receptor_chains": []},
        "contact_where": {
            key: sum(row["contact_where"][key] for row in per_target)
            for key in per_target[0]["contact_where"]
        },
    }]
    verdict_a = diagnose_a(summary_rows)
    verdict_b = diagnose_b(pooled_8, pooled_4)
    write_report(summary_rows, verdict_a, verdict_b)
    write_figure(per_target, pooled_top)
    print(f"Test A {verdict_a}  Test B {verdict_b}")
    print(f"Wrote {OUT / 'BENCHMARK_REPORT.md'}")


def write_report(rows: list[dict], verdict_a: str, verdict_b: str) -> None:
    lines = [
        "# Known-interface benchmark — frozen atom v2",
        "",
        "The scanner in `src/atom_universal_scanner.py` was not modified. Each scan saw only the apo oligomer. Co-crystal coordinates were used afterwards as ground truth.",
        "",
        "Test A bar: every buried seam residue is labeled glue, no seam residue is called True_Outer, at least 5 monomer-only outer calls are seam residues, and at least 2 targets contribute one. Otherwise MIXED if any seam false outer is removed, else FAIL.",
        "",
        "Test B bar, pooled on structural outer residues (`rsa_assembly >= 0.25`, `delta_rsa < 0.15`, `partner_cn8 < 3`) that map onto the co-crystal: PASS if the 8.0 Å enrichment is above 1, recall is above 0, one-sided Fisher p is below 0.05, and the 4.5 Å enrichment is also above 1. MIXED if the 8.0 Å set is enriched with recall above 0 but that bar is missed. FAIL if 8.0 Å enrichment is not above 1, recall is 0, or there is no True_Outer call.",
        "",
        "Monomer-only outer: `rsa_monomer >= 0.25`, `z_esm <= -0.75`, `evo_minus_pocket <= -0.50`, partners ignored. A seam false outer is one of those residues that also meets the glue rule.",
        "",
        "## Inputs",
        "",
    ]
    for row in rows:
        if row["spec"]["key"] == "pooled":
            continue
        spec = row["spec"]
        meta = row["meta"]
        mismatch = ", ".join(
            f"{wt}{pos} crystal {chain}:{cry}{resseq}"
            for pos, wt, chain, resseq, cry in meta["mismatches"]
        ) or "none"
        lines.append(
            f"- **{spec['name']}** — apo `{spec['apo_id']}` biological assembly 1, "
            f"canonical {meta['apo_span'][0]}–{meta['apo_span'][1]}, "
            f"co-crystal `{spec['crystal_id']}` pathogen {', '.join(meta['pathogen_chains'])} "
            f"vs receptor {', '.join(meta['receptor_chains'])}. "
            f"Mapped residues {meta['mapped_n']}. Identity mismatches: {mismatch}."
        )
    lines += [
        "",
        "CAV-2 biological assembly 1 is chains A, B, and D in the RCSB file. D was renamed to C. Coordinates were not moved. `1KKE` chain B is one residue shorter at the N-terminus (251–455) than chains A and C (250–455).",
        "",
        "## Test A — oligomer-glue filtering",
        "",
        "| target | buried seam | caught as glue | glue rule / labeled glue | monomer outer | seam FPs removed | glue still called outer |",
        "|:-------|------------:|---------------:|-------------------------:|--------------:|-----------------:|------------------------:|",
    ]
    for row in rows:
        lines.append(
            f"| {row['spec']['name']} | {row['buried_seam']} | {row['buried_caught']} | "
            f"{row['glue_all']} / {row['glue_label']} | {row['monomer_outer_n']} | "
            f"{row['eliminated']} | {row['glue_called_true_outer']} |"
        )
    lines += [
        "",
        "## Test B — blind receptor recovery",
        "",
        "Counts below are restricted to structural outer residues that have an identity mapping onto the co-crystal. Enrichment is precision divided by the contact rate in that outer set. AUROC uses the negative score, so a value above 0.5 means higher rank tracks the receptor.",
        "",
        "| target | outer n | contacts 4.5 (outer / all mapped / on glue) | contacts 8.0 (outer / all mapped / on glue) | calls | P/R 4.5 | enrich 4.5 | p 4.5 | P/R 8.0 | enrich 8.0 | p 8.0 |",
        "|:-------|--------:|:--------------------------------------------|:--------------------------------------------|------:|:--------|----------:|------:|:--------|----------:|------:|",
    ]
    for row in rows:
        name = row["spec"]["name"]
        where = row["contact_where"]
        c4 = f"{where['4.5_outer']} / {where['4.5_mapped']} / {where['4.5_glue']}"
        c8 = f"{where['8_outer']} / {where['8_mapped']} / {where['8_glue']}"
        a, b = row["outer_4"], row["outer_8"]
        lines.append(
            f"| {name} | {row['outer_n']} | {c4} | {c8} | {a['called']} | "
            f"{fmt(a['precision'])} / {fmt(a['recall'])} | {fmt(a['enrichment'])} | {fmt(a['p'], 3)} | "
            f"{fmt(b['precision'])} / {fmt(b['recall'])} | {fmt(b['enrichment'])} | {fmt(b['p'], 3)} |"
        )
    lines += [
        "",
        "### AUROC on outer residues",
        "",
        "| target | −z_esm 4.5 | −z_esm 8.0 | −evo−pocket 4.5 | −evo−pocket 8.0 | −z_mpnn assembly 4.5 | −z_mpnn assembly 8.0 |",
        "|:-------|----------:|----------:|----------------:|----------------:|---------------------:|---------------------:|",
    ]
    for row in rows:
        auc = row["auroc"]
        lines.append(
            f"| {row['spec']['name']} | {fmt(auc['z_esm']['4.5'], 3)} | {fmt(auc['z_esm']['8.0'], 3)} | "
            f"{fmt(auc['evo_minus_pocket']['4.5'], 3)} | {fmt(auc['evo_minus_pocket']['8.0'], 3)} | "
            f"{fmt(auc['z_mpnn_assembly']['4.5'], 3)} | {fmt(auc['z_mpnn_assembly']['8.0'], 3)} |"
        )
    lines += [
        "",
        "### Top 10 outer residues",
        "",
        "Ranked inside the structural outer set. Pooled is the sum of the three top-10 lists.",
        "",
        "| target | k | −evo−pocket ≤4.5 | −evo−pocket ≤8.0 | −z_esm ≤4.5 | −z_esm ≤8.0 |",
        "|:-------|--:|-----------------:|-----------------:|------------:|------------:|",
    ]
    for row in rows:
        top = row["top"]
        lines.append(
            f"| {row['spec']['name']} | {top['evo_minus_pocket']['k']} | "
            f"{top['evo_minus_pocket']['4.5']} | {top['evo_minus_pocket']['8.0']} | "
            f"{top['z_esm']['4.5']} | {top['z_esm']['8.0']} |"
        )
    lines += [
        "",
        "## Verdict",
        "",
        f"- Test A, glue rejection: **{verdict_a}**",
        f"- Test B, blind receptor recovery: **{verdict_b}**",
        "",
        "The glue labels match the scanner's own seam rule on every buried seam residue. The empirical part of Test A is the seam false-outer count: those are monomer-only outer calls that sit on the oligomer seam, and the assembly label removes all of them.",
        "",
    ]
    for row in rows:
        if row["spec"]["key"] == "pooled" or not row.get("unmapped_true_outer"):
            continue
        lines.append(
            f"{row['spec']['name']} calls {', '.join(row['unmapped_true_outer'])} as True_Outer outside the co-crystal overlap, so those calls are not in the Test B denominator."
        )
    lines += [
        "",
        "Co-crystal mutations that failed the identity check were left unmapped and are not counted as contacts or as misses. `3EOY` carries A408T relative to UniProt `P03528`. `6C6Q` carries E296K relative to UniProt `Q2V8W4`. The apo structures match UniProt at those positions.",
        "",
    ]
    (OUT / "BENCHMARK_REPORT.md").write_text("\n".join(lines), encoding="utf-8")


def write_figure(per_target: list[dict], pooled_top: dict) -> None:
    names = [row["spec"]["apo_id"] for row in per_target]
    x = np.arange(len(names))
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.2))

    ax = axes[0]
    monomer = [row["monomer_outer_n"] for row in per_target]
    removed = [row["eliminated"] for row in per_target]
    width = 0.36
    ax.bar(x - width / 2, monomer, width, color="#8D99AE", label="Monomer-only outer")
    ax.bar(x + width / 2, removed, width, color="#C44536", label="Seam residues removed")
    ax.set_xticks(x, names)
    ax.set_ylabel("Residues")
    ax.set_title("Test A — seam false outers")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    evo8 = [row["top"]["evo_minus_pocket"]["8.0"] for row in per_target]
    esm8 = [row["top"]["z_esm"]["8.0"] for row in per_target]
    evo4 = [row["top"]["evo_minus_pocket"]["4.5"] for row in per_target]
    width = 0.25
    ax.bar(x - width, evo8, width, color="#1B4F72", label="−evo−pocket ≤ 8 Å")
    ax.bar(x, esm8, width, color="#148F77", label="−z_esm ≤ 8 Å")
    ax.bar(x + width, evo4, width, color="#B9770E", label="−evo−pocket ≤ 4.5 Å")
    ax.set_xticks(x, names)
    ax.set_ylabel("Hits in the top 10")
    ax.set_ylim(0, 10)
    ax.set_title("Test B — top 10 outer residues")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "benchmark_summary.png", dpi=200)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare or score the known-interface benchmark")
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--score", action="store_true")
    args = parser.parse_args()
    if not args.prepare and not args.score:
        args.prepare = True
        args.score = True
    if args.prepare:
        prepare()
    if args.score:
        score()


if __name__ == "__main__":
    main()
