"""Score whether GTP-locked PmRab7 switches land on VP28 G113-Q114.

Rules fixed from the apo-complex report and the docking contact cutoff:
- A switch lands on the strip when its heavy atoms come within 4.5 A of
  G113 or Q114 on the same VP28 chain.
- The strip survives only if both Switch I (35-42) and Switch II (69-72)
  land on that same chain AND the VP28-Rab7 chain-pair ipTM is at least 0.60.
- AlphaFold coordinates are for this contact read only. They are not a
  docking receptor.
"""
from __future__ import annotations

import csv
import json
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np

ZIP = Path(r"C:\Users\Axonyx\Downloads\fold_vp28_trimer_pmrab7_gtp.zip")
OUT = Path(__file__).resolve().parent
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
SWITCH_I = range(35, 43)
SWITCH_II = range(69, 73)
STRIP = {113: "G", 114: "Q"}
OUTER = {
    127: "N", 129: "S", 131: "K", 135: "T",
    164: "D", 166: "D", 167: "E", 170: "T",
    113: "G",
}
CONTACT = 4.5
USABLE_IPTM = 0.60


def parse_atoms(text: str):
    rows = []
    for line in text.splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        parts = line.split()
        element = parts[2]
        if element == "H":
            continue
        seq_token = parts[8]
        seq = None if seq_token == "." else int(seq_token)
        rows.append(
            {
                "record": parts[0],
                "atom": parts[3],
                "resname": parts[5],
                "chain": parts[6],
                "seq": seq,
                "xyz": np.array([float(parts[10]), float(parts[11]), float(parts[12])]),
                "plddt": float(parts[14]),
            }
        )
    return rows


def mind(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    dist = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)
    return float(dist.min())


def stack(atoms):
    return np.vstack([item["xyz"] for item in atoms])


def residue_map(rows, chain):
    grouped = defaultdict(list)
    for row in rows:
        if row["chain"] == chain and row["seq"] is not None:
            grouped[row["seq"]].append(row)
    return grouped


def sequence_of(grouped) -> str:
    return "".join(AA3[grouped[i][0]["resname"]] for i in range(1, max(grouped) + 1))


def mean_plddt(grouped, residues) -> float:
    vals = [row["plddt"] for i in residues for row in grouped[i]]
    return float(np.mean(vals))


def closest_residue(query: np.ndarray, partners: dict, offset: int):
    ranked = []
    for seq, atoms in partners.items():
        dist = mind(query, stack(atoms))
        aa = AA3[atoms[0]["resname"]]
        plddt = float(np.mean([row["plddt"] for row in atoms]))
        ranked.append((dist, aa, seq + offset, plddt))
    ranked.sort()
    return ranked


def main() -> None:
    archive = zipfile.ZipFile(ZIP)
    job = json.loads(archive.read("fold_vp28_trimer_pmrab7_gtp_job_request.json"))[0]
    seed = job["modelSeeds"][0]
    templates = []
    for name in archive.namelist():
        if name.endswith(".cif") and "/fold_" in name and "template_hit_" in name:
            head = archive.read(name).decode().splitlines()[0]
            templates.append((name.rsplit("/", 1)[-1], head.replace("data_", "")))

    rows0 = parse_atoms(archive.read("fold_vp28_trimer_pmrab7_gtp_model_0.cif").decode())
    vp_seq = sequence_of(residue_map(rows0, "A"))
    rab_seq = sequence_of(residue_map(rows0, "D"))
    expected_vp = job["sequences"][0]["proteinChain"]["sequence"]
    expected_rab = job["sequences"][1]["proteinChain"]["sequence"]
    if vp_seq != expected_vp or rab_seq != expected_rab:
        raise RuntimeError("parsed sequence does not match the job request")
    for canonical, aa in {**STRIP, **OUTER}.items():
        if vp_seq[canonical - 32] != aa:
            raise RuntimeError(f"VP28 {canonical} is {vp_seq[canonical - 32]}, expected {aa}")
    for seq, aa in ((37, "Y"), (41, "I"), (69, "R"), (70, "F"), (178, "S")):
        if rab_seq[seq - 1] != aa:
            raise RuntimeError(f"Rab7 {seq} is {rab_seq[seq - 1]}, expected {aa}")

    table = []
    detail_lines = []
    for model_index in range(5):
        summary = json.loads(
            archive.read(f"fold_vp28_trimer_pmrab7_gtp_summary_confidences_{model_index}.json")
        )
        rows = parse_atoms(
            archive.read(f"fold_vp28_trimer_pmrab7_gtp_model_{model_index}.cif").decode()
        )
        vp = {chain: residue_map(rows, chain) for chain in "ABC"}
        rab = residue_map(rows, "D")
        gtp = stack([row for row in rows if row["chain"] == "E"])
        mg = stack([row for row in rows if row["chain"] == "F"])
        pair = summary["chain_pair_iptm"]
        pae = summary["chain_pair_pae_min"]
        vp_rab_iptm = [pair[i][3] for i in range(3)]
        vp_rab_pae = [pae[i][3] for i in range(3)]
        sw1 = stack([row for seq in SWITCH_I for row in rab[seq]])
        sw2 = stack([row for seq in SWITCH_II for row in rab[seq]])
        sw1_plddt = mean_plddt(rab, SWITCH_I)
        sw2_plddt = mean_plddt(rab, SWITCH_II)
        focus = {37: "Y", 41: "I", 69: "R", 70: "F", 71: "Q", 72: "S"}
        focus_plddt = {f"{aa}{seq}": round(mean_plddt(rab, [seq]), 1) for seq, aa in focus.items()}

        def target_xyz(chain, canonical):
            return stack(vp[chain][canonical - 31])

        landings = []
        for chain in "ABC":
            sw1_g = mind(sw1, target_xyz(chain, 113))
            sw1_q = mind(sw1, target_xyz(chain, 114))
            sw2_g = mind(sw2, target_xyz(chain, 113))
            sw2_q = mind(sw2, target_xyz(chain, 114))
            sw1_best = min(sw1_g, sw1_q)
            sw2_best = min(sw2_g, sw2_q)
            landings.append(
                {
                    "chain": chain,
                    "sw1": sw1_best,
                    "sw2": sw2_best,
                    "sw1_g": sw1_g,
                    "sw1_q": sw1_q,
                    "sw2_g": sw2_g,
                    "sw2_q": sw2_q,
                    "both": sw1_best <= CONTACT and sw2_best <= CONTACT,
                }
            )
        landings.sort(key=lambda item: item["sw1"] + item["sw2"])
        best_land = landings[0]

        def patch_closest(spec):
            best = (1e9, "", "")
            for chain in "ABC":
                for canonical, aa in spec.items():
                    dist = mind(stack([row for seq in rab for row in rab[seq]]), target_xyz(chain, canonical))
                    if dist < best[0]:
                        best = (dist, chain, f"{aa}{canonical}")
            return best

        loop = patch_closest({127: "N", 129: "S", 131: "K", 135: "T"})
        dede = patch_closest({164: "D", 166: "D", 167: "E", 170: "T"})
        strip = patch_closest(STRIP)
        outer_rows = []
        for canonical, aa in sorted(OUTER.items()):
            best = patch_closest({canonical: aa})
            outer_rows.append((best[0], best[1], f"{aa}{canonical}"))

        vp_all = {seq: atoms for chain in "ABC" for seq, atoms in vp[chain].items()}
        # Closest VP28 residue to each switch, searched per chain so the chain is known.
        sw1_hits = []
        sw2_hits = []
        for chain in "ABC":
            sw1_hits.extend(
                (dist, chain, f"{aa}{canonical}", plddt)
                for dist, aa, canonical, plddt in closest_residue(sw1, vp[chain], 31)
            )
            sw2_hits.extend(
                (dist, chain, f"{aa}{canonical}", plddt)
                for dist, aa, canonical, plddt in closest_residue(sw2, vp[chain], 31)
            )
        sw1_hits.sort()
        sw2_hits.sort()

        rab_all = stack([row for seq in rab for row in rab[seq]])
        vp_xyz = stack([row for chain in "ABC" for seq in vp[chain] for row in vp[chain][seq]])
        any_contact = mind(rab_all, vp_xyz)

        def ca_of(grouped, seq):
            return next(row["xyz"] for row in grouped[seq] if row["atom"] == "CA")

        vp_ca = np.vstack([ca_of(vp[chain], seq) for chain in "ABC" for seq in vp[chain]])
        thr32 = np.vstack([ca_of(vp[chain], 1) for chain in "ABC"])
        rab_ca = np.vstack([ca_of(rab, seq) for seq in rab])
        viral = thr32.mean(axis=0) - vp_ca.mean(axis=0)
        host = ca_of(rab, 178) - rab_ca.mean(axis=0)
        viral = viral / np.linalg.norm(viral)
        host = host / np.linalg.norm(host)
        angle = float(np.degrees(np.arccos(np.clip(float(np.dot(viral, host)), -1, 1))))
        stalk = mind(stack([row for chain in "ABC" for row in vp[chain][1]]), rab_all)
        tail = mind(stack([row for seq in range(174, 179) for row in rab[seq]]), vp_xyz)
        if angle >= 120 and stalk > CONTACT and tail > CONTACT:
            membrane = "PASS"
        elif angle >= 90 and stalk > CONTACT and tail > CONTACT:
            membrane = "WARN"
        else:
            membrane = "FAIL"

        row = {
            "model": model_index,
            "ranking_score": summary["ranking_score"],
            "ptm": summary["ptm"],
            "iptm": summary["iptm"],
            "vp_ptm": summary["chain_ptm"][0],
            "rab_ptm": summary["chain_ptm"][3],
            "vp_rab_iptm_min": min(vp_rab_iptm),
            "vp_rab_iptm_max": max(vp_rab_iptm),
            "vp_rab_pae_min": min(vp_rab_pae),
            "rab_gtp_iptm": pair[3][4],
            "rab_gtp_pae": pae[3][4],
            "rab_mg_iptm": pair[3][5],
            "rab_mg_pae": pae[3][5],
            "switch_I_plddt": round(sw1_plddt, 1),
            "switch_II_plddt": round(sw2_plddt, 1),
            "focus_plddt": focus_plddt,
            "closest_chain": best_land["chain"],
            "sw1_to_strip": round(best_land["sw1"], 2),
            "sw2_to_strip": round(best_land["sw2"], 2),
            "sw1_G113": round(best_land["sw1_g"], 2),
            "sw1_Q114": round(best_land["sw1_q"], 2),
            "sw2_G113": round(best_land["sw2_g"], 2),
            "sw2_Q114": round(best_land["sw2_q"], 2),
            "both_switches_on_strip": best_land["both"],
            "loop_closest": f"{loop[1]} {loop[2]} {loop[0]:.2f}",
            "dede_closest": f"{dede[1]} {dede[2]} {dede[0]:.2f}",
            "strip_any_rab7": f"{strip[1]} {strip[2]} {strip[0]:.2f}",
            "sw1_nearest": ", ".join(
                f"{chain} {label} {dist:.2f}" for dist, chain, label, _plddt in sw1_hits[:3]
            ),
            "sw2_nearest": ", ".join(
                f"{chain} {label} {dist:.2f}" for dist, chain, label, _plddt in sw2_hits[:3]
            ),
            "any_rab7_vp28": round(any_contact, 2),
            "gtp_to_sw1": round(mind(gtp, sw1), 2),
            "gtp_to_sw2": round(mind(gtp, sw2), 2),
            "gtp_to_Y37": round(mind(gtp, stack(rab[37])), 2),
            "mg_to_gtp": round(mind(mg, gtp), 2),
            "membrane": membrane,
            "anchor_angle": round(angle, 1),
            "stalk32_A": round(stalk, 2),
            "tail174_A": round(tail, 2),
            "outer": "; ".join(f"{label} {chain} {dist:.2f}" for dist, chain, label in sorted(outer_rows)),
        }
        usable = row["vp_rab_iptm_max"] >= USABLE_IPTM and best_land["both"]
        row["strip_survives"] = usable
        table.append(row)
        detail_lines.append(row)
        print(
            f"model {model_index} iptm {row['iptm']:.2f} vp-rab {row['vp_rab_iptm_min']:.2f}-{row['vp_rab_iptm_max']:.2f} "
            f"pae {row['vp_rab_pae_min']:.1f} swI {row['sw1_to_strip']:.2f} swII {row['sw2_to_strip']:.2f} "
            f"both {row['both_switches_on_strip']} survives {usable} membrane {membrane} {angle:.1f}"
        )
        print(f"  sw1 nearest {row['sw1_nearest']}")
        print(f"  sw2 nearest {row['sw2_nearest']}")
        print(f"  loop {row['loop_closest']}  dede {row['dede_closest']}  any {row['any_rab7_vp28']}")
        print(f"  pLDDT swI {sw1_plddt:.1f} swII {sw2_plddt:.1f} focus {focus_plddt}")
        print(f"  GTP swI {row['gtp_to_sw1']} swII {row['gtp_to_sw2']} Y37 {row['gtp_to_Y37']} Mg {row['mg_to_gtp']}")

    csv_path = OUT / "gtp_complex_contacts.csv"
    fieldnames = [key for key in table[0] if key != "focus_plddt"]
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in table:
            writer.writerow({key: row[key] for key in fieldnames})

    survives = [row for row in table if row["strip_survives"]]
    print("TEMPLATES")
    for name, pdb in templates:
        print(f"  {pdb}  {name}")
    print(f"SEED {seed}")
    print(f"SURVIVES {len(survives)} of 5")
    print(f"WROTE {csv_path}")


if __name__ == "__main__":
    main()
