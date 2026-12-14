"""
Stage 2 small-molecule docking and hotspot-blocker screen.

Windows path: AutoDock Vina is invoked as vina_1.2.7_win.exe via subprocess.
The receptor PDBQT writer is pure Python (standard amino acids, zero partial charge).
Ligands are built with RDKit and written with Meeko.

Does not modify Phase 3/4 scanners or existing reports/wssv_vp28 files.
"""
from __future__ import annotations

import subprocess
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
VINA_EXE = ROOT / "tools" / "vina" / "vina_1.2.7_win.exe"
VINA_URL = "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_win.exe"

PDB_PATH = ROOT / "data" / "custom_targets" / "wssv_vp28" / "2ED6.pdb"
FASTA_PATH = ROOT / "data" / "custom_targets" / "wssv_vp28" / "Q9ICB7.fasta"
AUDIT_CSV = ROOT / "reports" / "wssv_vp28" / "vp28_trimer_audit.csv"
LIGAND_CSV = ROOT / "data" / "custom_targets" / "wssv_vp28" / "starter_ligands.csv"
OUT_DIR = ROOT / "reports" / "wssv_vp28_docking"

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AROMATIC_C = {
    "PHE": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TYR": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TRP": {"CG", "CD1", "CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "HIS": {"CG", "CD2", "CE1"},
}
# Nitrogens that are acceptors when the crystal has no explicit polar H.
ACCEPTOR_N = {("HIS", "ND1"), ("HIS", "NE2")}
DONOR_N = {
    ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
    ("LYS", "NZ"), ("ASN", "ND2"), ("GLN", "NE2"), ("TRP", "NE1"),
}
PATCHES = {
    "patch_B_DEDE": {
        "residues": (164, 166, 167, 170),
        "labels": ("D164", "D166", "E167", "T170"),
        "size": (22.0, 22.0, 22.0),
    },
    "patch_A_loop127": {
        "residues": (127, 129, 131, 135),
        "labels": ("N127", "S129", "K131", "T135"),
        "size": (22.0, 22.0, 22.0),
    },
}

# PubChem isomeric SMILES (CID noted). RDKit re-canonicalizes before the CSV is written.
LIGANDS = [
    ("egcg", "Polyphenol", "Epigallocatechin gallate", 65064, "C1[C@H]([C@H](OC2=CC(=CC(=C21)O)O)C3=CC(=C(C(=C3)O)O)O)OC(=O)C4=CC(=C(C(=C4)O)O)O"),
    ("quercetin", "Polyphenol", "Quercetin", 5280343, "C1=CC(=C(C=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O)O)O"),
    ("rutin", "Polyphenol", "Rutin", 5280805, "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H]([C@@H](O2)OC3=C(OC4=CC(=CC(=C4C3=O)O)O)C5=CC(=C(C=C5)O)O)O)O)O)O)O)O"),
    ("kaempferol", "Polyphenol", "Kaempferol", 5280863, "C1=CC(=CC=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O)O"),
    ("baicalein", "Polyphenol", "Baicalein", 5281605, "C1=CC=C(C=C1)C2=CC(=O)C3=C(O2)C=C(C(=C3O)O)O"),
    ("curcumin", "Polyphenol", "Curcumin", 969516, "COC1=C(C=CC(=C1)/C=C/C(=O)CC(=O)/C=C/C2=CC(=C(C=C2)O)OC)O"),
    ("resveratrol", "Polyphenol", "Resveratrol", 445154, "C1=CC(=CC=C1/C=C/C2=CC(=CC(=C2)O)O)O"),
    ("gallic_acid", "Polyphenol", "Gallic acid", 370, "C1=C(C=C(C(=C1O)O)O)C(=O)O"),
    ("caffeic_acid", "Polyphenol", "Caffeic acid", 689043, "C1=CC(=C(C=C1/C=C/C(=O)O)O)O"),
    ("rosmarinic_acid", "Polyphenol", "Rosmarinic acid", 5281792, "C1=CC(=C(C=C1C[C@H](C(=O)O)OC(=O)/C=C/C2=CC(=C(C=C2)O)O)O)O"),
    ("stigmasterol", "Triterpenoid", "Stigmasterol", 5280794, "CC[C@H](/C=C/[C@@H](C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C)C(C)C"),
    ("lupeol", "Triterpenoid", "Lupeol", 259846, "CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)C"),
    ("betulin", "Triterpenoid", "Betulin", 72326, "CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)CO"),
    ("betulinic_acid", "Triterpenoid", "Betulinic acid", 64971, "CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)C(=O)O"),
    ("ursolic_acid", "Triterpenoid", "Ursolic acid", 64945, "C[C@@H]1CC[C@@]2(CC[C@@]3(C(=CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CC[C@@H](C5(C)C)O)C)C)[C@@H]2[C@H]1C)C)C(=O)O"),
    ("berberine", "Alkaloid", "Berberine", 2353, "COC1=C(C2=C[N+]3=C(C=C2C=C1)C4=CC5=C(C=C4CC3)OCO5)OC"),
    ("piperine", "Alkaloid", "Piperine", 638024, "C1CCN(CC1)C(=O)/C=C/C=C/C2=CC3=C(C=C2)OCO3"),
    ("thymol", "Essential oil", "Thymol", 6989, "CC1=CC(=C(C=C1)C(C)C)O"),
    ("carvacrol", "Essential oil", "Carvacrol", 10364, "CC1=C(C=C(C=C1)C(C)C)O"),
    ("eugenol", "Essential oil", "Eugenol", 3314, "COC1=C(C=CC(=C1)CC=C)O"),
]


def ensure_vina() -> Path:
    VINA_EXE.parent.mkdir(parents=True, exist_ok=True)
    if not VINA_EXE.exists() or VINA_EXE.stat().st_size < 100_000:
        req = urllib.request.Request(VINA_URL, headers={"User-Agent": "atom-docking/0.1"})
        VINA_EXE.write_bytes(urllib.request.urlopen(req, timeout=120).read())
    proc = subprocess.run([str(VINA_EXE), "--version"], capture_output=True, text=True, check=False)
    text = (proc.stdout or "") + (proc.stderr or "")
    if "AutoDock Vina" not in text:
        raise RuntimeError(f"Vina --version failed:\n{text}")
    print(text.strip())
    return VINA_EXE


def read_fasta(path: Path) -> str:
    return "".join(l.strip() for l in path.read_text(encoding="utf-8").splitlines() if not l.startswith(">")).upper()


def format_atom_name(atom: str) -> str:
    atom = atom.strip()
    if len(atom) >= 4:
        return atom[:4]
    return f" {atom:<3s}"[:4]


def element_of(atom_name: str, element_col: str) -> str:
    if element_col:
        return element_col.upper()
    letters = "".join(c for c in atom_name if c.isalpha())
    if not letters:
        return ""
    if letters[0] in {"H", "C", "N", "O", "S", "P"} and (len(letters) == 1 or letters[1].islower() or letters[0] != "C"):
        # CA, CB, CD1 are carbon; HG, HD1 are hydrogen when the first letter says so.
        return letters[0]
    return letters[0]


def autodock_type(resname: str, atom_name: str, element: str) -> str | None:
    """Return an AutoDock type, or None to drop the atom (nonpolar H)."""
    if element == "H":
        return "HD"
    if element == "C":
        return "A" if atom_name in AROMATIC_C.get(resname, set()) else "C"
    if element == "N":
        if (resname, atom_name) in ACCEPTOR_N:
            return "NA"
        return "N"
    if element == "O":
        return "OA"
    if element == "S":
        return "SA" if resname == "CYS" else "S"
    return None


def load_trimer_atoms(pdb_path: Path) -> list[dict]:
    atoms = []
    seen = set()
    with pdb_path.open(encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            resname = line[17:20].strip()
            if resname not in AA3:
                continue
            chain = line[21]
            if chain not in ("A", "B", "C"):
                continue
            atom_name = line[12:16].strip()
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            element = element_of(atom_name, line[76:78].strip() if len(line) >= 78 else "")
            atype = autodock_type(resname, atom_name, element)
            if atype is None or (element == "H" and atype != "HD"):
                continue
            # Crystal structures have no hydrogens; drop H unless we can prove a polar parent.
            if element == "H":
                continue
            key = (chain, resseq, line[26], atom_name)
            if key in seen:
                continue
            seen.add(key)
            atoms.append({
                "atom": atom_name,
                "resname": resname,
                "chain": chain,
                "resseq": resseq,
                "icode": line[26].strip(),
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
                "element": element,
                "atype": atype,
                "aa": AA3[resname],
            })
    if not atoms:
        raise RuntimeError(f"No protein atoms read from {pdb_path}")
    return atoms


def write_receptor_pdbqt(atoms: list[dict], dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    lines = ["REMARK VP28 biological trimer chains A B C", "REMARK partial charges set to 0.000 (Vina score ignores them)"]
    serial = 1
    prev_chain = None
    for atom in atoms:
        if prev_chain is not None and atom["chain"] != prev_chain:
            lines.append("TER")
        name = format_atom_name(atom["atom"])
        lines.append(
            f"ATOM  {serial:5d} {name} {atom['resname']:>3s} {atom['chain']}{atom['resseq']:4d}    "
            f"{atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}  1.00  0.00     0.000 {atom['atype']:>2s}"
        )
        serial += 1
        prev_chain = atom["chain"]
    lines.append("TER")
    lines.append("END")
    text = "\n".join(lines) + "\n"
    if "NaN" in text or "nan" in text:
        raise RuntimeError("Receptor PDBQT contains NaN coordinates")
    dest.write_text(text, encoding="utf-8")
    chains = set()
    n_atom = 0
    for line in text.splitlines():
        if line.startswith("ATOM"):
            n_atom += 1
            chains.add(line[21])
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            if not np.isfinite(xyz).all():
                raise RuntimeError("Non-finite receptor coordinate")
            atype = line.split()[-1]
            if atype not in {"C", "A", "N", "NA", "OA", "S", "SA", "HD"}:
                raise RuntimeError(f"Bad atom type {atype}")
    if chains != {"A", "B", "C"}:
        raise RuntimeError(f"Receptor chains are {chains}, expected A B C")
    print(f"Receptor PDBQT: {n_atom} atoms, chains {sorted(chains)} -> {dest}")


def chain_a_sequence_ok(atoms: list[dict], canonical: str) -> None:
    cas = [a for a in atoms if a["chain"] == "A" and a["atom"] == "CA"]
    seq = "".join(a["aa"] for a in cas)
    start = canonical.find(seq)
    if start != 31 or cas[0]["resseq"] != 32 or cas[-1]["resseq"] != 201:
        raise RuntimeError(
            f"Chain A mapping unexpected: find={start} res {cas[0]['resseq']}..{cas[-1]['resseq']} len={len(seq)}"
        )
    if canonical[31:201] != seq:
        raise RuntimeError("Chain A sequence does not match Q9ICB7 32-201")


def patch_boxes(atoms: list[dict]) -> dict[str, dict]:
    boxes = {}
    for name, spec in PATCHES.items():
        wanted = set(spec["residues"])
        xyz = [
            (a["x"], a["y"], a["z"])
            for a in atoms
            if a["chain"] == "A" and a["resseq"] in wanted and a["element"] != "H"
        ]
        found = {a["resseq"] for a in atoms if a["chain"] == "A" and a["resseq"] in wanted}
        if found != wanted:
            raise RuntimeError(f"{name} missing residues {sorted(wanted - found)}")
        arr = np.asarray(xyz, dtype=np.float64)
        center = arr.mean(axis=0)
        boxes[name] = {
            "center": tuple(float(v) for v in center),
            "size": spec["size"],
            "labels": spec["labels"],
            "residues": spec["residues"],
        }
        print(
            f"{name} center=({center[0]:.3f}, {center[1]:.3f}, {center[2]:.3f}) "
            f"size={spec['size'][0]:.1f} x {spec['size'][1]:.1f} x {spec['size'][2]:.1f} "
            f"n_heavy={len(xyz)}"
        )
    return boxes


def prepare_ligands(dest_dir: Path) -> pd.DataFrame:
    from rdkit import Chem
    from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    dest_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    preparator = MoleculePreparation()
    for ligand_id, group, title, cid, raw_smiles in LIGANDS:
        mol = Chem.MolFromSmiles(raw_smiles)
        if mol is None:
            raise RuntimeError(f"Invalid SMILES for {ligand_id}")
        smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        status = AllChem.EmbedMolecule(mol, params)
        if status != 0:
            params.useRandomCoords = True
            status = AllChem.EmbedMolecule(mol, params)
        if status != 0:
            raise RuntimeError(f"3D embed failed for {ligand_id}")
        if AllChem.MMFFHasAllMoleculeParams(mol):
            ff = "MMFF94"
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        else:
            ff = "UFF"
            AllChem.UFFOptimizeMolecule(mol, maxIters=500)
        setups = preparator.prepare(mol)
        if not setups:
            raise RuntimeError(f"Meeko produced no setup for {ligand_id}")
        pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not ok:
            pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0], bad_charge_ok=True)
        if not ok:
            raise RuntimeError(f"Meeko PDBQT failed for {ligand_id}: {err}")
        (dest_dir / f"{ligand_id}.pdbqt").write_text(pdbqt, encoding="utf-8")
        mw = float(Descriptors.MolWt(Chem.RemoveHs(mol)))
        logp = float(Crippen.MolLogP(Chem.RemoveHs(mol)))
        hbd = int(Lipinski.NumHDonors(Chem.RemoveHs(mol)))
        hba = int(Lipinski.NumHAcceptors(Chem.RemoveHs(mol)))
        tpsa = float(Descriptors.TPSA(Chem.RemoveHs(mol)))
        rot = int(Lipinski.NumRotatableBonds(Chem.RemoveHs(mol)))
        heavy = int(Lipinski.HeavyAtomCount(Chem.RemoveHs(mol)))
        violations = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
        rows.append({
            "ligand_id": ligand_id,
            "name": title,
            "group": group,
            "pubchem_cid": cid,
            "smiles": smiles,
            "forcefield": ff,
            "mw": mw,
            "logp": logp,
            "hbd": hbd,
            "hba": hba,
            "tpsa": tpsa,
            "rot_bonds": rot,
            "heavy_atoms": heavy,
            "lipinski_violations": violations,
        })
        print(f"Ligand {ligand_id:18s} heavy={heavy:3d} rot={rot:2d} ff={ff} violations={violations}")
    frame = pd.DataFrame(rows)
    LIGAND_CSV.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(LIGAND_CSV, index=False)
    return frame


def target_atoms(atoms: list[dict], resseqs: tuple[int, ...]) -> dict[int, list[dict]]:
    out = {r: [] for r in resseqs}
    for atom in atoms:
        if atom["chain"] == "A" and atom["resseq"] in out and atom["element"] != "H":
            out[atom["resseq"]].append(atom)
    return out


def parse_pose_heavy(path: Path) -> tuple[float, list[dict]]:
    affinity = None
    heavy = []
    in_first = False
    saw_model = False
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL"):
            if saw_model:
                break
            saw_model = True
            in_first = True
            continue
        if line.startswith("ENDMDL") and in_first:
            break
        if line.startswith("REMARK VINA RESULT") and affinity is None:
            affinity = float(line.split()[3])
        if in_first or not saw_model:
            if line.startswith(("ATOM", "HETATM")):
                atype = line.split()[-1]
                if atype in {"HD", "H"}:
                    continue
                name = line[12:16].strip()
                element = element_of(name, "")
                if element == "H":
                    continue
                heavy.append({
                    "element": element if element in {"C", "N", "O", "S", "P", "F", "Cl", "Br"} else atype[:1],
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                })
    if affinity is None or not heavy:
        raise RuntimeError(f"Could not parse mode 1 from {path}")
    return affinity, heavy


def contact_metrics(pose: list[dict], residue_atoms: dict[int, list[dict]], labels: tuple[str, ...], resseqs: tuple[int, ...]) -> dict:
    lig = np.array([[a["x"], a["y"], a["z"]] for a in pose], dtype=np.float64)
    lig_el = [a["element"] for a in pose]
    touched = []
    min_dist = 1e9
    polar = 0
    for resseq, label in zip(resseqs, labels):
        rec = residue_atoms[resseq]
        rec_xyz = np.array([[a["x"], a["y"], a["z"]] for a in rec], dtype=np.float64)
        dist = np.linalg.norm(lig[:, None, :] - rec_xyz[None, :, :], axis=-1)
        min_dist = min(min_dist, float(dist.min()))
        if float(dist.min()) <= 4.0:
            touched.append(label)
        for i, el_l in enumerate(lig_el):
            if el_l not in {"N", "O"}:
                continue
            for j, atom in enumerate(rec):
                if atom["element"] in {"N", "O"} and dist[i, j] <= 3.5:
                    polar += 1
    return {
        "n_target_residues_touched_4A": len(touched),
        "touched_residues": ",".join(touched),
        "polar_contacts_3p5A": polar,
        "min_dist_to_patch_A": min_dist,
    }


def run_vina(vina: Path, receptor: Path, ligand: Path, box: dict, out_path: Path) -> None:
    if out_path.exists() and "REMARK VINA RESULT" in out_path.read_text(encoding="utf-8", errors="ignore"):
        return
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cx, cy, cz = box["center"]
    sx, sy, sz = box["size"]
    cmd = [
        str(vina),
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--center_x", f"{cx:.3f}",
        "--center_y", f"{cy:.3f}",
        "--center_z", f"{cz:.3f}",
        "--size_x", f"{sx:.1f}",
        "--size_y", f"{sy:.1f}",
        "--size_z", f"{sz:.1f}",
        "--exhaustiveness", "16",
        "--num_modes", "9",
        "--seed", "42",
        "--out", str(out_path),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0 or not out_path.exists():
        raise RuntimeError(
            f"Vina failed for {out_path.name} (code {proc.returncode})\n{proc.stdout}\n{proc.stderr}"
        )


def make_plot(results: pd.DataFrame, dest: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"patch_B_DEDE": "#E4572E", "patch_A_loop127": "#1F4E79"}
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 8.2), dpi=200)

    ax = axes[0]
    y = 0
    yticks = []
    ylabels = []
    for patch in ("patch_B_DEDE", "patch_A_loop127"):
        top = results[results["patch"] == patch].nsmallest(10, "affinity_kcal_mol")
        top = top.sort_values("affinity_kcal_mol", ascending=False)
        for row in top.itertuples(index=False):
            ax.barh(y, -row.affinity_kcal_mol, color=colors[patch], height=0.72)
            ax.text(
                -row.affinity_kcal_mol + 0.05,
                y,
                f"{row.affinity_kcal_mol:.2f}  ({int(row.n_target_residues_touched_4A)} res)",
                va="center",
                fontsize=7,
            )
            yticks.append(y)
            short = "B" if patch.endswith("DEDE") else "A"
            ylabels.append(f"{row.ligand} [{short}]")
            y += 1
        y += 0.6
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=8)
    ax.set_xlabel("Predicted tightness (−kcal/mol)")
    ax.set_title("Top 10 hits per patch")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    for patch, color in colors.items():
        sub = results[results["patch"] == patch]
        ax.scatter(
            sub["affinity_kcal_mol"],
            sub["LE"],
            s=40 + 28 * sub["n_target_residues_touched_4A"],
            c=color,
            alpha=0.9,
            label=patch,
            linewidths=0,
        )
    top6 = results.nsmallest(6, "affinity_kcal_mol")
    offsets = [(6, 6), (6, -10), (-48, 8), (-52, -8), (8, 12), (-40, 14)]
    for i, row in enumerate(top6.itertuples(index=False)):
        ax.annotate(
            row.ligand,
            (row.affinity_kcal_mol, row.LE),
            textcoords="offset points",
            xytext=offsets[i],
            fontsize=8,
            arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.6},
        )
    ax.set_xlabel("Affinity (kcal/mol)")
    ax.set_ylabel("Ligand efficiency")
    ax.set_title("Affinity vs ligand efficiency")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(dest, dpi=200)
    plt.close(fig)


def write_report(path: Path, boxes: dict, results: pd.DataFrame, elapsed: float) -> None:
    lines = [
        "# WSSV VP28 trimer docking screen",
        "",
        "Rigid AutoDock Vina 1.2.7 screen of 20 feed-grade natural products against the intact biological trimer (2ED6 chains A, B, C). The monomer interface seam around I44 is occupied by chains B and C, so it is not an open pocket.",
        "",
        f"- Wall time: **{elapsed / 60:.1f} min** ({elapsed:.0f} s)",
        "- Exhaustiveness 16, 9 modes, seed 42",
        "- Ligand efficiency = −affinity / heavy atoms",
        "",
        "## Grid boxes (Chain A heavy-atom centroids)",
        "",
        "| patch | residues | center (Å) | size (Å) |",
        "|:------|:---------|:-----------|:---------|",
    ]
    for name, box in boxes.items():
        c = box["center"]
        s = box["size"]
        lines.append(
            f"| {name} | {', '.join(box['labels'])} | ({c[0]:.3f}, {c[1]:.3f}, {c[2]:.3f}) | {s[0]:.1f} × {s[1]:.1f} × {s[2]:.1f} |"
        )
    for patch, title in (
        ("patch_B_DEDE", "Top 10 — acidic velcro patch D164/D166/E167/T170"),
        ("patch_A_loop127", "Top 10 — protrusion loop N127/S129/K131/T135"),
    ):
        lines += [
            "",
            f"## {title}",
            "",
            "| rank | ligand | kcal/mol | LE | residues ≤4 Å | polar ≤3.5 Å | min dist (Å) |",
            "|-----:|:-------|---------:|---:|:--------------|-------------:|-------------:|",
        ]
        top = results[results["patch"] == patch].nsmallest(10, "affinity_kcal_mol")
        for i, row in enumerate(top.itertuples(index=False), 1):
            lines.append(
                f"| {i} | {row.ligand} | {row.affinity_kcal_mol:.2f} | {row.LE:.3f} | {row.touched_residues or '—'} | {int(row.polar_contacts_3p5A)} | {row.min_dist_to_patch_A:.2f} |"
            )
    lines += [
        "",
        "A hit that scores well but lists no touched residues is sitting in the search box without contacting the mapped hotspot.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def print_top(results: pd.DataFrame) -> None:
    for patch in ("patch_B_DEDE", "patch_A_loop127"):
        print(f"\nTop 5 {patch}")
        top = results[results["patch"] == patch].nsmallest(5, "affinity_kcal_mol")
        for i, row in enumerate(top.itertuples(index=False), 1):
            print(
                f"  {i}. {row.ligand:18s} {row.affinity_kcal_mol:7.2f} kcal/mol  "
                f"LE={row.LE:.3f}  touched={row.touched_residues or '—'}  "
                f"polar={int(row.polar_contacts_3p5A)}  min={row.min_dist_to_patch_A:.2f} A"
            )


def main():
    t0 = time.perf_counter()
    vina = ensure_vina()
    canonical = read_fasta(FASTA_PATH)
    if not AUDIT_CSV.exists():
        raise RuntimeError(f"Missing trimer audit {AUDIT_CSV}")
    audit = pd.read_csv(AUDIT_CSV)
    outer = audit[audit["trimer_bucket"] == "True_Outer_Receptor_Target"]
    print(f"Audit outer-receptor residues: {', '.join(outer.wt_aa + outer.pos.astype(int).astype(str))}")

    atoms = load_trimer_atoms(PDB_PATH)
    chain_a_sequence_ok(atoms, canonical)
    receptor = OUT_DIR / "receptor" / "vp28_trimer_ABC.pdbqt"
    write_receptor_pdbqt(atoms, receptor)
    boxes = patch_boxes(atoms)

    library = prepare_ligands(OUT_DIR / "ligands_pdbqt")
    pose_dir = OUT_DIR / "poses"
    rows = []
    jobs = [(patch, lig) for lig in library.itertuples(index=False) for patch in boxes]
    for n, (patch, lig) in enumerate(jobs, 1):
        out_path = pose_dir / f"{patch}_{lig.ligand_id}_out.pdbqt"
        print(f"[{n}/{len(jobs)}] {patch} {lig.ligand_id}", flush=True)
        run_vina(vina, receptor, OUT_DIR / "ligands_pdbqt" / f"{lig.ligand_id}.pdbqt", boxes[patch], out_path)
        affinity, pose = parse_pose_heavy(out_path)
        spec = boxes[patch]
        metrics = contact_metrics(
            pose,
            target_atoms(atoms, spec["residues"]),
            spec["labels"],
            spec["residues"],
        )
        rows.append({
            "patch": patch,
            "ligand": lig.ligand_id,
            "affinity_kcal_mol": affinity,
            "LE": -affinity / lig.heavy_atoms,
            **metrics,
            "mw": lig.mw,
            "logp": lig.logp,
            "hbd": lig.hbd,
            "hba": lig.hba,
            "tpsa": lig.tpsa,
            "rot_bonds": lig.rot_bonds,
            "heavy_atoms": lig.heavy_atoms,
            "lipinski_violations": lig.lipinski_violations,
        })
    results = pd.DataFrame(rows).sort_values(["affinity_kcal_mol", "ligand", "patch"]).reset_index(drop=True)
    if len(results) != 40:
        raise RuntimeError(f"Expected 40 docking rows, got {len(results)}")
    results_path = OUT_DIR / "docking_results.csv"
    results.to_csv(results_path, index=False)
    make_plot(results, OUT_DIR / "docking_leaderboard.png")
    elapsed = time.perf_counter() - t0
    write_report(OUT_DIR / "WSSV_DOCKING_REPORT.md", boxes, results, elapsed)
    print_top(results)
    print(f"\nWrote {results_path}")
    print(f"Wall time {elapsed:.0f} s")


if __name__ == "__main__":
    main()
