"""
Fetch AlphaFold DB structures and extract per-residue 3D geometry features.
Pure Python + NumPy (+ Bio.PDB.SASA.ShrakeRupley for exact RSA when available).
Handles standard proteins and overlapping human fragments (>2700 aa).
"""
from __future__ import annotations

import hashlib
import json
import time
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
AF_CACHE = ROOT / "data" / "cache" / "afdb_v1"
PDB_DIR = AF_CACHE / "pdbs"

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# Tien et al. (2013) MaxASA (Å²)
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}


def seq_sha256(seq: str) -> str:
    return hashlib.sha256(seq.encode()).hexdigest()


def afdb_cache_path(uniprot: str, sha: str) -> Path:
    return AF_CACHE / f"{uniprot}_{sha[:12]}.npz"


def _download_bytes(url: str, timeout: int = 60) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "atom-research/1.2"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def fetch_afdb_entries(uniprot: str) -> list[dict]:
    url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"
    try:
        raw = _download_bytes(url)
        entries = json.loads(raw.decode("utf-8"))
        return entries if isinstance(entries, list) else [entries]
    except Exception as e:
        print(f"  [AFDB] API lookup failed for {uniprot}: {e}")
        return []


def parse_pdb_geometry(pdb_path: Path) -> dict:
    residues: dict = {}
    suffix = pdb_path.suffix.lower()
    if suffix == ".cif":
        # mmCIF path (GCS proteome shards)
        try:
            from Bio.PDB import MMCIFParser
            from Bio.PDB.SASA import ShrakeRupley

            parser = MMCIFParser(QUIET=True)
            struct = parser.get_structure("af", str(pdb_path))
            for res in struct.get_residues():
                het, resseq, _ = res.id
                if het.strip():
                    continue
                resname = res.get_resname()
                aa = AA3_TO_1.get(resname)
                if aa is None:
                    continue
                ca = res["CA"] if "CA" in res else None
                cb = res["CB"] if "CB" in res else None
                if ca is None:
                    continue
                residues[int(resseq)] = {
                    "aa": aa,
                    "plddt": float(ca.get_bfactor()),
                    "ca": np.array(ca.get_coord(), dtype=np.float32),
                    "cb": np.array(cb.get_coord(), dtype=np.float32) if cb is not None else None,
                    "sasa": np.nan,
                }
            try:
                sr = ShrakeRupley()
                sr.compute(struct, level="R")
                for res in struct.get_residues():
                    resseq = int(res.id[1])
                    if resseq in residues:
                        residues[resseq]["sasa"] = float(getattr(res, "sasa", np.nan))
            except Exception as e:
                print(f"  [AFDB] SASA skip ({pdb_path.name}): {e}")
            return residues
        except Exception as e:
            print(f"  [AFDB] CIF parse fail {pdb_path.name}: {e}")
            return {}

    with pdb_path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            atom = line[12:16].strip()
            if atom not in ("CA", "CB"):
                continue
            resname = line[17:20].strip()
            aa = AA3_TO_1.get(resname)
            if aa is None:
                continue
            resseq = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bfac = float(line[60:66])
            rec = residues.setdefault(
                resseq, {"aa": aa, "plddt": bfac, "ca": None, "cb": None, "sasa": np.nan}
            )
            if atom == "CA":
                rec["ca"] = np.array([x, y, z], dtype=np.float32)
                rec["plddt"] = bfac
            elif atom == "CB":
                rec["cb"] = np.array([x, y, z], dtype=np.float32)

    try:
        from Bio.PDB import PDBParser
        from Bio.PDB.SASA import ShrakeRupley

        parser = PDBParser(QUIET=True)
        struct = parser.get_structure("af", str(pdb_path))
        sr = ShrakeRupley()
        sr.compute(struct, level="R")
        for res in struct.get_residues():
            resseq = int(res.id[1])
            if resseq in residues:
                residues[resseq]["sasa"] = float(getattr(res, "sasa", np.nan))
    except Exception as e:
        print(f"  [AFDB] SASA skip ({pdb_path.name}): {e}")

    return residues


def compute_fragment_contacts(residues: dict) -> dict:
    keys = sorted(residues.keys())
    coords = []
    for k in keys:
        c = residues[k]["cb"] if residues[k]["cb"] is not None else residues[k]["ca"]
        coords.append(c if c is not None else np.array([np.nan, np.nan, np.nan], np.float32))
    coords = np.asarray(coords, dtype=np.float32)
    res_arr = np.asarray(keys, dtype=np.int32)

    diff = coords[:, None, :] - coords[None, :, :]
    dist = np.sqrt((diff ** 2).sum(axis=-1))
    seq_sep = np.abs(res_arr[:, None] - res_arr[None, :])
    valid = np.isfinite(dist)

    cn8 = ((dist <= 8.0) & (seq_sep >= 1) & valid).sum(axis=1).astype(np.float32)
    cn12 = ((dist <= 12.0) & (seq_sep >= 1) & valid).sum(axis=1).astype(np.float32)
    lr_cn12 = ((dist <= 12.0) & (seq_sep >= 6) & valid).sum(axis=1).astype(np.float32)
    return {k: (cn8[i], cn12[i], lr_cn12[i]) for i, k in enumerate(keys)}


def _ingest_fragment_pdb(
    pdb_file: Path,
    canonical_seq: str,
    residues_out: dict,
    best_margin: dict[int, int],
) -> int:
    """Parse one fragment PDB; map via exact CA-seq substring; return # residues added."""
    L = len(canonical_seq)
    residues = parse_pdb_geometry(pdb_file)
    if not residues:
        return 0
    keys = sorted(residues.keys())
    frag_seq = "".join(residues[i]["aa"] for i in keys)
    start0 = canonical_seq.find(frag_seq)
    if start0 < 0 and len(frag_seq) > 50:
        start0 = canonical_seq.find(frag_seq[10:-10])
        if start0 >= 0:
            start0 = start0 - 10
    if start0 < 0:
        print(f"  [AFDB] substring miss {pdb_file.name} len={len(frag_seq)}")
        return 0
    frag_start = start0 + 1
    frag_end = frag_start + len(frag_seq) - 1
    contacts = compute_fragment_contacts(residues)
    n_add = 0
    for idx_in_frag, local_pos in enumerate(keys):
        abs_pos = frag_start + idx_in_frag
        if not (1 <= abs_pos <= L):
            continue
        if canonical_seq[abs_pos - 1] != residues[local_pos]["aa"]:
            continue
        margin = min(abs_pos - frag_start, frag_end - abs_pos)
        if margin >= best_margin.get(abs_pos, -1):
            best_margin[abs_pos] = margin
            residues_out[abs_pos] = {**residues[local_pos], "_cn": contacts[local_pos]}
            n_add += 1
    return n_add


def fetch_afdb_fragments_by_files(uniprot: str, canonical_seq: str) -> dict:
    """
    For long proteins: use local AF-{uniprot}-F{k}-*.pdb (from proteome tar extract)
    or download until 404. Align via exact substring match of CA sequence.
    Overlapping residues keep the fragment where the residue is farthest from ends.
    """
    residues_out: dict = {}
    best_margin: dict[int, int] = {}
    PDB_DIR.mkdir(parents=True, exist_ok=True)

    # Prefer already-extracted local fragment PDBs/CIFs (proteome shards —
    # website/API omit human L>2700 fragments).
    local = sorted(PDB_DIR.glob(f"AF-{uniprot}-F*.pdb")) + sorted(
        PDB_DIR.glob(f"AF-{uniprot}-F*.cif")
    )
    if local:
        print(f"  [AFDB] {uniprot}: using {len(local)} local fragment files")
        for pdb_file in local:
            _ingest_fragment_pdb(pdb_file, canonical_seq, residues_out, best_margin)
        if residues_out:
            return residues_out

    versions = ["model_v6", "model_v4", "model_v3", "model_v2"]
    for ver in versions:
        got_any = False
        for k in range(1, 40):
            entry_id = f"AF-{uniprot}-F{k}"
            url = f"https://alphafold.ebi.ac.uk/files/{entry_id}-{ver}.pdb"
            pdb_file = PDB_DIR / f"{entry_id}-{ver}.pdb"
            if not pdb_file.exists():
                try:
                    pdb_file.write_bytes(_download_bytes(url, timeout=90))
                    time.sleep(0.12)
                except Exception:
                    break
            got_any = True
            _ingest_fragment_pdb(pdb_file, canonical_seq, residues_out, best_margin)
        if got_any and residues_out:
            break
    return residues_out


def build_afdb_cache_for_protein(uniprot: str, canonical_seq: str, force: bool = False) -> Path:
    sha = seq_sha256(canonical_seq)
    AF_CACHE.mkdir(parents=True, exist_ok=True)
    PDB_DIR.mkdir(parents=True, exist_ok=True)
    out_path = afdb_cache_path(uniprot, sha)
    if out_path.exists() and not force:
        try:
            old = np.load(out_path, allow_pickle=True)
            old_cov = float(old["coverage"]) if "coverage" in old.files else float(np.isfinite(old["plddt"]).mean())
            # Auto-retry long proteins with empty/low coverage via fragment path
            if old_cov >= 0.90 or len(canonical_seq) <= 2000:
                return out_path
            print(f"  [AFDB] {uniprot}: stale low coverage={old_cov:.1%} — rebuilding")
        except Exception:
            return out_path

    L = len(canonical_seq)
    plddt = np.full(L, np.nan, dtype=np.float32)
    rsa = np.full(L, np.nan, dtype=np.float32)
    cn8 = np.full(L, np.nan, dtype=np.float32)
    cn12 = np.full(L, np.nan, dtype=np.float32)
    lr_cn12 = np.full(L, np.nan, dtype=np.float32)
    best_margin = np.full(L, -1, dtype=np.int32)

    entries = fetch_afdb_entries(uniprot)
    for entry in entries:
        pdb_url = entry.get("pdbUrl")
        if not pdb_url:
            continue
        frag_start = int(entry.get("uniprotStart", 1))
        frag_end = int(entry.get("uniprotEnd", L))
        entry_id = entry.get("entryId", f"AF-{uniprot}")
        pdb_file = PDB_DIR / f"{entry_id}.pdb"
        if not pdb_file.exists():
            try:
                pdb_file.write_bytes(_download_bytes(pdb_url))
                time.sleep(0.15)
            except Exception as e:
                print(f"  [AFDB] download fail {entry_id}: {e}")
                continue

        residues = parse_pdb_geometry(pdb_file)
        if not residues:
            continue
        contacts = compute_fragment_contacts(residues)

        # Detect numbering: absolute UniProt vs fragment-local 1-based
        abs_hits = 0
        loc_hits = 0
        for local_pos, rec in residues.items():
            if 1 <= local_pos <= L and canonical_seq[local_pos - 1] == rec["aa"]:
                abs_hits += 1
            abs_pos = frag_start + local_pos - 1
            if 1 <= abs_pos <= L and canonical_seq[abs_pos - 1] == rec["aa"]:
                loc_hits += 1
        use_absolute = abs_hits >= loc_hits

        matched, checked = 0, 0
        for local_pos, rec in residues.items():
            abs_pos = local_pos if use_absolute else (frag_start + local_pos - 1)
            if 1 <= abs_pos <= L:
                checked += 1
                if canonical_seq[abs_pos - 1] == rec["aa"]:
                    matched += 1
        if checked == 0 or (matched / checked) < 0.98:
            print(f"  [AFDB] Sequence mismatch {entry_id} ({matched}/{checked}) — skipped")
            continue

        for local_pos, rec in residues.items():
            abs_pos = local_pos if use_absolute else (frag_start + local_pos - 1)
            if not (1 <= abs_pos <= L) or canonical_seq[abs_pos - 1] != rec["aa"]:
                continue
            margin = min(abs_pos - frag_start, frag_end - abs_pos)
            idx = abs_pos - 1
            if margin >= best_margin[idx]:
                best_margin[idx] = margin
                plddt[idx] = float(rec["plddt"]) / 100.0
                c8, c12, lrc12 = contacts[local_pos]
                cn8[idx], cn12[idx], lr_cn12[idx] = c8, c12, lrc12
                if np.isfinite(rec["sasa"]):
                    rsa[idx] = min(float(rec["sasa"]) / MAX_ASA[rec["aa"]], 1.0)

    cov = float(np.isfinite(plddt).mean())
    # Long proteins / API miss → fragment file download + substring align
    if cov < 0.90 and L > 2000:
        print(f"  [AFDB] {uniprot}: coverage={cov:.1%} — trying fragment files...")
        frag_res = fetch_afdb_fragments_by_files(uniprot, canonical_seq)
        for abs_pos, rec in frag_res.items():
            idx = abs_pos - 1
            plddt[idx] = float(rec["plddt"]) / 100.0
            c8, c12, lrc12 = rec["_cn"]
            cn8[idx], cn12[idx], lr_cn12[idx] = c8, c12, lrc12
            if np.isfinite(rec.get("sasa", np.nan)):
                rsa[idx] = min(float(rec["sasa"]) / MAX_ASA[rec["aa"]], 1.0)
        cov = float(np.isfinite(plddt).mean())

    plddt_win11 = np.full(L, np.nan, dtype=np.float32)
    for i in range(L):
        win = plddt[max(0, i - 5) : min(L, i + 6)]
        if np.isfinite(win).any():
            plddt_win11[i] = float(np.nanmean(win))

    burial = np.where(
        np.isfinite(rsa),
        1.0 - rsa,
        np.clip(lr_cn12 / 25.0, 0.0, 1.0),
    ).astype(np.float32)

    np.savez_compressed(
        out_path,
        plddt=plddt,
        plddt_win11=plddt_win11,
        rsa=rsa,
        burial=burial,
        cn8=cn8,
        cn12=cn12,
        lr_cn12=lr_cn12,
        coverage=np.asarray(cov),
        seq_sha256=np.asarray(sha),
    )
    print(
        f"  [AFDB] {uniprot} (L={L}): coverage={cov:.1%}, "
        f"RSA={np.isfinite(rsa).mean():.1%}"
    )
    return out_path


def load_afdb_arrays(uniprot: str, sha: str) -> dict[str, np.ndarray] | None:
    path = afdb_cache_path(uniprot, sha)
    if not path.exists():
        return None
    z = np.load(path, allow_pickle=True)
    return {k: z[k] for k in z.files}


if __name__ == "__main__":
    import pandas as pd

    gene_map = json.loads((ROOT / "data" / "clinvar" / "uniprot_gene_map.json").read_text(encoding="utf-8"))
    layer = pd.read_csv(ROOT / "data" / "clinmave" / "layer_f_pilot.csv", usecols=["gene"])
    genes = sorted(layer["gene"].unique())
    print(f"Caching AFDB for {len(genes)} genes")
    for g in genes:
        if g not in gene_map:
            print(f"  skip {g}: no map")
            continue
        build_afdb_cache_for_protein(gene_map[g]["acc"], gene_map[g]["seq"])
