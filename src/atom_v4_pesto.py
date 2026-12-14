"""PeSTo i_v4_1 protein-protein channel (i_pp = output index 0) inference.

The recommended checkpoint is model/save/i_v4_1_2021-09-07_11-21.
config_data['r_types'] order is protein, nucleic acid, ion, ligand, lipid,
so sigmoid(z[:, 0]) is the protein-protein interface probability.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import torch as pt

ROOT = Path(__file__).resolve().parents[1]
PESTO_ROOT = ROOT / "external" / "PeSTo"
PESTO_SAVE = PESTO_ROOT / "model" / "save" / "i_v4_1_2021-09-07_11-21"
I_PP = 0


def _import_pesto():
    for path in (str(PESTO_SAVE), str(PESTO_ROOT)):
        if path not in sys.path:
            sys.path.insert(0, path)
    from config import config_model
    from model import Model
    from src.data_encoding import encode_features, encode_structure, extract_topology
    from src.dataset import collate_batch_features
    from src.structure import clean_structure
    from src.structure_io import read_pdb

    return {
        "config_model": config_model,
        "Model": Model,
        "encode_features": encode_features,
        "encode_structure": encode_structure,
        "extract_topology": extract_topology,
        "collate_batch_features": collate_batch_features,
        "clean_structure": clean_structure,
        "read_pdb": read_pdb,
    }


_MODEL = None
_DEVICE = None


def load_model(device: str | None = None):
    global _MODEL, _DEVICE
    if _MODEL is not None and (device is None or device == _DEVICE):
        return _MODEL, _DEVICE
    api = _import_pesto()
    if device is None:
        device = "cuda" if pt.cuda.is_available() else "cpu"
    model = api["Model"](api["config_model"])
    ckpt = PESTO_SAVE / "model_ckpt.pt"
    try:
        state = pt.load(ckpt, map_location="cpu", weights_only=False)
    except TypeError:
        state = pt.load(ckpt, map_location="cpu")
    model.load_state_dict(state)
    model = model.eval().to(pt.device(device))
    _MODEL = (model, api)
    _DEVICE = device
    return _MODEL, _DEVICE


def predict_i_pp(pdb_path: Path, device: str | None = None) -> list[dict]:
    """Per-residue protein-protein probabilities in PDB chain / author resid order."""
    (model, api), device = load_model(device)
    raw = api["read_pdb"](str(pdb_path))
    raw["orig_chain"] = np.array([c.split(":")[0] for c in raw["chain_name"]])
    raw["orig_resid"] = raw["resid"].copy()
    raw["orig_resname"] = raw["resname"].copy()
    structure = api["clean_structure"](raw)
    dev = pt.device(device)
    X, M = api["encode_structure"](structure)
    q = api["encode_features"](structure)[0]
    ids_topk, _, _, _, _ = api["extract_topology"](X, 64)
    X, ids_topk, q, M = api["collate_batch_features"]([[X, ids_topk, q, M]])
    with pt.no_grad():
        z = model(X.to(dev), ids_topk.to(dev), q.to(dev), M.float().to(dev))
        p = pt.sigmoid(z).detach().cpu().numpy()
    rows = []
    resids = structure["resid"]
    for resid in np.unique(resids):
        m = resids == resid
        rows.append(
            {
                "chain": str(structure["orig_chain"][m][0]),
                "resid": int(structure["orig_resid"][m][0]),
                "resname": str(structure["orig_resname"][m][0]),
                "p_pp": float(p[int(resid) - 1, I_PP]),
                "p_channels": [float(v) for v in p[int(resid) - 1]],
            }
        )
    return rows
