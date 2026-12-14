"""Smoke-test PeSTo i_pp on the already-scored CAV-2 2J2J oligomer."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from atom_v4_pesto import predict_i_pp

ROOT = Path(__file__).resolve().parents[1]
APO = ROOT / "data" / "benchmark_known_interfaces" / "apo" / "2J2J_trimer.pdb"
CSV = ROOT / "reports" / "benchmark_known_interfaces" / "cav2_2j2j_residues.csv"
SMOKE_DIR = ROOT / "data" / "benchmark_temporal_v4" / "smoke"
OUT = ROOT / "reports" / "benchmark_v4_testb" / "pesto_smoke_2J2J.json"


def extract_chain(src: Path, dest: Path, chain: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for line in src.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("ATOM") and len(line) > 21 and line[21] == chain:
            lines.append(line)
        elif line.startswith("REMARK 350") or line.startswith("END"):
            continue
    lines.append("END")
    dest.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    SMOKE_DIR.mkdir(parents=True, exist_ok=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    mono = SMOKE_DIR / "2J2J_chainA.pdb"
    extract_chain(APO, mono, "A")
    assembly = predict_i_pp(APO)
    monomer = predict_i_pp(mono)
    frame = pd.read_csv(CSV)
    outer = (
        frame["has_3d"]
        & frame["rsa_assembly"].ge(0.25)
        & frame["delta_rsa"].lt(0.15)
        & frame["partner_cn8"].lt(3)
    )
    glue = (
        frame["has_3d"]
        & frame["rsa_monomer"].ge(0.25)
        & ((frame["delta_rsa"].ge(0.15)) | (frame["partner_cn8"].ge(3)))
    )
    asm = {(r["chain"], r["resid"]): r["p_pp"] for r in assembly}
    mon = {(r["chain"], r["resid"]): r["p_pp"] for r in monomer}
    p_asm = []
    p_mon = []
    for row in frame.itertuples(index=False):
        key = ("A", int(row.pos))
        p_asm.append(asm.get(key))
        p_mon.append(mon.get(key))
    frame = frame.copy()
    frame["p_pesto_assembly"] = p_asm
    frame["p_pesto_monomer"] = p_mon
    asm_vals = [v for v in p_asm if v is not None]
    mon_vals = [v for v in p_mon if v is not None]
    outer_asm = frame.loc[outer, "p_pesto_assembly"].dropna()
    outer_mon = frame.loc[outer, "p_pesto_monomer"].dropna()
    glue_mon = frame.loc[glue, "p_pesto_monomer"].dropna()
    seam_fp = frame.loc[glue & frame["p_pesto_monomer"].ge(0.50)]
    removed = seam_fp.loc[~outer.reindex(seam_fp.index).fillna(False)]
    payload = {
        "pdb": str(APO),
        "device_note": "see stderr",
        "n_assembly_residues": len(assembly),
        "n_monomer_residues": len(monomer),
        "n_channels": len(assembly[0]["p_channels"]) if assembly else 0,
        "p_assembly_min": min(r["p_pp"] for r in assembly),
        "p_assembly_max": max(r["p_pp"] for r in assembly),
        "p_monomer_min": min(r["p_pp"] for r in monomer),
        "p_monomer_max": max(r["p_pp"] for r in monomer),
        "mapped_assembly": len(asm_vals),
        "mapped_monomer": len(mon_vals),
        "outer_n": int(outer.sum()),
        "outer_p_assembly_ge_0.50": int((outer_asm >= 0.50).sum()),
        "outer_p_monomer_ge_0.50": int((outer_mon >= 0.50).sum()),
        "glue_n": int(glue.sum()),
        "glue_p_monomer_ge_0.50": int((glue_mon >= 0.50).sum()),
        "monomer_seam_calls_removed_by_outer_mask": int(len(removed)),
        "p_in_unit_interval": bool(
            min(asm_vals) >= 0.0 and max(asm_vals) <= 1.0 and min(mon_vals) >= 0.0 and max(mon_vals) <= 1.0
        ),
    }
    OUT.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
