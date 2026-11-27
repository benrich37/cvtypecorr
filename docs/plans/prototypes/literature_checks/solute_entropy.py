"""Solvated species: G from the cache's free-volume trans/rot TS minus G from ideal-gas trans/rot at 1 M (eV, 300 K).

The cache's 'trans-std'/'rot-std' are ideal gas at 1 atm; 1 atm -> 1 M lowers TS_trans by kT ln(V_1atm / V_1M).
A positive value means the free-volume model makes the solute that much less stable than the 1 M ideal-gas route.
Usage: python solute_entropy.py <example dir>
"""
import json, math, sys
from pathlib import Path
d = Path(sys.argv[1])
s = json.loads((d / "data" / "settings.json").read_text())
kT = s["kB_eV_per_K"] * s["T_K"]
v_1atm = 1.380649e-23 * s["T_K"] / 101325 * 1e30   # A^3 per molecule
v_1M = 1e27 / 6.02214076e23                         # A^3 per molecule at 1 mol/L
shift = kT * math.log(v_1atm / v_1M)
print(f"kT ln(V_1atm/V_1M) = {shift:.4f} eV")
for r in json.loads((d / "data" / "molecules.json").read_text())["records"]:
    TS = r["cache_entry"]["TS"]
    if abs(TS["trans"] - TS["trans-std"]) < 1e-9:   # gas-phase calcs (trans = trans-std): skip
        continue
    d_tr = (TS["trans-std"] - shift) - TS["trans"]
    d_rot = TS["rot-std"] - TS["rot"]
    print(f"{r['species']:6s} trans {d_tr:+.3f}  rot {d_rot:+.3f}  total {d_tr + d_rot:+.3f} eV")
