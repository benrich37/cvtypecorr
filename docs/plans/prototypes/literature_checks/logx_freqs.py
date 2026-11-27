"""Read-only: projected vibrational frequencies of the cached free molecules, from each vib dir's use_vib.logx.

Usage: python logx_freqs.py <PBED30_GBRV_20Ha root> [calc names...]
Prints the number of modes, the harmonic ZPE from the real modes, any imaginary (negative) modes and the lowest mode.
"""
import sys
from pathlib import Path

CM_TO_EV = 1.23984e-4
NAMES = ["H2O", "H3O_p1", "OH_n1", "NH3", "NH4_p1", "NO3H", "NO3_n1", "NO2H", "NO2_n1", "NHO", "NH2O", "NH2OH",
         "NO_gas", "H2_gas", "NH3_gas", "NH2_gas", "NH_gas", "NHO_gas", "NOH_gas", "NHOH_gas", "NH2OH_gas", "NH3O_gas"]
root = Path(sys.argv[1])
for name in sys.argv[2:] or NAMES:
    f = root / "mols" / name / "vib" / "jdftx_run" / "use_vib.logx"
    if not f.exists():
        print(f"{name:10s} no use_vib.logx")
        continue
    freqs = [complex(x) for line in f.read_text().splitlines() if "Frequencies --" in line for x in line.split("--")[1].split()]
    real = [x.real for x in freqs if abs(x.imag) < 1e-2]
    imag = [round(abs(x.imag)) for x in freqs if abs(x.imag) >= 1e-2]
    print(f"{name:10s} n={len(freqs):2d} ZPE={0.5 * sum(real) * CM_TO_EV:.3f} eV imag={imag} lowest real={min(real):.0f} cm-1")
