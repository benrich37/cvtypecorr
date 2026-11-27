"""Electrons drawn from the electrode, dN_e = N(products) - N(reactants), for FeN4-i steps (lowest configs, cache N)."""
import sys
sys.path.insert(0, sys.argv[1])
import energies as en
from surface_steps import STEPS, SURF
for key, r, p in STEPS:
    for bias in ("0V", "n1p0V"):
        try:
            N = lambda s: en.lowest(SURF, s[1:] or "*", bias)[1]["cache_entry"]["N"] if s.startswith("*") else en.MOLECULES[s]["cache_entry"]["N"]
            dN = sum(n * N(s) for s, n in p) - sum(n * N(s) for s, n in r)
            print(f"{key:13s} {bias:6s} dN_e = {dN:+.2f}")
        except LookupError:
            pass
