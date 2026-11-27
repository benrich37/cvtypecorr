"""Refit the no3rr example chain at two v0 values; print correction shifts vs species charge."""
import sys
sys.path.insert(0, sys.argv[1])
import energies, fit_corrections as fc
from cvtypecorr.data.rxn import get_specie_charge
res = {}
for v0 in (4.66, 4.44):
    fc.V0 = v0
    res[v0] = fc.fit_corrections()[0].corrections
d = 4.44 - 4.66
print(f"{'species':7s} {'c(4.66)':>8s} {'c(4.44)':>8s} {'shift':>8s} {'q*d':>7s}")
for k in res[4.66]:
    print(f"{k:7s} {res[4.66][k]:+8.4f} {res[4.44][k]:+8.4f} {res[4.44][k]-res[4.66][k]:+8.4f} {get_specie_charge(k)*d:+7.3f}")
