import sys
sys.argv = ["x"]
exec(open("t_no3rr.py").read().split("rigid, _ = fc.fit_corrections()")[0])
from cvtypecorr.data.rxn import get_specie_charge
a = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), fc.CHAIN, fc.CLOSURE)
fc.V0 += 0.1
b = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), fc.CHAIN, fc.CLOSURE)
for n in a.rows:
    ra, da = a.rows[n]; rb, db = b.rows[n]
    q = sum(c * get_specie_charge(s) for s, c in ra.products if s != "e-") - sum(c * get_specie_charge(s) for s, c in ra.reactants if s != "e-")
    print(f"{n[:40]:40s} dDFT {db-da:+.4f} dExp {rb.delta_E-ra.delta_E:+.4f} sumAq {q:+.1f} n {getattr(ra,'electrons',0)}")
