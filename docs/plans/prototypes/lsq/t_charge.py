import sys, numpy as np, scipy.linalg
exec(open("t_no3rr.py").read().split("rigid, _ = fc.fit_corrections()")[0])
no_redox = [row for row in fc.CHAIN if row[1] != "redox"]
g = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), no_redox)
try:
    g.fit()
except ValueError as e:
    print("ERR no redox rows:", e)
# null vector printout
free = sorted({s for rxn, _ in g.rows.values() for s, _ in rxn.reactants + rxn.products} - set(g.corrections))
from cvtypecorr.fit.rigid import Collection
A = np.array([[Collection({s: 1.0}).get_reaction_correction(rx, zero_on_missing=True) for s in free] for rx, _ in g.rows.values()])
N = scipy.linalg.null_space(A); v = N[:, 0] / N[np.abs(N[:, 0]).argmax(), 0]
print({s: round(x, 3) for s, x in zip(free, v) if abs(x) > 1e-8})
# isomer-only species: NOH appears only in NHO -> NOH ; fine. Pair that only appears together: drop NHO formation row
g2 = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), [row for row in fc.CHAIN if row[0] != "NHO"])
try:
    g2.fit()
except ValueError as e:
    print("ERR no NHO formation:", e)
