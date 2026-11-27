"""Named gauge check: which shift vectors (charge, element counts) leave every recorded reaction unchanged."""
import numpy as np
from pymatgen.core import Composition
from cvtypecorr.data.rxn import get_specie_charge, get_specie_name
from cvtypecorr.fit.rigid import Collection
exec(open("t_no3rr.py").read().split("rigid, _ = fc.fit_corrections()")[0])

def named_gauges(corrs, free, A):
    cands = {"charge": [get_specie_charge(s) for s in free]}
    for el in sorted({el for s in free for el in Composition(get_specie_name(s)).as_dict()}):
        cands[f"{el} count"] = [Composition(get_specie_name(s)).as_dict().get(el, 0) for s in free]
    return [k for k, g in cands.items() if np.any(g) and np.abs(A @ np.array(g, float)).max() < 1e-9]

def A_of(corrs):
    free = sorted({s for rxn, _ in corrs.rows.values() for s, _ in rxn.reactants + rxn.products} - set(corrs.corrections))
    A = np.array([[Collection({s: 1.0}).get_reaction_correction(rx, zero_on_missing=True) for s in free] for rx, _ in corrs.rows.values()])
    return free, A

for label, grounded, chain in [("full chain", fc.GROUNDED, fc.CHAIN),
                               ("no redox rows", fc.GROUNDED, [r for r in fc.CHAIN if r[1] != "redox"]),
                               ("NO3H not grounded", ["H2", "H2O"], fc.CHAIN),
                               ("H2O not grounded", ["H2", "NO3H"], fc.CHAIN)]:
    c = record(LSQCollection({s: 0.0 for s in grounded}, v0=fc.V0), chain)
    free, A = A_of(c)
    print(f"{label:20s} nullity {len(free) - np.linalg.matrix_rank(A)}  named: {named_gauges(c, free, A)}")
import scipy.linalg
def gauge_combos(free, A):
    names = ["charge"] + sorted({el for s in free for el in Composition(get_specie_name(s)).as_dict()})
    C = np.array([[get_specie_charge(s) for s in free]] + [[Composition(get_specie_name(s)).as_dict().get(el, 0) for s in free] for el in names[1:]], float).T
    X = scipy.linalg.null_space(A @ C)
    X = X[:, [np.abs(C @ x).max() > 1e-9 for x in X.T]]  # drop combos that vanish on the free species
    out = []
    for x in X.T:
        x = x / x[np.abs(x).argmax()]
        out.append(" + ".join(f"{v:+.3g}*{n}" for v, n in zip(x, names) if abs(v) > 1e-9))
    return out
print("--- combos")
for label, grounded, chain in [("no redox rows", fc.GROUNDED, [r for r in fc.CHAIN if r[1] != "redox"]),
                               ("NO3H not grounded", ["H2", "H2O"], fc.CHAIN),
                               ("H2O not grounded", ["H2", "NO3H"], fc.CHAIN),
                               ("nothing grounded", [], fc.CHAIN)]:
    c = record(LSQCollection({s: 0.0 for s in grounded}, v0=fc.V0), chain)
    free, A = A_of(c)
    print(f"{label:20s} nullity {len(free) - np.linalg.matrix_rank(A)}  {gauge_combos(free, A)}")
