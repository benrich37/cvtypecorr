"""Reviewer check (read-only): one label, two formation rows in different phases (gas fit row + solution check row)."""
import sys
sys.argv = ["x"]
exec(open("gaps.py").read().split('print("neutral end candidates')[0].replace("print(", "(lambda *a, **k: None)("))
from cvtypecorr.fit.lsq import LSQCollection
g = exp.formation_reaction("NO", {"NO": "g", "NH3": "g", "H2O": "g", "H2": "g"}, "H298")
a = exp.formation_reaction("NO", {"NO": "aq", "NH3": "aq", "H2": "g"})
c = LSQCollection(dict(base.corrections), dft=dft)
c.apply_correction(g); c.apply_correction(a)
print("rows recorded with the default names:", list(c.rows), "-> level kept:", c.rows["NO"][0].level)
g.name, a.name = "NO (g, H298)", "NO (aq, G298)"
c = LSQCollection(dict(base.corrections), dft=dft)
c.apply_correction(g); c.apply_correction(a)
for w in ({"NO (aq, G298)": 0.0}, {"NO (g, H298)": 0.0}, {}):
    r = c.fit(weights=w)
    print(w or "both fitted", "-> c(NO)", round(r.corrections["NO"], 4), "dof", r.dof, {k: (round(r.residuals[k], 4), round(float(r.loo[k]), 4)) for k in r.residuals})
