"""Real-data check of the package fit (cvtypecorr.fit.lsq) on the no3rr chain. Run from this directory, NO3RR_EX set.

1. Square LSQ in the old frame (H2 = H2O = NO3H = 0) reproduces data/research_reference.json (research
   get_collection) to 1e-8.
2. t_frame.py (least_squares.md section 8) rerun with the package LSQCollection in place of the lsq_plan.py sketch.
"""
import sys

import cvtypecorr.fit.lsq

sys.modules["lsq_plan"] = cvtypecorr.fit.lsq  # t_frame.py imports the sketch under this name
exec(open("t_no3rr.py").read().split("rigid, _ = fc.fit_corrections()")[0]
     .replace("from lsq_plan_v1 import", "from cvtypecorr.fit.lsq import"))

sq = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), fc.CHAIN)
r = sq.fit()
sq.corrections.update({s: 0.0 for s in fc.ZERO})
err = fc.check_against_research(sq)
assert err < 1e-8, err
print(f"square LSQ, old frame: rows {len(sq.rows)}, free {len(r.species)}, dof {r.dof}; "
      f"max |c - research_reference.json| = {err:.1e} eV")

exec(open("t_frame.py").read())
