import numpy as np
from cvtypecorr.data.rxn import ThermoReaction
from lsq_plan_v1 import LSQCollection
c = LSQCollection({"H2": 0.0, "O2": 0.0})
c.apply_correction(ThermoReaction("a", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46), -2.36)   # error +0.10 -> c = -0.10
c.apply_correction(ThermoReaction("b", [("H2", 2), ("O2", 1)], [("H2O", 2)], -4.92), -4.52)  # error +0.40 over 2 H2O -> c = -0.20
r = c.fit(); print("unweighted", r.corrections, r.residuals, r.leverage, r.stderr)
# analytic: min (c+0.1)^2 + (2c+0.4)^2 -> c = -(0.1+0.8)/5 = -0.18
r = c.fit(weights={"a": 4.0, "b": 1.0}, absolute_sigma=True); print("w", r.corrections, r.stderr)
# analytic: min 4(c+.1)^2 + (2c+.4)^2 -> c = -(0.4+0.8)/8 = -0.15; var = 1/(4*1 + 1*4) -> stderr 0.3536
