"""First-order v0 sensitivity of FeN4-i steps, dG(v0 + d) - dG(v0) = d * S, S = dN_e + dq_used, for four label schemes.

dN_e: electrons drawn from the electrode (cache N, lowest configurations). dq_used: net charge of the correction
labels (products - reactants) as each scheme uses them; free species carry their integer charge.
  anion   : *NO3, *NO2, *OH carry NO3-, NO2-, OH- (q = -1); other adsorbates neutral (the current scheme)
  neutral : every adsorbate label neutral
  clamp   : *NO3, *NO2, *OH interpolate between X (0) and X- (-1) at their electron-count charge, clamped to [-1, 0];
            labels with one charge state (NO, NHO, ..., O, H) stay neutral
  extrap  : as clamp, but linear beyond [-1, 0]
Slab curvature (the second-order term in the literature agent's v0_steps.py) is left out. Run with NO3RR_EX set."""
import os, sys
from pathlib import Path
sys.path.insert(0, str(Path(os.environ["NO3RR_EX"])))
import energies as en
from surface_steps import STEPS, SURF
from cvtypecorr.data.rxn import get_specie_charge
from t_ads_charge import q_ads

TWO_STATE = {"NO3", "NO2", "OH"}

def q_used(ads, q, scheme):
    if scheme == "anion":
        return -1.0 if ads in TWO_STATE else 0.0
    if scheme == "neutral" or ads not in TWO_STATE:
        return 0.0
    return min(0.0, max(-1.0, q)) if scheme == "clamp" else q

schemes = ("anion", "neutral", "clamp", "extrap")
allS = {sc: [] for sc in schemes}
print(f"{'step':13s} {'bias':6s} {'dN_e':>6s}  " + "  ".join(f"{s:>7s}" for s in schemes))
for key, rcts, pdts in STEPS:
    for bias in ("0V", "n1p0V"):
        try:
            dN, dq = 0.0, dict.fromkeys(schemes, 0.0)
            for sign, side in ((-1, rcts), (1, pdts)):
                for s, n in side:
                    if s.startswith("*"):
                        ads = s[1:] or "*"
                        dN += sign * n * en.lowest(SURF, ads, bias)[1]["cache_entry"]["N"]
                        if ads != "*":
                            q = q_ads(SURF, ads, bias)
                            for sc in schemes:
                                dq[sc] += sign * n * q_used(ads, q, sc)
                    else:
                        dN += sign * n * en.MOLECULES[s]["cache_entry"]["N"]
                        for sc in schemes:
                            dq[sc] += sign * n * get_specie_charge(s)
            print(f"{key:13s} {bias:6s} {dN:+6.2f}  " + "  ".join(f"{dN + dq[sc]:+7.2f}" for sc in schemes))
            for sc in schemes:
                allS[sc].append(dN + dq[sc])
        except LookupError:
            pass
import numpy as np
for sc, v in allS.items():
    v = np.abs(v)
    print(f"{sc:8s} mean |S| {v.mean():.2f}  max {v.max():.2f}  over {len(v)} step/bias pairs")
