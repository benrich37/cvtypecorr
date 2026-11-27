"""Reviewer check (read-only): DFT vs experimental gas -> solution transfer free energies of species that have both
calcs and both tables. eps = DFT - exp is the error made when a gas-fitted correction is reused in solution."""
import json, math, sys
from cvtypecorr.data import exp

d = json.load(open("/Users/richb/vs/research/NO3_ads_gen/anl/mnc/data.json"))["molecules"]
T = 300.0; kT = 8.617333262e-5 * T
TAGS = ("elec", "vib", "trans", "rot")

def G(name, tags=TAGS):
    e = d[name]
    return sum(e["E"][t] for t in tags) - sum(e["TS"][t] for t in tags)

rows = [("NH3", "NH3", "NH3_gas", "aq"), ("H2O", "H2O", "H2O_gas", "l"), ("NO", "NO", "NO_gas", "aq"),
        ("NO2H", "NO2H", "NO2H_gas", "aq"), ("NO3H", "NO3H", "NO3H_gas", "aq")]
print(f"{'species':6s} {'DFT':>8s} {'exp':>8s} {'eps':>8s}   (eV; G(solution) - G(gas), 300 K cache, free-volume solute entropy)")
for sp, sol, gas, ph in rows:
    try:
        dft = G(sol) - (G(gas) + kT) + (kT * math.log(55.34) if ph == "l" else 0.0)  # gas G includes pV = kT
        ex = exp.get_formation(sp, ph)[0] - exp.get_formation(sp, "g")[0]
        print(f"{sp:6s} {dft:+8.4f} {ex:+8.4f} {dft - ex:+8.4f}")
    except Exception as err:
        print(sp, "failed:", repr(err))
for k in ("NO", "NO_gas", "NO2", "NO2_gas", "H2O_gas", "NO3H_gas", "NO2H_gas"):
    e = d[k]; print(k, {t: (round(e["E"].get(t, float("nan")), 4), round(e["TS"].get(t, float("nan")), 4)) for t in TAGS}, e.get("N"))
