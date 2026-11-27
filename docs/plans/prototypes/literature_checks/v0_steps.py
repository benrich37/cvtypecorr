"""FeN4-i step energies at U = 0 V_SHE, refit and re-evaluated with v0 = 4.44 instead of 4.66.

Slab states at mu = -(0 + v0) are linearly interpolated between the cached 0 V (mu=-4.66) and -1 V (mu=-3.66) calcs;
free molecules get -N*dmu exactly. Labels: as in the example (anion labels on *NO3, *NO2, *OH) and 'neutral'
(each anion label plus c(H3O+) - c(H2O) - c(H2)/2, which has zero net charge).
"""
import math, sys
sys.path.insert(0, sys.argv[1])
import energies as en, fit_corrections as fc
from surface_steps import STEPS, SURF, CONC

def G(species, mu):
    if species.startswith("*"):
        ads = species[1:] or "*"
        g0, g1 = en.lowest(SURF, ads, "0V")[0], en.lowest(SURF, ads, "n1p0V")[0]
        m0, m1 = en.MU["0V"], en.MU["n1p0V"]
        return g0 + (g1 - g0) * (mu - m0) / (m1 - m0)
    N = en.MOLECULES[species]["cache_entry"]["N"]
    return en.molecule_G(species, "0V", CONC.get(species)) - N * (mu - en.MU["0V"])

def label(species, c, neutral):
    if not species.startswith("*"):
        return c[species]
    lab = en.adsorbate_label(species[1:] or "*")
    if lab is None:
        return 0.0
    extra = (c["H3O+"] - c["H2O"] - 0.5 * c["H2"]) if (neutral and lab.endswith("-")) else 0.0
    return c[lab] + extra

def step(r, p, v0, neutral):
    fc.V0 = v0
    c = fc.fit_corrections()[0].corrections
    mu = -(0.0 + v0)
    try:
        return sum(n * (G(s, mu) + label(s, c, neutral)) for s, n in p) - sum(n * (G(s, mu) + label(s, c, neutral)) for s, n in r)
    except LookupError:
        return math.nan

print(f"{'step':13s} {'anion labels: 4.66':>18s} {'4.44':>7s} {'diff':>6s} | {'neutral: 4.66':>13s} {'4.44':>7s} {'diff':>6s}")
for key, r, p in STEPS:
    a, b = step(r, p, 4.66, False), step(r, p, 4.44, False)
    na, nb = step(r, p, 4.66, True), step(r, p, 4.44, True)
    print(f"{key:13s} {a:>18.3f} {b:>7.3f} {b-a:>+6.3f} | {na:>13.3f} {nb:>7.3f} {nb-na:>+6.3f}")
