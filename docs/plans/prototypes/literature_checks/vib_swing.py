"""Where the vib-included refit moves each correction: the link's own vib term vs what it inherits up the chain.

dc(X) = own + inherited, own = -(1/side) * dGvib(link) / coef, inherited = from corrections already changed.
dGvib(link) = sum_p n*(E_vib - TS_vib) - sum_r n*(E_vib - TS_vib), molecules as the link uses them (gas links: E_vib
only, since they compare enthalpies). The acid links' 300 -> 298.15 K rescale is ignored in 'own' (<= 1%).
"""
import sys
sys.path.insert(0, sys.argv[1])
import energies as en, fit_corrections as fc
VIB = (*en.TAGS, "vib")

def fit(tags):
    fc.TAGS = tags
    fc.molecule_G = lambda s, b, c=None: en.molecule_G(s, b, c, tags=tags)
    return fc.fit_corrections()[0].corrections

base, full = fit(en.TAGS), fit(VIB)
def gvib(s, gas):
    e = en.MOLECULES["H2" if s == "H2" else (f"{s}(g)" if gas else s)]["cache_entry"]
    return e["E"]["vib"] - (0.0 if gas else e["TS"]["vib"])
print(f"{'species':7s} {'c none':>7s} {'c vib':>7s} {'dc':>7s} {'own':>7s} {'inherit':>8s}  link")
for species, kind, r, p, _ in fc.CHAIN:
    gas = kind == "gas"
    dg = sum(n * gvib(s, gas) for s, n in p if s != "e-") - sum(n * gvib(s, gas) for s, n in r if s != "e-")
    coef, side = next((n, +1) for s, n in p if s == species) if any(s == species for s, _ in p) else (next(n for s, n in r if s == species), -1)
    own = -dg / coef if side > 0 else dg / coef
    dc = full[species] - base[species]
    print(f"{species:7s} {base[species]:+7.3f} {full[species]:+7.3f} {dc:+7.3f} {own:+7.3f} {dc-own:+8.3f}  "
          f"{' + '.join(f'{n} {s}' for s, n in r)} -> {' + '.join(f'{n} {s}' for s, n in p)}")

# Prediction: dc(X) = -[Gvib(X) - sum_el n_el g_el], with element references set by the grounded species:
# g_H = Gvib(H2)/2, g_O = Gvib(H2O) - Gvib(H2), g_N = Gvib(HNO3) - g_H - 3 g_O; and with NH3 as the N reference instead.
from pymatgen.core import Composition
from cvtypecorr.data.rxn import get_specie_name
g = {"H": gvib("H2", False) / 2}
g["O"] = gvib("H2O", False) - 2 * g["H"]
gN_hno3 = gvib("NO3H", False) - g["H"] - 3 * g["O"]
gN_nh3 = gvib("NH3", False) - 3 * g["H"]
print(f"\ng_H {g['H']:.3f}  g_O {g['O']:.3f}  g_N(HNO3 grounded) {gN_hno3:+.3f}  g_N(NH3 as reference) {gN_nh3:+.3f}")
print(f"{'species':7s} {'dc':>7s} {'pred':>7s}  {'pred, N<-NH3':>12s}")
for species, kind, *_ in fc.CHAIN:
    comp = Composition(get_specie_name(species)).as_dict()
    gas = kind == "gas"
    ref = sum(n * g.get(el, 0.0) for el, n in comp.items())
    pred = -(gvib(species, gas) - ref - comp.get("N", 0) * gN_hno3)
    pred_nh3 = -(gvib(species, gas) - ref - comp.get("N", 0) * gN_nh3)
    print(f"{species:7s} {full[species]-base[species]:+7.3f} {pred:+7.3f}  {pred_nh3:+12.3f}")
