"""no3rr data under the user's decisions (revision 2): explicit frame, closure couples in the fit, per-electron redox
rows, sigma_model 0.03 eV, leave-one-out per reaction; without and with vibrations.

Frame: H2 = H2O = NH3 = 0 (references), e- = 0, c(H3O+) fixed exactly by the SHE couple at v0 = 4.66 (rigid Collection).
E0(NO2-/NH3) = 0.8094 V (NH3(aq), NBS) instead of the chain's 0.792 V (NH3(g)).
Run from this directory with NO3RR_EX set (see ../README.md).
"""
import os
import sys
from pathlib import Path

import numpy as np

EX = Path(os.environ["NO3RR_EX"])
sys.path.insert(0, str(EX))
import energies as en
import fit_corrections as fc
from cvtypecorr.data.pka import delta_g_to_pka
from cvtypecorr.data.rxn import AcidDeprotReaction, RedoxReaction, ThermoReaction, get_specie_name
from cvtypecorr.fit.rigid import Collection
from pymatgen.core import Composition
from lsq_plan import LSQCollection

FRAME = {"H2": 0.0, "H2O": 0.0, "NH3": 0.0}
CHAIN = [r if r[0] != "NH3" else (*r[:4], 0.8094) for r in fc.CHAIN]


def use_tags(tags):
    fc.TAGS = tags  # gas links: E terms of these tags (+ kT per gas mol), i.e. H298 = E + ZPE + H_thermal with vib
    fc.molecule_G = lambda s, b, c=None: en.molecule_G(s, b, c, tags=tags)


def redox_dft(reactants, products):
    dE, dN = fc.dft_reaction(reactants, products)
    return -dE / dN - fc.V0


def build(chain, closure):
    frame = Collection(dict(FRAME), v0=fc.V0)
    she = chain[0]
    frame.apply_redox_correction(RedoxReaction("SHE", she[2], she[3], she[4]), dft_eq_pot=redox_dft(she[2], she[3]))
    corrs = LSQCollection(dict(frame.corrections), v0=frame.v0)  # H2, H2O, NH3, e-, H3O+ fixed
    for species, kind, reactants, products, exp in chain[1:]:
        name = f"{fc.side_str(reactants)} -> {fc.side_str(products)}"
        if kind == "redox":
            corrs.apply_redox_correction(RedoxReaction(name, reactants, products, exp), dft_eq_pot=redox_dft(reactants, products))
        elif kind == "acid":
            dft = delta_g_to_pka(fc.dft_reaction(reactants, products)[0], n_protons=1, T=fc.SETTINGS["T_K"])
            rxn = AcidDeprotReaction(name, reactants[0][0], products[0][0], exp, ref_acid_base_pair_and_pKa=("H3O+", "H2O", 0.0), T=298.15)
            corrs.apply_acid_correction(rxn, dft)
        else:
            dft = fc.dft_reaction(reactants, products)[0] if kind == "formation" else fc.gas_enthalpy_change(reactants, products)
            corrs.apply_correction(ThermoReaction(name, reactants, products, exp), dft)
    for couple, reactants, products, exp, _ in closure:
        corrs.apply_redox_correction(RedoxReaction(couple, reactants, products, exp), dft_eq_pot=redox_dft(reactants, products))
    return corrs


def unit(rxn):
    return "mV" if getattr(rxn, "electrons", 0) else "meV"


for label, tags in [("no vib", en.TAGS), ("with vib", (*en.TAGS, "vib"))]:
    use_tags(tags)
    sq = build(CHAIN, []).fit()            # one row per species: the rigid result in this frame
    corrs = build(CHAIN, fc.CLOSURE)
    r = corrs.fit()
    print(f"\n=== {label}: rows {len(corrs.rows)}, free {len(r.species)}, dof {r.dof}, chi2/dof {r.chi2 / r.dof:.3f} "
          f"(sigma_model 0.03), frame {({k: round(v, 4) for k, v in r.frame.items()})}")
    print(f"{'species':7s} {'rigid':>8s} {'lsq':>8s} {'diff':>8s} {'stderr':>7s}")
    for s in r.species:
        print(f"{s:7s} {sq.corrections[s]:+8.4f} {r.corrections[s]:+8.4f} {r.corrections[s] - sq.corrections[s]:+8.4f} {r.stderr[s]:7.4f}")
    print(f"{'row':42s} {'resid':>7s} {'LOO':>7s} {'lev':>5s}")
    loo = []
    for name, (rxn, _) in corrs.rows.items():
        f = 1000
        tag = "" if np.isfinite(r.loo[name]) else "  anchor"
        print(f"{name[:42]:42s} {f * r.residuals[name]:+7.1f} {f * r.loo[name]:+7.1f} {r.leverage[name]:5.2f} {unit(rxn)}{tag}")
        if np.isfinite(r.loo[name]):
            loo.append((unit(rxn), r.loo[name]))
    for u in ("mV", "meV"):
        v = [x for uu, x in loo if uu == u]
        if v:
            print(f"LOO rms over {len(v)} predictable {'redox rows (mV per electron)' if u == 'mV' else 'eV rows (meV)'}: {1000 * np.sqrt(np.mean(np.square(v))):.1f}")

# element gauge: the old frame (HNO3 grounded) and the new frame (NH3 reference) differ by an N-count shift only
use_tags(en.TAGS)
old = Collection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0)
fc.CHAIN = CHAIN
old = fc.fit_corrections()[0].corrections
new = build(CHAIN, []).fit().corrections | dict(FRAME)
lam = -old["NH3"]
dev = max(abs(new[s] - old[s] - lam * Composition(get_specie_name(s)).as_dict().get("N", 0)) for s in new if s in old and s != "e-")
print(f"\nold frame (HNO3 = 0) -> new frame (NH3 = 0): every correction shifts by {lam:+.4f} eV per N atom; max deviation {dev:.1e} eV")
