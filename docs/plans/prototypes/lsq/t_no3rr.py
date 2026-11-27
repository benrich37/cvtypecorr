"""no3rr chain (branch no3rr-correction-example) as LSQ: square = rigid; plus closure couples = overdetermined."""
import os, sys
from pathlib import Path
EX = Path(os.environ["NO3RR_EX"])  # examples/no3rr_corrections from branch no3rr-correction-example
sys.path.insert(0, str(EX))
import fit_corrections as fc
from cvtypecorr.data.pka import delta_g_to_pka
from cvtypecorr.data.rxn import AcidDeprotReaction, RedoxReaction, ThermoReaction
from lsq_plan_v1 import LSQCollection

def record(corrs, chain, closure=()):
    """Same branches as fc.fit_corrections, minus the per-step read-back of corrs.corrections."""
    for species, kind, reactants, products, exp in chain:
        name = f"{fc.side_str(reactants)} -> {fc.side_str(products)}"
        if kind == "redox":
            dE, dN = fc.dft_reaction(reactants, products)
            corrs.apply_redox_correction(RedoxReaction(name, reactants, products, exp), dft_eq_pot=-dE / dN - fc.V0, overwrite=species)
        elif kind == "acid":
            dft = delta_g_to_pka(fc.dft_reaction(reactants, products)[0], n_protons=1, T=fc.SETTINGS["T_K"])
            rxn = AcidDeprotReaction(name, reactants[0][0], products[0][0], exp, ref_acid_base_pair_and_pKa=("H3O+", "H2O", 0.0), T=298.15)
            corrs.apply_acid_correction(rxn, dft, overwrite=species)
        else:
            dft = fc.dft_reaction(reactants, products)[0] if kind == "formation" else fc.gas_enthalpy_change(reactants, products)
            corrs.apply_correction(ThermoReaction(name, reactants, products, exp), dft, overwrite=species)
    for couple, reactants, products, exp, _ in closure:
        dE, dN = fc.dft_reaction(reactants, products)
        corrs.apply_redox_correction(RedoxReaction(couple, reactants, products, exp), dft_eq_pot=-dE / dN - fc.V0)
    return corrs

rigid, _ = fc.fit_corrections()
sq = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), fc.CHAIN)
r_sq = sq.fit()
print("square: rows", len(sq.rows), "free", len(r_sq.species), "max |lsq - rigid|", max(abs(sq.corrections[s] - rigid.corrections[s]) for s in r_sq.species))

ov = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), fc.CHAIN, fc.CLOSURE)
r = ov.fit()
print(f"overdetermined: rows {len(ov.rows)} free {len(r.species)} dof {r.dof} chi2 {r.chi2:.4g} rms {(r.chi2/len(ov.rows))**.5:.4f} eV")
print(f"{'species':7s} {'rigid':>8s} {'lsq':>8s} {'diff':>8s} {'stderr':>7s}")
for s in r.species:
    d = ov.corrections[s] - rigid.corrections[s]
    if abs(d) > 1e-6:
        print(f"{s:7s} {rigid.corrections[s]:+8.4f} {ov.corrections[s]:+8.4f} {d:+8.4f} {r.stderr[s]:7.4f}")
print("unchanged:", [s for s in r.species if abs(ov.corrections[s] - rigid.corrections[s]) <= 1e-6])
print(f"{'row':45s} {'resid eV':>9s} {'mV/e':>6s} {'lev':>5s}")
for name, (rxn, _) in ov.rows.items():
    n = abs(getattr(rxn, "electrons", 0)) or None
    if r.leverage[name] < 1 - 1e-9:
        print(f"{name[:45]:45s} {r.residuals[name]:+9.4f} {'' if n is None else f'{-1000*r.residuals[name]/n:+6.0f}':>6s} {r.leverage[name]:5.2f}")

# weighted: trust the NBS-derived couples 10x less
w = {c[0]: 0.1 for c in fc.CLOSURE[1:]}
rw = ov.fit(weights=w)
print("weighted (NBS couples w=0.1): NO3- %.4f NO %.4f NO2- %.4f NH4+ %.4f" % tuple(ov.corrections[s] for s in ("NO3-", "NO", "NO2-", "NH4+")))

# gauge: drop SHE row -> H3O+ undetermined with charge gauge
g = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), fc.CHAIN[1:], fc.CLOSURE)
try:
    g.fit()
except ValueError as e:
    print("ERR no SHE row:", e)

# v0 gauge: v0 + 0.1 with electronless DFT energies held fixed (dft_eq_pot recomputed from the same dE)
fc.V0 = fc.V0 + 0.1
sh = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), fc.CHAIN, fc.CLOSURE); rs = sh.fit()
from cvtypecorr.data.rxn import get_specie_charge
print("v0+0.1: max |dc - 0.1 q| =", max(abs(sh.corrections[s] - r.corrections[s] - 0.1 * get_specie_charge(s)) for s in r.species),
      " chi2 change", rs.chi2 - r.chi2)
for s in r.species:
    print(s, round(sh.corrections[s] - r.corrections[s], 4), get_specie_charge(s))
