"""Reviewer check (read-only): the neutral-vs-anion gap a charge-weighted label interpolates across, in one frame
(H2 = H2O = NH3 = 0, H3O+ from the SHE couple, vibrations and pV included), from the package lookups."""
import sys
sys.argv = ["x"]
exec(open("levels_check.py").read().split('print("gas targets')[0])
from cvtypecorr.data.rxn import RedoxReaction
for s, calc in [("NO3-", "NO3_n1"), ("NO2-", "NO2_n1"), ("OH-", "OH_n1"), ("H3O+", "H3O_p1"), ("NH4+", "NH4_p1")]:
    dft[(s, "aq")] = comps(calc, False)
dft[("NO2", "aq")] = comps("NO2", False)
base = Collection({"H2": 0.0, "H2O": 0.0, "NH3": 0.0}, dft=dft)
base.apply_redox_correction(RedoxReaction("SHE", [("H3O+", 2), ("e-", 2)], [("H2", 1), ("H2O", 2)], 0.0,
                                          phases={"H3O+": "aq", "H2": "g", "H2O": "l"}))
print("c(H3O+) =", round(base.corrections["H3O+"], 4))
out = {}
for ion in ("NO3-", "NO2-", "OH-", "NH4+"):
    rxn = exp.formation_reaction(ion, {"NH3": "aq", "H2": "g"})
    c = Collection(dict(base.corrections), dft=dft); c.apply_correction(rxn); out[ion] = c.corrections[ion]
    print(f"{ion:5s} aq G298 {out[ion]:+8.4f}   {rxn.reactants} -> {rxn.products}  dG_exp {rxn.delta_E:.4f}")
print("neutral end candidates (eV):")
print(f"  NO2 radical gas H298 {corr('NO2', 'g', 'H298')[0]:+.4f}   gap to NO2- {corr('NO2', 'g', 'H298')[0] - out['NO2-']:+.4f}")
print(f"  NO2H aq {corr('NO2H', 'aq', 'G298')[0]:+.4f}, gas H298 {corr('NO2H', 'g', 'H298')[0]:+.4f}")
print(f"  NO3H aq {corr('NO3H', 'aq', 'G298')[0]:+.4f}, gas H298 {corr('NO3H', 'g', 'H298')[0]:+.4f};  NO3- {out['NO3-']:+.4f}")
# DFT solvation of the NO2 radical (no table value in the package): G(solvated) - G(gas incl. pV)
g = lambda k: sum(dft[k][c] * s for c, s in (("E", 1), ("ZPE", 1), ("H_thermal", 1), ("TS", -1)))
print(f"  DFT gas -> solution transfer of NO2 radical: {g(('NO2', 'aq')) - g(('NO2', 'g')):+.4f} eV (experiment not in the pinned tables)")
