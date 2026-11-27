"""Reviewer check (read-only): what a closure couple rebuilt from the same table does to the fit (question 9), and
that sigma_model does not move the corrections on such data (question 10)."""
import sys
sys.argv = ["x"]
exec(open("gaps.py").read().split('print("neutral end candidates')[0].replace("print(", "(lambda *a, **k: None)("))
from cvtypecorr.fit.lsq import LSQCollection
ph = {"NH3": "aq", "H2": "g"}
def build(with_couple, sigma_model=0.03, extra=()):
    c = LSQCollection(dict(base.corrections), dft=dft)
    for ion in ("NO3-", "NO2-", "NH4+"):
        c.apply_correction(exp.formation_reaction(ion, ph))
    for s in extra:
        c.apply_correction(exp.formation_reaction(s, {s: "g", "NH3": "g", "H2O": "g", "H2": "g"}, "H298"))
    if with_couple:
        r, p = [("NO3-", 1), ("H3O+", 2), ("e-", 2)], [("NO2-", 1), ("H2O", 3)]
        e0 = exp.equilibrium_potential(r, p)[0]
        c.apply_redox_correction(RedoxReaction("NO3-/NO2- (same table)", r, p, e0, phases={"NO3-": "aq", "NO2-": "aq", "H3O+": "aq", "H2O": "l"}))
    return c, c.fit(sigma_model=sigma_model)
for wc in (False, True):
    c, r = build(wc)
    print(f"same-table couple in fit: {wc}:  dof {r.dof}, chi2 {r.chi2:.2e}, stderr NO3- {r.stderr['NO3-']:.4f}, c(NO3-) {r.corrections['NO3-']:+.4f}")
    print("   residual / LOO / leverage:", {k: (round(1e3 * r.residuals[k], 3), round(1e3 * r.loo[k], 3), round(r.leverage[k], 2)) for k in r.residuals})
# sigma_model and the corrections: with ATcT sigmas in the fit (gas rows), 0.03 vs 0.01
a = build(False, 0.03, extra=("NO", "NHO", "NOH", "NH3O"))[1].corrections; b = build(False, 0.01, extra=("NO", "NHO", "NOH", "NH3O"))[1].corrections
print("max |c(0.03) - c(0.01)| with ATcT sigmas, square system:", max(abs(a[k] - b[k]) for k in a))
