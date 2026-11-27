"""Checks of lsq_plan.py (revision 2): rigid equivalence, per-electron rows, sigma weights, LOO = refit, DFT levels."""
import numpy as np
from cvtypecorr.data.rxn import RedoxReaction, ThermoReaction
from cvtypecorr.fit.rigid import Collection
from lsq_plan import LSQCollection, dft_reaction_energy
exec(open("t_notebook.py").read().split("rigid = chain")[0].replace("from lsq_plan_v1 import", "from lsq_plan import"))

# 1. square chain = rigid, any weights
rigid, lsq = chain(Collection()), chain(LSQCollection())
r = lsq.fit(weights={"NO3H pKa": 7.0})
assert max(abs(r.corrections[s] - rigid.corrections[s]) for s in r.species) < 1e-12
assert all(abs(h - 1) < 1e-9 for h in r.leverage.values()) and all(np.isnan(v) for v in r.loo.values())
print("1. square = rigid; all rows anchors, LOO undefined")

# 2. per electron: a 2-electron couple and a 1-electron couple of the same species X (H2O-like test, X = "H2O2")
#    H2O2 + 2 H3O+ + 2e- -> 4 H2O (E0 1.776) and an eV formation row that disagree (c = +0.20 vs -0.30)
def two_rows(c):
    c.corrections.update({"H2O": 0.0, "H3O+": 0.0, "e-": 0.0, "H2": 0.0, "O2": 0.0})
    red = RedoxReaction("H2O2/H2O", [("H2O2", 1), ("H3O+", 2), ("e-", 2)], [("H2O", 4)], 1.776)
    c.apply_correction(red, red.delta_E + 2 * 0.10)  # DFT E0 off by -0.10 V -> electronless energy +0.20 eV
    form = ThermoReaction("H2O2 formation", [("H2", 1), ("O2", 1)], [("H2O2", 1)], -1.394)
    c.apply_correction(form, -1.394 + 0.30)           # DFT error +0.30 eV
    return c
c = two_rows(LSQCollection()); r = c.fit()
# per electron the redox row is (a, b) / n with a = -1, b = -0.20, n = -2
A = np.array([[-1 / -2], [1.0]]); b = np.array([-0.20 / -2, -0.30])  # a/n, (delta_E - dft)/n
c_hand = np.linalg.lstsq(A, b, rcond=None)[0][0]
assert abs(r.corrections["H2O2"] - c_hand) < 1e-12, (r.corrections, c_hand)
print(f"2. per-electron row: c = {c_hand:+.4f} (eV-scale fit would give {np.linalg.lstsq(A * [[-2], [1]], b * [-2, 1], rcond=None)[0][0]:+.4f})")

# 3. LOO closed form = explicit refit without the row (overdetermined: 3 rows, 1 species)
def three(c, skip=None):
    c.corrections.update({"H2": 0.0, "O2": 0.0})
    for name, k, err in [("a", 1, 0.10), ("b", 2, 0.40), ("c", 1, 0.05)]:
        if name != skip:
            c.apply_correction(ThermoReaction(name, [("H2", k), ("O2", 0.5 * k)], [("H2O", k)], -2.46 * k), -2.46 * k + err)
    return c
full = three(LSQCollection()).fit(weights={"a": 2.0})
for name in "abc":
    sub = three(LSQCollection(), skip=name).fit(weights={"a": 2.0} if name != "a" else None)
    rxn = three(LSQCollection()).rows[name][0]
    pred = (dict(a=0.10, b=0.40, c=0.05)[name] + Collection(sub.corrections).get_reaction_correction(rxn, zero_on_missing=True))
    assert abs(pred - full.loo[name]) < 1e-12, (name, pred, full.loo[name])
print("3. LOO closed form = refit without the row:", {k: round(v, 4) for k, v in full.loo.items()})

# 4. sigma weights: missing sigma -> floor only; a listed sigma down-weights its row
c = three(LSQCollection()); c.rows["b"][0].delta_E_unc = 0.06
r1 = c.fit(); w_b = 1 / (0.06**2 + 0.03**2) / (1 / 0.03**2)
c_hand = (1 * -0.10 + 4 * w_b * -0.20 + 1 * -0.05) / (1 + 4 * w_b + 1)  # weighted mean of per-unit errors
assert abs(r1.corrections["H2O"] - c_hand) < 1e-12
print(f"4. sigma_exp 0.06 on row b -> relative weight {w_b:.2f}; c = {c_hand:+.4f}; chi2/dof = {r1.chi2 / r1.dof:.2f}")

# 5. DFT levels from components
dft = {"H2": {"E": -31.7, "ZPE": 0.27, "H_thermal": 0.09, "TS": 0.40},
       "O2": {"E": -9.0, "ZPE": 0.10, "H_thermal": 0.09, "TS": 0.63},
       "H2O": {"E": -14.2, "ZPE": 0.56, "H_thermal": 0.10, "TS": 0.58}}
rx = ThermoReaction("w", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46)
for level, keys in [("H0K", ("E", "ZPE")), ("H298", ("E", "ZPE", "H_thermal"))]:
    rx.level = level
    hand = sum(dft["H2O"][k] for k in keys) - sum(dft["H2"][k] for k in keys) - 0.5 * sum(dft["O2"][k] for k in keys)
    assert abs(dft_reaction_energy(rx, dft) - hand) < 1e-12
rx.level = "G298"
assert abs(dft_reaction_energy(rx, dft) - (dft_reaction_energy(rx, {s: {**v, "TS": 0} for s, v in dft.items()})
                                         - (0.58 - 0.40 - 0.5 * 0.63))) < 1e-12
try:
    dft_reaction_energy(rx, {**dft, "H2O": {"E": -14.2}})
except KeyError as e:
    print("5. levels assemble the right components; missing component:", e)

# 6. phases: the table is keyed by (name, phase) when the reaction carries rxn.phases
rx.level, rx.phases = "H298", {"H2": "g", "O2": "g", "H2O": "g"}
gas = {(s, "g"): v for s, v in dft.items()}
assert abs(dft_reaction_energy(rx, gas) - dft_reaction_energy(type("R", (), {"reactants": rx.reactants, "products": rx.products, "level": "H298"})(), dft)) < 1e-12
print("6. (name, phase) keys used when rxn.phases is set")
