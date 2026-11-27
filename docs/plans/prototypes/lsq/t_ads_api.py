"""Sketch of the planned Collection.charge_states / get_correction / 3-tuple _get_reaction_correction, with checks."""
import numpy as np
from cvtypecorr.data.rxn import get_specie_charge, get_specie_name
from cvtypecorr.fit.rigid import Collection


class ChargeCollection(Collection):  # in the package these methods go on Collection itself
    def charge_states(self, label):
        base = get_specie_name(label)
        return sorted((get_specie_charge(s), c) for s, c in self.corrections.items() if s != "e-" and get_specie_name(s) == base)

    def get_correction(self, label, q=None):
        if q is None:
            return self.corrections[label]
        states = self.charge_states(label)
        if not states:
            raise KeyError(f"no correction for any charge state of {get_specie_name(label)}")
        return float(np.interp(q, *zip(*states)))  # linear between states; clamped outside; one state -> its value

    def _get_reaction_correction(self, reactants, products, zero_on_missing):
        corr = 0.0
        for sign, side in zip([-1, 1], [reactants, products]):
            for specie, coef, *q in side:
                try:
                    corr += sign * coef * self.get_correction(specie, *q)
                except KeyError:
                    if not zero_on_missing:
                        raise
        return corr


c = ChargeCollection({"NO3-": -0.20, "NO3": 0.10, "OH-": -0.50, "H3O+": 0.29, "H2O": 0.0, "O": 0.0, "e-": 0.0})
assert c.get_correction("NO3-") == -0.20 and abs(c.get_correction("NO3", -0.5) - (-0.20 + 0.10) / 2) < 1e-12
assert c.get_correction("NO3", -2.4) == -0.20 and c.get_correction("NO3", 0.3) == 0.10   # clamped
assert c.get_correction("OH", -0.3) == -0.50 and c.get_correction("O", -0.33) == 0.0     # single state
try:
    c.get_correction("NO2", -0.5)
except KeyError as e:
    print("no state:", e)
# gauge covariance: corrections shifted by q*d -> interpolated label shifts by q*d (in range), by q_end*d (clamped)
d = 0.1
g = ChargeCollection({s: v + get_specie_charge(s) * d for s, v in c.corrections.items()})
for q in (-0.51, -0.95, 0.0, -1.0):
    assert abs(g.get_correction("NO3", q) - c.get_correction("NO3", q) - q * d) < 1e-12
assert abs(g.get_correction("NO3", -2.0) - c.get_correction("NO3", -2.0) - (-1.0) * d) < 1e-12
# 3-tuples next to 2-tuples; 2-tuples alone unchanged
step = c._get_reaction_correction([("O", 1, -0.33), ("H3O+", 1)], [("OH", 1, -0.74), ("H2O", 1)], zero_on_missing=False)
assert abs(step - (0.0 - 0.29 + (-0.50) + 0.0)) < 1e-12
assert c._get_reaction_correction([("NO3-", 1)], [("H3O+", 1)], False) == Collection(dict(c.corrections))._get_reaction_correction([("NO3-", 1)], [("H3O+", 1)], False)
print("charge-weighted labels: interpolation, clamping, single state, gauge covariance and tuple forms check out")
