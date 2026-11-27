import pytest
from cvtypecorr.data.rxn import get_specie_charge
from cvtypecorr.data.rxn import FormationReaction, reference_species, Reaction, RedoxReaction, AcidDeprotReaction, ThermoReaction
from cvtypecorr.data.pka import data_dict as pka_ref_dict, pka_to_delta_g, k_ev
from cvtypecorr.fit.rigid import Collection
import numpy as np


def test_collection_reg():
    rxn1 = Reaction("test1", ["H3O+", "NO3-"], ["H2O", "NO3H"], -1)
    test_collection = Collection(
        corrections={"H3O+": 0, "H2O": 0, "NO3H": 0}
    )
    assert all([specie in test_collection.corrections for specie in ["H3O+", "H2O", "NO3H"]])
    test_collection.apply_correction(rxn1, -2)
    assert test_collection.corrections["NO3-"] == -1

def test_collection_redox():
    nelec = 2
    delta_V = -1
    V_exp = -1
    rxn1 = RedoxReaction("test1", ["CO2", ("e-", nelec), "H+"], ["HCOO-"], V_exp)
    grounded_species = ["CO2", "H+"]
    test_collection = Collection(
        corrections={sp: 0 for sp in grounded_species}
    )
    assert all([specie in test_collection.corrections for specie in grounded_species])
    test_collection.apply_redox_correction(rxn1, V_exp + delta_V)
    assert test_collection.corrections["HCOO-"] == nelec*delta_V

def test_collection_acid():
    acid = "NO3H"
    base = "NO3-"
    pka = -1.3  # test value: this tests the mechanism, not the data
    delta_pka = -1
    rxn1 = AcidDeprotReaction("test1", acid, base, pka)
    grounded_species = [acid, "H3O+", "H2O"]
    test_collection = Collection(
        corrections={sp: 0 for sp in grounded_species}
    )
    assert all([specie in test_collection.corrections for specie in grounded_species])
    test_collection.apply_acid_correction(rxn1, pka + delta_pka)
    expected_correction = pka_to_delta_g(delta_pka, n_protons=1, T=rxn1.T)
    assert test_collection.corrections[base] == -expected_correction

# test_collection_reg()
# test_collection_redox()


def _charge_collection():
    return Collection({"NO3-": -0.20, "NO3": 0.10, "OH-": -0.50, "OH": 0.05, "NO2-": -0.30,
                       "H3O+": 0.29, "H2O": 0.0, "O": 0.0, "e-": 0.0})

def _gauged(collection, d):
    """Every correction shifted by its charge times d, as a v0 shift by d moves them."""
    return Collection({s: v + get_specie_charge(s) * d for s, v in collection.corrections.items()})

def test_get_correction():
    c = _charge_collection()
    assert c.get_correction("NO3-") == -0.20 and c.get_correction("NO3") == 0.10  # q None: the label as written
    assert c.charge_states("NO3-") == [(-1, -0.20), (0, 0.10)]
    assert c.get_correction("NO3", -0.5) == pytest.approx((-0.20 + 0.10) / 2)
    assert c.get_correction("NO3", -2.4) == -0.20 and c.get_correction("NO3", 0.3) == 0.10  # clamped
    assert c.get_correction("NO2", -0.5) == c.get_correction("NO2", 3.0) == -0.30  # lone state
    with pytest.raises(KeyError):
        c.get_correction("NH3", -0.5)
    with pytest.raises(KeyError):
        c.get_correction("e-", -1.0)  # e- is never a charge state

def test_get_correction_gauge_covariance():
    c, d = _charge_collection(), 0.1
    g = _gauged(c, d)
    for q in (-1.0, -0.95, -0.51, 0.0):
        assert g.get_correction("NO3", q) - c.get_correction("NO3", q) == pytest.approx(q * d)
    for q, q_end in ((-2.0, -1), (0.4, 0)):
        assert g.get_correction("NO3", q) - c.get_correction("NO3", q) == pytest.approx(q_end * d)

def test_reaction_correction_charge_tuples():
    c = _charge_collection()
    step = c._get_reaction_correction([("O", 1, -0.33), ("H3O+", 1)], [("OH", 1, -0.74), ("H2O", 1)], zero_on_missing=False)
    assert step == pytest.approx(-0.0 - 0.29 + (0.05 - 0.74 * 0.55) + 0.0)
    two = c._get_reaction_correction([("NO3-", 1), ("H3O+", 2)], [("NO3", 1), ("H2O", 1)], zero_on_missing=False)
    assert two == pytest.approx(0.20 - 2 * 0.29 + 0.10 + 0.0)
    with pytest.raises(ValueError):
        c._get_reaction_correction([("NH3", 1)], [("NO3-", 1)], zero_on_missing=False)
    assert c._get_reaction_correction([("NH3", 1, -0.2)], [("NO3-", 1)], zero_on_missing=True) == -0.20

def test_step_v0_sensitivity_zero_in_range():
    """S = dN_e + (change in step correction)/d is 0 when every adsorbate is interpolated within its charge range."""
    c, d = _charge_collection(), 0.1
    g = _gauged(c, d)
    def net_charge(side):  # adsorbates carry their electron-count charge as the tuple's third element
        return sum(t[1] * (t[2] if len(t) == 3 else get_specie_charge(t[0])) for t in side)
    steps = [([("NO3-", 1)], [("NO3", 1, -0.51)]),                  # * + NO3- -> *NO3 (FeN4-i, 0 V)
             ([("OH", 1, -0.74), ("H3O+", 1)], [("H2O", 2)])]       # *OH + H3O+ -> * + 2 H2O (FeN4-i, -1 V)
    for rcts, pdts in steps:
        dN_e = net_charge(rcts) - net_charge(pdts)
        dcorr = g._get_reaction_correction(rcts, pdts, False) - c._get_reaction_correction(rcts, pdts, False)
        assert dN_e + dcorr / d == pytest.approx(0.0, abs=1e-12)
