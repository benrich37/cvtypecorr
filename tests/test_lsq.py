"""Tests of the least-squares fit and the DFT-by-component table (docs/plans/least_squares.md, section 7)."""
import numpy as np
import pytest
from pymatgen.core import Composition

from cvtypecorr.data.pka import delta_g_to_pka
from cvtypecorr.data.rxn import (
    AcidDeprotReaction, FormationReaction, Reaction, RedoxReaction, ThermoReaction,
    get_specie_charge, get_specie_name, reference_species, v0_SHE_CANDLE,
)
from cvtypecorr.fit.lsq import LSQCollection
from cvtypecorr.fit.rigid import Collection

PKA = {"NO3H": -1.3, "NO2H": 3.29, "NH4+": 9.24}  # literal test values, so the tests stay offline


def notebook_chain(corrs):
    """examples/obtaining_rigid_corrections.ipynb, fed unchanged into either class."""
    corrs.corrections.update({"H2O": 0.0, "H2": 0.0})
    ref = {"H3O+": -481.2319834995524, "H2O": -470.015149552908, "H2": -31.77556979989912}
    she = ref["H2"] + 2 * ref["H2O"] - 2 * ref["H3O+"]
    corrs.apply_redox_correction(RedoxReaction("SHE", [("H3O+", 2), ("e-", 2)], [("H2O", 2), ("H2", 1)], 0.0),
                                 dft_electronless_reduction_energy=she, overwrite="H3O+")
    corrs.corrections["NO3H"] = 0.0
    corrs.apply_acid_correction(AcidDeprotReaction("NO3H pKa", "NO3H", "NO3-", PKA["NO3H"]), -4.0, overwrite="NO3-")
    corrs.apply_redox_correction(RedoxReaction("NO3-/NO", [("NO3-", 1), ("e-", 3), ("H3O+", 4)], [("NO", 1), ("H2O", 6)], 0.96), 0.8, overwrite="NO")
    corrs.apply_redox_correction(RedoxReaction("NO2H/NO", [("NO2H", 1), ("e-", 1), ("H3O+", 1)], [("NO", 1), ("H2O", 2)], 0.996), 1.1, overwrite="NO2H")
    corrs.apply_acid_correction(AcidDeprotReaction("NO2H pKa", "NO2H", "NO2-", PKA["NO2H"]), 4.0, overwrite="NO2-")
    return corrs


# synthetic DFT table for a small overdetermined nitrogen system (any numbers do)
_rng = np.random.default_rng(0)
DFT = {s: {"E": _rng.uniform(-30, -5), "ZPE": _rng.uniform(0, 1), "H_thermal": _rng.uniform(0, 0.2),
           "TS": _rng.uniform(0, 1)} for s in ["H2", "H2O", "NH3", "H3O+", "NO3H", "NO3-", "NH4+"]}
REFS = [ref.name for ref in reference_species.values()]  # H2O, H2, NH3, CH4


def frame(refs=REFS, v0=v0_SHE_CANDLE):
    """References at 0, then c(H3O+) exactly from the SHE couple (plain Collection), as in least_squares.md 2.3."""
    f = Collection({s: 0.0 for s in refs}, v0=v0, dft=DFT)
    f.apply_redox_correction(RedoxReaction("SHE", [("H3O+", 2), ("e-", 2)], [("H2", 1), ("H2O", 2)], 0.0))
    return f


def nitrogen_fit(refs=REFS, v0=v0_SHE_CANDLE, fit=True):
    """4 rows (2 pKa's, 1 couple, 1 formation) for 3 free species: dof 1. DFT numbers from the table."""
    f = frame(refs, v0)
    c = LSQCollection(dict(f.corrections), v0=f.v0, dft=DFT)
    c.apply_acid_correction(AcidDeprotReaction("pKa NO3H", "NO3H", "NO3-", PKA["NO3H"]))
    c.apply_acid_correction(AcidDeprotReaction("pKa NH4+", "NH4+", "NH3", PKA["NH4+"]))
    c.apply_redox_correction(RedoxReaction("NO3-/NH4+", [("NO3-", 1), ("H3O+", 10), ("e-", 8)], [("NH4+", 1), ("H2O", 13)], 0.88))
    c.apply_correction(FormationReaction("NO3H", [("N", 1), ("O", 3), ("H", 1)], -0.8))
    return (c, c.fit()) if fit else c


def three(c, skip=None):
    """3 rows of H2 + 1/2 O2 -> H2O (the second written x2) for one free species, H2O."""
    c.corrections.update({"H2": 0.0, "O2": 0.0})
    for name, k, err in [("a", 1, 0.10), ("b", 2, 0.40), ("c", 1, 0.05)]:
        if name != skip:
            c.apply_correction(ThermoReaction(name, [("H2", k), ("O2", 0.5 * k)], [("H2O", k)], -2.46 * k), -2.46 * k + err)
    return c


# 1. square = rigid
def test_square_chain_equals_rigid():
    rigid, lsq = notebook_chain(Collection()), notebook_chain(LSQCollection())
    r = lsq.fit(weights={"NO3H pKa": 7.0})
    assert r.dof == 0 and set(r.species) == {"H3O+", "NO3-", "NO", "NO2H", "NO2-"}
    assert {s: lsq.corrections[s] for s in r.species} == pytest.approx({s: rigid.corrections[s] for s in r.species}, abs=1e-12)
    assert all(h == pytest.approx(1) for h in r.leverage.values()) and all(np.isnan(v) for v in r.loo.values())


@pytest.mark.parametrize("grounded, apply", [
    (["H3O+", "H2O", "NO3H"], lambda c: c.apply_correction(Reaction("t", ["H3O+", "NO3-"], ["H2O", "NO3H"], -1), -2)),
    (["CO2", "H+"], lambda c: c.apply_redox_correction(RedoxReaction("t", ["CO2", ("e-", 2), "H+"], ["HCOO-"], -1), -2)),
    (["NO3H", "H3O+", "H2O"], lambda c: c.apply_acid_correction(AcidDeprotReaction("t", "NO3H", "NO3-", -1.3), -2.3)),
])
def test_rigid_cases_equal(grounded, apply):  # the three test_rigid.py cases
    rigid, lsq = Collection({s: 0.0 for s in grounded}), LSQCollection({s: 0.0 for s in grounded})
    apply(rigid)
    apply(lsq)
    lsq.fit()
    assert lsq.corrections == pytest.approx(rigid.corrections, abs=1e-12)


# 2. redox rows per electron
def test_redox_rows_per_electron():
    c = LSQCollection({"H2O": 0.0, "H3O+": 0.0, "e-": 0.0, "H2": 0.0, "O2": 0.0})
    red = RedoxReaction("H2O2/H2O", [("H2O2", 1), ("H3O+", 2), ("e-", 2)], [("H2O", 4)], 1.776)
    c.apply_correction(red, red.delta_E + 2 * 0.10)  # DFT E0 off by -0.10 V
    c.apply_correction(ThermoReaction("H2O2 formation", [("H2", 1), ("O2", 1)], [("H2O2", 1)], -1.394), -1.394 + 0.30)
    r = c.fit()
    # hand: rows (a/n, b/n) = (0.5, 0.10) and (1, -0.30) -> c = -0.25 / 1.25; the eV-scale fit would give -0.05
    assert r.corrections["H2O2"] == pytest.approx(-0.20, abs=1e-12)
    assert r.residuals["H2O2/H2O"] == pytest.approx(0.5 * -0.20 - 0.10)  # V: corrected E0 minus E0_exp


# 3. leave-one-out
def test_loo_equals_refit():
    full = three(LSQCollection()).fit(weights={"a": 2.0})
    for name, err in [("a", 0.10), ("b", 0.40), ("c", 0.05)]:
        sub = three(LSQCollection(), skip=name).fit(weights={"a": 2.0} if name != "a" else None)
        rxn = three(LSQCollection()).rows[name][0]
        assert err + Collection(sub.corrections).get_reaction_correction(rxn, zero_on_missing=True) == pytest.approx(full.loo[name], abs=1e-12)
    assert 0 < min(full.leverage.values()) and max(full.leverage.values()) < 1 and full.dof == 2


# 4. sigma weights
def test_sigma_weights():
    c = three(LSQCollection())
    c.rows["b"][0].delta_E_unc = 0.06
    w_b = (1 / (0.06**2 + 0.03**2)) / (1 / 0.03**2)
    assert w_b == pytest.approx(0.2)
    r = c.fit()
    assert r.corrections["H2O"] == pytest.approx((-0.10 + 4 * w_b * -0.20 - 0.05) / (1 + 4 * w_b + 1), abs=1e-12)
    c.rows["b"][0].delta_E_unc = None  # not listed -> sigma_exp 0, the floor alone
    r = c.fit()
    assert r.corrections["H2O"] == pytest.approx((-0.10 + 4 * -0.20 - 0.05) / 6, abs=1e-12)
    assert r.chi2 == pytest.approx(sum(v**2 for v in r.residuals.values()) / 0.03**2)


# 5. levels and the DFT table
TABLE = {"H2": {"E": -31.7, "ZPE": 0.27, "H_thermal": 0.09, "TS": 0.40},
         "O2": {"E": -9.0, "ZPE": 0.10, "H_thermal": 0.09, "TS": 0.63},
         "H2O": {"E": -14.2, "ZPE": 0.56, "H_thermal": 0.10, "TS": 0.58}}


@pytest.mark.parametrize("level, comps", [("H0K", {"E": 1, "ZPE": 1}), ("H298", {"E": 1, "ZPE": 1, "H_thermal": 1}),
                                          ("G298", {"E": 1, "ZPE": 1, "H_thermal": 1, "TS": -1})])
def test_dft_levels(level, comps):
    rx = ThermoReaction("w", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46, level=level)
    g = lambda s: sum(k * TABLE[s][c] for c, k in comps.items())
    assert Collection(dft=TABLE).dft_reaction_energy(rx) == pytest.approx(g("H2O") - g("H2") - 0.5 * g("O2"), abs=1e-12)


def test_dft_phases_and_missing():
    rx = ThermoReaction("w", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46, phases={"H2": "g", "O2": "g", "H2O": "l"})
    by_phase = {**{(s, "g"): v for s, v in TABLE.items()}, ("H2O", "l"): {**TABLE["H2O"], "E": -14.5}}
    plain = ThermoReaction("w", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46)
    assert Collection(dft=by_phase).dft_reaction_energy(rx) == pytest.approx(Collection(dft=TABLE).dft_reaction_energy(plain) - 0.3)
    with pytest.raises(KeyError, match="H2O"):
        Collection(dft={**TABLE, "H2O": {"E": -14.2}}).dft_reaction_energy(plain)
    with pytest.raises(KeyError):
        Collection(dft=TABLE).dft_reaction_energy(rx)  # name keys are not used when phases are set
    # NH4+ formation leaves ("H2", 0.0), which has no phase
    nh4 = FormationReaction("NH4+", [("N", 1), ("H", 4)], 0.0, phases={"NH4+": "aq", "H3O+": "aq", "H2O": "l", "NH3": "aq"})
    tab = {k: {"E": 1.0, "ZPE": 0.0, "H_thermal": 0.0, "TS": 0.0} for k in [("NH4+", "aq"), ("H3O+", "aq"), ("H2O", "l"), ("NH3", "aq")]}
    assert Collection(dft=tab).dft_reaction_energy(nh4) == pytest.approx(0.0)


TABLE2 = {**TABLE, **{s: dict(zip(("E", "ZPE", "H_thermal", "TS"), v)) for s, v in
                      {"H2O2": (-18.0, 0.7, 0.1, 0.8), "H3O+": (-14.9, 0.9, 0.1, 0.6),
                       "NO3H": (-28.0, 0.7, 0.1, 0.9), "NO3-": (-27.5, 0.5, 0.1, 0.8)}.items()}}


@pytest.mark.parametrize("free, make, method, number", [
    ("H2O", lambda: ThermoReaction("w", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46),
     "apply_correction", lambda dG, rxn: {"dft_nrg": dG}),
    ("H2O2", lambda: RedoxReaction("H2O2/H2O", [("H2O2", 1), ("H3O+", 2), ("e-", 2)], [("H2O", 4)], 1.776),
     "apply_redox_correction", lambda dG, rxn: {"dft_electronless_reduction_energy": dG}),
    ("NO3-", lambda: AcidDeprotReaction("pKa", "NO3H", "NO3-", -1.3),
     "apply_acid_correction", lambda dG, rxn: {"dft_pka": delta_g_to_pka(dG, T=rxn.T)}),
])
def test_apply_methods_use_table(free, make, method, number):
    by_table, by_number = (Collection({s: 0.1 for s in TABLE2 if s != free}, dft=d) for d in (TABLE2, None))
    getattr(by_table, method)(make())
    rxn = make()
    getattr(by_number, method)(rxn, **number(by_table.dft_reaction_energy(rxn), rxn))
    assert by_table.corrections[free] == pytest.approx(by_number.corrections[free], abs=1e-12)
    lsq = LSQCollection(dft=TABLE2)
    getattr(lsq, method)(make())
    assert lsq.rows[rxn.name][1] == pytest.approx(by_table.dft_reaction_energy(rxn))


# 6. reference frame
def test_frame():
    c, r = nitrogen_fit()
    she_dft = Collection(dft=DFT).dft_reaction_energy(RedoxReaction("SHE", [("H3O+", 2), ("e-", 2)], [("H2", 1), ("H2O", 2)], 0.0))
    assert r.frame == pytest.approx({"H2O": 0, "H2": 0, "NH3": 0, "CH4": 0, "e-": 0, "H3O+": (she_dft + 2 * v0_SHE_CANDLE) / 2})
    assert r.species == ["NH4+", "NO3-", "NO3H"] and r.dof == 1 and max(abs(v) for v in r.residuals.values()) > 1e-3
    # old frame HNO3 = 0: every correction moves by lam * n_N, residuals unchanged
    c_old, r_old = nitrogen_fit(refs=["H2", "H2O", "NO3H"])
    lam = -c.corrections["NO3H"]
    for s in set(c.corrections) | set(c_old.corrections):
        n_N = Composition(get_specie_name(s)).as_dict().get("N", 0) if s != "e-" else 0
        assert c_old.corrections.get(s, 0.0) - c.corrections.get(s, 0.0) == pytest.approx(lam * n_N, abs=1e-12), s
    assert r_old.residuals == pytest.approx(r.residuals, abs=1e-12)


# 7. rank errors name the undetermined shifts
@pytest.mark.parametrize("fixed, rows, match", [
    ({"H2O": 0.0, "H3O+": 0.0}, [AcidDeprotReaction("pKa", "NO3H", "NO3-", -1.3)], r"Undetermined: \['NO3-', 'NO3H'\]"),
    ({"H2": 0.0, "H2O": 0.0, "H3O+": 0.0, "e-": 0.0},
     [AcidDeprotReaction("pKa NO3H", "NO3H", "NO3-", -1.3), AcidDeprotReaction("pKa NH4+", "NH4+", "NH3", 9.24),
      RedoxReaction("NO3-/NH4+", [("NO3-", 1), ("H3O+", 10), ("e-", 8)], [("NH4+", 1), ("H2O", 13)], 0.88)], r"\+1\*N"),
    ({"H2O": 0.0, "NO3H": 0.0, "NH3": 0.0},
     [AcidDeprotReaction("pKa NO3H", "NO3H", "NO3-", -1.3), AcidDeprotReaction("pKa NH4+", "NH4+", "NH3", 9.24)], r"charge"),
])
def test_rank_errors(fixed, rows, match):
    c = LSQCollection(fixed)
    for rxn in rows:
        c.apply_correction(rxn, 0.0)
    with pytest.raises(ValueError, match=match):
        c.fit()


# 8. v0 gauge
def test_v0_gauge():
    (c, r), (c2, r2) = nitrogen_fit(), nitrogen_fit(v0=v0_SHE_CANDLE + 0.1)  # electronless DFT energies fixed
    assert {s: c2.corrections[s] - c.corrections[s] for s in c.corrections} == pytest.approx(
        {s: 0.1 * get_specie_charge(s) if s != "e-" else 0.0 for s in c.corrections}, abs=1e-12)
    assert r2.residuals == pytest.approx(r.residuals, abs=1e-12) and r2.chi2 == pytest.approx(r.chi2)


# 9. re-recording, refits, hand-set species, bad weights
def test_rerecord_and_refit():
    c = nitrogen_fit(fit=False)
    form = FormationReaction("NO3H", [("N", 1), ("O", 3), ("H", 1)], -0.8)
    c.apply_correction(form, 1.23)
    assert len(c.rows) == 4 and c.rows["NO3H"][1] == 1.23
    with pytest.raises(ValueError, match="different reaction"):
        c.apply_correction(ThermoReaction("NO3H", [("NH3", 1)], [("NH3", 1)], 0.0), 0.0)
    gas = {s: "g" for s, _ in form.reactants + form.products}
    with pytest.raises(ValueError, match="different reaction"):  # same species and name, other phase: not a re-recording
        c.apply_correction(FormationReaction("NO3H", [("N", 1), ("O", 3), ("H", 1)], -0.8, phases=gas), 1.0)
    r1 = c.fit()
    r2 = c.fit()
    assert r2.species == r1.species and r2.corrections == pytest.approx(r1.corrections, abs=1e-12)
    c.corrections["NO3-"] = 0.5  # set by hand after a fit: stays fixed
    r3 = c.fit()
    assert "NO3-" not in r3.species and r3.frame["NO3-"] == c.corrections["NO3-"] == 0.5
    before = dict(c.corrections)
    for bad in ({"nope": 1.0}, {"NO3H": -1.0}):
        with pytest.raises(ValueError, match="weights"):
            c.fit(weights=bad)
    assert c.corrections == before  # a failed fit leaves the corrections as they were
