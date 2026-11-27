import importlib
import math

import pytest

from cvtypecorr.data import exp, sources
from cvtypecorr.data.pka import data_dict

K = exp.KJ_PER_EV
H2O_L = -237.141  # JANAF dfG(H2O, l, 298.15 K), kJ/mol

# Synthetic snippets in the files' formats; the numbers are made up.
ATCT_SNIPPET = """<table>
<tr><th>Species Name</th><th>Preferred Formula</th><th>Image</th><th>&Delta;<sub>f</sub>H&deg;(0 K)</th>
<th>&Delta;<sub>f</sub>H&deg;(298.15 K)</th><th>Uncertainty</th><th>Units</th><th>Mass</th><th>ATcT ID</th></tr>
<tr><td>Foo</td><td><a href="x">XY (g)</a></td><td><img src="x.png"></td><td>-1.5</td><td>-2.25</td>
<td>&plusmn; 0.10</td><td>kJ/mol</td><td>1.0</td><td>1-2-3*0</td></tr>
<tr><td>Dixy</td><td>X2 (g)</td><td></td><td>0</td><td>0</td><td>exact</td><td></td><td>2.0</td><td>4*0</td></tr>
<tr><td>Bar</td><td>XY (aq)</td><td></td><td></td><td>-7.5</td><td>± 0.2</td><td>kJ/mol</td><td>1.0</td><td>7*0</td></tr>
</table>"""
OBIGT_SNIPPET = """name,abbrv,formula,state,ref1,ref2,date,model,E_units,G,H,S,Cp,V,a1.a,a2.b,a3.c,a4.d,c1.e,c2.f,omega.lambda,z.T
foo,foo,XY-,aq,R1,NA,2000-01-01,HKF,cal,-1000,-900,1,1,1,1,1,1,1,1,1,1,-1
bar,bar,XY,aq,R1,NA,2000-01-01,HKF,J,-2000,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,0
baz,baz,X2,aq,R1,NA,2000-01-01,HKF,J,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,0
"""
FAKE_ATCT = {"NH3 (g)": (-40.0, -45.0, 0.04), "H2O (g)": (-240.0, -242.0, 0.02), "H2 (g)": (0.0, 0.0, 0.0),
             "HONO (g, trans)": (-70.0, -80.0, 0.08), "HNO (g)": (None, 100.0, 0.1)}
FAKE_OBIGT = {"NO3-": -110.0, "NO2-": -30.0, "NH3": -25.0, "NH4+": -80.0}


@pytest.fixture
def fake_tables(monkeypatch):
    monkeypatch.setattr(exp, "_atct", lambda: FAKE_ATCT)
    monkeypatch.setattr(exp, "_obigt", lambda: FAKE_OBIGT)


def test_parse_atct():
    assert exp._parse_atct(ATCT_SNIPPET) == {"XY (g)": (-1.5, -2.25, 0.10), "X2 (g)": (0.0, 0.0, 0.0),
                                             "XY (aq)": (None, -7.5, 0.2)}


def test_parse_obigt():
    assert exp._parse_obigt(OBIGT_SNIPPET) == pytest.approx({"XY-": -4.184, "XY": -2.0})


def test_level_rules(fake_tables):
    with pytest.raises(ValueError, match="gas species only"):
        exp.get_formation("NO3-", "aq", "H298")
    with pytest.raises(ValueError, match="gas species only"):  # one level per reaction: the aq term cannot be H298
        exp.reaction_energy(["NH3", "H3O+"], ["NH4+", "H2O"], {"NH3": "g"}, level="H298")
    with pytest.raises(ValueError, match="level"):
        exp.get_formation("NH3", "g", "G300")
    with pytest.raises(KeyError, match="H0K"):  # ATcT lists no 0 K value for it
        exp.get_formation("NHO", "g", "H0K")
    with pytest.raises(KeyError, match="NH2OH"):
        exp.get_formation("NH2OH", "aq")


def test_phase_required():
    with pytest.raises(ValueError, match="phase of NH3"):
        exp.reaction_energy(["NH3", "H3O+"], ["NH4+", "H2O"])


def test_janaf():
    assert exp.janaf_formation("NH3")[1] == pytest.approx(-16.367)
    assert exp.janaf_formation("H2O", "l")[1] == pytest.approx(H2O_L)
    value, unc, _ = exp.get_formation("H2O", "l")
    assert value == pytest.approx(H2O_L / K) and unc is None


def test_ion_formation_through_h3o(fake_tables):
    no3 = exp.formation_reaction("NO3-", {"NH3": "aq", "H2": "g"})
    assert dict(no3.reactants) == {"H3O+": -1, "H2O": 4, "NH3": 1, "H2": -4}
    assert no3.phases == {"H3O+": "aq", "H2O": "l", "NH3": "aq", "H2": "g", "NO3-": "aq"}
    assert no3.delta_E == pytest.approx((-110.0 + 25.0 - 3 * H2O_L) / K) and no3.delta_E_unc is None
    nh4 = exp.formation_reaction("NH4+", {"NH3": "aq"})  # NH3 + H3O+ -> NH4+ + H2O; H2O(l) cancels
    assert {s: c for s, c in nh4.reactants if c} == {"NH3": 1, "H3O+": 1, "H2O": -1}
    assert nh4.delta_E == pytest.approx((-80.0 + 25.0) / K)


def test_sigma_propagation(fake_tables):
    gas = {"NH3": "g", "H2O": "g", "H2": "g", "NO2H": "g"}  # NH3 + 2 H2O -> NO2H + 3 H2
    rxn = exp.formation_reaction("NO2H", gas, level="H298")
    assert rxn.level == "H298"
    assert rxn.delta_E == pytest.approx((-80.0 + 45.0 + 2 * 242.0) / K)
    assert rxn.delta_E_unc == pytest.approx(math.sqrt(0.04**2 + 0.08**2 + (2 * 0.02) ** 2) / 2 / K)
    assert exp.reaction_energy(["NH3", ("H2O", 2)], ["NO2H", ("H2", 3)], gas, "H0K")[0] == pytest.approx(
        (-70.0 + 40.0 + 2 * 240.0) / K)
    # JANAF and OBIGT give no sigma, so neither does a reaction with one of their terms (H+ itself is exact)
    assert exp.reaction_energy([("H+", 2)], ["H2"], {"H2": "g"}) == (0.0, None)


def test_potential_and_pka(fake_tables):
    assert exp.equilibrium_potential([("H3O+", 2), ("e-", 2)], ["H2", ("H2O", 2)], {"H2": "g"}) == (0.0, None)
    e0, _ = exp.equilibrium_potential(["NO3-", ("H3O+", 2), ("e-", 2)], ["NO2-", ("H2O", 3)])
    assert e0 == pytest.approx(-(-30.0 + 110.0 + H2O_L) / K / 2)
    assert exp.pka("H3O+", "H2O") == (0.0, None)  # the convention, from H2O(l) alone


def test_data_dict_offline():
    assert set(data_dict) == {"NO3H", "NO2H", "H3O+", "H2O", "NH4+"}
    assert data_dict["H3O+"] == 0.0
    with pytest.raises(TypeError):
        data_dict["H3O+"] = 1.0


def test_data_dir_override(monkeypatch, tmp_path):
    monkeypatch.setenv("CVTYPECORR_DATA_DIR", str(tmp_path))
    try:
        assert importlib.reload(sources).REGISTRY.abspath == tmp_path
    finally:
        monkeypatch.undo()
        importlib.reload(sources)


@pytest.fixture(scope="module")
def pinned():
    try:
        for name in sources.REGISTRY.registry:
            sources.fetch(name)
    except OSError as err:  # requests' connection errors; a hash mismatch (ValueError) still fails
        pytest.skip(f"pinned files neither cached nor downloadable: {err}")


@pytest.mark.network
def test_pka_from_obigt(pinned):
    assert data_dict["NH4+"] == pytest.approx(9.24, abs=0.02)
    assert data_dict["NO3H"] == pytest.approx(-1.30, abs=0.01)
    assert data_dict["NO2H"] == pytest.approx(3.23, abs=0.01)
    assert data_dict["H2O"] == pytest.approx(14.0, abs=0.02)


@pytest.mark.network
def test_potentials_from_obigt(pinned):
    e, unc = exp.equilibrium_potential(["NO2-", ("H3O+", 8), ("e-", 6)], ["NH4+", ("H2O", 10)])
    assert e == pytest.approx(0.901, abs=0.001) and unc is None
    e, _ = exp.equilibrium_potential(["NO2-", ("H+", 7), ("e-", 6)], ["NH3", ("H2O", 2)], {"NH3": "aq"})
    assert e == pytest.approx(0.810, abs=0.001)


@pytest.mark.network
def test_no3_formation(pinned):
    assert exp.formation_reaction("NO3-", {"NH3": "aq", "H2": "g"}).delta_E == pytest.approx(6.501, abs=0.001)
    assert exp.get_formation("NO3-", "aq")[0] * K == pytest.approx(-110.905, abs=0.001)


@pytest.mark.network
def test_atct(pinned):
    value, unc, _ = exp.get_formation("NH3", "g", "H298")
    assert (value * K, 2 * unc * K) == pytest.approx((-45.556, 0.029))
    assert exp.get_formation("NH3", "g", "H0K")[0] * K == pytest.approx(-38.563)
    assert [x * K for x in exp.get_formation("NO3", "g", "H298")[:2]] == pytest.approx([74.12, 0.095])
    assert exp.get_formation("H2", "g", "H298")[:2] == (0.0, 0.0)
