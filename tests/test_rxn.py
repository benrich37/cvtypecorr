import pytest
from cvtypecorr.data.rxn import FormationReaction, reference_species, Reaction


def test_reaction():
    name = "Test Reaction"
    reactants = [("H2O", 3), ("CO2", 2)]
    products = [("C2H5OH", 1), ("O2", 3)]
    test = Reaction(name, reactants, products, 0.0)
    assert test.name == name
    assert test.reactants == reactants
    assert test.products == products
    with pytest.raises(ValueError, match=f"Reaction is not atom balanced. Imbalanced elements: *"):
        Reaction(name, reactants[:-1], products, 0.0)
    with pytest.raises(ValueError, match=f"Reaction is not charge balanced. Charge balance: {1}"):
        Reaction(name, reactants, products + [("e-", 1)], 0.0)


@pytest.mark.parametrize("name, formula, delta_g, el_by_priority", [
    ("C2H3OH", [("C", 2), ("O", 1), ("H", 4)], -10.0, None),
    ("C2H3OH", [("C", 2), ("O", 1), ("H", 4)], -10.0, ["C", "O", "H"]),
])
def test_formation_reaction(name, formula, delta_g, el_by_priority):
    test = FormationReaction(name, formula, delta_g, el_by_priority)
    assert test.name == name
    assert test.delta_g == delta_g
    assert test.el_by_priority == (el_by_priority if el_by_priority is not None else ["O", "C", "H"])
    # # Check that the reactants and products have the correct formula
    # reactant_formula = {}
    # for specie_name, coeff in test.reactants:
    #     specie = reference_species[specie_name]
    #     for el, el_coeff in specie.formula:
    #         reactant_formula[el] = reactant_formula.get(el, 0) + el_coeff * coeff
    # for el, el_coeff in formula:
    #     assert reactant_formula.get(el, 0) == el_coeff, f"Element {el} has incorrect coefficient in reactants (expected {el_coeff}, got {reactant_formula.get(el, 0)})"
    # product_formula = {}
    # for specie_name, coeff in test.products:
    #     specie = reference_species[specie_name]
    #     for el, el_coeff in specie.formula:
    #         product_formula[el] = product_formula.get(el, 0) + el_coeff * coeff
    # for el, el_coeff in formula:
    #     assert product_formula.get(el, 0) == el_coeff, f"Element {el} has incorrect coefficient in products (expected {el_coeff}, got {product_formula.get(el, 0)})"
    el_by_priority_missing_one = test.el_by_priority[:-1]
    with pytest.raises(AssertionError):
        FormationReaction(name, formula, delta_g, el_by_priority_missing_one)

@pytest.mark.parametrize("n_electrons", [-3, -1, 1, 2])
def test_eq_pot_roundtrip(n_electrons):
    from cvtypecorr.data.rxn import eq_pot_to_electronless_reduction_energy, electronless_reduction_energy_to_eq_pot
    eq_pot = 0.96
    nrg = eq_pot_to_electronless_reduction_energy(eq_pot, n_electrons)
    assert electronless_reduction_energy_to_eq_pot(nrg, n_electrons) == pytest.approx(eq_pot)


def test_acid_deprot_setters():
    from cvtypecorr.data.rxn import AcidDeprotReaction
    rxn = AcidDeprotReaction("test", "NO3H", "NO3-", -1.3)
    delta_E_default = rxn.delta_E
    rxn.T = 350.0
    assert rxn.delta_E == pytest.approx(AcidDeprotReaction("test", "NO3H", "NO3-", -1.3, T=350.0).delta_E)
    rxn.T = 298.15
    assert rxn.delta_E == pytest.approx(delta_E_default)
    rxn.ref_acid_base_pair_and_pKa = ("NH4+", "NH3", 9.24)
    assert rxn.delta_E == pytest.approx(AcidDeprotReaction("test", "NO3H", "NO3-", -1.3, ref_acid_base_pair_and_pKa=("NH4+", "NH3", 9.24)).delta_E)


def net_stoich(rxn):
    """{species: products minus reactants coefficient}, zero terms dropped."""
    net = {}
    for sign, side in [(-1, rxn.reactants), (1, rxn.products)]:
        for specie, coeff in side:
            net[specie] = net.get(specie, 0) + sign * coeff
    return {s: c for s, c in net.items() if c}


@pytest.mark.parametrize("name, formula, expected", [
    ("NO3-", [("N", 1), ("O", 3)], {"NH3": -1, "H2O": -4, "NO3-": 1, "H3O+": 1, "H2": 4}),
    ("NH4+", [("N", 1), ("H", 4)], {"NH3": -1, "H3O+": -1, "NH4+": 1, "H2O": 1}),
])
def test_ion_formation(name, formula, expected):
    assert net_stoich(FormationReaction(name, formula, 0.0)) == expected


def test_reaction_attributes():
    from cvtypecorr.data.rxn import AcidDeprotReaction, RedoxReaction, ThermoReaction
    from cvtypecorr.data.pka import pka_to_delta_g
    rxn = Reaction("w", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46)
    assert (rxn.level, rxn.phases, rxn.tags, rxn.delta_E_unc) == ("G298", None, set(), None)
    with pytest.raises(ValueError, match="level"):
        Reaction("w", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46, level="G300")
    thermo = ThermoReaction("w", [("H2", 1), ("O2", 0.5)], ["H2O"], -2.46, level="H298", delta_g_unc=0.01,
                            phases={"H2": "g", "O2": "g", "H2O": "g"}, tags="theory_dominated")
    assert (thermo.level, thermo.delta_E_unc, thermo.tags) == ("H298", 0.01, {"theory_dominated"})
    assert FormationReaction("NO", [("N", 1), ("O", 1)], 0.9, level="H0K", tags=["a", "b"]).level == "H0K"
    # e- needs no phase; a missing or unknown phase raises
    she = [("H3O+", 2), ("e-", 2)], [("H2O", 2), ("H2", 1)]
    redox = RedoxReaction("SHE", *she, 0.0, equilibrium_potential_unc=0.01, phases={"H3O+": "aq", "H2O": "l", "H2": "g"})
    assert redox.level == "G298" and redox.delta_E_unc == pytest.approx(0.02)
    with pytest.raises(ValueError, match="missing"):
        RedoxReaction("SHE", *she, 0.0, phases={"H3O+": "aq", "H2O": "l"})
    with pytest.raises(ValueError, match="bad"):
        RedoxReaction("SHE", *she, 0.0, phases={"H3O+": "aq", "H2O": "l", "H2": "gas"})
    acid = AcidDeprotReaction("NO3H pKa", "NO3H", "NO3-", -1.3, pKa_unc=0.1)
    assert acid.ref_acid_base_pair_and_pKa == ("H3O+", "H2O", 0.0)
    assert acid.level == "G298" and acid.delta_E_unc == pytest.approx(pka_to_delta_g(0.1))
    acid.T = 350.0
    assert acid.delta_E_unc == pytest.approx(pka_to_delta_g(0.1, T=350.0))
