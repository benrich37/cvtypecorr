"""Experimental formation energies, and the reaction energies, potentials and pKa's built from them.

No value is typed in here: each is read from a source, chosen by (phase, level):

| phase | H0K / H298                                  | G298                     |
|-------|---------------------------------------------|--------------------------|
| g     | ATcT v1.202 (sources.py), sigma = 95% limit / 2 | NIST-JANAF (`janaf`), no sigma |
| l     | not offered                                 | NIST-JANAF, no sigma     |
| aq    | not offered (CANDLE solvation is a free energy) | OBIGT v2.3.0 (sources.py), no sigma |

Conventions: H+(aq) = 0 and e- at SHE = 0 (e- is left out of every sum); H3O+(aq) := H+(aq) + H2O(l). Elements in
their reference states are 0 in every table.
Standard states: 298.15 K; gas at 1 bar; solutes at a hypothetical 1 m, taken as 1 M (< 0.1 meV); liquid a = 1. No
1 bar <-> 1 M or water-activity shift is applied: those belong on the DFT side (its TS component).
Values are eV per formula unit.

Phases: `phases` maps species -> "g", "l" or "aq". Ions default to aq and H2O to l; every other species must be
given, because its phase has to match its DFT calc (e.g. NH3(g) vs solvated NH3).
"""
import csv
import html
import io
import math
import re
from functools import cache

import janaf
import polars as pl
from pymatgen.core import Composition
from scipy import constants as const

from cvtypecorr.data import sources
from cvtypecorr.data.pka import T_def, delta_g_to_pka
from cvtypecorr.data.rxn import (LEVELS, FormationReaction, electronless_reduction_energy_to_eq_pot,
                                 get_num_electrons, get_specie_charge, get_specie_name, remove_atomless_species,
                                 resolve_specie_set)

KJ_PER_EV = const.eV * const.N_A / 1e3
T = T_def  # must be a temperature the JANAF tables list

# janaf.search() arguments of each (species, phase) table: formula and phase as JANAF writes them ("ref" is the
# element's reference state). Moved from research's NO3_ads_gen/corrections_test.py, plus H2O(l) and CH4.
JANAF_TABLES = {
    ("H2", "g"):       dict(formula="H2", phase="ref"),
    ("H2O", "g"):      dict(formula="H2O", phase="g"),
    ("H2O", "l"):      dict(formula="H2O", phase="l"),
    ("NH3", "g"):      dict(formula="H3N", phase="g"),
    ("CH4", "g"):      dict(formula="CH4", phase="g"),
    ("NO3H", "g"):     dict(formula="HNO3", phase="g"),
    ("NO2H", "g"):     dict(formula="HNO2", phase="g", name="Nitrous Acid, Trans"),
    ("NO2H_cis", "g"): dict(formula="HNO2", phase="g", name="Nitrous Acid, Cis"),
    ("NHO", "g"):      dict(formula="HNO", phase="g"),
    ("NO", "g"):       dict(formula="NO", phase="g"),
    ("NO2", "g"):      dict(formula="NO2", phase="g"),
    ("NO3", "g"):      dict(formula="NO3", phase="g"),
    ("NH2", "g"):      dict(formula="H2N", phase="g"),
    ("NH", "g"):       dict(formula="HN", phase="g"),
    ("N", "g"):        dict(formula="N", phase="g"),
    ("OH", "g"):       dict(formula="HO", phase="g"),
    ("O", "g"):        dict(formula="O", phase="g"),
    ("H", "g"):        dict(formula="H", phase="g"),
    ("N2", "g"):       dict(formula="N2", phase="ref"),
    ("N2O", "g"):      dict(formula="N2O", phase="g"),
}
# ATcT v1.202 labels of the gas species. NOH, NHOH and NH3O are theory-dominated in ATcT (tag their targets).
ATCT_NAMES = {
    "H2": "H2 (g)", "H2O": "H2O (g)", "NH3": "NH3 (g)", "CH4": "CH4 (g)", "NO3H": "HON(O)O (g)",
    "NO2H": "HONO (g, trans)", "NO2H_cis": "HONO (g, cis)", "NHO": "HNO (g)", "NO": "NO (g)", "NO2": "ONO (g)",
    "NO3": "ON(O)O (g)", "NH2": "NH2 (g)", "NH": "NH (g)", "N": "N (g)", "OH": "OH (g)", "O": "O (g)", "H": "H (g)",
    "N2": "N2 (g)", "N2O": "NNO (g)", "NOH": "NOH (g)", "NH2O": "NH2O (g)", "NHOH": "HNOH (g)",
    "NH2OH": "NH2OH (g, trans)", "NH3O": "NH3O (g)",
}
OBIGT_NAMES = {"NO2H": "HNO2", "NO3H": "HNO3"}  # any other species: its OBIGT formula is its name


@cache
def janaf_table(name: str, phase: str = "g") -> janaf.Table:
    """name's NIST-JANAF table in phase (exact match on formula, phase and, if given, table name)."""
    return janaf.search(**{key: f"^{re.escape(value)}$" for key, value in JANAF_TABLES[(name, phase)].items()})


@cache
def janaf_formation(name: str, phase: str = "g") -> tuple[float, float]:
    """(dfH, dfG) of name in phase at T, kJ/mol."""
    row = janaf_table(name, phase).df.filter(pl.col("T(K)") == T)
    return row["delta-f H"].item(), row["delta-f G"].item()


def _parse_atct(text: str) -> dict[str, tuple[float | None, float, float]]:
    """ATcT label (e.g. 'NH3 (g)') -> (dfH 0 K or None, dfH 298.15 K, 95% limit), kJ/mol, from the main table."""
    out = {}
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", text, flags=re.S | re.I):
        c = [re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", x))).strip()
             for x in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, flags=re.S | re.I)]
        # columns: name, label, image, dfH 0 K, dfH 298 K, +/-, units; "exact" rows (reference states) have no units
        if len(c) > 6 and c[4] and (c[6] == "kJ/mol" or c[5] == "exact"):
            unc = c[5].replace("±", "").strip()
            out.setdefault(c[1], (float(c[3]) if c[3] else None, float(c[4]), 0.0 if unc == "exact" else float(unc)))
    return out


def _parse_obigt(text: str) -> dict[str, float]:
    """OBIGT formula -> dfG(298.15 K), kJ/mol; rows without G are skipped."""
    out = {}
    for r in csv.DictReader(io.StringIO(text)):
        if r["G"] != "NA":
            out.setdefault(r["formula"], float(r["G"]) * {"J": 1.0, "cal": const.calorie}[r["E_units"]] / 1e3)
    return out


@cache
def _atct() -> dict[str, tuple[float | None, float, float]]:
    return _parse_atct(sources.fetch("atct_1.202.html").read_text(encoding="utf-8"))


@cache
def _obigt() -> dict[str, float]:
    return _parse_obigt(sources.fetch("obigt_2.3.0_inorganic_aq.csv").read_text(encoding="utf-8"))


def get_formation(species: str, phase: str, level: str = "G298") -> tuple[float, float | None, str]:
    """(value eV, 1-sigma eV or None, source) of species' formation energy in phase at level."""
    if level not in LEVELS:
        raise ValueError(f"level must be one of {LEVELS}, got {level!r}")
    if level != "G298" and phase != "g":
        raise ValueError(f"{level} is offered for gas species only; {species}({phase}) needs G298")
    if (species, phase) == ("H+", "aq"):
        return 0.0, 0.0, "convention"
    if (species, phase) == ("H3O+", "aq"):
        g, unc, src = get_formation("H2O", "l")
        return g, unc, f"H+(aq) + H2O(l) from {src}"
    if level != "G298" and species in ATCT_NAMES:
        h0, h298, u95 = _atct()[ATCT_NAMES[species]]
        h = h0 if level == "H0K" else h298
        if h is not None:
            return h / KJ_PER_EV, u95 / 2 / KJ_PER_EV, "ATcT v1.202"
    if level == "G298" and (species, phase) in JANAF_TABLES:
        return janaf_formation(species, phase)[1] / KJ_PER_EV, None, f"NIST-JANAF (janaf {janaf.__version__})"
    if level == "G298" and phase == "aq" and OBIGT_NAMES.get(species, species) in _obigt():
        return _obigt()[OBIGT_NAMES.get(species, species)] / KJ_PER_EV, None, "OBIGT v2.3.0"
    raise KeyError(f"no experimental {level} for {species}({phase})")


def _phase(species: str, phases: dict[str, str] | None) -> str:
    if phases and species in phases:
        return phases[species]
    if get_specie_charge(species):
        return "aq"
    if species == "H2O":
        return "l"
    raise ValueError(f"give the phase of {species} in phases ('g', 'l' or 'aq'); it must match its DFT calc")


def _terms(reactants, products) -> list[tuple[str, float]]:
    """[(species, nu)], products positive, reactants negative; e- and zero coefficients left out."""
    return [(s, sign * c) for side, sign in ((reactants, -1), (products, 1))
            for s, c in remove_atomless_species(resolve_specie_set(side)) if c]


def reaction_energy(reactants, products, phases=None, level="G298") -> tuple[float, float | None]:
    """sum(nu * value), products minus reactants, eV; sigma = sqrt(sum nu^2 sigma^2), None if any term has none."""
    vals = [(nu, *get_formation(s, _phase(s, phases), level)[:2]) for s, nu in _terms(reactants, products)]
    unc = None if any(u is None for _, _, u in vals) else math.sqrt(sum((nu * u) ** 2 for nu, _, u in vals))
    return sum(nu * v for nu, v, _ in vals), unc


def formation_reaction(name: str, phases=None, level="G298") -> FormationReaction:
    """name formed from the reference species (NH3, H2O, H2, CH4, and H3O+ for ions), with delta_E, delta_E_unc,
    level and phases filled from the tables."""
    formula = list(Composition(get_specie_name(name)).as_dict().items())
    reactants = FormationReaction(name, formula, 0.0).reactants
    phases = {s: _phase(s, phases) for s, _ in _terms(reactants, [name])}
    delta_g, unc = reaction_energy(reactants, [name], phases, level)
    return FormationReaction(name, formula, delta_g, level=level, delta_g_unc=unc, phases=phases)


def equilibrium_potential(reactants, products, phases=None) -> tuple[float, float | None]:
    """(E0 in V vs SHE, sigma or None) at G298; for a reduction the electrons are among the reactants."""
    delta_g, unc = reaction_energy(reactants, products, phases)
    n = get_num_electrons(resolve_specie_set(reactants), resolve_specie_set(products))
    return electronless_reduction_energy_to_eq_pot(delta_g, n, v0=0.0), None if unc is None else unc / abs(n)


def pka(acid: str, base: str, phases=None) -> tuple[float, float | None]:
    """(pKa, sigma or None) at T_def from the G298 of acid + H2O -> base + H3O+."""
    delta_g, unc = reaction_energy([acid, "H2O"], [base, "H3O+"], phases)
    return delta_g_to_pka(delta_g), None if unc is None else delta_g_to_pka(unc)
