# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

`cvtypecorr` derives per-species energy corrections for DFT calculations (CANDLE solvation by default) so that DFT-computed reaction energies reproduce experimental values — formation energies, standard reduction potentials, and pKa's.

## Commands

The package is installed editable in the `research` conda env (`/Users/richb/miniforge3/envs/research`), imported as `cvtypecorr` from `src/`.

```bash
pip install -e .                                    # install (editable)
pytest                                              # all tests
pytest tests/test_rigid.py::test_collection_acid    # single test
pytest -m "not network"                             # offline: skip tests that need the downloaded data files
```

Experimental data files are downloaded on first use into the pooch cache (`~/Library/Caches/cvtypecorr` on macOS),
or read from `CVTYPECORR_DATA_DIR`; `python -m cvtypecorr.data.sources` prefetches them (e.g. for offline HPC nodes).

There is no linter/formatter config.

`/Users/richb/vs/research` (`src/research/projects/no3_ads_gen/corrections.py`, `get_collection()`) is a downstream consumer; changes to reaction energies or correction signs here change its fitted corrections.

## Architecture

Two layers: `data/` defines reactions with experimental reference energies; `fit/` fits species corrections against them.

### `cvtypecorr/data/rxn.py` — reactions
- Species are strings parsed by pymatgen `Composition`; charge is a `+`/`-` suffix (`"NO3-"`, `"H3O+"`, `"SO4-2"`). `"e-"` is the electron and is excluded from atom balance.
- Reactant/product lists accept `"H2O"` or `("H2O", 2)`; `resolve_specie_set` normalizes to `[(name, coeff), ...]`. The `Reaction` base class raises `ValueError` if it is not atom- and charge-balanced.
- Every reaction exposes `delta_E` (eV) as the reference value the fitter compares against:
  - `ThermoReaction` — `delta_E = delta_g` given directly.
  - `FormationReaction` — builds reactants from `reference_species` (O←H2O, H←H2, N←NH3, C←CH4) by iterating elements in `el_by_priority` (default: descending Z) until mass balance; reference species can introduce elements absent from the target formula (with possibly negative coefficients). Adding an element requires a `reference_species` entry.
  - `RedoxReaction` — electrons must appear explicitly (reactants for reduction). `delta_E` is the *electronless* reaction energy derived from the potential vs SHE and `v0` (absolute SHE potential, default `v0_SHE_CANDLE = 4.66`); setting `.v0` recomputes `delta_E`. `RedoxReaction.electrons` is the summed electron *charge* (reactants minus products), so it is **negative** for reductions; the conversion functions (`eq_pot_to_electronless_reduction_energy` and its inverse) expect that signed value, giving `delta_E = -|n|(V + v0)` for a reduction.
  - `AcidDeprotReaction` — `acid + ref_base -> base + ref_acid` (default reference pair H3O+/H2O with pKa 0.0); `delta_E` is the pKa difference converted to free energy at temperature `T`.
- Every `Reaction` also carries:
  - `level`: which experimental quantity `delta_E` is, one of `LEVELS = ("H0K", "H298", "G298")`; the default is
    `"G298"`, and redox and acid reactions are always `"G298"`;
  - `phases`: `{species: "g" | "l" | "aq"}` or None;
  - `tags`: a set of str;
  - `delta_E_unc`: the 1σ of `delta_E` in eV, or None. The subclasses take it in native units (`delta_g_unc`,
    `equilibrium_potential_unc`, `pKa_unc`).
- `FormationReaction` builds ions through `CHARGE_REFERENCE = "H3O+"`, e.g. `NH3 + 4 H2O -> NO3- + H3O+ + 4 H2`.
- `data/pka.py` holds `pka_to_delta_g`/`delta_g_to_pka` and `data_dict`, a lazy read-only mapping of reference
  pKa's computed by `exp.pka` from OBIGT on first access. H3O+ is the convention 0.

### `cvtypecorr/data/exp.py`, `data/sources.py`: experimental values
- Rule: no experimental number is typed into the package. Values come from a dependency (`janaf`) or from files
  that `sources.fetch` downloads by pinned URL and sha256 with pooch: ATcT v1.202 (Wayback snapshot) and OBIGT
  v2.3.0.
- `get_formation(species, phase, level)` returns (eV, 1σ or None, source). The source is chosen by phase and level:
  - gas H0K/H298 from ATcT;
  - gas and liquid G298 from JANAF;
  - aqueous G298 from OBIGT.
- `reaction_energy`, `formation_reaction`, `equilibrium_potential` and `pka` build on it.
- Potentials and pKa's are rebuilt from formation free energies, not quoted.
- Charged species default to `aq` and H2O to `l`; every other species needs an explicit phase that matches its DFT
  calc.

### `cvtypecorr/fit/rigid.py` — `Collection`
- `Collection.corrections` is a plain `dict[str, float]` of additive per-species energy corrections, plus `v0`.
- "Rigid" fitting: `apply_correction(rxn, dft_nrg)` solves for exactly **one** species missing from `corrections`; it raises if more than one is missing. Corrections must therefore be chained species-by-species, grounding some species (typically neutrals) to 0 first. `overwrite=<species>` drops that species' existing correction so it is refit.
- `dft_nrg` is the **raw, uncorrected** DFT reaction energy; already-known corrections are folded in via `get_reaction_correction` (products minus reactants, weighted by coefficient). The new correction is chosen so that `dft_nrg + get_reaction_correction(rxn) == rxn.delta_E`.
- `apply_redox_correction` accepts a DFT equilibrium potential or an electronless reaction energy (exactly one), syncs `rxn.v0` to the collection's `v0`, and pins `corrections["e-"] = 0`. `apply_acid_correction` takes a DFT pKa.
- `Collection(dft={name or (name, phase): {"E", "ZPE", "H_thermal", "TS": eV}})` holds DFT energies by component.
  - `dft_reaction_energy(rxn)` adds up the components that `rxn.level` needs (`LEVELS` in `rigid.py`). It keys
    species by (name, phase) when `rxn.phases` is set; correction labels are per name, shared across phases.
  - A missing component raises.
  - The `apply_*` methods use this table when no DFT number is passed.
- `get_correction(label, q)` interpolates linearly in charge `q` between a label's charge states (`charge_states`),
  e.g. NO3 and NO3-, and clamps at the ends.
- `_get_reaction_correction` accepts `(label, coeff, q)` tuples for adsorbates as well as `(label, coeff)`.

### `cvtypecorr/fit/lsq.py`: `LSQCollection`
- It subclasses `Collection`. Its `apply_*` calls record rows instead of solving them.
- `fit(weights=None, sigma_model=0.03)` then solves every species missing from `corrections` at once, with one SVD.
- Redox rows are divided by their signed electron count, so their residuals and `sigma_model` are in V per
  electron.
- The weight of each row is trust / (σ_exp² + σ_model²).
- It returns an `LSQResult` with:
  - the corrections and residuals;
  - closed-form leave-one-out errors;
  - leverage (1 means the row alone sets a correction);
  - the covariance;
  - the frame, i.e. the corrections that were held fixed.
- An underdetermined fit raises `ValueError` naming the undetermined shifts.
- Frame used by the plans: H2 = H2O = NH3 (= CH4) = 0, with c(H3O+) set exactly by the SHE couple before the fit.
- A recorded redox row keeps the `v0` it had when it was recorded.

Design notes, prototypes and the user's open decisions: `docs/plans/` (`open_decisions.md` lists what is still
provisional in the code).

`examples/obtaining_rigid_corrections.ipynb` walks through a full correction chain (H3O+ → NO3- → NO → NO2H → NO2-) and is the best reference for intended usage and sign conventions.
