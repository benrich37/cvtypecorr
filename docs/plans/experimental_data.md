# Plan: experimental thermochemistry as a data source for cvtypecorr

Status: plan only, revised 2026-11-27 after the user's decisions (section 0). Nothing is implemented. Branch
`expansion`. Companion plans: `least_squares.md` (owns the fit and the DFT-component API; the level tags in
section 5.3 are agreed with it) and `literature_review.md`. The probes behind every number below are in
`prototypes/data_probes/`: `probe_sources.py` with `probe_sources_output.txt`, and `probe_atct_provenance.py` with
`probe_atct_provenance_output.txt`.

## 0. User decisions this plan follows

1. **Potentials are reconstructed, not quoted.** E0 comes from formation free energies (aqueous dfG, or gas dfG
   plus solvation dG), never from typed literature potentials. The chain's 0.792 V for NO2-/NH3 was itself computed
   by Choueiri et al. (elsa.202100142, eq. 10) from Lange's Handbook dfG, for NH3(g); it is not a measurement.
2. **No hard-coded data.** Values come from a dependency that ships them (as `janaf` does) or are downloaded on
   first use from an authoritative source into a cache pinned by URL and sha256. cvtypecorr ships none of "our"
   numbers. This includes `data/pka.py`'s `data_dict`. Physical constants come from `scipy.constants`.
   `v0_SHE_CANDLE = 4.66` stays as a cited default.
3. **Vibrations are included.** Every target has a level, and the DFT side is assembled to match it (decision 6).
4. **No arbitrary grounding.** HNO3 = 0 goes away. NO3- and the other ions get formation targets through an H3O+
   charge reference.
5. **Each target carries its level:** dfH°(0 K), dfH°(298.15 K) or dfG°(298.15 K). ATcT enthalpies stay
   enthalpy targets, compared with DFT E + ZPE (+ thermal enthalpy) and no TS. This also covers the radicals that
   have no S°.
6. **DFT energies are given per component** (E, ZPE, thermal enthalpy, TS). The fit assembles the level each
   target needs. The least-squares plan owns that API.

## 1. Recommendation

- Keep **`janaf`** (already a dependency) for gas and liquid dfG°(298.15 K), including H2O(l).
- Download two sources on first use, both pinned:
  - **ATcT v1.202** main table: gas dfH° at 0 K and 298.15 K with 95% limits, for the enthalpy targets.
  - **OBIGT v2.3.0** `inorganic_aq.csv`, from the CHNOSZ GitHub tag: aqueous dfG°, one internally consistent set
    for ions and neutral solutes.
- Add **`pooch`** for the pinned download and cache. It is 0.5 MB and BSD-3, and its dependencies (requests,
  platformdirs, packaging) are already in the `research` env. It is the only new dependency.
- New module `cvtypecorr/data/exp.py`, with four lookups and a `formation_reaction` that handles ions via H3O+.
- pKa's and E0's are derived from the same dfG table: they become closure checks, not fit inputs.
- Rejected after checking:
  - NBS 1982: a book, not downloadable. Its NO3- is the outlier among the sources (section 4).
  - Armstrong 2015: a paper, not machine-readable.
  - The IUPAC pKa set: organic only.
  - `thermo`/`chemicals`: about 260 MB, old CRC NO3-.
  - Reaktoro: conda only.
  - mp-api ion data: network plus an API key.
- Kept as optional cross-checks: CODATA Key Values, Sander's Henry's-law compilation and Burcat. The probe
  downloads and uses all three.

## 2. What the user's code has today (and what this replaces)

| Where | Typed data / helpers | Fate |
|---|---|---|
| cvtypecorr `data/pka.py` `data_dict` | pKa NO3H -1.3, NO2H 3.29, H3O+ 0, H2O 14, NH4+ 9.24, no sources | values derived from OBIGT (section 5.5); H3O+ 0 is a convention |
| cvtypecorr `data/rxn.py` `v0_SHE_CANDLE = 4.66` | CANDLE calibration | stays; cite Sundararaman & Goddard, JCP 142, 064107 (2015), Table III (literature agent) |
| research `corrections.py` | `KJ_PER_EV = 96.485`, `DFG_AQ_KJ` (NBS NH3, H2O; Armstrong HNO, H2NO), `DFH_GAS_KJ` (ATcT v1.202, no +/-), `E0_NH2O_TO_NH2OH = 0.900`, typed 0.96 / 0.996 / 0.792 V | all replaced by lookups (research edit is the user's call) |
| research `corrections_test.py` | `JANAF_TABLES`, `janaf_table`, `janaf_formation`, `formation_reaction` | moved into `exp.py` (the probe already reuses them) |
| example `fit_corrections.py` (branch `no3rr-correction-example`) | `DFG_AQ`, `DFH_GAS`, `table_value`, closure couples "from NBS dfG" | replaced by `reaction_energy` / `equilibrium_potential` |
| `data_dict` importers | research: `corrections.py` and 5 scripts in `NO3_ads_gen/anl/mnc/`; cvtypecorr: `rxn.py`, `tests/test_rigid.py`, both example notebooks, example `fit_corrections.py` | the name keeps working (section 5.5) |

`janaf` is declared in `pyproject.toml` but nothing in cvtypecorr imports it on any branch. Only research's
`corrections_test.py` uses it.

## 3. Sources checked (downloaded and parsed 2026-11-27 unless marked)

| Source | Content relevant here | Levels | Uncertainty | Format, pin | License / terms | Verdict |
|---|---|---|---|---|---|---|
| **`janaf` 1.2.1** (NIST-JANAF 4th ed.) | gas: H2O, NH3, NO, NO2, NO3, N2O, HNO, cis/trans-HONO, HNO3, N2H4, NH2, NH, N, OH, O, H, CH4, CO2; liquid: H2O, N2H4. No NH2OH, no aqueous | dfH, dfG at listed T (298.15 present) | none | ships in the package | MIT code; NIST data | **keep**: gas/liquid G298 |
| **ATcT v1.202** main table (atct.anl.gov) | 3,346 species: dfH(0 K), dfH(298.15 K), 95% limits, mass, ATcT ID; gas and some aqueous dfH (NH4+, OH-, HNO3 diss., NH3, NH2OH undissoc.) | H0K, H298 only; no dfG, no S° | 95% limits (page says so); sigma = limit/2 | HTML, versioned path. The live page's bytes change cosmetically (image alt text) while values stay identical (3,346 rows, 0 differences vs the 2026-01-19 copy). Pin the Wayback raw snapshot `web.archive.org/web/20260119211357id_/...`, sha256 `2e99631b...` | no license text; cite Ruscic et al. 2004/2005 and the v1.202 reference | **download**: gas enthalpy targets |
| ATcT species pages | per-species provenance: top contributors with % share, reaction, measured quantity, reference label | | prior +/- per contributor | HTML, one page per species | as above | optional, for tags (5.8) |
| **OBIGT** (CHNOSZ `inst/extdata/OBIGT/inorganic_aq.csv`, tag v2.3.0) | NO3-, NO2-, NH4+, OH-, NH3, HNO2, HNO3 (undissoc.), NO, N2O, N2, H2, O2, N2H5+, CO2, HCO3-, CO3-2 ... with refs (SH88, SHS89, SSWS97, SSW01). No NH2OH, NH3OH+, N2H4(aq), HNO(aq), H2NO(aq) | G298, H298, S, HKF parameters (cal) | none | CSV; GitHub tag raw URL, sha256 `d3009326...` | GPL-3 (CHNOSZ repo). Downloaded at run time, not redistributed, so cvtypecorr takes on no GPL obligation; cite Dick 2019 and the per-species refs | **download**: aqueous G298 |
| CODATA Key Values (Cox, Wagman, Medvedev 1989) | ~150 rows incl. NO3-, NH4+, OH-, H+, H2O(l,g), NH3(g), N, H, O, CO2(aq), HCO3-, CO3-2; no NO2-, no NH3(aq) | dfH, S° (so G298) | **yes**, on dfH and S° | HTML, unversioned but static; live bytes = Wayback copy, sha256 `88049de2...` | no license; "use encouraged" | optional: cross-check and sigma for aqueous ions |
| Sander Henry's-law v5.0.0 (`henry_5.0.0_f90.zip`) | Hscp with type flag (L, M, V, R, T, Q, E, ?) and reference per value. NH3 13 experimental values, HNO2 5, NO 9, N2O 24, HNO3 2; NH2OH QSPR only; HNO, H2NO none | solvation dG (1 bar -> 1 M) | spread over values | zip; versioned file name; live = Wayback, sha256 `07ed4190...` | cite Sander 2023 (ACP, CC BY 4.0) | optional: gas + solvation route for neutrals OBIGT lacks; cross-check |
| Burcat (respecth.elte.hu, 2023, ATcT-updated) | NASA-7 polynomials incl. NOH, NH2O, HNOH, NH2OH; no NH3O | S° (so G298 with ATcT dfH) | in comments only | text; **unversioned, updated in place, not archived** | non-commercial use only, citation required | not needed after decision 5 |
| IUPAC digitized pKa v2.4 | 24,211 rows from Perrin and Serjeant: organic only (no HNO2, NH4+, HNO3, H2O) | pKa | assessment flag | CSV, GitHub tag | CC BY-NC 4.0 | no: no inorganic acids |
| USGS PHREEQC `phreeqc.dat`, `llnl.dat` | log K of reactions (NO3-/NO2-, NO3-/NH4+, NH4+/NH3, HNO2, HNO3 ...) | log K, dH | none | text, GitHub master | public domain | no: reaction data derived from the same tables; OBIGT is simpler |
| `thermo` 0.6.1 CRC aqueous ions; `chemicals` (ATcT 1.112) | ions only; NO3- = -111.3 (old NBS 270); old ATcT | | ATcT +/- only | pip, ~260 MB | MIT | no |
| NBS 1982 (Wagman); Armstrong 2015 | the values typed in research today | | Armstrong +/- | book; paper (PDF tables) | | no: not machine-readable downloads |
| Reaktoro (SUPCRT); pyCHNOSZ; mp-api ion data | | | | conda only; needs R; needs an API key | | no (mp-api not tested: needs the user's key) |

## 4. What the probes show

All from `probe_sources_output.txt`.

- **JANAF vs ATcT gas dfH(298), eV:** NH -0.184, HNO +0.076, NH2 -0.045, OH -0.015, NO2 +0.010, NO +0.009,
  NH3 +0.004. JANAF's radicals are dated, so radicals take ATcT enthalpy targets.
- **Aqueous dfG, OBIGT vs CODATA, eV:** NO3- -0.0012, NH4+ -0.0006, OH- -0.0008. OBIGT's NO3- (-110.905 kJ/mol)
  agrees with CODATA, and NBS 1982 (-108.74, the value research uses) is 0.022 eV off both.
- **Gas + Sander solvation vs OBIGT, eV:** NH3 +0.006, NO +0.010 (mostly the ATcT-vs-JANAF NO dfH), N2O 0.000,
  HNO3 +0.004. HNO2 is -0.033, the gas/solution inconsistency the benchmark report also flags.
- **pKa from OBIGT** (+ JANAF H2O(l)): HNO3 -1.30, HNO2 3.23, NH4+ 9.24, H2O 13.99. `data_dict` has -1.3, 3.29,
  9.24, 14.0.
- **E0 reconstructed, V vs SHE:**

  | Couple | Reconstructed | Value in use or for comparison |
  |---|---|---|
  | NO3-/NO2- | 0.821 | NBS 0.832 |
  | NO2-/NH4+ | 0.901 | |
  | NO3-/NH4+ | 0.881 | |
  | NO2-/NH3(aq) | 0.8097 | |
  | NO2-/NH3(g) | 0.791 | 0.792, the value in use |
  | NO3-/NO(g) | 0.953 | typed 0.96 |
  | HNO2/NO(g) | 1.027 | typed 0.996 |

  The NO(g) couples use ATcT-corrected JANAF.
- **NO3- with an H3O+ charge reference:** NH3(aq) + 4 H2O(l) -> NO3- + H3O+ + 4 H2(g) has dG = 6.5007 eV.
- **Burcat S° matches JANAF:** HNO and NH2 dfG agree to 0.07 kJ/mol between the two. NH3O has no S° anywhere.
- **ATcT provenance** (`probe_atct_provenance_output.txt`): contributor tables are on the species pages only. The
  experiment-vs-theory nature of each contributor is not tagged. A method-token heuristic (W1, G4, CBS, CCSD ...)
  gives a 15% "theory share" for NOH, yet its top contributors, Dixon 2006 (48.6%) and Klippenstein 2017 (25.7%),
  are ab initio papers. Their bibliography titles say so; the labels do not.

## 5. Design

### 5.1 Pinned download and cache: `src/cvtypecorr/data/sources.py` (new)

```python
REGISTRY = pooch.create(path=pooch.os_cache("cvtypecorr"), base_url="", env="CVTYPECORR_DATA_DIR",
                        registry={"atct_1.202.html": "sha256:2e99631b...", "obigt_2.3.0_inorganic_aq.csv": "sha256:d3009326..."},
                        urls={"atct_1.202.html": "https://web.archive.org/web/20260119211357id_/https://atct.anl.gov/...",
                              "obigt_2.3.0_inorganic_aq.csv": "https://raw.githubusercontent.com/jedick/CHNOSZ/v2.3.0/..."})
def fetch(name: str) -> Path: ...
```

- URLs and hashes are configuration, not data. Each entry records the live URL, version and citation in a comment.
- Download happens on first use, never at import, so `import cvtypecorr` stays offline-safe.
- Offline HPC nodes: `python -m cvtypecorr.data.sources` prefetches everything on a login node. Alternatively,
  `CVTYPECORR_DATA_DIR` points at a directory holding copies.
- A hash mismatch raises; pooch does that. The fix is a deliberate new pin in a cvtypecorr release, never a silent
  update.
- Pooch over a hand-rolled urllib + hashlib: same length of calling code, plus caching, retries and the env-var
  override, already tested. Searched: nothing in the user's repos downloads and caches data. `pooch` is not
  installed in `research` (its dependencies are).

### 5.2 Lookups: `src/cvtypecorr/data/exp.py` (new)

```python
KJ_PER_EV = const.eV * const.N_A / 1e3      # 96.4853 (research uses 96.485, 3.4 ppm)
LEVELS = ("H0K", "H298", "G298")

def get_formation(species, phase, level="G298") -> tuple[float, float | None, str]:
    """(value eV, 1-sigma eV or None, source) of one species at the given level."""
def reaction_energy(reactants, products, phases=None, level="G298") -> tuple[float, float | None]:
    """sum(nu * value), products minus reactants, eV; sigma = sqrt(sum nu^2 sigma^2)."""
def formation_reaction(name, phases=None, level="G298") -> FormationReaction:
    """Target from references NH3, H2O, H2 (CH4), plus H3O+ for ions (5.4); delta_E, delta_E_unc and level filled."""
def equilibrium_potential(reactants, products, phases=None) -> tuple[float, float | None]:   # G298 only
def pka(acid, base, phases=None) -> tuple[float, float | None]:                               # G298 only
```

Source by (phase, level). It raises, naming the species and level, when nothing fits:

| phase | H0K / H298 | G298 |
|---|---|---|
| `g` | ATcT v1.202 (95% limit / 2 -> sigma) | JANAF (no sigma) |
| `l` | (not offered) | JANAF (H2O(l) -237.141 kJ/mol) |
| `aq` | (not offered: CANDLE solvation is a free energy) | OBIGT (no sigma) |
| conventions | H+(aq) = e- = elements in reference state = 0 | H3O+(aq) := H+(aq) + H2O(l); e- at SHE = 0 |

- Species-name maps (`JANAF_TABLES` moved from `corrections_test.py`; `ATCT_NAMES` such as `NO2H -> "HONO (g,
  trans)"`, `NH2O -> "NH2O (g)"`; `OBIGT_NAMES`) are names, not values. They follow the `JANAF_TABLES` pattern
  that already exists.
- Parsers are private and `functools.cache`d:
  - ATcT: the HTML table, about 15 lines with `re` + `html` (the probe's `parse_atct`);
  - OBIGT: `csv` from the standard library, with `const.calorie` for `E_units = cal`;
  - JANAF: `janaf_formation` moved from `corrections_test.py`.

  No pandas.
- `phases` is a dict species -> phase. Defaults: charged species -> `aq`, `H2O` -> `l`. Any other species must be
  given, because the phase has to match the DFT calc (the NH3(g)-vs-solvated-NH3 issue).
- The reaction keeps it as `Reaction.phases`, None for hand-built reactions; `e-` is skipped. Phases stay out of
  species names: rxn.py cannot parse "NH3(g)", and names are the correction labels. The least-squares plan keys
  its DFT table by (name, phase) when `phases` is set. Correction labels are shared across phases unless the user
  splits them (open question 2; splitting needs a parsable label scheme, not designed here).
- One level per reaction. H0K/H298 accept only gas species. Any `aq` or `l` term forces G298, otherwise it raises.

### 5.3 Levels and DFT components (agreed with the least-squares agent)

- `Reaction.level`: a plain str, one of `"H0K"`, `"H298"`, `"G298"`, default `"G298"`. `ThermoReaction` and
  `FormationReaction` take `level=`. `RedoxReaction` and `AcidDeprotReaction` are always `"G298"`.
- DFT components per species (the least-squares API stores them as `{species: {component: eV}}`, keyed by
  (name, phase) when the reaction has `phases`):
  - `E`: electronic, including the implicit-solvation free energy of solvated calcs;
  - `ZPE`;
  - `H_thermal`: 0 -> 298.15 K vib + trans + rot, plus pV = kT for gas;
  - `TS`, which also carries the concentration and activity terms, e.g. H2O(l) from a 1 M calc gets
    TS -= kT ln 55.5.
- Levels: H0K = E + ZPE; H298 = E + ZPE + H_thermal; G298 = E + ZPE + H_thermal - TS.
- The DFT G must be at 298.15 K: the research cache is at 300 K (noted in research CLAUDE.md).

### 5.4 Ion formation through H3O+ (`rxn.py` change)

`FormationReaction` today is neutral-only: the charge check raises for ions. The change: for target charge
z != 0, seed `reactants` with `("H3O+", z)`, then let the existing element loop balance O with H2O and H with H2.
`get_cur_reactants_formula_dict` must know the composition of H3O+ (a module-level `CHARGE_REFERENCE = "H3O+"`).
This was worked through on the current algorithm:

- NO3-: `NH3 + 4 H2O -> NO3- + H3O+ + 4 H2`;
- NH4+: `NH3 + H3O+ -> NH4+ + H2O`.

The fit frame (least-squares plan) is H2 = H2O = NH3 (= CH4) = 0, with c(H3O+) fixed by the SHE couple
2 H3O+ + 2 e- -> H2 + 2 H2O (E0 = 0 by definition) at v0 = 4.66. So v0 enters every ion exactly once, through
H3O+. No HNO3 grounding is needed.

### 5.5 pKa's and potentials: derived, not stored

- `pka(acid, base)` = dG(acid + H2O -> base + H3O+) / (RT ln10) from the G298 table, with R and T from
  `scipy.constants` and `pka.T_def`. `equilibrium_potential` = -dG/|n| with electrons at SHE, built on
  `rxn.electronless_reduction_energy_to_eq_pot(dG, n, v0=0.0)`.
- They are closure checks (and inputs for users who build Redox/Acid rows), not fit rows by default. A potential or
  pKa derived from the same table as the formation rows is an exact linear combination of them. Told to the
  least-squares agent.
- `data_dict`: its importers (section 2) only import the name, and import must stay offline. So `data_dict` becomes
  a small lazy read-only mapping in `pka.py` that calls `exp.pka` on first item access. The keys are the same.
  H3O+ is the convention 0, which `AcidDeprotReaction`'s default reference pair now spells out instead of reading
  `data_dict`.
- New values: NO3H -1.30, NO2H 3.23, NH4+ 9.24, H2O 13.99. They move `get_collection`'s NO2- and OH- links,
  as intended.
- `tests/test_rigid.py::test_collection_acid` takes a literal test pKa instead (it tests the mechanism).

### 5.6 Standard states and units

- 298.15 K. Gas at 1 bar (JANAF, ATcT, OBIGT/SUPCRT gas data). Solutes in OBIGT are at a hypothetical 1 m, taken
  as 1 M (< 0.1 meV). Liquid a = 1.
- Proton convention: dfG(H+) = 0.
- The lookups apply no 1 bar <-> 1 M or water-activity shift. Those belong on the DFT side, in `TS` (5.3).
- Units: eV per formula unit via `KJ_PER_EV`; `const.calorie` for OBIGT; `const.R`, `const.k`. The research
  constants `KJ_PER_EV = 96.485` and `kb` are replaced.

### 5.7 Uncertainties (unchanged agreement with the least-squares plan)

- `Reaction(..., delta_E_unc=None)`: the 1 sigma of `delta_E`, in eV. Native-unit kwargs are
  `delta_g_unc`, `equilibrium_potential_unc` (x |electrons|) and `pKa_unc` (x kT ln10).
- Filled from ATcT (limit / 2) for H-level gas targets. JANAF and OBIGT give None, which the fit handles with its
  `sigma_missing`.
- Optional: CODATA sigmas for NO3-, NH4+, OH-, H2O(l): 0.0043, 0.0029, 0.0007, 0.0004 eV as stated limits.
- Stated sigmas understate the spread between sources (section 4: up to 0.03 eV aqueous, 0.18 eV JANAF vs ATcT).

### 5.8 Tags and theory-dominated targets

- `Reaction.tags`: a set of str, default empty. The least-squares plan filters or down-weights with no new API,
  e.g. `{n: 0.1 for n, (r, _) in corrs.rows.items() if "theory_dominated" in r.tags}`.
- ATcT gives no machine-readable experiment/theory flag. Core: the user tags.
- Optional `exp.atct_provenance(species)` returns the contributor table (%, reaction, quantity, reference) from
  the species page, so the user can judge.
- Do not ship a heuristic "theory share": the token heuristic is wrong for NOH (15% vs ~90% from theory).
- ATcT itself marks NOH, HNOH and NH3O as theory-dominated (benchmark report).

### 5.9 Targets for the research chain species

| Species | DFT calc | Level | Source | Note |
|---|---|---|---|---|
| H2, H2O, NH3 | anchors | (zero correction) | their dfG enter every target via the references: H2 0, H2O(l) JANAF, NH3(aq) OBIGT -26.706 kJ/mol | |
| H3O+ | solvated | G298 | SHE couple, E0 = 0 by definition | v0 = 4.66 cited default |
| NO3-, NO2-, NH4+, OH- | solvated | G298 | OBIGT via H3O+ formation | replaces the HNO3 grounding and the pKa/redox links |
| NO3H, NO2H | solvated | G298 | OBIGT (undissociated) | neutral formation |
| NO | `NO_gas` | H0K or H298 (ATcT) or G298 (JANAF) | | NO(aq) in OBIGT if a solvated calc is used |
| NHO, NH2O, NH2OH, NH2, NH, N | `*_gas` | H0K or H298 | ATcT | gas refs NH3(g), H2O(g), H2 at the same level |
| NOH, NHOH, NH3O | `*_gas` | H0K or H298 | ATcT | tag `theory_dominated` |
| HNO(aq), H2NO(aq), NH2OH(aq) | | none | no downloadable dfG (Armstrong is a paper; Sander has only QSPR for NH2OH) | only gas-phase targets (open question 2) |
| NO3•, NO2•, OH• (neutral radicals, wanted by the adsorbate plan for X/X- interpolation) | `*_gas` (NO2_gas exists; no NO3 or OH gas calc yet) | H0K or H298 | ATcT: NO3 74.12 +/- 0.19, NO2 34.054 +/- 0.064, OH 37.517 +/- 0.022 kJ/mol at 298 K (95%) | aqueous radicals: no downloadable source (open question 7) |

## 6. Reuse map

- **Moved:** `corrections_test.py`'s `JANAF_TABLES`, `janaf_table`, `janaf_formation`, `formation_reaction`.
- **Called as they are:**
  - `rxn.py`: `resolve_specie_set`, `remove_atomless_species`, `get_num_electrons`,
    `electronless_reduction_energy_to_eq_pot`, `reference_species`, the `FormationReaction` loop (extended in 5.4);
  - `pka.py`: `delta_g_to_pka`, `k_ev`, `T_def`.
- **Replaced:** the example's `table_value` by `reaction_energy`. Research's `KJ_PER_EV`, `DFG_AQ_KJ`, `DFH_GAS_KJ`,
  `E0_NH2O_TO_NH2OH` and the typed potentials by lookups (edit not made: research is the user's).
- The parsers are new: searched cvtypecorr, research and the listed analysis repos for ATcT/OBIGT/Henry readers,
  and found none.
- The example's `research_reference.json` will no longer match once research switches; regenerate it with
  `extract/extract_from_research.py`.

## 7. Tests (`tests/test_exp.py`)

1. Offline, always run:
   - parsers on tiny synthetic snippets in the files' formats (made-up numbers; no copied data);
   - level rules (aq + H298 raises; one level per reaction);
   - the phase-required error;
   - the H3O+ formation balance for NO3- and NH4+;
   - sigma propagation and None.
2. `@pytest.mark.network`, skipped when the cache is empty and offline. These use the real pinned files:
   - pKa(NH4+) 9.24 +/- 0.02, pKa(HNO3) -1.30, pKw 14.0 +/- 0.02;
   - E(NO2-/NH4+) 0.901, E(NO2-/NH3(aq)) 0.810 +/- 0.001 V;
   - NO3- formation 6.501 eV;
   - ATcT NH3(g) dfH(298) -45.556 +/- 0.029.

   Expected numbers live in tests, not in the package.
3. `janaf` lookups: the values `corrections_test.py` prints (NH3(g) dfG -16.367 kJ/mol, H2O(l) -237.141).
4. After the change, rerun the existing tests and the no3rr example scripts. Their research-agreement asserts are
   expected to change once research migrates.

## 8. Optional extras (not core)

1. CODATA as a third download, for sigmas on NO3-, NH4+, OH-, H2O(l) and an automatic OBIGT cross-check.
2. Sander as a gas + solvation route for neutrals that OBIGT lacks but Sander has measured, e.g. N2H4 (type V).
   Exclude Q/E/? types.
3. `exp.atct_provenance(species)` (5.8).
4. Burcat S° for G298 gas targets of NOH, NH2O, HNOH, NH2OH. Non-commercial terms, unversioned URL.
5. Full covariance (A Sigma A^T) for the fit.

## 9. Open questions for the user

1. **Gas enthalpy level:** H0K (DFT E + ZPE, the fewest model terms) or H298 (adds the thermal enthalpy)? ATcT
   gives both.
2. **Species with only gas-phase targets** (HNO, H2NO, NH2OH, NH2, NH, N, NOH, NHOH, NH3O): their corrections are
   fitted on `*_gas` calcs. Should the same correction apply to their solvated/adsorbed use, as the research chain
   assumes today (gas and aqueous errors agree to < 0.08 eV for six species)?
3. **NO:** gas enthalpy target (ATcT) or G298 (JANAF, dated by 0.009 eV)? Or a solvated calc against OBIGT NO(aq)?
4. **Pinning ATcT to a Wayback snapshot** (identical values, immutable bytes): acceptable, or pin the live page and
   accept breakage when its HTML changes?
5. **pooch** as a new dependency: OK?
6. **NH3O:** ATcT marks it theory-dominated and nothing uses its correction (no adsorbed NH3O exists). Drop it?
7. **Aqueous NO3•, NO2•, OH•** (the adsorbate plan wants them for X/X- interpolation). Their only aqueous dfG are
   in Armstrong 2015 (Pure Appl. Chem. 87, 1139). That is a PDF with no machine-readable supplement found (De
   Gruyter, OSTI). Two options:
   - a documented exception to the sourcing rule: typed with DOI and +/-, one route per species (dfG, or the
     one-electron couples, not both);
   - the gas route from ATcT, which needs new NO3_gas and OH_gas calcs and a correction shared across phases.

   If the exception were extended to HNO(aq), note the disputed value behind it (literature agent).
   E0(NO,H+/HNO) = -0.15 V (Shafirovich & Lymar 2002; Armstrong 2015) is what research uses today. A 2022 review
   (Front. Chem., doi:10.3389/fchem.2022.930657) gives +0.27 V at pH 0 from computation, 0.41 eV apart. The core
   plan avoids this: NHO takes the ATcT gas enthalpy target.

## 10. Exchanged with the other agents

- **Least-squares agent:**
  - confirmed `delta_E_unc`, the level names `H0K`/`H298`/`G298` as `rxn.level`, the components `E`/`ZPE`/
    `H_thermal`/`TS` (concentration terms inside `TS`), and `rxn.tags`;
  - asked that every ion formation row go through H3O+ (5.4);
  - their API assembles the DFT side from `Collection(..., dft=...)`;
  - agreed `Reaction.phases`, with DFT components keyed by (name, phase) and correction labels shared across
    phases unless split;
  - they asked for aqueous NO3•, NO2•, OH• from Armstrong. I answered that no downloadable source exists and that
    the user has to decide (open question 7).
- **Literature agent:**
  - v0 citation: Sundararaman & Goddard 2015, Table III;
  - no published scheme uses CODATA or ATcT for aqueous dfG;
  - NOH, HNOH and NH3O have no experimental S°;
  - the Lange's-Handbook origin of 0.792 V, which they added to their review.
