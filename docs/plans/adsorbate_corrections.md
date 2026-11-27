# Plan: charge-weighted corrections for adsorbates

Status: plan only (2026-11-27). Nothing in `src/`, `tests/` or the research repo has changed. Written for branch
`expansion`. It builds on `least_squares.md` (the species fit and its frame), `experimental_data.md` (targets) and
`literature_review.md` (finding 2: labels and v0). Prototype scripts are in `prototypes/lsq/` (section 10).

## What the user asked

- Label neutral and charged species separately, so they can carry different errors.
- Feed the total charge of each adsorbed species into its correction. When corrections exist for more than one
  charge state, the adsorbate's correction is weighted by its charge. Example: *NO3 with charge q interpolates
  between NO3 and NO3-.

## Summary

- **The rule.** For a label `X` with charge q, take every correction whose name has base name `X` ("NO3", "NO3-",
  ...) as a charge state.
  - Interpolate linearly in q between neighbouring states.
  - Clamp to the end state outside the range.
  - With one state, use it.
  - With no charge given, the label is used as written, which is today's behaviour.

  The whole rule is one `np.interp` call in a new `Collection.get_correction(label, q=None)`. `_get_reaction_correction`
  also accepts `(label, coeff, q)` tuples, so the research step code would only add q to its tuples.
- **Why linear.** It is the only rule under which the adsorbate's correction transforms like a species of charge q
  under the v0/charge gauge: c → c + q·d, for any pair of states.
- **The charge.** Use the electron-count charge q(*X) = N_val(X) − (N(*X) − N(*)), from the cached electron counts.
  With this charge, a step's first-order v0 sensitivity is exactly d·Σ_ads ν(q_used − q). That is zero for every
  adsorbate interpolated within its range.
- **FeN4-i (first order).** The mean |dG/dv0| over 37 step/bias pairs:

  | labels | mean | max |
  |---|---:|---:|
  | anion (today) | 0.32 | 1.38 |
  | all neutral | 0.39 | 1.12 |
  | charge-interpolated | 0.20 | 0.51 |

  What remains comes from labels with only one charge state (O, H, NO, NHx).
- **Neutral counterparts.** NO3, NO2 and OH get their corrections from data, as ordinary species in the LSQ fit. The
  data route needs a user decision (open question 1). Until one of the routes is done, the rule falls back to the
  single anion state, which is today's scheme.
- **No published precedent** is known for charge-weighted correction labels (literature agent). Section 3 gives the
  closest analogs.

## 1. Today's scheme and its problem

- Research labels (`no3rr_pathway_map.py`; the no3rr example's `ANION_LABELS`): *NO3 → NO3-, *NO2 → NO2-,
  *OH → OH-, every other *X → X, and *O, *H → 0.
- A step's correction is Σ c(labels) over products minus reactants, through `Collection._get_reaction_correction`.
- Problem (literature review, finding 2): at fixed U_SHE, moving v0 by d moves a step by d·(ΔN_e + Δq_labels). ΔN_e is
  the electrons drawn from the electrode; Δq_labels is the net label charge.
- Anion labels on adsorbates that are not anions break the cancellation. The literature agent refit FeN4-i at
  v0 = 4.44 and found O → OH +0.26 eV with anion labels, against +0.04 eV with neutral ones.
- The adsorbates are not integer-charged. Electron-count charges on FeN4-i (`t_ads_charge.py`), at 0 V / −1 V:

| *NO3 | *NO2 | *OH | *O | *NO | *H |
|---:|---:|---:|---:|---:|---:|
| −0.51 / −0.95 | −0.75 / −1.12 | +0.05 / −0.74 | −0.33 / −0.51 | +0.02 / −0.16 | −0.07 / −0.30 |

Neither integer label fits *NO3. *OH is neutral at 0 V and mostly anionic at −1 V. Labelling neutral and charged
species separately also suits CANDLE, whose errors differ by charge (water MAE: neutrals 0.05 eV, anions 0.15 eV;
literature review, section 3).

## 2. Corrections for the neutral counterparts (NO3, NO2, OH), from data

- **No assumed zero-error reaction.** In particular, not the "neutral version" c(X-) + c(H3O+) − c(H2O) − c(H2)/2,
  which assumes an error-free proton/electron transfer.
- Each radical becomes an ordinary free species in the fit of `least_squares.md`:
  - one target row through the frame (H2 = H2O = NH3 = 0, c(H3O+) from the SHE couple);
  - σ and LOO like any other row.
- One route per species: two targets from the same source would be redundant (`least_squares.md`, section 6).

The data agent reports what the sourcing rule allows (data from a dependency or a download, never typed in):

| route | target | data status | DFT calculations needed |
|---|---|---|---|
| (a) aqueous | Armstrong et al. 2015 (Pure Appl. Chem. 87, 1139, doi:10.1515/pac-2014-0502) dfG(aq) of NO3•, NO2•, OH•, with σ; or its one-electron couples X + e- → X- | **PDF only**: no CSV or data file found; OBIGT v2.3.0 has no aqueous NO3, NO2 or OH radicals. Needs a documented exception (values typed with DOI and ±) | solvated NO3, NO2, OH (not in the cache) |
| (b) gas | ATcT v1.202 dfH(298) at `H298` (or `H0K`), downloadable with 95% limits: NO3 74.12 ± 0.19, NO2 34.054 ± 0.064, OH 37.517 ± 0.022 kJ/mol; or JANAF at `G298` | allowed | NO3(g), OH(g) (NO2(g) exists in research), plus gas calcs of each row's partners. The correction is shared across phases, as the research gas links assume now (gas and aqueous errors agreed to < 0.08 eV for six closed-shell species; untested for radicals) |

## 3. The weighting rule

For a label with base name B (`rxn.get_specie_name`) and charge q, the states are S = {(q_k, c_k)}: all corrections
whose name parses (`rxn.get_name_and_charge`) to base B, excluding `e-`.

| case | correction | v0 behaviour (section 5) |
|---|---|---|
| q not given | `corrections[label]` as written (today) | as today |
| no state | `KeyError` (0 with `zero_on_missing`, as today) | - |
| one state | c_1 for any q (today's scheme when only NO3- exists) | residual d·(q_1 − q) |
| q_min ≤ q ≤ q_max | linear between the bracketing states | exact: c → c + q·d |
| q outside | clamped to the nearest end state | residual d·(q_end − q) |

- **Linear in q.** If c_k → c_k + q_k·d for every state, then any linear interpolation or extrapolation between two
  states moves by q·d. Other rules (step, nearest state, nonlinear) do not.
- **Clamped, not extrapolated.** The correction is an empirical error measured only at the states that have data.
  Extrapolation keeps the v0 covariance but is unbounded: ZrN4-i *NO3 at −1 V (q = −2.44) would get
  c(NO3) + 2.44·[c(NO3-) − c(NO3)]. Clamped and out-of-range cases are flagged (section 6). Open question 3.
- **Analogs** (literature agent):
  - MP2020 assigns anion corrections discretely by oxidation state ("a specie is classified as an anion if its
    estimated oxidation state is negative"; Sci. Rep. 11, 15496 (2021)); this rule is its continuous version.
  - Chan & Nørskov, J. Phys. Chem. Lett. 6, 2663 (2015) interpolate energies linearly in transferred charge between
    charge states (abstract only).
  - Partial charge transfer (electrosorption valency) is the physical basis for a fractional adsorbate charge
    (Schmickler & Guidelli; from memory, citation not checked).

## 4. Where the charges come from

cvtypecorr takes q as a number from the user, per adsorbate state: per surface, potential and configuration, the one
the step uses. Two sources in the user's code:

1. **Electron-count charge (recommended default).** q(*X) = N_val(X) − (N(*X) − N(*)), with N(*) the clean slab at
   the same potential. N_val(X) is the electron count of neutral X with the same pseudopotentials (GBRV: N 5, O 6,
   H 1).
   - Every cached calc has N (`cache_entry["N"]`), so this needs no new calculations.
   - It is the charge that makes step energies consistent under v0 (section 5).
   - It counts every electron the cell draws on adsorption, including any taken up by the slab when the adsorbate
     changes the interface, not only those on the adsorbate.
   - *NO3 across the 29 MN4-i surfaces spans −1.00 to +0.20 at 0 V and −2.44 to −0.01 at −1 V. At −1 V, 13 surfaces
     are outside [−1, 0]: most by ≤ 0.12 e, but Ti, Zr, Hf and Nb by 0.8–1.4. Those are the structures the no3rr
     README already flags for checking.
   - The literature agent's `prototypes/literature_checks/electrons_drawn.py` computes the per-step ΔN_e from the
     same counts.
2. **DDEC6 charges summed over the adsorbate's atoms.** Research `NO3_ads_gen/anl/bias_scan_bonding/no3_bias_bonding.py`
   has `ddec6(calc_dir)`, which reads `DDEC6_even_tempered_net_atomic_charges.xyz`, sums the charges over atom groups,
   and checks that they add up to the cell charge.
   - This is the adsorbate's own, localized charge.
   - It needs a DDEC6 run per configuration.
   - It leaves a v0 sensitivity of d·Σ_ads ν (q_DDEC6 − q_ec).
   - Use it as a cross-check on the electron count, or as the charge if the user prefers localized charges (open
     question 2).

## 5. How this changes the v0 dependence of step energies

At fixed U_SHE, v0 → v0 + d shifts three terms of a step:
- the electrode term, by ΔN_e·d;
- each free species' correction, by q_k·d (the gauge, `least_squares.md`, section 4b);
- each adsorbate's label, by q_used·d.

Atom balance and the electron-count definition give ΔN_e = −Σ ν q over all species, with q = q_ec for adsorbates.
The first-order sensitivity is therefore

    dG(v0 + d) − dG(v0) = d · S,    S = Σ_adsorbates ν (q_used − q_ec).

- An adsorbate interpolated within its range contributes 0.
- Clamped and single-state labels contribute their charge mismatch.

FeN4-i, all 19 steps at 0 and −1 V (`t_ads_v0.py`; first order, without the slab-curvature term that the literature
agent's `v0_steps.py` includes). S in eV per eV of v0:

| step | bias | ΔN_e | anion (today) | all neutral | interpolated, clamped |
|---|---|---:|---:|---:|---:|
| * + NO3- → *NO3 | 0 V | −0.49 | −0.49 | +0.51 | 0.00 |
| * + NO3- → *NO3 | −1 V | −0.05 | −0.05 | +0.95 | 0.00 |
| * + NO2- → *NO2 | −1 V | +0.12 | +0.12 | +1.12 | +0.12 (clamped, q = −1.12) |
| *O + H3O+ → *OH + H2O | 0 V | +0.62 | −1.38 | −0.38 | −0.38 (*O single state) |
| *O + H3O+ → *OH + H2O | −1 V | +1.22 | −0.78 | +0.22 | −0.51 |
| *OH + H3O+ → * + 2 H2O | −1 V | +0.26 | +0.26 | −0.74 | 0.00 |
| *NO3 → *O + NO2- | 0 V | +0.82 | +0.82 | −0.18 | +0.33 |
| *NO2 + H3O+ → *NO2H + H2O | 0 V | +0.45 | +0.45 | −0.55 | +0.20 |
| *NO + H3O+ → *NHO + H2O | 0 V | +1.01 | +0.01 | +0.01 | +0.01 (single states) |
| **mean \|S\| (37 step/bias pairs)** | | | **0.32** | **0.39** | **0.20** |
| **max \|S\|** | | | **1.38** | **1.12** | **0.51** |

Clamping and extrapolation give the same mean (0.20). They differ only where q falls outside [−1, 0].

- **What remains** comes from single-state labels with nonzero electron-count charge: *O (−0.33 / −0.51), *H, and
  *NO, *NHx (small).
- Removing it would need a second charge state for those labels (extra 1). Candidates (literature agent):
  - NO-: E0(NO/³NO-) = −0.81 V and pKa(¹HNO/³NO-) = 11.4 (Shafirovich & Lymar, PNAS 99, 7340 (2002); abstract and
    secondary sources). Caveat: ³NO- is a triplet, while HNO is a singlet.
  - O-: from Armstrong 2015, E0(OH/OH-) = 1.90 V and pKa(OH/O-) = 11.9. These are from memory, and the source is the
    same PDF as route (a).
  - An O- end point would bring in the solvation error of a small radical anion, the concern that motivated this plan.
- **Consistency, not accuracy.** v0 invariance is a consistency property. Whether charge-weighted corrections are
  more accurate cannot be tested without experimental adsorption data, which this project does not have.

## 6. cvtypecorr API (on `Collection`, in `rigid.py`)

Tested sketch: `prototypes/lsq/t_ads_api.py`.

```python
def charge_states(self, label: str) -> list[tuple[float, float]]:
    """(charge, correction) of every correction with the same base name as label, e- excluded, sorted by charge."""
    base = get_specie_name(label)
    return sorted((get_specie_charge(s), c) for s, c in self.corrections.items() if s != "e-" and get_specie_name(s) == base)

def get_correction(self, label: str, q: float | None = None) -> float:
    """corrections[label] if q is None; else linear in q between the charge states, clamped at the ends."""
    if q is None:
        return self.corrections[label]
    states = self.charge_states(label)
    if not states:
        raise KeyError(f"no correction for any charge state of {get_specie_name(label)}")
    return float(np.interp(q, *zip(*states)))   # np.interp clamps outside the range and returns a lone state as is

def _get_reaction_correction(self, reactants, products, zero_on_missing):
    # unchanged except: `for specie, coef, *q in collection:` and `self.get_correction(specie, *q)`,
    # so (label, coeff) and (label, coeff, q) tuples both work; KeyError -> 0 when zero_on_missing, as now
```

- Everything existing is unchanged. Two-element tuples, `get_reaction_correction(rxn)` and the fits are untouched.
  `Reaction` objects carry no adsorbate charges, and adsorbate steps are not `Reaction`s (they are not
  charge-balanced in the labels).
- Flags: the caller compares q with `charge_states(label)`: a single state, or q outside [q_min, q_max]. Research
  would put these in its step tables' `flags` column, as it does for unfinished minima.
- The fit does not change. Adsorbates are not fitted; the rule is applied to the fitted species corrections.

## 7. What research would feed it later (not now: `get_collection` and the step code stay as they are)

1. Labels: `ANION_LABELS` (*NO3 → NO3-) goes away. Every adsorbate label becomes its base name plus a charge, e.g.
   `("NO3", 1, q)`. That includes *NO, *NHO, ... and *O and *H, which are single-state today.
2. Charges: q_ec per lowest configuration at the step's bias, from `cache_entry["N"]` of the adsorbate and the clean
   slab plus the neutral valence count, as in `t_ads_charge.py`.
3. Step tuples: the `rct_tuples`/`pdt_tuples` passed to `cna.corrs._get_reaction_correction` (in
   `no3_pathway_sim_tools.py`) gain q for adsorbate labels.
4. Species corrections: the neutral radicals in the fit (route a or b), with their calculations.
5. With vibrations included (`least_squares.md`, decision 7): the labels then carry vibrational free-energy
   differences. The adsorbates' own ZPE/TS must be computed first (literature review, section 5), or steps lose the
   ZPE the labels now hold.

## 8. Tests (`tests/test_rigid.py` additions)

1. `get_correction`:
   - q None gives `corrections[label]`;
   - two states: q = −0.5 gives the midpoint;
   - q beyond either end clamps;
   - a single state returns its value for any q;
   - no state raises `KeyError`, and `e-` never counts as a state.
2. Gauge covariance: shifting every correction by q_k·d moves `get_correction(label, q)` by q·d in range, and by
   q_end·d when clamped.
3. `_get_reaction_correction`: mixed 2- and 3-tuples equal the hand sum; 2-tuple calls give the same result as
   before.
4. A synthetic step with electron-count charges has S = 0 when every adsorbate is in range.

## 9. Open questions for the user

1. Neutral radicals: route (a), with a documented exception for Armstrong's aqueous dfG (typed with DOI and ±) plus
   solvated radical calcs? Or route (b), ATcT gas H298 with labels shared across phases plus new NO3(g) and OH(g)
   calcs?
2. Charge: electron count (default; exact v0 consistency, no new calcs) or DDEC6 (localized, needs DDEC6 runs)?
3. Outside the range: clamp (default) or extrapolate (keeps v0 invariance, unbounded)?
4. Second charge states for the single-state labels (NO- from Shafirovich & Lymar, O- from Armstrong), or leave them
   single-state?
5. *O and *H: keep the 0 placeholders (they have no molecular analog)?

## 10. Exchanges and reproduction

- **Data agent:**
  - Under the sourcing rule, the aqueous radicals are not available: Armstrong exists only as a PDF, and OBIGT has no
    radicals.
  - The gas route is: ATcT values with σ, plus new gas calcs.
  - Both are in section 2.
- **Literature agent:**
  - No precedent for charge-weighted labels is known.
  - Analogs: MP2020's oxidation-state classes and Chan & Nørskov's charge interpolation.
  - Candidate second charge states: NO- (Shafirovich & Lymar) and O- (Armstrong).
  - Caveat: the HNO potential is disputed. A 2022 review (doi:10.3389/fchem.2022.930657) gives E0(NO/HNO) = +0.27 V
    at pH 0, which would move c(NHO) by about 0.41 eV; they flagged it to the data agent.
  - Their finding 2 is the basis of section 1.
- **Scripts** (`prototypes/lsq/`; run from that directory with `NO3RR_EX` set, see `../README.md`):
  - `t_ads_charge.py`: the electron-count charges (section 4);
  - `t_ads_v0.py`: the S table (section 5);
  - `t_ads_api.py`: the API sketch and its checks (section 6).
