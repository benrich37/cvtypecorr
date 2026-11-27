# Plan: simultaneous least-squares fit of species corrections

Status: plan only. Revision 2 (2026-11-27) applies the user's answers to the first revision's open questions (section
0). Nothing in `src/`, `tests/` or the research repo has changed. Written for branch `expansion`. Companion plans:
`experimental_data.md` (targets, levels, `delta_E_unc`, `phases`), `literature_review.md` and
`adsorbate_corrections.md` (charge-weighted adsorbate labels, which build on this fit). Prototype scripts are in
`prototypes/lsq/` (section 13).

## 0. User decisions and where the plan follows them

| # | decision | in this plan |
|---|---|---|
| 1 | An equilibrium potential is a reaction with explicit electrons that carry no error (e- = 0). Its DFT error is Σc(products) − Σc(reactants), and the experimental value is exact. Each redox row's squared error is counted per electron (weight 1/n², i.e. potentials fitted in V); other rows stay in eV | row construction checked against this in section 3: it matches |
| 2 | Closure couples go into the fit. Validation is leave-one-out per reaction | LOO is a core output (section 5) |
| 3 | Uncertainty weights with σ_model = 0.03 eV by default; a target with no listed σ gets σ_exp = 0; trust weights stay available | `fit(weights=None, sigma_model=0.03)` (section 6) |
| 4 | The research `get_collection` stays as it is for now | downstream changes are described, not made (section 9) |
| 5 | v0 = 4.66 is fixed, as a cited default | `v0_SHE_CANDLE`, cited (section 4b) |
| 6 | Explicit reference species (H2, H2O, NH3, with H3O+ setting the charge frame) instead of arbitrary grounding such as HNO3 = 0. Ions get formation free-energy targets (data plan) | reference frame (section 2.3) |
| 7 | Vibrations are included. DFT energies can be given by component (E, ZPE, thermal enthalpy, TS). Each reaction carries its target's level, and the fit assembles the matching DFT side | `Collection(dft=...)` with levels `H0K`/`H298`/`G298` (section 2.1), agreed with the data agent |

## Summary

- **Collection (`fit/rigid.py`), small additions that the rigid fit also uses:**
  - an optional per-species DFT table `dft={name or (name, phase): {"E", "ZPE", "H_thermal", "TS"}}`;
  - `dft_reaction_energy(rxn)`, which assembles the DFT side at `rxn.level` (`H0K` = E+ZPE, `H298` = +H_thermal,
    `G298` = −TS);
  - the `apply_*` methods take their DFT number from that table when none is passed.

  The existing float inputs are unchanged.
- **`fit/lsq.py`:** `LSQCollection(Collection)` overrides only `apply_correction`, which records the row. The
  inherited `apply_redox_correction` and `apply_acid_correction` still do the conversions.
  `fit(weights=None, sigma_model=0.03)` then:
  - divides each redox row by its electron count;
  - weights each row by trust/(σ_exp² + σ_model²);
  - solves with one SVD;
  - writes the corrections into `corrections`;
  - returns the residuals, **leave-one-out prediction errors**, leverages, covariance, χ² and the fixed frame.
- **Frame:** H2 = H2O = NH3 (= CH4) = 0 (`rxn.reference_species`), e- = 0, v0 = 4.66. c(H3O+) is fixed exactly by
  the SHE couple, using a plain `Collection` before the fit. Moving from HNO3 = 0 to NH3 = 0 is checked to be a pure
  N-count shift (+0.0287 eV per N atom, exact to 7e-16 eV).
- **Real data (no3rr, NO2-/NH3 at 0.8094 V, closure couples in):**
  - 20 rows, 16 free species, dof 4;
  - LOO rms 10.6 mV per electron (7 predictable redox rows) and 12.7 meV (4 eV rows);
  - 9 of the 20 rows are anchors that LOO cannot test;
  - adding vibrations moves the corrections by up to about 1 eV but the residuals and LOO by ≤ 0.5 meV.
- **Identifiability:**
  - three sources of rank deficiency: element gauges, the charge/v0 gauge, and species seen only in fixed
    combinations;
  - a rank-deficient fit raises an error that names the shifts and a grounding that fixes them;
  - no regularization.

## 1. What is reused, and what was searched

| need | existing code used |
|---|---|
| fixed corrections, `v0` | `Collection.__init__` (`corrections` dict, `v0`) |
| fixed part of each row | `Collection.get_reaction_correction(rxn, zero_on_missing=True)` |
| coefficient matrix, with the same sign convention | `Collection({s: 1.0}).get_reaction_correction(rxn, zero_on_missing=True)` |
| reference value of each row | `rxn.delta_E` (all four reaction classes) |
| redox input (potential or electronless energy, `v0` sync, e- = 0) | inherited `Collection.apply_redox_correction` |
| pKa input | inherited `Collection.apply_acid_correction` |
| reference species of the frame | `rxn.reference_species` (O←H2O, H←H2, N←NH3, C←CH4) |
| charge frame | `Collection.apply_redox_correction` on the SHE couple (rigid, exact) |
| electrons left out of the DFT side | `rxn.remove_atomless_species` |
| charge and element parsing (rank report) | `rxn.get_specie_charge`, `rxn.get_specie_name`, pymatgen `Composition` |
| linear algebra | `numpy.linalg.svd`, `matrix_rank`; `scipy.linalg.null_space`, `qr(pivoting=True)` |
| target level, phases, σ_exp | data plan: `rxn.level`, `rxn.phases`, `rxn.delta_E_unc`, `rxn.tags` |

Searched in the first revision, and nothing fit:
- cvtypecorr (all branches);
- research `src/` and project scripts;
- JDFTxFreeNrg, crawfish, id_unusable, misc_useful_adsorbate_placement_tools, remotePathSync;
- pymatgen-core (it has no `entries`/`compatibility` module).

The closest is upstream pymatgen's `pymatgen.analysis.compatibility.correction_calculator.CorrectionCalculator` (the
MP2020 fit). It fits element/anion columns for solid formation energies, normalized per atom, with
`curve_fit(sigma=..., absolute_sigma=True)` and missing σ replaced by the mean σ. It cannot be reused here, and is
kept as the precedent for σ weights and covariance.

For the component split, research already has the pieces:
- `JDFTxFreeNrg.qrrho.get_qrrho_vib_enthalpies(..., sep_zpe=True)` separates the ZPE;
- `energy_caching` stores `E`/`TS` per tag (`elec`, `vib`, `trans`, `rot`).

## 2. API

### 2.1 DFT side by component (`Collection`, planned in `rigid.py`)

These names were agreed with the data agent:
- `rxn.level` ∈ {`"H0K"`, `"H298"`, `"G298"`}, default `G298`; `RedoxReaction` and `AcidDeprotReaction` are always
  `G298`.
- `rxn.phases` (`{name: "g" | "l" | "aq"}` or None) is set by the data plan's lookups.
- The DFT components per species are:
  - `E`: electronic energy, including the implicit-solvation free energy for solvated calculations;
  - `ZPE`;
  - `H_thermal`: H(298.15 K) − H(0) for vibrations, translation and rotation, plus pV = kT for gas species;
  - `TS`: the total entropy term at 298.15 K, **including** the standard-state and activity terms. For example,
    H2O(l) from a 1 M solvated calculation gets TS −= kT ln 55.5. These terms therefore apply only at `G298`.

```python
LEVELS = {"H0K": {"E": 1, "ZPE": 1},
          "H298": {"E": 1, "ZPE": 1, "H_thermal": 1},
          "G298": {"E": 1, "ZPE": 1, "H_thermal": 1, "TS": -1}}

class Collection:
    def __init__(self, corrections=None, v0=None, dft=None): ...   # dft: {name or (name, phase): {component: eV}}
    def dft_reaction_energy(self, rxn) -> float:
        # sum(nu * components at rxn.level) over products minus reactants, e- skipped (remove_atomless_species);
        # key (name, rxn.phases[name]) when rxn.phases is set, else name; KeyError names the species and missing components
    def apply_correction(self, rxn, dft_nrg=None, overwrite=None):                  # None -> self.dft_reaction_energy(rxn)
    def apply_redox_correction(self, rxn, dft_eq_pot=None, dft_electronless_reduction_energy=None, overwrite=None):
        # neither given -> electronless energy from the table; both given -> ValueError (as now)
    def apply_acid_correction(self, rxn, dft_pka=None, overwrite=None):             # None -> the dG from the table
```

- A missing component raises. An adsorbate without vibrations must not be used silently at `G298`.
- With the table, an acid row takes the DFT ΔG directly. This removes the pKa round trip and the 300/298.15 K
  rescaling that the literature review flagged.
- Labels are shared across phases unless the user names them differently (data plan, open question 2 there).
- The research mapping, described here and not made:
  - E = `E["elec"] − TS["elec"]`;
  - ZPE and H_thermal from `E["vib"]`, split with `sep_zpe`, plus `E["trans"] + E["rot"]` and kT for gases;
  - TS = `TS["vib"] + TS["trans"] + TS["rot"] − kT ln c`.

  All of these should be recomputed at 298.15 K: the cache is at 300 K, and the literature review asks for one
  temperature everywhere.

### 2.2 `LSQCollection` (`fit/lsq.py`)

The tested sketch is `prototypes/lsq/lsq_plan.py`. It is about 90 lines with the rank report. Its core:

```python
class LSQCollection(Collection):
    def apply_correction(self, rxn, dft_nrg=None, overwrite=None):
        # record (rxn, dft_nrg or self.dft_reaction_energy(rxn)) under rxn.name; same name again replaces,
        # a different reaction under the same name raises; overwrite drops that species from corrections (free)

    def fit(self, weights: dict[str, float] | None = None, sigma_model: float = 0.03) -> LSQResult:
        # free = species in the rows that are not in corrections (minus what the last fit wrote)
        A = [[Collection({s: 1.0}).get_reaction_correction(rxn, zero_on_missing=True) for s in free] for rxn in rows]
        b = [rxn.delta_E - dft - self.get_reaction_correction(rxn, zero_on_missing=True) for rxn, dft in rows]
        n = [getattr(rxn, "electrons", 0) or 1 for rxn in rows]      # signed electron count; 1 for non-redox rows
        A, b = A / n, b / n                                          # redox rows: residual = E0_corrected - E0_exp (V)
        sig_exp = [(rxn.delta_E_unc or 0.0) / abs(n_i) ...]          # decision 3: not listed -> 0
        w = trust / (sig_exp**2 + sigma_model**2)                    # trust = weights.get(name, 1); 0 drops a row
        # rank check on A[w > 0] -> ValueError with the named shifts (section 4); then one SVD of sqrt(w) A:
        c = V S^-1 U^T sqrt(w) b;  res = A c - b;  h = rowsum(U^2);  loo = res / (1 - h) (nan where h = 1)
        cov = V S^-2 V^T (absolute: sigma_model is a stated error);  chi2 = sum(w res^2);  dof = rows - free
```

```python
@dataclass
class LSQResult:
    species: list[str]; corrections: dict[str, float]
    frame: dict[str, float]        # the corrections held fixed in this fit: references, H3O+, e-, anything set by hand
    residuals: dict[str, float]    # rxn.name -> corrected minus experiment: V per electron (redox), eV otherwise
    loo: dict[str, float]          # rxn.name -> refit without the row and predict it, same units; nan for anchors
    leverage: dict[str, float]     # 1 = anchor: the row alone sets a correction
    stderr: dict[str, float]; cov: np.ndarray; chi2: float; dof: int
```

`fit()` writes into `corrections`, so the object stays a `Collection` for downstream code. A second `fit()` refits
the species the first one solved for, unless the user has since set them by hand.

### 2.3 The reference frame (decision 6)

There is no new code. The frame is two existing calls before the fit:

```python
frame = Collection({ref.name: 0.0 for ref in reference_species.values()}, v0=v0_SHE_CANDLE, dft=table)  # H2O, H2, NH3, CH4
frame.apply_redox_correction(RedoxReaction("SHE", [("H3O+", 2), ("e-", 2)], [("H2", 1), ("H2O", 2)], 0.0))  # exact c(H3O+)
corrs = LSQCollection(frame.corrections, v0=frame.v0, dft=table)
```

- The SHE couple is applied exactly, not fitted. This keeps the corrected proton equal to the computational hydrogen
  electrode at v0 = 4.66, as the rigid chain does now. In LSQ the charge frame would otherwise be set by all redox
  rows together.
- Every ion then gets its target through H3O+, e.g. `NH3 + 4 H2O -> NO3- + H3O+ + 4 H2` (data plan).
- `LSQResult.frame` records the frame with each fit.
- A reference that is used in no row (CH4 here) is harmless.

### 2.4 How existing chains feed it

The reactions and the `apply_*` calls stay the same. Two changes:
- Code that reads `corrs.corrections[species]` right after an `apply_*` call moves after `corrs.fit()`.
- The grounding line becomes the frame lines above.

| chain | change |
|---|---|
| notebook `obtaining_rigid_corrections.ipynb` | `Collection(` → `LSQCollection(`; the frame cell replaces `H2O`/`H2`/`NO3H` = 0; the prints move after the fit |
| no3rr `fit_corrections.py` (other branch) | as in `prototypes/lsq/t_frame.py`: the frame, then the CHAIN rows without `overwrite`, then the CLOSURE couples as `apply_redox_correction` rows |
| research `get_collection` | not changed now (decision 4); section 9 says what a later switch involves |
| research Patty `build_collection` | the same class swap and frame; its `fit()` helper reads corrections after the fit |

## 3. The linear system

Row i is one reaction, with raw DFT energy d_i (given, or `dft_reaction_energy(rxn)`), reference
δE_i = `rxn.delta_E`, and signed electron count n_i = `rxn.electrons` (1 for non-redox rows). With a_ij the
coefficient of free species j (products +ν, reactants −ν) and k_i = `get_reaction_correction(rxn,
zero_on_missing=True)` the fixed part:

    r_i = (d_i + k_i + Σ_j a_ij c_j − δE_i) / n_i,      minimize Σ_i w_i r_i²,   w_i = t_i / (σ_exp,i² + σ_model²)

**Check against decision 1:**
- Every term matches.
- The electrons are pinned (`e-` = 0, set by `apply_redox_correction`), so they contribute no correction and no DFT
  energy (d_i is electronless).
- The correction part k_i + Σ a_ij c_j is exactly Σ c(products) − Σ c(reactants), from `get_reaction_correction`.
- δE_i = n_i (E0 + v0) is the exact experimental electronless ΔG. Its σ is 0 unless the data list one (decision 3).
- Dividing by the signed n_i turns the residual into the corrected potential minus E0 in V:
  `electronless_reduction_energy_to_eq_pot` is (ΔG/n) − v0. The squared error is therefore counted per electron
  (weight 1/n² on the eV residual).
- Acid rows and formation rows have n = 1 and stay in eV.

Two consequences of the per-electron rule:
- σ_model applies in each row's own unit: 0.03 V per electron for a redox row (n·0.03 eV for an n-electron couple)
  and 0.03 eV otherwise. This is my reading of decisions 1 and 3 together (open question 1).
- The fit does not depend on how a redox reaction is scaled. A non-redox row written ×2 still counts 4×; write those
  per formula unit of the target.

Solver: one SVD of W^½A gives the solution, the rank, the covariance and the leverages. `lstsq` would not return V,
and `curve_fit` is nonlinear machinery that gives no rank information. The rank is checked on the unweighted A of the
rows with w > 0.

## 4. Identifiability

The fit is determined only if rank(A) equals the number of free species. The error message names each undetermined
shift. It was tested on all three kinds in `t_named.py`, `t_charge.py` and `t_v2.py`.

**(a) Element gauges.**
- Adding λ·n_X(s) to every correction changes no atom-balanced reaction, so there is one free shift per element.
- The frame removes them: H2 (H), H2O (O), NH3 (N), CH4 (C).
- The literature agent's point holds: the references must be explicit constraints, and the corrections are reported
  in that frame (`LSQResult.frame`).
- Changing the frame is a pure gauge shift. From HNO3 = 0 to NH3 = 0, every correction moves by +0.0287 eV per N
  atom (no-vibration data; `t_frame.py`, exact to 7e-16 eV). So no free-species reaction changes.
- No adsorbate step changes either, as long as every N-containing adsorbate carries an N-containing label of the same
  N count, which is true of the research labels.
- If the references are not independent, a combination survives. The message names it, e.g. `+1*N -0.333*O` when
  H2O is left out and HNO3 is grounded.

**(b) Charge gauge, v0 and the electron.**
- Charge balance gives Σ_j a_ij q_j = n_i. Three changes shift row i by the same d·n_i: c_j → c_j + q_j·d,
  v0 → v0 + d, and c(e-) → c(e-) + d. They are one degree of freedom (checked: c + 0.1·q to 3e-15, χ² unchanged).
- The frame fixes it with c(e-) = 0, v0 = 4.66 (Sundararaman & Goddard, J. Chem. Phys. 142, 064107 (2015), the
  CANDLE/PBE calibration against metal PZCs; to be cited at `v0_SHE_CANDLE` in `rxn.py`) and the exact SHE couple.
- v0 is not a fit parameter. Its column is −A·q, so fitting it is only a reparametrization of the ion corrections.
- This gauge argument covers reactions between free species only. Adsorbate steps whose label charges do not track
  the electrons drawn depend on v0 at first order (literature review, finding 2). `adsorbate_corrections.md` removes
  most of that dependence.

**(c) Species seen only in fixed combinations.** Examples: an acid/base pair linked only by its pKa, or an isomer
pair linked only by its isomerization. The message lists them with a grounding that fixes them.

**Anchors.**
- A row with leverage 1 sets a correction alone. Its residual is 0 by construction, and its LOO prediction is
  undefined.
- In the real data, 9 of 20 rows are anchors: pKa(HNO3), pKw, E(H2NO/NH2OH) and the six gas-phase links.
- The literature agent's second point: with one row per species, an additive per-species term (vibrations, the
  solute-entropy model) is absorbed exactly. Such a term shows up only in the residuals of overdetermined rows and in
  adsorbate labels. Section 8 confirms it: vibrations move the corrections by up to about 1 eV and the residuals by
  ≤ 0.5 meV.

**No regularization.** A minimum-norm or ridge solution would pick a gauge silently.

## 5. Outputs and validation

- `corrections`, `species`, `frame`.
- `residuals`: corrected minus experiment, in V per electron for redox rows and in eV otherwise.
- **`loo`** (decision 2): for each reaction, refit without it and predict it. The closed form r_i/(1 − h_i), from the
  same SVD, is exactly that refit; `t_v2.py` checks it against explicit refits to 1e-12.
  - Anchors get nan and are reported as untested.
  - A summary per unit group (rms over the predictable rows) goes with the per-reaction values.
  - LOO replaces held-out checks, since the closure couples are now in the fit.
- `leverage`: shows which rows are anchors, and how nearly the others are anchors.
- `cov`, `stderr`, `chi2`, `dof`:
  - The covariance is absolute (σ_model is a stated error), and χ²/dof shows whether σ_model fits the data. On the
    no3rr data χ²/dof = 0.012, so 0.03 is about 9× the observed scatter, and the stderr values are conservative.
  - Per-species stderr overstates prediction errors because corrections are correlated. For a reaction, use
    √(aᵀ cov a) (extra 2).

## 6. Weights

- **Default:** w_i = 1/(σ_exp,i² + σ_model²) with σ_model = 0.03, in each row's unit.
  - σ_exp,i = `rxn.delta_E_unc`/|n_i|. The data plan gives it as the 1σ of δE in eV: ATcT 95% limits halved;
    Armstrong where an exception is made; none for OBIGT or JANAF.
  - None → 0 (decision 3), so the floor alone applies.
  - With no σ listed anywhere, this is the unweighted fit: every row counts equally, per electron for redox rows.
- **Trust weights:** `fit(weights={rxn.name: t})` multiplies w_i by t. Missing names get 1; 0 drops a row; an
  unknown name or a negative value raises. Rows can be picked by the data plan's `rxn.tags`, e.g.
  `{n: 0.1 for n, (r, _) in corrs.rows.items() if "theory_dominated" in r.tags}`.
- **Redundant rows** (data agent):
  - The fit assumes independent rows.
  - A couple computed from the same dfG table as formation rows already in the fit is an exact combination of them:
    it adds no information and doubles their weight.
  - Under decision 6 this applies to the current closure couples, which are "from NBS dfG", once NO3-, NO2- and NH4+
    get NBS formation targets (open question 2).
  - Closure rows should be measured potentials and pKa's, or data from another source.

## 7. Tests (`tests/test_lsq.py`)

1. **Square = rigid.** Run the notebook chain on `Collection` and on `LSQCollection`; the corrections are equal to
   1e-12, every row is an anchor, and LOO is all nan. Also run the three `test_rigid.py` cases.
2. **Per electron.** A 2-electron couple plus an eV row: the result matches the hand solution in V per electron, and
   not the eV-scale one (c = −0.20 vs −0.05).
3. **LOO.** The closed form equals an explicit refit without each row (3 rows, 1 species, one row with trust 2).
4. **σ weights.** A row with `delta_E_unc` 0.06 gets relative weight 0.2 against σ_model 0.03 (hand-checked c); None
   gives 0.
5. **Levels.** `dft_reaction_energy` sums E+ZPE (`H0K`), +H_thermal (`H298`), −TS (`G298`). It uses (name, phase)
   keys when `rxn.phases` is set, and a missing component raises `KeyError`. The `apply_*` methods without a number
   use the table.
6. **Frame.**
   - References from `reference_species`, plus an exact SHE couple: c(H3O+) equals the rigid value, and the frame is
     reported.
   - Moving the frame from HNO3 to NH3 shifts every correction by λ·n_N and leaves the residuals unchanged.
7. **Rank errors** (parametrized): an ungrounded acid/base pair, a missing N reference (`N` in the message), and pKa
   rows only with H3O+ free (`charge` in the message).
8. **v0 gauge.** v0 + d with fixed electronless DFT energies gives c + q·d.
9. **Re-recording.** The same name replaces the row; a different reaction under the same name raises; a refit is
   idempotent; a species set by hand after a fit stays fixed; bad weights raise.
- Real data, on branch `no3rr-correction-example`: a square LSQ in the old frame reproduces
  `data/research_reference.json` to 1e-8.

## 8. Prototype results (real no3rr data, `t_frame.py`)

The setup follows decisions 1, 2, 3, 6 and 7:
- frame H2 = H2O = NH3 = 0, with c(H3O+) from the exact SHE couple;
- E0(NO2-/NH3) = 0.8094 V (NH3(aq)). The chain's 0.792 V is the NH3(g) couple (literature review, finding 1);
- the 16 chain links after the SHE couple, plus the 4 closure couples;
- per-electron redox rows, σ_model 0.03, no σ_exp.

Result: 20 rows, 16 free species, dof 4, χ²/dof 0.012. Without vibrations, the frame gives c(H3O+) = +0.2915 eV;
with vibrations, +0.0929 eV.

| species | rigid (one row per species, same frame) | LSQ − rigid |
|---|---:|---:|
| NO3-, NO3H | −0.1884, +0.0287 | −0.021 |
| NO | −0.5450 | −0.007 |
| NO2H | −0.1782 | −0.005 |
| NO2- | −0.4423 | −0.003 |
| NHO, NH2O, NH2OH, NHOH, NH3O, NOH | | ±0.001 |
| NH4+, NH3 family (NH2, NH, N), OH- | | ≤ 0.0001 |

| row | residual | LOO | leverage |
|---|---:|---:|---:|
| E(HNO2/NO) 0.996 V | +1.6 mV | **+24.3 mV** | 0.93 |
| pKa(HNO2) | +1.6 meV | +24.3 meV | 0.93 |
| NO3-/NO2- (closure) | +3.1 mV | +10.7 mV | 0.71 |
| E(NO3-/NO) 0.96 V | −4.9 mV | −8.1 mV | 0.39 |
| pKa(NH4+) | −0.1 meV | −5.8 meV | 0.98 |
| HNO,H+/H2NO (closure); NHO, NH2O formation | ±1.0 | ±3.1 | 0.67 |
| NO2-/NH3, NO2-/NH4+, NO3-/NH4+ | ≤ 0.6 mV | ≤ 1.0 mV | 0.25–0.40 |
| the 9 anchors | 0 | untested | 1.00 |

- LOO rms: 10.6 mV per electron over the 7 predictable redox rows, and 12.7 meV over the 4 predictable eV rows.
- The largest LOO error is E(HNO2/NO). Without that row, the other data predict it to 24 mV. That is within the
  0.983–1.036 V spread between sources that the benchmark report gives for this couple.
- **With vibrations** (cache `vib` on every molecule):
  - every correction absorbs its species' vibrational free energy relative to the frame: NO3- −0.21 → +0.82, NO
    −0.55 → +0.13, NH4+ +0.90 → +0.63 eV;
  - the residuals and LOO change by ≤ 0.5 meV, and the LSQ − rigid differences are the same to 0.3 meV.

  This is the literature agent's absorption point, confirmed. Vibrations matter for adsorbate steps through the labels
  (`adsorbate_corrections.md`), not for the fit.

## 9. Downstream (`get_collection` unchanged for now, decision 4)

What a later switch would involve, largest effects first:
1. **E0(NO2-/NH3) = 0.8094 V:** −0.104 eV on all 11 NH-family corrections. It is independent of LSQ, and it closes
   the NO2-/NH4+ and NO3-/NH4+ checks.
2. **Vibrations:** corrections change by up to about 1 eV, as they absorb the vibrational terms. This needs adsorbate
   vibrations first (literature review, section 5).
3. **Frame NH3 = 0 instead of HNO3 = 0:** +0.0287 eV per N atom (no vibrations). No reaction or labelled step
   changes.
4. **Closure couples in the fit:** NO3- and NO3H −0.021 eV, NO −0.007; the rest ≤ 0.005 eV.
5. **Code:**
   - the class swap and the frame lines;
   - prints after `fit()`;
   - a `dft` table built from the `CachedNrgAnl` cache with the component mapping of section 2.1;
   - charge-carrying label tuples for the steps (`adsorbate_corrections.md`).

## 10. Optional extras

1. Residuals and LOO also in pKa units for acid rows (`delta_g_to_pka`).
2. `prediction_stderr(rxn)` = √(aᵀ cov a).
3. Generalized least squares with the full experimental covariance (the data plan's per-species σ_f).
4. A robust loss (`scipy.optimize.least_squares(loss="soft_l1")`), if LOO shows outlier targets.
5. Group-additive columns A @ F (literature agent).
6. A warning when a redox row's target comes from the same table as formation rows covering all of its species,
   using the data plan's `rxn.tags` or source.
- Rejected: fitting v0 (a gauge) and regularization.

## 11. Open questions for the user

1. σ_model for redox rows: 0.03 V per electron (my reading, so an 8-electron couple tolerates 0.24 eV), or 0.03 eV
   per reaction (which would weight multi-electron couples more again)?
2. Under decision 6, the current closure couples (from NBS dfG) become exact combinations of the new NBS formation
   rows of NO3-, NO2- and NH4+. Should those couples be dropped once the formation rows exist, keeping measured
   couples and pKa's from other sources as the closure set?
3. σ_model = 0.03 gives χ²/dof = 0.012 on the current data. Keep 0.03 as a conservative default, or set it from the
   LOO rms (about 0.01)?

## 12. Exchanges with the other agents

- **Data agent:**
  - Agreed: levels `H0K`/`H298`/`G298` as `rxn.level`; components E, ZPE, H_thermal, TS, with the
    concentration/activity terms inside TS; `rxn.phases`, with the DFT table keyed by (name, phase) when it is set;
    `delta_E_unc`; `rxn.tags` for trust weights.
  - They reported:
    - H0K/H298 targets exist only for gas species;
    - aqueous targets are G298;
    - the aqueous NO3, NO2 and OH radical data (Armstrong 2015) exist only as a PDF, so the neutral counterparts
      need either a documented exception or a gas route (taken up in `adsorbate_corrections.md`).
  - I asked them to route ion formation targets through H3O+.
- **Literature agent:**
  - Their earlier results: the v0 gauge sign (+q·d, reproduced), the E0(NH3) phase error, the MP2020 and
    Urrego-Ortiz methods, and the v0 sensitivity of labelled steps.
  - The coordinator passed on their element-gauge point and their absorption point. Both are confirmed numerically
    (sections 4 and 8).
  - I sent them the charge-interpolation result of `adsorbate_corrections.md`.

## 13. Reproduction (`prototypes/lsq/`, run from that directory; real-data scripts need `NO3RR_EX`)

| script | what it checks |
|---|---|
| `lsq_plan.py` | the revision-2 sketch: `LSQCollection`, `LSQResult`, `dft_reaction_energy`, levels |
| `t_v2.py` | revision-2 unit checks: square = rigid, per electron, LOO = refit, σ weights, levels, phases |
| `t_frame.py` | section 8: frame, closure rows, LOO, with and without vibrations, HNO3 → NH3 frame shift |
| `t_ads_charge.py`, `t_ads_v0.py` | adsorbate electron-count charges and the v0 sensitivity per label scheme (`adsorbate_corrections.md`) |
| `lsq_plan_v1.py` + `t_notebook.py`, `t_small.py`, `t_no3rr.py`, `t_e0fix.py`, `t_gauge.py`, `t_charge.py`, `t_named.py` | the revision-1 sketch and the checks behind the revision-1 numbers (unweighted, eV, old frame) |
