# Open decisions for the expansion

This lists the user's open decisions from the four plans in this folder. Implementation started on 2026-11-27 with
the plans as they stood, so each row records the provisional choice the code uses until the user decides, and
where that choice lives in the code. When a decision is made, change that code, then move the row to "Decided".

The questions come from:
- [experimental_data.md](experimental_data.md) section 9 (prefix ED);
- [least_squares.md](least_squares.md) section 11 (prefix LS);
- [adsorbate_corrections.md](adsorbate_corrections.md) section 9 (prefix AC).

## Open

| # | Question | Recommendation | Provisional in code | Where |
|---|---|---|---|---|
| 1 (ED1) | Gas enthalpy targets at 0 K (`H0K`: E + ZPE) or 298 K (`H298`: adds the thermal enthalpy)? | `H298`, so every target is at 298.15 K | Both levels supported; the caller picks per reaction | `data/exp.py` lookups |
| 2 (ED2) | Species with only gas-phase targets (HNO, H2NO, NH2OH, NH2, NH, N, NOH, NHOH, NH3O): reuse the gas-fitted correction for solvated and adsorbed use? | Yes, and tag those species | Shared: correction labels carry no phase | `fit/rigid.py` DFT table keyed by (name, phase); one correction label per name |
| 3 (ED3) | NO target: ATcT gas enthalpy, JANAF gas `G298`, or OBIGT NO(aq) against a solvated calc? | OBIGT NO(aq) with the solvated calc (match the DFT phase) | All three available; the caller picks | `data/exp.py` |
| 4 (ED4) | Pin ATcT to a Wayback snapshot (fixed bytes, same values) or to the live page? | Wayback, with the live page as fallback | Wayback snapshot only, no fallback | `data/sources.py` registry |
| 5 (ED5) | Add `pooch` as a dependency? | Yes | Added | `pyproject.toml`, `data/sources.py` |
| 6 (ED6) | Drop NH3O (theory-dominated; no step uses it)? | Yes | Kept in the name maps (costs nothing) | `data/exp.py` name maps |
| 7 (ED7, AC1) | Neutral radicals NO3, NO2, OH: a documented, typed-in exception for Armstrong 2015 aqueous dfG, or the ATcT gas route (needs new NO3(g) and OH(g) calcs)? | Gas route | No Armstrong values typed; ATcT gas lookups available; adsorbates stay single-state (anion only) until the radicals are fitted | `data/exp.py`; `Collection.get_correction` |
| 8 (LS1) | Does σ_model = 0.03 mean 0.03 V per electron on redox rows (rows are divided by n), or 0.03 eV per reaction? | V per electron | V per electron | `fit/lsq.py` `fit(sigma_model=0.03)` |
| 9 (LS2) | Drop closure couples built from the same formation free energies as the ion formation rows (they add no information)? | Yes; keep measured couples and pKa's from other sources as checks | The fit takes whatever rows the caller records; nothing in the package | usage (examples, research) |
| 10 (LS3) | Keep σ_model = 0.03 (χ²/dof = 0.012 on current data) or set it from the leave-one-out rms (≈ 0.01)? | Keep 0.03 as the default; pass a value per fit | 0.03 | `fit/lsq.py` |
| 11 (AC2) | Adsorbate charge from the cached electron counts or from DDEC6? | Electron counts by default (cached; cancels the v0 artifact), with DDEC6 as a cross-check. Note: at -1 V the counts give *NO3 charges down to -2.4 (HfN4-i), so they count slab charge too | The caller passes q; the package does not choose | research (later) |
| 12 (AC3) | Outside the range of charge states: clamp or extrapolate? | Clamp (same v0 result on FeN4-i; invents no corrections) | Clamp (`np.interp`) | `Collection.get_correction` |
| 13 (AC4) | Add second charge states for single-state labels (NO- triplet from Shafirovich & Lymar; O- from Armstrong)? | Not now: O- brings in a small radical anion's solvation error; both are papers, not downloads | Single-state | usage |
| 14 (AC5) | Keep the *O and *H zero placeholders (no molecular analog)? | Keep | Kept | research (later) |

## Side effects to know about

- While `expansion` is checked out, the research env imports this code (editable install). Once `data_dict` comes
  from OBIGT (experimental_data.md 5.5), research `get_collection`'s pKa-based links (NO2-, OH-) change, and its
  first pKa lookup needs the network or a filled cache (`CVTYPECORR_DATA_DIR`). Research code itself stays
  unchanged until the expansion is finished (user, 2026-11-27).
  - Measured after the merge (2026-11-27): `get_collection()` still runs. NO2- moves from -0.426 to -0.4295 eV
    and NH3 from -0.768 to -0.7723 eV; everything downstream of NO2- in the NH chain moves by up to 4 meV.
  - The old pKa's were NO3H -1.3, NO2H 3.29, H2O 14.0 and NH4+ 9.24. The new ones are -1.303, 3.225, 13.988 and
    9.241.
  - For the same reason, the research-agreement asserts of `examples/no3rr_corrections` (branch
    `no3rr-correction-example`) will fail against this code until research migrates.
- A redox row recorded in `LSQCollection` keeps the `v0` it had when it was recorded. Set `v0` before recording.

## Decided (2026-11-27)

- Equilibrium potentials and pKa's are rebuilt from formation free energies, not quoted.
- Experimental values come from a dependency or a pinned download, never typed into the package.
- v0 = 4.66 eV, cited default (Sundararaman & Goddard, J. Chem. Phys. 142, 064107 (2015), Table III).
- Vibrations are included. DFT energies are given by component and matched to each target's level.
- No arbitrary grounding: the frame is H2 = H2O = NH3 (= CH4) = 0, with H3O+ fixed by the SHE couple.
- Redox rows are weighted per electron; the electron carries no error.
- Closure couples go into the fit; validation is leave-one-out per reaction.
- σ_model defaults to 0.03; a target with no listed uncertainty gets σ_exp = 0.
- Neutral and charged species get separate corrections; adsorbates interpolate between them by charge.
- Research code is unchanged until the expansion is finished.
