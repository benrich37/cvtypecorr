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
| 2 (ED2) | Species with only gas-phase targets (HNO, H2NO, NH2OH, NH2, NH, N, NOH, NHOH, NH3O): reuse the gas-fitted correction for solvated and adsorbed use? | Yes for adsorbate labels, and tag those species. For the same species free in solution the reuse is not validated, so flag any step that uses one (NH2OH or HNO leaving the surface, say). Measured on labels that have both targets and both calcs: the solution-fitted correction is lower than the gas-fitted one by 0.04 to 0.08 eV for NO and HNO2, and by 0.28 eV for HNO3. (was: Yes, and tag those species; the < 0.08 eV agreement it rests on does not hold for HNO3) | Shared: correction labels carry no phase | `fit/rigid.py` DFT table keyed by (name, phase); one correction label per name |
| 3 (ED3) | NO target: ATcT gas enthalpy, JANAF gas `G298`, or OBIGT NO(aq) against a solvated calc? | ATcT gas enthalpy with the `NO_gas` calc the chain already uses, at the level of question 1. Also record OBIGT NO(aq) with the solvated calc (`NO` in the research cache) at trust 0, as a standing check of question 2. The three routes give c(NO) = +0.07 eV (ATcT), +0.04 (JANAF `G298`) and 0.00 (OBIGT). Of that 0.075 eV spread, 0.04 comes from two defects of the `G298` routes: the cached TS has no electronic entropy for NO (0.034 eV), and OBIGT's NO(aq) is built on the pre-ATcT gas value (0.009 eV). (was: OBIGT NO(aq) with the solvated calc, to match the DFT phase; the gas row matches the calc in use and avoids both defects) | All three available; the caller picks | `data/exp.py` |
| 4 (ED4) | Pin ATcT to a Wayback snapshot (fixed bytes, same values) or to the live page? | Wayback only, with no fallback, as the code does. A live-page fallback cannot pass the sha256 pin: the live copy downloaded today is 4,204,752 bytes against the snapshot's 4,204,637. If Wayback is down on first use, copy the file into `CVTYPECORR_DATA_DIR`. (was: Wayback, with the live page as fallback; the fallback would fail the hash check) | Wayback snapshot only, no fallback | `data/sources.py` registry |
| 5 (ED5) | Add `pooch` as a dependency? | Yes | Added | `pyproject.toml`, `data/sources.py` |
| 6 (ED6) | Drop NH3O (theory-dominated; no step uses it)? | Yes | Kept in the name maps (costs nothing) | `data/exp.py` name maps |
| 7 (ED7, AC1) | Neutral radicals NO3, NO2, OH: a documented, typed-in exception for Armstrong 2015 aqueous dfG, or the ATcT gas route (needs new NO3(g) and OH(g) calcs)? | Gas route | No Armstrong values typed; ATcT gas lookups available; adsorbates stay single-state (anion only) until the radicals are fitted | `data/exp.py`; `Collection.get_correction` |
| 8 (LS1) | Does σ_model = 0.03 mean 0.03 V per electron on redox rows (rows are divided by n), or 0.03 eV per reaction? | V per electron | V per electron | `fit/lsq.py` `fit(sigma_model=0.03)` |
| 9 (LS2) | Drop closure couples built from the same formation free energies as the ion formation rows (they add no information)? | Yes; keep measured couples and pKa's from other sources as checks | The fit takes whatever rows the caller records; nothing in the package | usage (examples, research) |
| 10 (LS3) | Keep σ_model = 0.03 (χ²/dof = 0.012 on current data) or set it from the leave-one-out rms (≈ 0.01)? | Keep 0.03 as the default; pass a value per fit | 0.03 | `fit/lsq.py` |
| 11 (AC2) | Adsorbate charge from the cached electron counts or from DDEC6? | The adsorbate's own charge: DDEC6 summed over its atoms. Keep the electron count as a per-step v0-sensitivity column (S) and a flag, not as q. The count is the charge the whole interface takes up, slab included. On the 10-metal bias-scan set it differs from DDEC6 by 0.2 to 0.3 e on average for *NO3 and *NO2 and by up to 1.0 e, and in 6 of 24 cases it moves the opposite way with potential. DDEC6 stays between -0.29 and -0.95 for *NO3 and *NO2, so nothing is clamped, and its files already exist for 47 of the 51 FeN4-i configurations sampled. The choice matters: c(NO2) - c(NO2-) is +0.45 eV, so 0.3 e moves the *NO2 label by 0.14 eV. (was: electron counts by default, with DDEC6 as a cross-check; the count is not the adsorbate's charge. Its old note still holds: at -1 V the counts give *NO3 charges down to -2.4 on HfN4-i) | The caller passes q; the package does not choose | research (later) |
| 12 (AC3) | Outside the range of charge states: clamp or extrapolate? | Clamp (same v0 result on FeN4-i; invents no corrections) | Clamp (`np.interp`) | `Collection.get_correction` |
| 13 (AC4) | Add second charge states for single-state labels (NO- triplet from Shafirovich & Lymar; O- from Armstrong)? | Not now: O- brings in a small radical anion's solvation error; both are papers, not downloads | Single-state | usage |
| 14 (AC5) | Keep the *O and *H zero placeholders (no molecular analog)? | Keep | Kept | research (later) |

## Reviewer notes (2026-11-27)

A second, independent pass over the 14 questions. Rows 2, 3, 4 and 11 are revised; the other ten recommendations
stand. "Checked" means computed in this pass, on the research cache (300 K, vibrations and gas pV included) with the
package's own lookups and fits, in the frame H2 = H2O = NH3 = 0. Everything else is argument.

How the questions interact:
- **2, 3 and 9.** With one formation row per species from one table, the fit is square: every row is an anchor and
  leave-one-out is undefined (checked: dof 0). The only rows that can then test anything are two calcs under one
  label, a gas row and a solution row. The trust-0 NO(aq) row of question 3 is that test. The same row can be added
  for NO2H and NO3H.
- **9.** A couple rebuilt from the same table does more harm than adding no information. Its residual and
  leave-one-out error are exactly 0, dof goes from 0 to 1, and the stderr of NO3- shrinks from 0.0300 to 0.0274 eV
  (checked). The fit then reports a validation that did not happen.
- **1.** H298 and H0K corrections differ by at most 0.010 eV over 12 gas species (checked). H298 is also what the
  cache already holds: its vibrational E is ZPE plus the thermal term.
- **7.** NO2 can be fitted by the gas route now, since `NO2_gas` exists: c(NO2) = +0.81 eV, against +0.36 for NO2-
  (checked). NO3(g) and OH(g) are still to run (`mols/NO3` holds only a POSCAR).
- **3 and 7.** The cached TS has no electronic-degeneracy entropy. It is below JANAF by 11.0 J/mol/K for NO, 5.4 for
  NO2, 5.3 for NH2, 9.0 for NH and 11.5 for N, which is 0.02 to 0.04 eV at 298 K (checked). Enthalpy rows are
  unaffected. A `G298` row of a radical puts this term into the correction, and from there into the adsorbate label,
  unless the research TS adds kT ln(degeneracy). That applies to NO(aq), and to Armstrong's radicals if question 7
  goes that way.
- **11.** With DDEC6 charges, S is no longer zero by construction. It then reports each step's sensitivity to v0
  instead of cancelling it: |S| times the 0.11 eV RMS of the CANDLE calibration. DDEC6 is one population scheme
  among several. Any scheme is exact at the end states (free X is 0, free X- is -1), but not in between.
- **13.** DDEC6 puts *O between -0.5 and -1.7 on the bias-scan set (checked), so an O/O- pair would not bracket about
  half the cases. This supports "not now".

Code to change if the revisions are accepted:
- Fixed 2026-11-27 (the same-name check now compares `phases` and `level`, so the second row raises instead of replacing; rename one of them). Was: a gas row and a solution row of one species cannot both be recorded. `exp.formation_reaction` names its row
  by the species alone, and `LSQCollection.apply_correction` treats a second row with the same name and species as a
  re-recording, so the second silently replaces the first (checked). Either name formation rows by species, phase
  and level, or compare `phases` and `level` in the same-name check. Renaming the rows by hand works meanwhile.
- Nothing else in the package. In research, later: read q from the DDEC6 files, add the trust-0 rows, and put S in
  the step tables.

Flags on decided points (nothing is changed here):
- **Interpolating between X and X-.** Of the three forms of NO2, the radical is the outlier: c(NO2) = +0.81 eV,
  c(NO2H) = +0.46 in solution and +0.52 in the gas, c(NO2-) = +0.36 (checked). A chemisorbed NO2 is closed-shell at
  the adsorbate, so the neutral end state brings in open-shell error that the adsorbate may not have. The literature
  references *NO3 to closed-shell HNO3(g) + 1/2 H2 (Calle-Vallejo et al., PCCP 2013; from a search summary, full
  text not read). The acid's own fitted correction, c(XH), could serve as the neutral end state. It needs no radical
  data and no new calcs, and question 7 would fall away. It is not the "neutral version" that
  `adsorbate_corrections.md` rejects, which derives the neutral from the anion.
- **Per-electron redox rows, with targets rebuilt as formation rows.** A formation row is a redox couple written
  with H2: NO3- from NH3 is the 8-electron couple. It counts in eV (n = 1), so the same datum weighs 64 times more
  as a formation row than as a couple. Nothing changes while the system is square. It matters once both kinds of row
  constrain one species. On question 8: reading σ_model as 0.03 eV per reaction would cancel the per-electron rule
  exactly, so "V per electron" is the only answer consistent with that rule.
- **Zero for *O and *H (question 14), but not for *N.** *N carries the free quartet atom's correction, -0.35 eV
  (checked). That is the kind of analog ruled out for *O and *H. In the frame NH3 = 0, zero for *N is the matching
  choice.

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
