# Literature review: ad hoc species corrections, and how cvtypecorr compares

2026-11-27. Research and recommendations only; nothing in `src/` was changed. Companion plans:
`experimental_data.md` (data sources) and `least_squares.md` (simultaneous fitting). Updated the same day with the
user's decisions (section 7) and a diagnosis of the cached vibrational terms (section 5). Check scripts are in
`prototypes/literature_checks/` (section 9).

How each claim was checked:
- **[F]** read in the full text or in the source code;
- **[A]** abstract or search snippet only;
- **[M]** from memory, not checked;
- **[C]** computed here on the `no3rr-correction-example` data, or read from the calculation outputs.

## 1. Summary

The core of cvtypecorr is correct. The signs, the electronless redox energies, the pKa conversion and the rigid
solve all check out (section 4a). The problems are in what is fed to it and in how the corrections are carried to
adsorbates. cvtypecorr has no notion of phase, standard state or thermochemical level, so it cannot catch these.
Most consequential first:

1. **A standard-state error in the NH3 link (downstream data, [C]).**
   - The NO2-/NH3 couple, 0.792 V, is the couple for **NH3(g)**: NBS dfG gives 0.7920 V for NH3(g) and 0.8094 V
     for NH3(aq). The chain's DFT NH3, however, is the solvated calculation (`mols/NH3`).
   - Using 0.8094 V shifts all 11 corrections of the NH family by **-0.104 eV**. It also closes the two failing
     closure checks: NO2-/NH4+ goes from -17 to +1 mV and NO3-/NH4+ from -10 to +3 mV.
   - 0.8094 V is my value, computed from NBS dfG; it is not in the elsa.202100142 paper. The data agent found
     that the paper's authors computed 0.792 V from Lange's Handbook dfG for NH3(g), which confirms this finding.
   - **User decision:** equilibrium potentials will be rebuilt from reliable formation and solvation free energies
     rather than quoted from the literature. The user believes that paper's potentials are computed values.
2. **Anion labels on adsorbates make step energies depend on v0 ([C], my derivation).**
   - For free species, v0 is a pure gauge: refitting with v0 + d moves every correction by q·d, and no reaction
     among free species changes.
   - For a step on the electrode the first-order shift is d·(dN_e + dq_labels). dN_e is the number of electrons
     drawn from the electrode; dq_labels is the net charge of the correction labels (products minus reactants).
   - *NO3, *NO2 and *OH carry anion labels. On FeN4-i, moving v0 from 4.66 to 4.44 therefore shifts O -> OH by
     +0.26 eV, against +0.04 eV with a charge-neutral label.
   - The literature carries gas-phase bond and group errors over to adsorbates, not the solvation errors of free
     ions.
3. **Include vibrations on both sides and fit to free-energy targets (user decision; diagnosis in section 5).**
   - The cached vibrational terms of the free molecules are sound. The 1.1 eV "NH4+ swing" is not a data problem:
     it is the zero-point energy that the vibration-free corrections had been holding, measured against the
     grounded references.
   - In the rigid fit, adding vibrations to the molecules leaves every free-species reaction unchanged (closure
     couples move by < 0.1 mV). It changes only adsorbate steps.
   - Adsorbates have no vibrational terms in the cache. So a vibrations-included fit cannot be trusted until they
     do: with molecules only, steps would lose the ZPE that the labels now carry.
4. **The HNO3 = 0 grounding was an arbitrary choice for the rigid fits (user).**
   - With exactly one reaction per species, the grounding sets only the reference frame of the corrections. It
     shifts each correction by per-element amounts and leaves reaction energies alone.
   - The frame still matters in three places: how big the corrections look, cross-scheme comparisons, and
     adsorbates labelled 0. With vibrations included, grounding HNO3 puts the N reference at -0.34 eV, which is
     why the N species moved most (section 5).
   - The literature takes H2 as error-free and H2O and NH3 as well described (Urrego-Ortiz 2022 [F]). NO3- can come
     straight from NBS dfG once `FormationReaction` gets a charge reference (section 6, item 3).

## 2. What cvtypecorr does

- Corrections are per species, additive, and fitted rigidly: each reaction fixes one unknown species from
  `dE_DFT + sum c = dE_exp`, using the corrections already known.
- Downstream, H2, H2O and HNO3 are grounded at 0, and *O and *H carry 0.
- `RedoxReaction` uses electronless energies `delta_E = -|n|(E0 + v0)` with `v0 = 4.66` (CANDLE) and the e-
  correction pinned at 0.
- `AcidDeprotReaction` uses `HA + H2O -> A- + H3O+` with pKa(H3O+) = 0, so dG = 2.303 kT (pKa - 0).
- `FormationReaction` builds reactants from H2O/H2/NH3/CH4.
- The research chain (`no3_ads_gen/corrections.py`, mirrored in `examples/no3rr_corrections`) fits these in order:
  H3O+ (SHE couple), then NO3- (pKa), NO, NO2H, NO2-, OH-, NH3, NH4+, then the NHxOy extension (aqueous dfG,
  E0(H2NO/NH2OH), gas-phase ATcT dH).
- Adsorbates inherit labels: *NO3 -> NO3-, *NO2 -> NO2-, *OH -> OH-, every other *X -> X, and *O, *H -> 0.
- Molecules' free energies come from the research cache (`energy_caching.collect_molecule_data`, built on
  JDFTxFreeNrg):
  - `elec` (JDFTx);
  - `vib`: quasi-RRHO from the projected Hessian (`vib-rrho` is plain harmonic);
  - `trans`/`rot`: for solvated species, the free-volume solvation-entropy model in `JDFTxFreeNrg.solv_entropy`;
    for gas species, ideal gas at 1 atm.
  - The pathway analysis uses `elec`, `trans` and `rot`, with no `vib`.

## 3. Published schemes

| scheme | corrected unit | reference / grounding | data, thermo level | fit, weights | validation | check |
|---|---|---|---|---|---|---|
| CHE, Norskov et al., J. Phys. Chem. B 108, 17886 (2004), doi:10.1021/jp047349j | none (proton/electron reference) | H+ + e- = 1/2 H2 at 0 V_RHE | ZPE - TS added to adsorbates and molecules | - | - | [M] |
| Granda-Marulanda et al., ACS Catal. 10, 6900 (2020), doi:10.1021/acscatal.0c01075 | gas-phase molecules and bonds/groups, 27 C-cycle gases | errors found from formation energies | PBE, PW91, RPBE, BEEF-vdW | **sequential**, applied so mean and max error fall | MAE/MaxAE on the fit set; CO2RR onset potentials on Au/Ag/Cu | [A] |
| Urrego-Ortiz, Builes, Calle-Vallejo, ChemCatChem 13, 2508 (2021), doi:10.1002/cctc.202100125 | functional groups, 106 C/N gases | - | dfH | group additivity | MAE 0.32-0.75 -> ~0.05 eV | [A] |
| Urrego-Ortiz, Builes, Calle-Vallejo, ACS Catal. 12, 4784 (2022), doi:10.1021/acscatal.1c05333 | O-count-dependent error per family (N2Ox, NOx, HNOx); N2 via NH3 synthesis; O2 via H2O | "eps_H2 ~ 0"; "NH3 is generally well described" | NIST WebBook and CRC; calculated and experimental ZPEs "nearly identical", so the errors are in total energies | linear fit per family (~-0.45 eV/O) | in-sample; transfer to adsorbates is assumed ("errors of the active sites with and without adsorbates are similar") | [F] |
| Urrego-Ortiz, Builes, Calle-Vallejo, Ind. Eng. Chem. Res. 61, 13375 (2022), doi:10.1021/acs.iecr.2c02111 | bonds (N-O, N=O, N-N, O-H) and backbones (NOH, ONO, NNO), 13 N compounds | elements; H2 error-free | dfG = dE + dZPE - T dS at 298.15 K, no Cp; NIST/CRC | sequential vs **multiobjective min(MAE, MaxAE)** with 4 parameters (not least squares) | MAE/MAX in eV: raw 0.83/1.98, sequential 0.07/0.19 (0.06/0.13 amended), automated 0.11/0.26 and 0.05/0.08; in-sample only; decompositions not unique (trans-HNO2 residual 0.35 vs 0.00 eV by representation), so they recommend an ensemble over representations | [F] |
| Christensen, Hansen, Vegge, Catal. Sci. Technol. 5, 4946 (2015), doi:10.1039/C5CY01332A | bonds (C=O) found from how reaction energies vary across functionals (BEEF ensemble) | - | - | regression over the functional ensemble, then a fit to experiment | the C=O error, not the OCO backbone, dominates CO2RR | [A] |
| Wang, Maxisch, Ceder, PRB 73, 195107 (2006), doi:10.1103/PhysRevB.73.195107 | O2 binding (one shift, 1.36 eV/O2 as later used by MP) | elements | oxide dfH | one constant fitted to non-transition-metal oxides | plot of oxidation energies | [A] |
| FERE, Stevanovic et al., PRB 85, 115104 (2012), doi:10.1103/PhysRevB.85.115104 | one reference energy per element (~50 elements) | elements | 252 binary dfH | simultaneous fit | tested on ternaries | [A] |
| MP2020, Wang, Kingsbury et al., Sci. Rep. 11, 15496 (2021), doi:10.1038/s41598-021-94550-5 | per element (anions; oxide/peroxide/superoxide by O-O length) plus U corrections | elements | 222 solid dfH: Kubaschewski, NIST-JANAF, Kim et al.; >10 % relative uncertainty excluded | **all at once**, residuals divided by the experimental sigma (missing sigma -> mean); "previous schemes fit corrections for each specie separately" | parameter std reported as each correction's uncertainty; in-sample MAE 51 meV/atom; no CV | [F] |
| Persson et al., PRB 85, 235438 (2012), doi:10.1103/PhysRevB.85.235438; pymatgen `MaterialsProjectAqueousCompatibility`, mp_api `get_ion_entries` | aqueous ion energy = exp dfG(ion) + [DFT - exp] dfG of a reference solid | H2 energy adjusted so dfG(H2O) = -2.458 eV, O2 kept | experimental ion dfG (now MPContribs "Aqueous Ion Reference Data"), Pourbaix's Atlas as second source | one reference solid per ion: an exact one-unknown solve, like cvtypecorr's rigid step | - | [F] code, [A] paper |
| CANDLE, Sundararaman & Goddard, J. Chem. Phys. 142, 064107 (2015), doi:10.1063/1.4907731 | (solvation model) | mu_SHE = -4.66 eV, from metal PZCs with PBE; RMS 0.11 eV; "estimates range from 4.4 to 4.9 eV" | water MAE (kcal/mol): neutrals 1.27, cations 2.62, anions 3.46 (0.05/0.11/0.15 eV); ion set = the SCCS fitting set | - | - | [F] (ar5iv) |
| Absolute SHE: IUPAC 4.44 +/- 0.02 V (Trasatti 1986) vs 4.28 V (Kelly, Cramer, Truhlar, J. Phys. Chem. B 110, 16066 (2006), doi:10.1021/jp063552y; Isse & Gennaro, J. Phys. Chem. B 114, 7894 (2010), doi:10.1021/jp100402x) | - | 4.44 includes the water surface potential (Volta), 4.28 does not (Galvani); 4.28 matches the proton solvation free energy -265.9 kcal/mol used by continuum ion data sets | - | - | - | [A] (PCCP 23, 11727 (2021) snippet) |
| pKa in continuum solvent: Ho & Coote, Theor. Chem. Acc. 125, 3 (2010), doi:10.1007/s00214-009-0667-0; Klamt et al., J. Phys. Chem. A 107, 9380 (2003), doi:10.1021/jp034688o | - | proton exchange against a reference acid (MAD < 2 pKa) beats the direct method | - | Klamt: experimental pKa vs COSMO-RS dG has **58 %** of the ideal slope, so an affine calibration is used | 55 to 65 acids | [A] |
| pKa of water and H3O+: Silverstein & Heller, J. Chem. Educ. 94, 690 (2017), doi:10.1021/acs.jchemed.6b00623 | - | pKa(H3O+) = 0 and pKa(H2O) = 14 (a(H2O) = 1) are the thermodynamically correct values; -1.74 and 15.74 are not | - | - | - | [A] |
| Solution-phase entropy: Garza, J. Chem. Theory Comput. 15, 3204 (2019), arXiv:1901.11128 | - | free-volume (cavity) model of solute trans/rot entropy; argues that gas-phase formulas overstate entropy changes in reactions that change molecularity | - | - | - | [A] |
| Continuum models at electrodes: Gauthier et al., ACS Catal. 9, 920 (2019), doi:10.1021/acscatal.8b02793 | - | limits of PCM/Poisson-Boltzmann for charged interfaces | - | - | - | [A] |

The 2024 review by Urrego-Ortiz, Builes, Illas and Calle-Vallejo (EES Catal., doi:10.1039/D3EY00126A) could not
be fetched (403). Peterson et al. 2010 (doi:10.1039/C0EE00071J), the origin of the CO2/H2 gas corrections in CHE
work, was checked only for its metadata.

Common threads:
- Corrections are applied to **gas-phase** (functional) errors, expressed per bond or group or per element.
- The references are H2 (error-free), with O2 corrected via H2O and N2 via NH3.
- Both sides of the comparison are Gibbs energies or both are enthalpies, and the DFT side includes ZPE.
- When there are many data, all corrections are fitted at once (MP2020, FERE, Urrego-Ortiz's automated schemes).
- Validation is almost always in-sample.
- Ions are handled one of two ways: experimental energies tied to a computed reference (Persson), or isodesmic
  proton exchange (Ho & Coote), sometimes with an affine calibration (Klamt). None of these schemes carries ion
  corrections over to adsorbates.

## 4. Point-by-point comparison

**a. Sign conventions: agrees ([C], by reading the code).**
- `apply_correction` solves `dft + sum_p c - sum_r c = exp` correctly for an unknown on either side.
- The electronless energy of a reduction is -|n|(E0 + v0), consistent with mu_e = -(U + v0).
- pKa conversion: dG = 2.303 kT pKa.
- The redox and acid examples in the notebook give the expected signs.
- Two minor edge cases: a reaction with no unknown species raises `IndexError` rather than a clear error, and a
  species listed twice counts as two unknowns.

**b. Free energy vs enthalpy (ZPE, thermal, entropy): differs from practice; the user has decided to include
vibrations.**
- Today the aqueous links compare DFT E - TS (elec + trans + rot) with experimental dG, and the gas links compare
  DFT E + pV with ATcT dfH(298 K). Neither side includes ZPE or vibrational terms.
- Common practice puts ZPE on both sides: ATcT dfH(0 K) against E + ZPE, or dG(298) against E + ZPE - TS + ∫Cp.
- Section 5 shows what including vibrations does and what it needs.

**c. Standard states: mostly agrees, with one error (finding 1) and one open modelling question (section 5).**
- Gas species are ideal gas at 1 atm in the cache ([C]; 1 atm vs 1 bar is 0.3 meV). pKa(H3O+) = 0 together with
  pKw = 14 and H2O at 55.5 M in the fit is the thermodynamic convention (Silverstein & Heller).
- The water-activity choice is largely absorbed by c(H3O+). Every H3O+ in the chain pairs with an H2O, so moving
  G(H2O) by kT ln 55.5 moves c(H3O+) by the same amount and leaves the NO3- and NO2- corrections unchanged.
- The error: the NH3 couple is for NH3(g) but is used with NH3(aq) (-0.104 eV on 11 species, [C]).
- The modelling question: solutes are not ideal at 1 M. Their trans/rot terms come from a free-volume model that
  makes each solute 0.083-0.093 eV less stable than ideal gas at 1 M (section 5).

**d. Absolute SHE (4.44 vs CANDLE 4.66): the repo's choice is reasonable, but it is not harmless downstream.**
- 4.66 eV is the published CANDLE/PBE calibration against metal PZCs (RMS 0.11 eV), the right choice for JDFTx
  slabs.
- For free species it is a pure gauge ([C]: c -> c + q·d exactly; neutrals unchanged).
- It matters at first order wherever the adsorbate labels' charge does not track the electrons drawn (finding 2,
  table below).
- Hypothesis [M]: CANDLE was fit to the SCCS ion set. Continuum ion sets usually follow the -265.9 kcal/mol proton
  convention, which goes with an absolute SHE of about 4.28 V rather than 4.66. That would explain why c(H3O+) =
  +0.29 eV (DFT puts the SHE at 4.37 V): the ion corrections would then be largely a potential-scale offset of
  q × ~0.3 eV, not chemistry.

FeN4-i, 0 V_SHE, refit at v0 = 4.44 vs 4.66 ([C]). Slab G is interpolated linearly between the cached 0 and -1 V
calculations, so these shifts also contain about +/-0.05-0.1 eV of curvature and configuration switching. The
label part is exactly 0.22 eV per unit of label charge.

| step | dN_e at 0 V (cache) | shift, anion labels | shift, neutral labels |
|---|---:|---:|---:|
| * + NO3- -> *NO3 | -0.49 | +0.044 | -0.176 |
| *O + H3O+ -> *OH + H2O | +0.62 | +0.261 | +0.041 |
| *OH + H3O+ -> * + 2 H2O | +1.05 | -0.150 | +0.070 |
| *NO2 + H3O+ -> *NO2H + H2O | +0.45 | -0.085 | +0.135 |

What the electron counts show:
- *OH behaves as nearly neutral relative to *O (0.6 to 1.2 e drawn), so the OH- label is the worse choice.
- *NO3 on FeN4-i holds about half an electron, so neither integer label fits it.

**e. Per species vs per bond/group vs per element: differs; matters for extension, not for the current fit.**
- Per-species corrections reproduce every fitted datum exactly. But they average no noise, give no correction to a
  new species, and leave adsorbates with no molecular analog at 0 (*O, *H).
- The Calle-Vallejo group (bonds and backbones) and Christensen (C=O) use group-additive bases. MP2020 and FERE use
  per-element bases.

**f. Formation vs reaction energies; reference species: mostly agrees.**
- O <- H2O, H <- H2, N <- NH3 match Calle-Vallejo practice: H2 error-free, O2 via H2O, N2 via NH3 synthesis, "NH3
  well described" [F]. MP's aqueous scheme anchors O and H to water in a similar way [F].
- C <- CH4 I could not check against a paper.
- The downstream chain fits reaction energies, the quantities the corrections are later used in.
- Differences: HNO3 is grounded (finding 4), and `FormationReaction` cannot take an ion, so NBS ion dfG cannot be
  used directly.

**g. Sequential vs simultaneous; weights; uncertainties: differs from current best practice.**
- Sequential, unweighted fitting with no uncertainties is what Granda-Marulanda and Urrego-Ortiz call
  "sequential/chemically intuitive" and still use.
- MP2020 replaced its separate fits with one fit weighted by sigma, with parameter uncertainties.
- For cvtypecorr this matters once a species is over-determined. Errors build up along the chain, as the NH3 case
  shows. See `least_squares.md`.

**h. Validation: the repo does better than most of the literature.**
- The closure checks are true held-out tests. MP2020 and Urrego-Ortiz report in-sample errors only.
- Missing: leave-one-out once rows outnumber unknowns, and a statement that the corrections hold only for one
  functional, solvation model, pseudopotential set and build (Granda-Marulanda fit each functional separately [A]).

## 5. Diagnosis: can the cached vibrational terms be trusted? (read-only, [C])

Sources:
- The vibrational terms are `cache_entry["E"/"TS"]["vib"]` in the example's `data/molecules.json`, copied verbatim
  from the research cache `NO3_ads_gen/anl/mnc/data.json`.
- `energy_caching.collect_molecule_data_vib` builds them with `JDFTxFreeNrg.qrrho` from
  `get_freqs_cm_from_calc_dir`.
- The projected frequencies were read from each calculation's `mols/<name>/vib/jdftx_run/use_vib.logx` on the
  drive.

**Per species, the vibrational data are sound.**
- No imaginary modes, for any of the 22 molecules. Every molecule has 3N-6 modes (3N-5 if linear): the projection
  removes translations and rotations.
- No soft modes treated as harmonic: the lowest real mode is 242 cm-1 (NH2O), then 267 (NH2OH) and 415 (HNO3).
  qRRHO and plain harmonic agree to 0.1 meV, and TS_vib is at most 0.030 eV.
- Cached E_vib is ZPE plus the harmonic thermal term (for HNO3, 0.679 + 0.021 = 0.701 eV).
- ZPEs match expectations:
  - against CCCBDB values derived from experimental fundamentals [F]: H2O 0.564 vs 0.558 eV, NH3 0.909 vs 0.894,
    HNO3 0.679 vs 0.697;
  - against standard harmonic values [M]: H2 0.271, NO 0.118, NH4+ 1.314, H3O+ 0.898, OH- 0.236, NO3- 0.354,
    NO2- 0.198;
  - solvated vs gas-phase versions of the same molecule differ by at most 0.015 eV.
- Translational and rotational energies are 3/2 kT each (kT for a linear rotor). The rotational entropies use
  symmetry numbers (H2 TS_rot 0.041 eV, as expected). No term is missing or doubled.

**What moves NH4+ by 1.1 eV (`vib_swing.py`):**
- The refit with vibrations reproduces the README's values exactly.
- NH4+'s own link (a proton transfer) contributes only -0.07 eV. The other -1.04 eV comes from NH3 (-0.84) and
  H3O+ (-0.20). NH3 in turn gets +0.50 eV from its own link and -1.39 eV from the 7 protons of NO2- -> NH3, each
  carrying c(H3O+)'s -0.199.
- Each shift is predicted to within 1 meV (0.03 eV for the gas links) by
  `dc(X) = -[Gvib(X) - sum_el n_el g_el]`. The element references are set by the grounded species:
  g_H = Gvib(H2)/2 = 0.136, g_O = Gvib(H2O) - Gvib(H2) = 0.293, g_N = Gvib(HNO3) - g_H - 3 g_O = -0.343 eV.
  For NH4+: -(1.313 - 4(0.136) + 0.343) = -1.11 eV.
- So the vibration-free corrections were silently holding each species' vibrational free energy relative to
  H2/H2O/HNO3. The swing is large for N species only because HNO3's ZPE is far below what its atoms carry in
  H2/H2O, which makes g_N negative. With NH3 as the N reference, NH4+ would move by -0.27 eV, NH3 by 0, and NO3-
  by +1.03.
- The rigid fit absorbs this exactly (`vib_closure.py`): the corrected closure couples agree with and without
  vibrations to within 0.07 mV. Vibrations do bring the raw DFT closer to experiment (raw NO3-/NO2-: 0.426 ->
  0.555 V, experiment 0.832).

**Two findings on the solute standard state:**
- **Free-volume trans/rot model ([C], with [A]/[M] on intent).**
  - Solvated species take TS_trans and TS_rot from `JDFTxFreeNrg.solv_entropy`, Garza's cavity model, not from an
    ideal gas at 1 M. Against the ideal-gas-at-1 M route (`solute_entropy.py`), this makes every solute
    +0.083-0.093 eV less stable: 0.056-0.070 eV from translation, 0.014-0.033 eV from rotation.
  - The usual route takes the solute's free energy as ideal gas at 1 M plus the continuum's ΔG*solv. CANDLE's
    ΔG*solv is fitted to experiment, so it already contains the entropy lost on solvation; adding the model's
    reduced entropy on top may count that loss twice.
  - Garza argues the opposite: gas-phase formulas overstate entropy changes in reactions that change molecularity.
    I could not settle this from the abstract.
  - Because the offset is nearly constant per solute, the rigid fit absorbs it. But it enters adsorption and
    desorption steps directly: * + NO3- -> *NO3 loses 0.508 eV of NO3- trans+rot G with the model, 0.593 eV with
    an ideal gas at 1 M.
- **A latent unit bug in the `ssc` tag.** `get_standard_state_correction` returns kB ln(c_gas/c) in eV/K, but the
  cache stores it in `E["ssc"]` without multiplying by T, as -0.00028 "eV". The 1 atm -> 1 M correction is
  0.083 eV. `ssc` is not in the energy tags used, so nothing is affected today.

**What a vibrations-included fit needs before it can be trusted:**
1. **Vibrational terms for the adsorbates**: at least ZPE and harmonic TS of the adsorbate atoms with the slab
   frozen, as in the CHE. This is the hard prerequisite. Otherwise including vibrations only in the molecules makes
   adsorbate steps lose the ZPE that the labels now carry. Example: *NO -> *NHO would lose
   Gvib(NHO) - Gvib(NO) - g_H = 0.11 eV. *O and *H, labelled 0, would still have none.
2. **Free-energy targets for every link**, by user decision. The six gas links need dfG(298) or S°(298) on top of
   ATcT dfH.
   - JANAF has S° for N, NH and NH2.
   - Burcat (2023, with ATcT updates) adds S° for NOH, HNOH, NH2O and NH2OH, and matches JANAF to 0.07 kJ/mol for
     HNO and NH2 (data agent).
   - NH3O has no tabulated S°.
   - Equilibrium potentials should be rebuilt from the same dfG tables.
3. **One solute recipe**, used in the fit and in the steps alike: free-volume or ideal gas at 1 M plus
   ΔG*solv. The two differ by 0.085-0.09 eV per adsorbed or desorbed solute.
4. **A reference frame chosen on purpose** (finding 4): H2, H2O and NH3, as in the literature, or explicit
   constraints in the least-squares fit. Then report the corrections in that frame, since their values, though not
   free-species predictions, depend on it.
5. **One temperature (298.15 K) everywhere.** The cache is at 300 K, and the acid links rescale by 298.15/300.

## 6. Recommendations, ranked by effect on results

1. **Rebuild every target from formation and solvation free energies (user decision).** This is downstream data,
   but cvtypecorr should make it the default path.
   - Derive redox potentials and pKa's from one dfG table (aqueous dfG, or gas dfG plus solvation dG) instead of
     quoting them. That fixes finding 1 (NO2-/NH3(aq) = 0.8094 V from NBS) and the mixed-source spread.
   - Rerun the gas-vs-aqueous agreement check of 2026-10-23 afterwards, because c(NH3) moves by -0.104 eV.
   - Data comes from a reliable source downloaded at install time or through a dependency, never hard-coded
     (user decision; `experimental_data.md`).
2. **Phase and standard state on every species and reaction (cvtypecorr).**
   - Use phase-qualified names (`NH3(aq)`, `NH3(g)`, `H2O(l)`).
   - Record the reference quantity (dG°298, dH°298 or dH°0) on each reaction, so that a gas couple cannot be paired
     with an aqueous calculation without notice.
   - Add helpers for the two standard conversions: 1 bar -> 1 M is kT ln 24.79, and the H2O(l) activity term is
     kT ln 55.34.
3. **A charge reference in `FormationReaction`:** H3O+/H2O (or e- at the SHE), so that NBS ion dfG can be used
   directly, as Persson does. Example: `NH3 + 4 H2O -> NO3- + H3O+ + 4 H2` gives NO3- without grounding HNO3.
4. **Vibrations on both sides, with free-energy targets (user decision).** Not before section 5 items 1-3 are
   done; until then, keep the current vibration-free scheme, which is self-consistent for free species.
5. **Adsorbate labels (finding 2; the coordinator is explaining this to the user).** Make each adsorbate label's
   charge match the electrons the step draws, at least for *OH (neutral). Report each step's sensitivity to v0 by
   refitting at v0 +/- 0.2 eV. A neutral version of an anion label is `c(X-) + c(H3O+) - c(H2O) - c(H2)/2`.
6. **Simultaneous weighted least squares with covariance and leave-one-out** (`least_squares.md`). Pin v0 rather
   than fit it, and treat the grounded references as explicit constraints.
7. **Small fixes:**
   - `apply_acid_correction` takes a DFT pKa at the reaction's T. That invites the 300/298.15 K rescaling; accept a
     dG instead.
   - Give a clear error when a reaction has no unknown species.
   - The `ssc` unit bug (research/JDFTxFreeNrg, latent).

### Nice to have

- Group- or bond-additive bases as LSQ features (Calle-Vallejo group, Christensen), with an ensemble over
  decompositions as Urrego-Ortiz recommend.
- Affine pKa calibration per class of acid (Klamt's 0.58 slope).
- Error estimates from a functional ensemble (BEEF-vdW).
- Fractional-charge labels for adsorbates (charge from dN_e).
- A check that the corrections carry over to another functional or solvation model.

## 7. User decisions (2026-11-27) and remaining questions

1. NO2-/NH3 E0: rebuild potentials from reliable formation and solvation free energies. The user could not find
   0.8094 V in elsa.202100142 (it is my NBS value) and believes that paper's potentials are computed values.
   Finding 1 stands.
2. Experimental data: from a reliable source downloaded at install time or through a dependency, never as values
   hard-coded in the package.
3. Vibrations: include them on both sides, with free-energy targets. Section 5 lists what that needs first.
4. HNO3 = 0 was an arbitrary choice for the rigid fits.
5. Adsorbate labels: the coordinator is explaining finding 2 to the user; still open.

Later, through the least-squares agent: the user wants adsorbate labels interpolated by charge between X and X-
(`least_squares.md`). I know of no published precedent. The closest analogs:
- MP2020 assigns anion corrections discretely, by oxidation state [F];
- Chan & Norskov, J. Phys. Chem. Lett. 6, 2663 (2015) interpolate energies linearly in charge [A];
- electrosorption valency gives the physical basis for a fractional adsorbate charge [M].

Still open:
- Which solute recipe to use for trans/rot: free volume, or ideal gas at 1 M plus ΔG*solv (section 5).
- **HNO is disputed by 0.41 V ([A]).** The chain uses E0(NO,H+/HNO) = -0.15 V. That matches the older set:
  Shafirovich & Lymar, PNAS 99, 7340 (2002), doi:10.1073/pnas.112202099, give E0(NO/3NO-) = -0.81 V and
  pKa 11.4, i.e. -0.14 V at pH 0. A 2022 review (Front. Chem., doi:10.3389/fchem.2022.930657) reports a
  computational revision to +0.27 V at pH 0. Adopting it would move c(NHO) by about 0.41 eV. The HNO,H+/H2NO
  closure check stays within Armstrong's set, so it cannot settle which is right.
- Who computes adsorbate vibrations, and with which frozen-slab convention.

## 8. Exchanges with the other agents

- **Least-squares agent** (now paused):
  - Sent it: how published schemes fit (MP2020 simultaneous and sigma-weighted; Urrego-Ortiz multiobjective
    MAE/MaxAE, not LSQ; FERE; sequential Calle-Vallejo); the v0 gauge, which covers free species only; the NH3 data
    error.
  - It corrected my first-message sign to c -> c + q·d.
  - Its rerun with 0.8094 V: the closure-row LSQ has an rms residual of 2.8 meV (13.5 before) and moves NO2- and
    the NH family by about +0.02 eV.
  - Not yet sent (it is paused): the element gauge and the rigid absorption of additive terms from section 5. They
    are in the final report to the coordinator.
- **Data agent:**
  - Sent it: the databases and standard-state conventions of the published schemes; the NH3 phase error;
    `FormationReaction`'s lack of a charge reference for NBS ions; and, after the user's decisions, that the gas
    links need dfG/S°. It later found S° in Burcat for NOH, HNOH, NH2O and NH2OH (none for NH3O).
  - Also from the data agent:
    - OBIGT v2.3.0 (CHNOSZ) gives one self-consistent aqueous set. Its NO3-, NH4+ and OH- agree with CODATA to
      <= 1.2 meV, which makes NBS 1982's NO3- (-108.74 kJ/mol) the outlier by 0.022 eV.
    - Reconstructed pKa's: HNO3 -1.30, HNO2 3.23, NH4+ 9.24, H2O 13.99.
    - The 0.792 V of elsa.202100142 was computed from Lange's Handbook dfG for NH3(g).
    - It asked for the v0 citation: Sundararaman & Goddard 2015, Table III. The 2017 Sundararaman, Goddard & Arias
      paper only reuses the value.
  - Its question: has any scheme used CODATA Key Values or ATcT aqueous data? None that I know of.
  - It reported:
    - no pip package ships NBS 1982 neutral aqueous solutes;
    - `thermo`'s CRC table gives NO3- dfG as -111.3 kJ/mol against -108.74 in NBS 1982;
    - `janaf` has no uncertainties and no aqueous data;
    - `chemicals` bundles ATcT v1.112 with uncertainties.

## 9. Reproduction

The scripts are in `prototypes/literature_checks/`. Each takes the extracted example directory as `argv[1]`, except
`logx_freqs.py`, which takes the `PBED30_GBRV_20Ha` root on the drive. All are read-only. Run them with the
`research` env's python.

```bash
D=$(mktemp -d); git -C ~/vs/cvtypecorr archive no3rr-correction-example examples/no3rr_corrections | tar -x -C "$D"
EX="$D/examples/no3rr_corrections"; cd ~/vs/cvtypecorr/docs/plans/prototypes/literature_checks
python v0_shift.py "$EX"          # corrections at v0 = 4.66 and 4.44: shift = q*d
python v0_steps.py "$EX"          # FeN4-i steps at 0 V_SHE, both v0, anion vs neutral labels
python electrons_drawn.py "$EX"   # dN_e per step from the cache
python nh3_state.py "$EX"         # E0 for NH3(g)/NH3(aq), refit and closure checks
python vib_swing.py "$EX"         # vib-included refit: per-link own/inherited shift, element-reference prediction
python vib_closure.py "$EX"       # closure couples with and without vib (rigid fit absorbs vib)
python solute_entropy.py "$EX"    # free-volume vs ideal 1 M trans/rot G per solute
python logx_freqs.py /Volumes/Ext4TB/scratch_backup/perl/NO3_ads_gen/PBED30_GBRV_20Ha   # projected freqs, ZPE, imaginary modes
```
