# Prototype scripts behind the plans

Scratch checks the planning agents ran on 2026-11-27. They back up the numbers quoted in `../least_squares.md`,
`../literature_review.md` and `../experimental_data.md`. They are prototypes, not package code.

Several scripts need `examples/no3rr_corrections/` from branch `no3rr-correction-example`. Check it out somewhere
outside this tree:

```bash
git worktree add ../no3rr_ex no3rr-correction-example   # from the repo root; remove later with `git worktree remove`
export NO3RR_EX=$(cd ../no3rr_ex/examples/no3rr_corrections && pwd)
```

- `lsq/`: least-squares prototype. Run from inside `lsq/`, because `t_charge.py`, `t_e0fix.py`, `t_gauge.py` and
  `t_named.py` exec `t_no3rr.py` by relative path.
  - `lsq_plan.py` is the `LSQCollection` sketch in the plan, revision 2, which takes in the user's decisions.
    `lsq_plan_v1.py` and `lsq_proto.py` are earlier drafts; the first-round scripts below import `lsq_plan_v1`.
  - `t_notebook.py` checks that LSQ matches rigid on the notebook chain; `t_small.py` checks a hand-worked case.
  - `t_no3rr.py` checks LSQ against rigid on the real chain, then with the closure couples added.
  - `t_e0fix.py` reruns with NO2-/NH3 at 0.8094 V; `t_gauge.py` and `t_charge.py` check the v0 and charge gauges.
  - `t_named.py` checks the rank-deficiency messages.
  - `t_v2.py` checks revision 2: rigid equivalence, per-electron redox rows, sigma weights, leave-one-out equal to
    a refit, and the DFT side assembled per thermochemical level.
  - `t_frame.py` runs the real data under the user's decisions: the H2/H2O/NH3 frame, the closure couples in the
    fit, and leave-one-out errors, with and without vibrations.
  - `t_package.py` reruns the real-data checks on the package `cvtypecorr.fit.lsq`: the square fit in the old frame
    against `data/research_reference.json` (to 1e-8), then `t_frame.py`.
  - `t_ads_api.py`, `t_ads_charge.py` and `t_ads_v0.py` cover `../../adsorbate_corrections.md`: the
    charge-weighted label API, adsorbate charges from the cached electron counts, and the v0 sensitivity of the
    FeN4-i steps under four label schemes.
- `literature_checks/`: the literature agent's checks. Each takes `$NO3RR_EX` as its first argument.
  - `nh3_state.py`: the NH3(g) vs NH3(aq) E0 effect.
  - `v0_shift.py` and `v0_steps.py`: the v0 sensitivity of free species and of FeN4-i steps.
  - `electrons_drawn.py`: the electron counts per step.
  - `ext.py`: a PDF-to-text helper (needs `pypdf`).
- `review/`: the reviewer's checks behind the "Reviewer notes" in `../open_decisions.md`.
  - They read the research cache (`~/vs/research/NO3_ads_gen/anl/...`) and the calcs on `/Volumes/Ext4TB`.
  - Run them from inside `review/`: `gaps.py`, `two_rows.py` and `redundant.py` exec `levels_check.py` or `gaps.py` by
    relative path.
  - `levels_check.py`: H0K vs H298 corrections (question 1), the three NO routes (question 3), and the entropy gaps
    against JANAF.
  - `gas_vs_aq.py`: errors from carrying a gas-phase correction into solution (question 2).
  - `ddec_vs_count.py`: DDEC6 charges against electron counts (question 11).
  - `gaps.py`: the gaps between the neutral and anion corrections.
  - `redundant.py`: closure couples from the same table (questions 9 and 10).
  - `two_rows.py`: a gas row and a solution row under one label. Since the `LSQCollection` same-name fix it raises
    `ValueError` unless the two rows have different names.
- `data_probes/`: the data agent's checks of the experimental sources.
  - `probe_sources.py` downloads the pinned sources (ATcT v1.202, OBIGT v2.3.0 and the others in
    `../experimental_data.md`) into `--cache`, checks their sha256 and prints the dfG, pKa and E0 values the plan
    quotes. Its output is in `probe_sources_output.txt`.
  - `probe_atct_provenance.py` shows the per-species contributor tables, which are the only provenance ATcT exposes.
    Its output is in `probe_atct_provenance_output.txt`.
  - `probe_chem.py` and `probe_thermo.py` query `chemicals` and `thermo`, which are not in the `research` env; run
    them in a throwaway venv.
