"""Rerun the closure demo with E0(NO2-/NH3, aq) = 0.8094 V instead of 0.792 V (NH3 gas couple)."""
exec(open("t_no3rr.py").read().split("rigid, _ = fc.fit_corrections()")[0])
from cvtypecorr.fit.rigid import Collection
chain = [r if r[0] != "NH3" else (*r[:4], 0.8094) for r in fc.CHAIN]
fc.CHAIN = chain
rigid, _ = fc.fit_corrections()
sq = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), chain); rs = sq.fit()
print("square vs rigid:", max(abs(sq.corrections[s] - rigid.corrections[s]) for s in rs.species))
ov = record(LSQCollection({s: 0.0 for s in fc.GROUNDED}, v0=fc.V0), chain, fc.CLOSURE); r = ov.fit()
print(f"rows {len(ov.rows)} dof {r.dof} rms {(r.chi2/len(ov.rows))**.5:.4f} eV")
for s in r.species:
    d = r.corrections[s] - rigid.corrections[s]
    print(f"{s:6s} rigid {rigid.corrections[s]:+.4f} lsq {r.corrections[s]:+.4f} diff {d:+.4f} se {r.stderr[s]:.4f}")
print("closure (rigid corrected - exp, mV; lsq residual mV/e):")
for couple, reactants, products, exp, _ in fc.CLOSURE:
    rxn, dft = ov.rows[couple]
    rig = (dft + Collection(dict(rigid.corrections)).get_reaction_correction(rxn) - rxn.delta_E) / rxn.electrons
    print(f"  {couple:12s} rigid {1000*rig:+5.0f}  lsq {1000*r.residuals[couple]/rxn.electrons:+5.0f}")
for name in list(ov.rows)[:8]:
    rxn, _ = ov.rows[name]
    if getattr(rxn, "electrons", 0) and r.leverage[name] < 1 - 1e-9:
        print(f"  {name[:40]:40s} lsq {1000*r.residuals[name]/rxn.electrons:+5.0f} mV/e")
rw = ov.fit(weights={c[0]: 0.1 for c in fc.CLOSURE[1:]})
print("weighted NBS w=0.1:", {s: round(rw.corrections[s] - rigid.corrections[s], 4) for s in ("NO", "NO2H", "NO2-", "NH3", "NH4+")})
