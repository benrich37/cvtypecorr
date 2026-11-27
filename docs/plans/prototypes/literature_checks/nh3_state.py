"""E0(NO2-/NH3) from NBS dfG for NH3(g) vs NH3(aq), and the example's refit + closure checks with the aq value."""
import sys
sys.path.insert(0, sys.argv[1])
import fit_corrections as fc
F = 96.485
dfG = {"NO2-": -32.2, "NH3(g)": -16.45, "NH3(aq)": -26.50, "H2O": -237.129, "NH4+": -79.31}  # NBS 1982, kJ/mol
for nh3 in ("NH3(g)", "NH3(aq)"):
    print(f"E0(NO2- + 7H+ + 6e- -> {nh3} + 2H2O) = {-(dfG[nh3] + 2*dfG['H2O'] - dfG['NO2-'])/(6*F):.4f} V")
print(f"pKa(NH4+) from NBS = {(dfG['NH3(aq)'] - dfG['NH4+'])/(F*0.0591597*1):.3f}")
base = fc.fit_corrections()[0]
i = [k for k, row in enumerate(fc.CHAIN) if row[0] == "NH3"][0]
s, kind, r, p, _ = fc.CHAIN[i]
fc.CHAIN[i] = (s, kind, r, p, -(dfG["NH3(aq)"] + 2*dfG["H2O"] - dfG["NO2-"])/(6*F))
new = fc.fit_corrections()[0]
print("shift in corrections (aq - current):", {k: round(new.corrections[k] - base.corrections[k], 4) for k in base.corrections if abs(new.corrections[k] - base.corrections[k]) > 1e-9})
for a, b in zip(fc.closure_checks(base), fc.closure_checks(new)):
    print(f"{a['couple']:12s} exp {a['exp_V']:.3f}  current {1000*(a['corrected_V']-a['exp_V']):+5.0f} mV  NH3(aq) E0 {1000*(b['corrected_V']-b['exp_V']):+5.0f} mV")
