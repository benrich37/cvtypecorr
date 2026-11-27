"""Reviewer check (read-only): corrections of gas-target species at H0K vs H298 (question 1), and the three NO routes
(question 3), from the research cache (300 K) and the package's own lookups and rigid fit. Frame H2 = H2O = NH3 = 0."""
import json, math
from pathlib import Path
from cvtypecorr.data import exp
from cvtypecorr.fit.rigid import Collection

ROOT = Path("/Volumes/Ext4TB/scratch_backup/perl/NO3_ads_gen/PBED30_GBRV_20Ha/mols")
d = json.load(open("/Users/richb/vs/research/NO3_ads_gen/anl/mnc/data.json"))["molecules"]
T = 300.0; kT = 8.617333262e-5 * T; CM = 1.23984e-4

def zpe(calc):
    f = ROOT / calc / "vib" / "jdftx_run" / "use_vib.logx"
    if not f.exists():
        return float("nan")  # no projected frequencies on the drive: H0K not available for this calc
    fr = [complex(x) for line in f.read_text().splitlines() if "Frequencies --" in line for x in line.split("--")[1].split()]
    return 0.5 * sum(x.real for x in fr if abs(x.imag) < 1e-2) * CM

def comps(calc, gas, liquid=False):
    e = d[calc]; z = zpe(calc) if e["E"]["vib"] else 0.0
    return {"E": e["E"]["elec"] - e["TS"]["elec"], "ZPE": z,
            "H_thermal": e["E"]["vib"] - z + e["E"]["trans"] + e["E"]["rot"] + (kT if gas else 0.0),
            "TS": e["TS"]["vib"] + e["TS"]["trans"] + e["TS"]["rot"] - (kT * math.log(55.34) if liquid else 0.0)}

GAS = ["NH3", "H2O", "NO", "NHO", "NOH", "NH2O", "NHOH", "NH2OH", "NH3O", "NH2", "NH", "N", "NO2", "NO2H", "NO3H"]
dft = {("H2", "g"): comps("H2_gas", True)}
for s in GAS:
    dft[(s, "g")] = comps(f"{s}_gas", True)
for s, calc in [("NH3", "NH3"), ("NO", "NO"), ("NO2H", "NO2H"), ("NO3H", "NO3H")]:
    dft[(s, "aq")] = comps(calc, False)
dft[("H2O", "l")] = comps("H2O", False, liquid=True)

def corr(name, phase, level):
    ph = {name: phase, "H2": "g", "NH3": "g" if phase == "g" else "aq", "H2O": "g" if phase == "g" else "l"}
    rxn = exp.formation_reaction(name, ph, level)
    c = Collection({"H2": 0.0, "H2O": 0.0, "NH3": 0.0}, dft=dft)
    c.apply_correction(rxn)
    return c.corrections[name], rxn.delta_E_unc

print("gas targets (ATcT), correction in eV:  species   H0K      H298     H298-H0K   G298(JANAF)  G298-H298")
for s in GAS[2:]:
    c0, _ = corr(s, "g", "H0K"); c298, u = corr(s, "g", "H298")
    try:
        cg = corr(s, "g", "G298")[0]; g = f"{cg:+8.4f}    {cg - c298:+8.4f}"
    except KeyError:
        g = "   (no JANAF table)"
    print(f"{s:6s} {c0:+8.4f} {c298:+8.4f} {c298 - c0:+8.4f}   {g}")
print("\nsolution targets (OBIGT), G298, solvated calcs:")
for s in ("NO", "NO2H", "NO3H"):
    ca = corr(s, "aq", "G298")[0]
    print(f"{s:6s} aq G298 {ca:+8.4f}   minus gas H298 {ca - corr(s, 'g', 'H298')[0]:+8.4f}   minus gas G298 {ca - corr(s, 'g', 'G298')[0]:+8.4f}")
import janaf
print("\nNO entropy at 298.15 K: JANAF", exp.janaf_table("NO").df.filter(exp.pl.col("T(K)") == 298.15)["S"].item(), "J/mol/K;  DFT trans+rot+vib (300 K)",
      round(dft[("NO", "g")]["TS"] / T * 96485.33, 2))
for s in ("NO2", "NH2", "NH", "N", "NHO"):
    print(f"{s} entropy: JANAF {exp.janaf_table(s).df.filter(exp.pl.col('T(K)') == 298.15)['S'].item()}  DFT {dft[(s, 'g')]['TS'] / T * 96485.33:.2f}")
