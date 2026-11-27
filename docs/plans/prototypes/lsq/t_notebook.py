"""Notebook chain (examples/obtaining_rigid_corrections.ipynb) fed unchanged into Collection and LSQCollection."""
from cvtypecorr.data.rxn import RedoxReaction, AcidDeprotReaction
from cvtypecorr.data.pka import data_dict
from cvtypecorr.fit.rigid import Collection
from lsq_plan_v1 import LSQCollection

def chain(corrs):
    corrs.corrections.update({"H2O": 0.0, "H2": 0.0})
    ref = {"H3O+": -481.2319834995524, "H2O": -470.015149552908, "H2": -31.77556979989912}
    she = ref["H2"] + 2 * ref["H2O"] - 2 * ref["H3O+"]
    corrs.apply_redox_correction(RedoxReaction("SHE", [("H3O+", 2), ("e-", 2)], [("H2O", 2), ("H2", 1)], 0.0),
                                 dft_electronless_reduction_energy=she, overwrite="H3O+")
    corrs.corrections["NO3H"] = 0.0
    corrs.apply_acid_correction(AcidDeprotReaction("NO3H pKa", "NO3H", "NO3-", data_dict["NO3H"]), -4.0, overwrite="NO3-")
    corrs.apply_redox_correction(RedoxReaction("NO3-/NO", [("NO3-", 1), ("e-", 3), ("H3O+", 4)], [("NO", 1), ("H2O", 6)], 0.96), 0.8, overwrite="NO")
    corrs.apply_redox_correction(RedoxReaction("NO2H/NO", [("NO2H", 1), ("e-", 1), ("H3O+", 1)], [("NO", 1), ("H2O", 2)], 0.996), 1.1, overwrite="NO2H")
    corrs.apply_acid_correction(AcidDeprotReaction("NO2H pKa", "NO2H", "NO2-", data_dict["NO2H"]), 4.0, overwrite="NO2-")
    return corrs

rigid = chain(Collection())
lsq = chain(LSQCollection())
res = lsq.fit()
for s in res.species:
    print(f"{s:6s} rigid {rigid.corrections[s]:+.12f}  lsq {lsq.corrections[s]:+.12f}  diff {lsq.corrections[s]-rigid.corrections[s]:+.1e}")
print("dof", res.dof, "max|res|", max(abs(r) for r in res.residuals.values()), "leverage", res.leverage)
assert max(abs(lsq.corrections[s] - rigid.corrections[s]) for s in rigid.corrections) < 1e-10
# refit is idempotent
res2 = lsq.fit(); assert res2.species == res.species
# weights do not change a square system
res3 = lsq.fit(weights={"NO3H pKa": 100.0}); assert max(abs(res3.corrections[s]-res.corrections[s]) for s in res.species) < 1e-10
# ungrounded NO3H -> error
bad = chain(LSQCollection()); bad.corrections.pop("NO3H")
try:
    bad.fit()
except ValueError as e:
    print("ERR:", e)
# v0 sign check: electronless DFT energy fixed, v0 + 0.1
for v0 in (4.66, 4.76):
    c = chain(Collection(v0=v0)); print("v0", v0, {k: round(v, 4) for k, v in c.corrections.items() if k not in ("H2", "H2O", "NO3H", "e-")})
