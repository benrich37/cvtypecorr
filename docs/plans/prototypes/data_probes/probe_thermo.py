from thermo.electrochem import CRC_aqueous_thermodynamics as crc
df = crc.set_index("Formula")
print(df.loc[["NO3-","NO2-","NH4+","OH-","H+","N2H5+","HCO3-","CO3-2"], ["Hf(aq)","Gf(aq)","S(aq)"]])
print(len(df), "rows; NH3/HNO2 neutral present:", [f for f in ["NH3","HNO2","NH2OH","N2H4","CO2"] if f in df.index])
from chemicals.reaction import Hfg, Hfg_methods, Gibbs_formation
from chemicals.identifiers import CAS_from_any
for name in ["ammonia","nitric oxide","nitrous acid","hydroxylamine","nitric acid","water"]:
    cas = CAS_from_any(name)
    print(name, cas, Hfg_methods(cas), Hfg(cas))
