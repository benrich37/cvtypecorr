from collections.abc import Mapping

import numpy as np
from scipy import constants as const
k_ev = const.k / const.eV
T_def = 298.15

def pka_to_delta_g(pka, n_protons=1, T=T_def):
    return k_ev * T * np.log(10) * pka * n_protons

def delta_g_to_pka(delta_g, n_protons=1, T=T_def):
    return delta_g / (k_ev * T * np.log(10) * n_protons)

class _ExpPka(Mapping):
    """Read-only acid -> pKa, derived on first access from the experimental dfG tables (`exp.pka`), so importing
    stays offline. H3O+ is the convention 0 (H2O(l) only, offline); the others need the OBIGT download."""
    _bases = {"NO3H": ("NO3-", {"NO3H": "aq"}), "NO2H": ("NO2-", {"NO2H": "aq"}), "H3O+": ("H2O", None),
              "H2O": ("OH-", None), "NH4+": ("NH3", {"NH3": "aq"})}

    def __getitem__(self, acid):
        from cvtypecorr.data.exp import pka  # exp imports this module
        base, phases = self._bases[acid]
        return pka(acid, base, phases)[0]

    def __iter__(self):
        return iter(self._bases)

    def __len__(self):
        return len(self._bases)


data_dict = _ExpPka()
