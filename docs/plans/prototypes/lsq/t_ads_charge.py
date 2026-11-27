"""Electron-count charge of adsorbates, q(*X) = N_val(X) - (N(*X) - N(*)), from the cached electron counts
(lowest configurations, as in the pathway analysis). GBRV valences N 5, O 6, H 1. Run with NO3RR_EX set."""
import os, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(os.environ["NO3RR_EX"])))
import energies as en
from pymatgen.core import Composition

VAL = {"N": 5, "O": 6, "H": 1}
def q_ads(surf, ads, bias):
    n_val = sum(VAL[el] * k for el, k in Composition(ads).as_dict().items())
    return n_val - (en.lowest(surf, ads, bias)[1]["cache_entry"]["N"] - en.lowest(surf, "*", bias)[1]["cache_entry"]["N"])


if __name__ == "__main__":
    print("FeN4-i:", {(a, b): round(q_ads("FeN4-i", a, b), 2) for a in ("NO3", "NO2", "OH", "O", "NO", "H") for b in ("0V", "n1p0V")
                      if any(r["ads"] == a and r["surf"] == "FeN4-i" and r["bias"] == b for r in en.STRUCTURES)})
    qs = defaultdict(list)
    for surf in sorted({r["surf"] for r in en.STRUCTURES}):
        for bias in ("0V", "n1p0V"):
            try:
                qs[bias].append((surf, q_ads(surf, "NO3", bias)))
            except LookupError:
                pass
    for bias, v in qs.items():
        q = np.array([x for _, x in v])
        out = [(s, round(x, 2)) for s, x in v if not -1 <= x <= 0]
        print(f"*NO3 {bias}: {len(q)} surfaces, q from {q.min():+.2f} to {q.max():+.2f}, median {np.median(q):+.2f}; outside [-1, 0]: {out}")
