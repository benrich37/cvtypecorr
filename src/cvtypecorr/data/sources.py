"""Pinned downloads of the experimental thermochemistry tables that `exp.py` reads.

Each file is pinned by URL and sha256 and downloaded on first use (never at import) into the OS cache, or into
$CVTYPECORR_DATA_DIR if it is set. A hash mismatch raises; the fix is a new pin here, never a silent update.
Offline compute nodes: prefetch on a login node with `python -m cvtypecorr.data.sources`, or point
CVTYPECORR_DATA_DIR at a directory holding copies of the files under the names below.
"""
from pathlib import Path

import pooch

REGISTRY = pooch.create(
    path=pooch.os_cache("cvtypecorr"),
    base_url="",
    env="CVTYPECORR_DATA_DIR",
    retry_if_failed=2,
    registry={
        "atct_1.202.html": "sha256:2e99631bfc782c5592cf0701f92b98f6dda40444aabef89aa259598d53299a30",
        "obigt_2.3.0_inorganic_aq.csv": "sha256:d30093265c0fb6da4e595300463ed5e75e9a03a00db1787e19044bda8005b15b",
    },
    urls={
        # Active Thermochemical Tables v1.202 main table (gas dfH at 0 and 298.15 K, 95% limits). Cite B. Ruscic et
        # al., J. Phys. Chem. A 108, 9979 (2004); J. Phys. Conf. Ser. 16, 561 (2005); and B. Ruscic, D. H. Bross,
        # ATcT values based on ver. 1.202 of the Thermochemical Network, Argonne National Laboratory (2024),
        # doi:10.17038/CSE/2440256 (the citations the page asks for).
        # Live page: the same URL without the Wayback prefix. Its bytes change cosmetically (image alt text) while
        # the values stay identical, so the raw Wayback snapshot of 2026-01-19 is pinned instead.
        "atct_1.202.html": "https://web.archive.org/web/20260119211357id_/"
                           "https://atct.anl.gov/Thermochemical%20Data/version%201.202/index.php",
        # OBIGT v2.3.0 aqueous inorganic species (dfG, dfH, S at 298.15 K), from the CHNOSZ release tag. Cite
        # J. M. Dick, Front. Earth Sci. 7, 180 (2019) and the per-species refs in the file (SH88, SHS89, SSWS97,
        # SSW01, ...). GPL-3 data: downloaded at run time, not redistributed.
        "obigt_2.3.0_inorganic_aq.csv": "https://raw.githubusercontent.com/jedick/CHNOSZ/v2.3.0/"
                                        "inst/extdata/OBIGT/inorganic_aq.csv",
    },
)


def fetch(name: str) -> Path:
    """Local path of the pinned file `name`, downloaded and hash-checked on first use."""
    return Path(REGISTRY.fetch(name))


if __name__ == "__main__":
    for name in REGISTRY.registry:
        print(fetch(name))
