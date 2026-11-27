"""Probe of the downloadable experimental sources in ../../experimental_data.md (prototype, not package code).

Downloads each source once into --cache (URL- and sha256-pinned, as the planned pooch registry would), parses it, and
prints the numbers the plan quotes: gas dfG(298.15 K) of the NHxOy species, aqueous dfG, pKa's and E0's
reconstructed from dfG, and cross-checks between sources.

Run in the `research` env (needs janaf, scipy and, for the JANAF species map, the research repo):
    python -I probe_sources.py --cache /some/dir > probe_sources_output.txt
"""
import argparse
import csv
import hashlib
import html
import io
import math
import re
import statistics
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import janaf
import polars as pl
from scipy import constants as const

from research.projects.no3_ads_gen.corrections_test import JANAF_TABLES, janaf_formation  # reuse, T = 298.15 K

T = 298.15
KJ_PER_EV = const.eV * const.N_A / 1e3
RT = const.R * T / 1e3  # kJ/mol
RTLN10 = RT * math.log(10)
CAL = const.calorie / 1e3  # kJ per cal (thermochemical calorie, OBIGT's E_units)

SOURCES = {  # name: (url, sha256 of the file downloaded 2026-11-27)
    # Wayback raw snapshot: the live page (same URL without the prefix) changes cosmetically (image alt text) while
    # its values stay identical (checked 2026-11-27: 3346 rows, 0 differences), so its bytes cannot be pinned.
    "atct": ("https://web.archive.org/web/20260119211357id_/"
             "https://atct.anl.gov/Thermochemical%20Data/version%201.202/index.php",
             "2e99631bfc782c5592cf0701f92b98f6dda40444aabef89aa259598d53299a30"),
    "burcat": ("https://respecth.elte.hu/burcat/BURCAT.THR",
               "42a597ff852d1a2995f81d4fdca069f3cdcaef77ead5e3c66e02e80ed6699101"),
    "obigt_aq": ("https://raw.githubusercontent.com/jedick/CHNOSZ/v2.3.0/inst/extdata/OBIGT/inorganic_aq.csv",
                 "d30093265c0fb6da4e595300463ed5e75e9a03a00db1787e19044bda8005b15b"),
    "codata": ("https://www.codata.info/resources/databases/key1.html",
               "88049de2c7700bf44d233dacee019ac70c9b46ad280596270ebb3d5d0235d460"),
    "sander": ("https://henrys-law.org/henry_data/henry_5.0.0_f90.zip",
               "07ed41907eef19af24b47d7835c9f434f5ab284f98e9818f21f4a8561d6f3e79"),
}


def fetch(name: str, cache: Path) -> Path:
    url, sha = SOURCES[name]
    path = cache / name
    if not path.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "python-urllib (cvtypecorr data probe)"})
        path.write_bytes(urllib.request.urlopen(req, timeout=60).read())
    got = hashlib.sha256(path.read_bytes()).hexdigest()
    assert got == sha, f"{name}: sha256 {got} != pinned {sha} ({url} changed?)"
    return path


def cells(row_html: str) -> list[str]:
    return [re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", c))).strip()
            for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row_html, flags=re.S | re.I)]


def parse_atct(path: Path) -> dict[str, tuple[float, float]]:
    """ATcT formula (e.g. 'NH3 (g)') -> (dfH 298.15 K, 95% unc), kJ/mol. Also fills ATCT_0K: formula -> dfH 0 K."""
    out = {}
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", path.read_text(errors="replace"), flags=re.S | re.I):
        c = cells(row)
        if len(c) > 6 and c[6] == "kJ/mol" and c[4]:
            unc = c[5].replace("±", "").strip()
            out.setdefault(c[1], (float(c[4]), 0.0 if unc == "exact" else float(unc)))
            ATCT_0K.setdefault(c[1], float(c[3]) if c[3] else None)
    return out


ATCT_0K = {}


def parse_codata(path: Path) -> dict[tuple[str, str], tuple[float, float, float, float]]:
    """(substance, state) -> (dfH, unc, S, unc), kJ/mol and J/mol/K."""
    def val(s):
        v, _, u = s.partition("±")
        return float(v), float(u) if u else 0.0
    out = {}
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", path.read_text(encoding="latin-1"), flags=re.S | re.I):
        c = [x.replace(" ", "") for x in cells(row)]
        if len(c) >= 4 and re.match(r"^-?[0-9.]+(±[0-9.]+)?$", c[2]):
            out[(c[0], c[1])] = (*val(c[2]), *val(c[3]))
    return out


def parse_obigt(path: Path) -> dict[str, tuple[float, float, float, str]]:
    """aqueous formula -> (dfG kJ/mol, dfH kJ/mol, S J/mol/K, ref1)."""
    out = {}
    for r in csv.DictReader(io.StringIO(path.read_text())):
        f = 1.0 if r["E_units"] == "J" else const.calorie
        num = lambda x: float("nan") if x == "NA" else float(x) * f
        out.setdefault(r["formula"], (num(r["G"]) / 1e3, num(r["H"]) / 1e3, num(r["S"]), r["ref1"]))
    return out


def parse_burcat(path: Path) -> dict[str, list[float]]:
    """Burcat record name (first 18 chars) -> low-T NASA-7 coefficients a1..a7."""
    lines = path.read_text(encoding="latin-1").splitlines()
    out = {}
    for i, l in enumerate(lines[:-3]):
        if len(l) >= 80 and l[79] == "1" and lines[i + 1][79:80] == "2":
            try:
                num = [float(x[j * 15:(j + 1) * 15]) for x in lines[i + 1:i + 4] for j in range(5)]
            except ValueError:  # a few records carry N/A fields
                continue
            out.setdefault(l[:18].strip(), num[7:14])
    return out


def burcat_s298(a: list[float]) -> float:
    """S(298.15 K), J/mol/K, from low-T NASA-7 coefficients."""
    return const.R * (a[0] * math.log(T) + a[1] * T + a[2] * T**2 / 2 + a[3] * T**3 / 3 + a[4] * T**4 / 4 + a[6])


def parse_sander(path: Path) -> dict[str, list[tuple[float, str, str]]]:
    """CAS -> [(Hscp at 298.15 K in mol m-3 Pa-1, type, ref)] from HscpSI.f90."""
    text = zipfile.ZipFile(path).read("HscpSI.f90").decode("latin-1")
    out = {}
    for m in re.finditer(r"^HscpSI_+(\d+)_(\d+)_(\d)\s*=\s*([0-9.Ee+-]+).*type:\s*(\S+),\s*ref:\s*(\S+)", text, re.M):
        out.setdefault(f"{m[1]}-{m[2]}-{m[3]}", []).append((float(m[4]), m[5], m[6]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path, default=Path(tempfile.gettempdir()) / "cvtypecorr_probe_cache")
    cache = ap.parse_args().cache
    cache.mkdir(parents=True, exist_ok=True)
    atct = parse_atct(fetch("atct", cache))
    burcat = parse_burcat(fetch("burcat", cache))
    obigt = parse_obigt(fetch("obigt_aq", cache))
    codata = parse_codata(fetch("codata", cache))
    sander = parse_sander(fetch("sander", cache))
    print(f"parsed: ATcT {len(atct)} rows, Burcat {len(burcat)} records, OBIGT aq {len(obigt)}, "
          f"CODATA {len(codata)}, Sander {len(sander)} CAS numbers")

    # --- A. gas dfG(298.15 K) ---
    atct_names = {"H2O": "H2O (g)", "NH3": "NH3 (g)", "NO": "NO (g)", "NO2": "ONO (g)", "NHO": "HNO (g)",
                  "NO2H": "HONO (g, trans)", "NO3H": "HON(O)O (g)", "NH2": "NH2 (g)", "NH": "NH (g)", "N": "N (g)",
                  "OH": "OH (g)", "NOH": "NOH (g)", "NH2O": "NH2O (g)", "NHOH": "HNOH (g)",
                  "NH2OH": "NH2OH (g, trans)", "NH3O": "NH3O (g)"}
    burcat_names = {"NHO": "HNO", "NH2": "NH2  AMIDOGEN RAD", "NOH": "NOH", "NH2O": "NH2O* Nitroxyl",
                    "NHOH": "HNOH trans & Equ", "NH2OH": "NH2OH"}
    s_el = {"H": burcat_s298(burcat["H2 REF ELEMENT"]) / 2, "N": burcat_s298(burcat["N2  REF ELEMENT"]) / 2,
            "O": burcat_s298(burcat["O2 REF ELEMENT"]) / 2}
    atoms = {"NHO": "NHO", "NH2": "NH2", "NOH": "NOH", "NH2O": "NH2O", "NHOH": "NH2O", "NH2OH": "NH3O"}
    gas = {}  # species -> (dfG kJ/mol, sigma kJ/mol, route)
    print("\nA. Gas dfG(298.15 K), kJ/mol. ATcT-corrected JANAF = dfG_JANAF + dfH_ATcT - dfH_JANAF; "
          "Burcat route = dfH_ATcT - T dfS(Burcat S)")
    print(f"   {'species':7s} {'dfH JANAF':>10s} {'dfH ATcT':>9s} {'+/-95%':>7s} {'dfG JANAF':>10s} "
          f"{'ATcT-corr':>10s} {'Burcat rt':>10s}  diff to JANAF dfG (eV)")
    for sp, af in atct_names.items():
        h_a, u_a = atct[af]
        j = janaf_formation(sp) if sp in JANAF_TABLES else None
        g_corr = j[1] + h_a - j[0] if j else None
        g_b = None
        if sp in burcat_names:
            comp = re.findall(r"([A-Z])(\d*)", atoms[sp])
            ds = burcat_s298(burcat[burcat_names[sp]]) - sum(s_el[e] * int(n or 1) for e, n in comp)
            g_b = h_a - T * ds / 1e3
        gas[sp] = (g_corr if g_corr is not None else g_b, u_a / 2, "ATcT+JANAF" if j else ("ATcT+Burcat" if g_b else "none"))
        fmt = lambda x: f"{x:10.3f}" if x is not None else f"{'-':>10s}"
        d = f"{(g_corr - j[1]) / KJ_PER_EV:+.3f}" if j else ""
        print(f"   {sp:7s} {fmt(j[0] if j else None)} {h_a:9.3f} {u_a:7.3f} {fmt(j[1] if j else None)} "
              f"{fmt(g_corr)} {fmt(g_b)}  {d}")
    print("   NH3O: ATcT dfH only (no JANAF or Burcat entropy) -> no experimental dfG")
    print("   ATcT v1.202 enthalpy targets (kJ/mol, +/- 95%): species, dfH(0 K), dfH(298.15 K)")
    for sp, af in atct_names.items():
        print(f"     {sp:6s} {ATCT_0K[af]:9.3f} {atct[af][0]:9.3f} +/- {atct[af][1]:.3f}")

    # --- B. aqueous dfG ---
    # corrections_test's JANAF "H2O" is the gas; take the liquid table directly
    g_h2o_l = janaf.search(formula="^H2O$", phase="^l$").df.filter(pl.col("T(K)") == T)["delta-f G"].item()
    print(f"\nB. Aqueous dfG(298.15 K), kJ/mol. H2O(l) from JANAF: {g_h2o_l:.3f}")
    print("   OBIGT v2.3.0 inorganic_aq.csv (formula, dfG, ref):")
    for f in ["NO3-", "NO2-", "NH4+", "OH-", "NH3", "HNO2", "HNO3", "NO", "N2O", "N2", "H2", "O2", "N2H5+", "CO2"]:
        g, h, s, ref = obigt[f]
        print(f"     {f:6s} {g:9.3f}  {ref}")
    print("   Henry route: dfG(aq) = dfG(g) - RT ln(Hscp p0/c0), Sander v5.0.0, experimental types (L, M, V, R) only:")
    cas = {"NH3": "7664-41-7", "HNO2": "7782-77-6", "NO": "10102-43-9", "N2O": "10024-97-2", "NH2OH": "7803-49-8",
           "N2H4": "302-01-2", "HNO3": "7697-37-2", "NHO": "14332-28-6", "NH2O": "13408-29-6"}
    gas_g = {"NH3": gas["NH3"][0], "HNO2": gas["NO2H"][0], "NO": gas["NO"][0], "NH2OH": gas["NH2OH"][0],
             "NHO": gas["NHO"][0], "NH2O": gas["NH2O"][0], "HNO3": gas["NO3H"][0],
             "N2O": janaf_formation("N2O")[1]}
    for sp, c in cas.items():
        vals = sander.get(c, [])
        good = [v for v, ty, _ in vals if ty in ("L", "M", "V", "R")]
        types = sorted({ty for _, ty, _ in vals})
        if not good or sp not in gas_g:
            print(f"     {sp:6s} types {types or 'none'}: no experimental Henry constant or no gas dfG")
            continue
        dgs = [-RT * math.log(v * 1e5 / 1e3) for v in good]
        mean = statistics.median(dgs)  # robust to the odd outlier entry (NH3 has two)
        spread = statistics.median(abs(x - mean) for x in dgs)  # MAD
        ob = obigt.get(sp)
        cmp = f"OBIGT {ob[0]:.3f}, diff {(gas_g[sp] + mean - ob[0]) / KJ_PER_EV:+.3f} eV" if ob else ""
        print(f"     {sp:6s} n={len(good):2d} of types {types}  dG_solv median {mean:7.2f}, MAD {spread:.2f}  "
              f"dfG(aq) {gas_g[sp] + mean:9.3f}  {cmp}")

    # --- C. CODATA dfG with uncertainty ---
    print("\nC. CODATA Key Values dfG(298.15 K) = dfH - T dfS (ion convention: + z/2 S(H2), S(H+) = 0), kJ/mol:")
    s_c = {"H": codata[("H2", "g")][2] / 2, "N": codata[("N2", "g")][2] / 2, "O": codata[("O2", "g")][2] / 2}
    u_c = {"H": codata[("H2", "g")][3] / 2, "N": codata[("N2", "g")][3] / 2, "O": codata[("O2", "g")][3] / 2}
    for (sub, st), comp, z in [(("NO3-", "aq"), "NO3", -1), (("NH4+", "aq"), "NH4", 1), (("OH-", "aq"), "OH", -1),
                               (("H2O", "l"), "H2O", 0), (("NH3", "g"), "NH3", 0)]:
        h, uh, s, us = codata[(sub, st)]
        els = [(e, int(n or 1)) for e, n in re.findall(r"([A-Z])(\d*)", comp)]
        ds = s + z / 2 * 2 * s_c["H"] - sum(n * s_c[e] for e, n in els)
        g = h - T * ds / 1e3
        ug = math.sqrt(uh**2 + (T * us / 1e3) ** 2 + sum((T * n * u_c[e] / 1e3) ** 2 for e, n in els))
        print(f"     {sub:5s}({st:2s}) {g:9.3f} +/- {ug:.3f}"
              + (f"   OBIGT {obigt[sub][0]:9.3f} (diff {(obigt[sub][0] - g) / KJ_PER_EV:+.4f} eV)" if st == "aq" else ""))

    # --- D, E. pKa's and E0's reconstructed from OBIGT aq + JANAF H2O(l) + gas ---
    aq = {k: v[0] for k, v in obigt.items()}
    aq["H+"] = 0.0
    G = {("aq", k): v for k, v in aq.items()}
    G[("l", "H2O")] = g_h2o_l
    G[("g", "H2")] = 0.0
    G[("g", "NO")] = gas["NO"][0]
    G[("g", "NH3")] = gas["NH3"][0]
    G[("aq", "H3O+")] = G[("l", "H2O")]  # H+ + H2O(l), NBS/SUPCRT convention

    def dG(rcts, pdts):
        return sum(n * G[k] for k, n in pdts) - sum(n * G[k] for k, n in rcts)

    print("\nD. pKa reconstructed from OBIGT aq dfG (+ JANAF H2O(l)) vs cvtypecorr data_dict:")
    for acid, base, typed in [("HNO3", "NO3-", -1.3), ("HNO2", "NO2-", 3.29), ("NH4+", "NH3", 9.24)]:
        print(f"     {acid:5s} {dG([(('aq', acid), 1)], [(('aq', base), 1), (('aq', 'H+'), 1)]) / RTLN10:6.3f}"
              f"   (data_dict {typed})")
    print(f"     H2O   {dG([(('l', 'H2O'), 1)], [(('aq', 'OH-'), 1), (('aq', 'H+'), 1)]) / RTLN10:6.3f}   (data_dict 14.0)")

    print("\nE. E0 (V vs SHE) reconstructed, reduction written with H+ and e- (dfG = 0):")
    couples = [
        ("NO3-/NO2-", [(("aq", "NO3-"), 1), (("aq", "H+"), 2)], [(("aq", "NO2-"), 1), (("l", "H2O"), 1)], 2, "0.832 NBS"),
        ("NO2-/NH4+", [(("aq", "NO2-"), 1), (("aq", "H+"), 8)], [(("aq", "NH4+"), 1), (("l", "H2O"), 2)], 6, "0.901 NBS"),
        ("NO3-/NH4+", [(("aq", "NO3-"), 1), (("aq", "H+"), 10)], [(("aq", "NH4+"), 1), (("l", "H2O"), 3)], 8, "0.884 NBS"),
        ("NO2-/NH3(aq)", [(("aq", "NO2-"), 1), (("aq", "H+"), 7)], [(("aq", "NH3"), 1), (("l", "H2O"), 2)], 6, "0.8094 NBS aq"),
        ("NO2-/NH3(g)", [(("aq", "NO2-"), 1), (("aq", "H+"), 7)], [(("g", "NH3"), 1), (("l", "H2O"), 2)], 6, "0.792 typed"),
        ("NO3-/NO(g)", [(("aq", "NO3-"), 1), (("aq", "H+"), 4)], [(("g", "NO"), 1), (("l", "H2O"), 2)], 3, "0.96 typed"),
        ("HNO2/NO(g)", [(("aq", "HNO2"), 1), (("aq", "H+"), 1)], [(("g", "NO"), 1), (("l", "H2O"), 1)], 1, "0.996 typed"),
        ("H+/H2", [(("aq", "H+"), 2)], [(("g", "H2"), 1)], 2, "0 by definition"),
    ]
    for name, r, p, n, ref in couples:
        print(f"     {name:13s} {-dG(r, p) / (n * KJ_PER_EV):7.4f}   ({ref})")
    e = dG([(("aq", "NH3"), 1), (("l", "H2O"), 4)], [(("aq", "NO3-"), 1), (("aq", "H3O+"), 1), (("g", "H2"), 4)])
    print(f"\n   NO3- formation with H3O+ charge reference, NH3(aq) + 4 H2O(l) -> NO3- + H3O+ + 4 H2(g): "
          f"{e / KJ_PER_EV:.4f} eV")


if __name__ == "__main__":
    main()
