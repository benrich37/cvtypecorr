"""What ATcT exposes about provenance (prototype for ../../experimental_data.md, section on tags).

The main v1.202 table has no provenance column. Each species page lists its top contributors (share %, reaction,
measured quantity, reference label). This fetches a few pages (not pinned: informational only), prints the table,
and shows that a method-token heuristic for "theory share" misses theory papers cited by author and year
(Dixon 2006 and Klippenstein 2017 are ab initio, as their bibliography titles say).

Run: python -I probe_atct_provenance.py
"""
import html
import re
import urllib.request

BASE = "https://atct.anl.gov/Thermochemical%20Data/version%201.202/species/?species_number="
PAGES = {"NH3 (g)": 35, "NH2O (g)": 269, "NOH (g)": 1085, "NH3O (g)": 1232, "HNOH (g)": 3329}
THEORY_TOKENS = re.compile(r"\b(W[1-4]\w*|G[2-4]\w*|CBS\w*|CCSD\w*|HEAT\w*|FPD|ANL\d\w*|MRCI\w*|B3LYP\w*)\b")


def contributors(number: int) -> list[tuple[float, str, str, str]]:
    req = urllib.request.Request(BASE + str(number), headers={"User-Agent": "python-urllib (cvtypecorr data probe)"})
    page = urllib.request.urlopen(req, timeout=60).read().decode("utf-8", errors="replace")
    out = []
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", page, flags=re.S | re.I):
        c = [re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", x))).strip()
             for x in re.findall(r"<td[^>]*>(.*?)</td>", row, flags=re.S | re.I)]
        if len(c) == 5 and re.match(r"^\d+(\.\d+)?$", c[0]):
            out.append((float(c[0]), c[2], c[3], c[4]))
    return out


for name, number in PAGES.items():
    rows = contributors(number)
    token_share = sum(p for p, _, _, ref in rows if THEORY_TOKENS.search(ref))
    print(f"\n{name}: {len(rows)} contributors, {sum(p for p, *_ in rows):.1f}% listed, "
          f"method-token 'theory share' {token_share:.1f}%")
    for p, rxn, q, ref in rows[:6]:
        print(f"   {p:5.1f}%  {rxn:40.40s}  {q:45.45s}  {ref}")
