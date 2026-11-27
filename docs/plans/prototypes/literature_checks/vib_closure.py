"""Closure couples (corrected) with and without vib in the DFT energies: identical if the rigid fit absorbs vib."""
import sys
sys.path.insert(0, sys.argv[1])
import energies as en, fit_corrections as fc
out = {}
for tags in (en.TAGS, (*en.TAGS, "vib")):
    fc.TAGS = tags
    fc.molecule_G = lambda s, b, c=None, t=tags: en.molecule_G(s, b, c, tags=t)
    corrs = fc.fit_corrections()[0]
    out[tags] = [(r["couple"], r["corrected_V"], r["raw_V"]) for r in fc.closure_checks(corrs)]
for (c, a, ra), (_, b, rb) in zip(*out.values()):
    print(f"{c:12s} corrected: no vib {a:.4f}  vib {b:.4f}  diff {1000*(b-a):+.2f} mV   (raw: {ra:.3f} vs {rb:.3f})")
