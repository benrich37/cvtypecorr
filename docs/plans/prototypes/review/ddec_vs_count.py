"""Reviewer check (read-only): electron-count charge vs DDEC6 adsorbate charge, from the research bias-scan table."""
import polars as pl
df = pl.read_csv("/Users/richb/vs/research/NO3_ads_gen/anl/bias_scan_bonding/slab_regions.csv")
print(df.columns); print(df["kind"].unique().to_list(), df["mol"].unique().to_list(), df["bias"].unique().to_list(), len(df))
df = df.filter(pl.col("kind") == "calc")
VAL = {"NO3": 23, "NO2": 17, "O": 6}
clean = {(r["surf"], r["bias"]): r["N"] for r in df.filter(pl.col("mol") == "clean").iter_rows(named=True)}
rows = []
for r in df.filter(pl.col("mol") != "clean").iter_rows(named=True):
    if (r["surf"], r["bias"]) in clean and r["ddec6 ads"] is not None:
        rows.append((r["mol"], r["surf"], r["bias"], r["config"], VAL[r["mol"]] - (r["N"] - clean[(r["surf"], r["bias"])]), r["ddec6 ads"], VAL[r["mol"]] - r["ads"]))
print(f"{'ads':4s} {'surf':8s} {'bias':7s} {'q_count':>8s} {'q_ddec6':>8s} {'q_lowdin':>9s}  config")
for m, s, b, c, qe, qd, ql in sorted(rows):
    print(f"{m:4s} {s:8s} {b:7s} {qe:+8.2f} {qd:+8.2f} {ql:+9.2f}  {c}")
import numpy as np
for m in VAL:
    for b in ("0V", "n1p0V"):
        v = [(qe, qd) for mm, s, bb, c, qe, qd, ql in rows if mm == m and bb == b]
        if v:
            a = np.array(v); print(f"{m} {b}: n={len(a)}  count {a[:,0].min():+.2f}..{a[:,0].max():+.2f} (mean {a[:,0].mean():+.2f})   DDEC6 {a[:,1].min():+.2f}..{a[:,1].max():+.2f} (mean {a[:,1].mean():+.2f})")
    # change with bias, same surface and config
    d = {}
    for mm, s, b, c, qe, qd, ql in rows:
        if mm == m: d.setdefault((s, c), {})[b] = (qe, qd)
    ch = np.array([[v["n1p0V"][0] - v["0V"][0], v["n1p0V"][1] - v["0V"][1]] for v in d.values() if "0V" in v and "n1p0V" in v])
    if len(ch): print(f"{m}: change 0 V -> -1 V (n={len(ch)}): count mean {ch[:,0].mean():+.2f} (range {ch[:,0].min():+.2f}..{ch[:,0].max():+.2f}),  DDEC6 mean {ch[:,1].mean():+.2f} (range {ch[:,1].min():+.2f}..{ch[:,1].max():+.2f})")

print("\n|clamp(q_count) - clamp(q_ddec6)| on [-1, 0], GC points only (0 V, -1 V):")
cl = lambda x: min(0.0, max(-1.0, x))
for m in ("NO3", "NO2"):
    v = np.array([abs(cl(qe) - cl(qd)) for mm, s, b, c, qe, qd, ql in rows if mm == m and b != "No_bias"])
    raw = np.array([abs(qe - qd) for mm, s, b, c, qe, qd, ql in rows if mm == m and b != "No_bias"])
    print(f"  {m}: n={len(v)}  clamped mean {v.mean():.2f} max {v.max():.2f};  unclamped mean {raw.mean():.2f} max {raw.max():.2f}")
opp = [(m, s) for m in ("NO3", "NO2", "O") for (s, c), v in {(s, c): {b: (qe, qd) for mm, ss, b, cc, qe, qd, ql in rows if mm == m and ss == s and cc == c} for mm, s, b, c, *_ in rows if mm == m}.items()
       if "0V" in v and "n1p0V" in v and (v["n1p0V"][0] - v["0V"][0]) > 0.02 and (v["n1p0V"][1] - v["0V"][1]) < 0]
print("  count charge rises (less negative) from 0 V to -1 V while DDEC6 falls:", opp, f"({len(opp)} of 24 surface/adsorbate pairs)")
