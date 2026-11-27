"""MSD at a fixed lag in each block, per charge set: mean +/- standard error."""
import glob, re
import numpy as np
LAG = 500.0   # ps: well inside a 2.33 ns block (<= ~20 % of it), so plenty of time origins
res = {}
for f in sorted(glob.glob("msdblk_*_b*.xvg")):
    lab, b = re.match(r"msdblk_(.+)_b(\d)\.xvg", f).groups()
    rows = [l.split()[:2] for l in open(f) if l.strip() and l[0] not in "#@"]
    t, m = np.array(rows, dtype=float).T
    res.setdefault(lab, {})[int(b)] = np.interp(LAG, t - t[0], m)
print(f"DEHP MSD at {LAG:.0f} ps lag (nm^2), per block\n")
print(f"{'system':<11}" + "".join(f"{'block '+str(b):>10}" for b in range(3)) + f"{'mean':>10}{'SE':>9}")
for lab, d in res.items():
    v = np.array([d[b] for b in sorted(d)])
    se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else float("nan")
    print(f"{lab:<11}" + "".join(f"{x:10.4f}" for x in v) + f"{v.mean():10.4f}{se:9.4f}")
order = [sorted(res, key=lambda k: res[k][b], reverse=True) for b in range(3) if all(b in res[k] for k in res)]
print("\nranking (most -> least mobile) in each block:")
for b, o in enumerate(order): print(f"  block {b}: " + " > ".join(o))
print("\nSame ranking in every block and non-overlapping mean +/- 2 SE -> the difference is real.")
