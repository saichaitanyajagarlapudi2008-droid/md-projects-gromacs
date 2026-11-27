"""
Density vs temperature from the slow-cool run, with a two-line fit for Tg.
Usage:  python3 plot_density_T.py dens_temp.xvg
Input: gmx energy output with columns  time  density  temperature
(select Density first, then Temperature, so the columns come in that order).
"""
import sys
import numpy as np
import matplotlib.pyplot as plt

rows = [l.split()[:3] for l in open(sys.argv[1]) if l.strip() and l[0] not in "#@"]
t, a, b = np.array(rows, dtype=float).T
# gmx energy writes terms in .edr order, not selection order: density is the column in the ~1000s
rho, T = (a, b) if a.mean() > b.mean() else (b, a)

# average into 10 K bins so each point is a block average along the cooling ramp
edges = np.arange(300, 601, 10)
Tb, rb, eb = [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (T >= lo) & (T < hi)
    if m.sum() > 5:
        Tb.append(T[m].mean()); rb.append(rho[m].mean()); eb.append(rho[m].std() / np.sqrt(m.sum()))
Tb, rb, eb = map(np.array, (Tb, rb, eb))

def two_line_fit(Tx, rx):
    """Scan the break point, keep the pair of lines with the lowest total squared error."""
    best = None
    for k in range(4, len(Tx) - 4):
        lo, hi = slice(0, k), slice(k, None)
        p1 = np.polyfit(Tx[lo], rx[lo], 1); p2 = np.polyfit(Tx[hi], rx[hi], 1)
        sse = ((np.polyval(p1, Tx[lo]) - rx[lo])**2).sum() + ((np.polyval(p2, Tx[hi]) - rx[hi])**2).sum()
        if best is None or sse < best[0]:
            best = (sse, p1, p2)
    _, p1, p2 = best
    return (p2[1] - p1[1]) / (p1[0] - p2[0]), p1, p2   # Tg = where the two lines cross

# sensitivity check: how much does Tg move when the melt side of the fit is cut at different T?
print("upper fit limit (K)   Tg (K)")
for Tmax in (450, 500, 550, 600):
    m = Tb <= Tmax
    print(f"      {Tmax}            {two_line_fit(Tb[m], rb[m])[0]:.0f}")

Tmax = float(sys.argv[2]) if len(sys.argv) > 2 else 600
m = Tb <= Tmax
Tg, p1, p2 = two_line_fit(Tb[m], rb[m])

plt.rcParams.update({"font.size": 16})
fig, ax = plt.subplots(figsize=(10, 5.5))
ax.errorbar(Tb[m], rb[m], yerr=eb[m], fmt="o", color="#183965", ms=6, capsize=3, label="10 K block averages (fitted)")
if (~m).any():
    ax.plot(Tb[~m], rb[~m], "o", mfc="none", mec="#183965", ms=6, label=f"not fitted (> {Tmax:g} K)")
Tl = np.linspace(300, Tg + 40, 50); Th = np.linspace(Tg - 40, Tmax, 50)
ax.plot(Tl, np.polyval(p1, Tl), "--", color="#c0392b", lw=1.5, label="glass fit")
ax.plot(Th, np.polyval(p2, Th), "--", color="#e67e22", lw=1.5, label="melt fit")
ax.axvline(Tg, color="grey", ls=":", lw=1.5)
ax.text(Tg + 5, rb.max() - 5, f"Tg ≈ {Tg:.0f} K", fontsize=15)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("Density (kg/m³)")
ax.set_title("PVC/DEHP density on cooling (600 → 300 K, 50 ns)")
ax.legend(frameon=False, fontsize=13, loc="upper right")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig("density_vs_T_slide.png", dpi=200)
print(f"Tg (line crossing) = {Tg:.1f} K; saved density_vs_T_slide.png")
