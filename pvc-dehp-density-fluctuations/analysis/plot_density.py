"""
Slide-ready density vs time plot.
Usage:  python3 plot_density.py density.xvg  [equil_start_ps]
Input: two columns (time in ps, density in kg/m^3); lines starting with # or @ are skipped,
so a gmx energy .xvg works directly. If you have the MDAnalysis arrays instead, save them with
np.savetxt("density.dat", np.column_stack([t, rho])) and pass density.dat.
"""
import sys
import numpy as np
import matplotlib.pyplot as plt

fname = sys.argv[1]
t0 = float(sys.argv[2]) if len(sys.argv) > 2 else 1000.0   # start of averaging window, ps

rows = [l.split()[:2] for l in open(fname) if l.strip() and l[0] not in "#@"]
t, rho = np.array(rows, dtype=float).T
t_ns = t / 1000

mask = t >= t0
mean, std = rho[mask].mean(), rho[mask].std()

# running average over ~100 ps to show the trend under the noise
dt = t[1] - t[0]
w = max(1, int(100 / dt))
run = np.convolve(rho, np.ones(w) / w, mode="valid")
t_run = t_ns[w // 2 : w // 2 + len(run)]

plt.rcParams.update({"font.size": 16})
fig, ax = plt.subplots(figsize=(10, 5.5))
ax.plot(t_ns, rho, color="#9bb3d1", lw=0.8, label="instantaneous")
ax.plot(t_run, run, color="#183965", lw=2, label="100 ps running mean")
ax.axhline(mean, color="#c0392b", ls="--", lw=1.5,
           label=f"mean after {t0/1000:g} ns: {mean:.0f} ± {std:.0f} kg/m³")

ax.set_ylim(mean - 40, mean + 25)          # zoom on the plateau; the initial compression is cut off
ax.set_xlim(0, t_ns.max())
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Density (kg/m³)")
ax.set_title("PVC/DEHP density at 300 K")
ax.legend(frameon=False, fontsize=13, loc="lower right")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

fig.tight_layout()
out = fname.rsplit(".", 1)[0] + "_slide.png"
fig.savefig(out, dpi=200)
print(f"mean = {mean:.1f} kg/m3, std = {std:.1f}, saved {out}")
