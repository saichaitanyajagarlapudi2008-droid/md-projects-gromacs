"""
Slide plots for DEHP diffusion from the run_windows.sh output (msd_T590.xvg ... msd_T310.xvg).
Usage:  python3 plot_diffusion_slide.py            (run in the folder with the msd_T*.xvg files)
Makes:  msd_loglog_slide.png   - log-log MSD for a few temperatures with a slope-1 guide
        arrhenius_slide.png    - ln D vs 1000/T; diffusive windows filled and fitted, subdiffusive hollow
Same analysis as arrhenius.py: D and alpha from 10-50 % of each window, alpha < 0.9 = subdiffusive.
"""
import glob, re
import numpy as np
import matplotlib.pyplot as plt

R = 8.314e-3  # kJ/mol/K

def load(f):
    rows = [l.split()[:2] for l in open(f) if l.strip() and l[0] not in "#@"]
    t, msd = np.array(rows, dtype=float).T
    return t - t[0], msd           # time from window start (ps), MSD (nm^2)

data = {}
for f in glob.glob("msd_T*.xvg"):
    T = int(re.search(r"msd_T(\d+)\.xvg", f).group(1))
    data[T] = load(f)
if not data:
    raise SystemExit("No msd_T*.xvg files here - run this in the folder where run_windows.sh wrote them.")

Ts, Ds, alphas = [], [], []
for T in sorted(data):
    t, msd = data[T]
    m = (t >= 0.1 * t.max()) & (t <= 0.5 * t.max()) & (msd > 0)
    slope = np.polyfit(t[m], msd[m], 1)[0]
    alpha = np.polyfit(np.log(t[m]), np.log(msd[m]), 1)[0]
    D = slope / 6 * 1e-2           # nm^2/ps -> cm^2/s
    Ts.append(T); Ds.append(D); alphas.append(alpha)
    print(f"T = {T} K   alpha = {alpha:.2f}   D = {D:.3e} cm2/s")
Ts, Ds, alphas = map(np.array, (Ts, Ds, alphas))

plt.rcParams.update({"font.size": 16})

# ---- log-log MSD ----
show = [T for T in (570, 490, 430, 370, 310) if T in data]
cols = plt.cm.coolwarm(np.linspace(1, 0, len(show)))
fig, ax = plt.subplots(figsize=(10, 5.5))
for T, c in zip(show, cols):
    t, msd = data[T]
    m = (t > 0) & (msd > 0)
    a = alphas[Ts == T][0]
    ax.loglog(t[m], msd[m], color=c, lw=2, label=f"{T} K  (α = {a:.2f})")
tg = np.array([20, 2000])
t590, msd590 = data[show[0]]
ref = np.interp(200, t590, msd590)
ax.loglog(tg, ref * tg / 200 * 0.5, "k--", lw=1.2, label="slope 1 (diffusive)")
ax.set_xlabel("Lag time (ps)")
ax.set_ylabel("MSD of DEHP (nm²)")
ax.set_title("DEHP mean-squared displacement along the cooling run")
ax.legend(frameon=False, fontsize=12, loc="upper left")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig("msd_loglog_slide.png", dpi=200)

# ---- Arrhenius ----
ok = alphas >= 0.9
x = 1000 / Ts
p = np.polyfit(x[ok], np.log(Ds[ok]), 1)
Ea = -p[0] * 1000 * R
fig, ax = plt.subplots(figsize=(10, 5.5))
ax.plot(x[ok], np.log(Ds[ok]), "o", color="#183965", ms=8, label="diffusive (α ≥ 0.9), fitted")
ax.plot(x[~ok], np.log(Ds[~ok]), "o", mfc="none", mec="#183965", ms=8, label="subdiffusive (α < 0.9), not fitted")
xf = np.linspace(x[ok].min() - 0.05, x[ok].max() + 0.05, 20)
ax.plot(xf, np.polyval(p, xf), "--", color="#c0392b", lw=1.5, label=f"Arrhenius fit: Ea ≈ {Ea:.0f} kJ/mol")
ax.set_xlabel("1000 / T (K⁻¹)")
ax.set_ylabel("ln D  (D in cm²/s)")
ax.set_title("DEHP diffusion coefficient vs temperature")
ax.legend(frameon=False, fontsize=13, loc="lower left")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig("arrhenius_slide.png", dpi=200)
print(f"Ea (alpha >= 0.9 windows only) = {Ea:.1f} kJ/mol; saved msd_loglog_slide.png, arrhenius_slide.png")
