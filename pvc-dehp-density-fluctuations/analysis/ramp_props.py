"""ramp_props.py -- collect per-window properties along the cooling ramp and plot them vs T.
Run inside ramp_out/ (ramp_props.sh does this). Reads:
  fv_T*.xvg, msd_pvcC_T*.xvg, rot_T*.xvg (here); msd_dehp_T*.xvg (DEHP COM, this run);
  ../dens_temp.xvg (Density + Temperature); ref.gro + nojump.xtc (for the non-Gaussian parameter)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TCS = [590, 570, 550, 530, 510, 490, 470, 450, 430, 410, 390, 370, 350, 330, 310]

def xvg(path):
    if not os.path.exists(path): return None
    rows = []
    for l in open(path):
        if l.startswith("&"): break
        if l.strip() and l[0] not in "@#":
            rows.append([float(x) for x in l.split()])
    return np.array(rows) if rows else None

def msd_stats(path, lag=1000.0):
    d = xvg(path)
    if d is None: return np.nan, np.nan, np.nan
    t, m = d[:, 0] - d[0, 0], d[:, 1]
    w = (t >= 0.1 * t.max()) & (t <= 0.5 * t.max()) & (m > 0)
    alpha = np.polyfit(np.log(t[w]), np.log(m[w]), 1)[0]
    D = np.polyfit(t[w], m[w], 1)[0] / 6 * 1e-2
    return np.interp(lag, t, m), alpha, D

def hinge(x, y):
    """Two straight lines meeting at a break point: scan the break, return (x_break, p_low, p_high)."""
    o = np.argsort(x); x, y = x[o], y[o]; best = None
    for k in range(3, len(x) - 3):
        p1 = np.polyfit(x[:k], y[:k], 1); p2 = np.polyfit(x[k:], y[k:], 1)
        sse = ((np.polyval(p1, x[:k]) - y[:k]) ** 2).sum() + ((np.polyval(p2, x[k:]) - y[k:]) ** 2).sum()
        if best is None or sse < best[0]: best = (sse, p1, p2)
    _, p1, p2 = best
    return (p2[1] - p1[1]) / (p1[0] - p2[0]), p1, p2

R = {k: [] for k in ["T", "FFV", "DEHP_MSD1ns", "DEHP_alpha", "DEHP_D", "PVC_MSD1ns", "PVC_alpha",
                     "ratio", "rot_P2_500ps", "rot_tau"]}
for Tc in TCS:
    fv = xvg(f"fv_T{Tc}.xvg")
    m_d, a_d, D_d = msd_stats(f"msd_dehp_T{Tc}.xvg")   # DEHP COM, this run
    m_p, a_p, _ = msd_stats(f"msd_pvcC_T{Tc}.xvg")
    rc = xvg(f"rot_T{Tc}.xvg")
    if rc is not None:
        p500 = np.interp(500, rc[:, 0], rc[:, 1]); below = np.where(rc[:, 1] < np.exp(-1))[0]
        tau = rc[below[0], 0] if len(below) else np.nan
    else:
        p500 = tau = np.nan
    for k, v in zip(R, [Tc, fv[:, 1].mean() if fv is not None else np.nan, m_d, a_d, D_d, m_p, a_p,
                        m_d / m_p if m_p else np.nan, p500, tau]):
        R[k].append(v)
R = {k: np.array(v, dtype=float) for k, v in R.items()}

# ---- non-Gaussian parameter alpha2 of DEHP centres of mass, per window ----
a2_max = np.full(len(TCS), np.nan); a2_100 = np.full(len(TCS), np.nan)
try:
    import MDAnalysis as mda
    u = mda.Universe("ref.gro", "nojump.xtc")
    dehp = u.select_atoms("resname DEHP UNK")
    times, coms = [], []
    for ts in u.trajectory:
        times.append(ts.time); coms.append(dehp.center_of_mass(compound="residues") / 10.0)
    times, coms = np.array(times), np.array(coms)
    dt = times[1] - times[0]
    for i, Tc in enumerate(TCS):
        b = (600 - (Tc + 10)) * 1000 / 6; e = (600 - (Tc - 10)) * 1000 / 6
        X = coms[(times >= b) & (times <= e)]
        vals = {}
        for lag in [10, 30, 100, 300, 1000]:
            k = int(round(lag / dt))
            if k >= len(X): continue
            d2 = ((X[k:] - X[:-k]) ** 2).sum(-1).ravel()
            vals[lag] = 3 * (d2 ** 2).mean() / (5 * d2.mean() ** 2) - 1
        if vals:
            a2_max[i] = max(vals.values()); a2_100[i] = vals.get(100, np.nan)
except Exception as ex:
    print("non-Gaussian parameter skipped:", ex)

# ---- density: Tg and thermal expansion coefficients (300-500 K fit, as in the report) ----
dens = xvg("../dens_temp.xvg"); Tg_rho = aG = aM = np.nan
if dens is not None:
    a, b = dens[:, 1], dens[:, 2]
    rho, T = (a, b) if a.mean() > b.mean() else (b, a)
    edges = np.arange(300, 601, 10); Tb, rb = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (T >= lo) & (T < hi)
        if m.sum() > 5: Tb.append(T[m].mean()); rb.append(rho[m].mean())
    Tb, rb = np.array(Tb), np.array(rb); m = Tb <= 500
    Tg_rho, p1, p2 = hinge(Tb[m], rb[m])
    rg = np.polyval(p1, Tg_rho)
    aG, aM = -p1[0] / rg, -p2[0] / rg        # 1/K

ok = np.isfinite(R["FFV"])
Tg_fv = hinge(R["T"][ok], R["FFV"][ok])[0] if ok.sum() > 7 else np.nan
if not (R["T"].min() + 20 <= Tg_fv <= R["T"].max() - 20):
    Tg_fv = np.nan        # break point outside the data = no kink
T_a2 = R["T"][np.nanargmax(a2_max)] if np.isfinite(a2_max).any() else np.nan

# ---- table ----
with open("ramp_table.txt", "w") as f:
    hdr = f"{'T(K)':>5} {'FFV%':>6} {'DEHP MSD1ns':>11} {'a_DEHP':>6} {'PVC-C MSD1ns':>12} {'a_PVC':>6} {'ratio':>6} {'a2max':>6} {'P2(500ps)':>9} {'tau_rot':>8}"
    print(hdr); f.write(hdr + "\n")
    for i in range(len(TCS)):
        line = (f"{R['T'][i]:5.0f} {R['FFV'][i]:6.2f} {R['DEHP_MSD1ns'][i]:11.4f} {R['DEHP_alpha'][i]:6.2f} "
                f"{R['PVC_MSD1ns'][i]:12.4f} {R['PVC_alpha'][i]:6.2f} {R['ratio'][i]:6.2f} {a2_max[i]:6.2f} "
                f"{R['rot_P2_500ps'][i]:9.3f} {R['rot_tau'][i]:8.0f}")
        print(line); f.write(line + "\n")
    summ = (f"\nTg from density (300-500 K two-line fit): {Tg_rho:.0f} K"
            f"\nthermal expansion coefficient, glass: {aG*1e4:.2f} x 10^-4 /K ; melt: {aM*1e4:.2f} x 10^-4 /K"
            f"\nTg from free-volume kink: {Tg_fv:.0f} K (nan = free volume falls smoothly, no kink)"
            f"\npeak of non-Gaussian parameter at: {T_a2:.0f} K"
            f"\n(ratio = DEHP centre-of-mass MSD / PVC backbone-carbon MSD at 1 ns lag)")
    print(summ); f.write(summ + "\n")

# ---- plots ----
plt.rcParams.update({"font.size": 12})
fig, ax = plt.subplots(2, 3, figsize=(16, 9)); ax = ax.ravel()
T = R["T"]
ax[0].plot(T, R["FFV"], "o-", color="#183965"); ax[0].set_ylabel("free volume (%)")
if np.isfinite(Tg_fv): ax[0].axvline(Tg_fv, ls=":", color="grey"); ax[0].text(Tg_fv + 5, np.nanmin(R["FFV"]), f"kink ≈ {Tg_fv:.0f} K")
ax[0].set_title("Free volume (probe radius 0)")
good = np.isfinite(R["DEHP_D"]) & np.isfinite(R["FFV"]) & (R["DEHP_alpha"] >= 0.9)
ax[1].plot(1 / R["FFV"], np.log(R["DEHP_MSD1ns"]), "o", mfc="none", mec="#183965", label="all windows (MSD at 1 ns)")
ax[1].plot(1 / R["FFV"][good], np.log(R["DEHP_MSD1ns"][good]), "o", color="#183965", label="diffusive windows")
ax[1].set_xlabel("1 / free volume (1/%)"); ax[1].set_ylabel("ln MSD_DEHP(1 ns)"); ax[1].set_title("Free-volume test"); ax[1].legend(frameon=False, fontsize=10)
ax[2].semilogy(T, R["DEHP_MSD1ns"], "o-", label="DEHP (COM)"); ax[2].semilogy(T, R["PVC_MSD1ns"], "s-", label="PVC backbone C")
ax2b = ax[2].twinx(); ax2b.plot(T, R["ratio"], "k--", lw=1); ax2b.set_ylabel("ratio DEHP / PVC", fontsize=10)
ax[2].set_ylabel("MSD at 1 ns (nm²)"); ax[2].set_title("DEHP vs PVC mobility"); ax[2].legend(frameon=False, fontsize=10, loc="lower right")
ax[3].plot(T, a2_max, "o-", color="#c0392b"); ax[3].set_ylabel("max non-Gaussian α₂"); ax[3].set_title("Dynamic heterogeneity")
ax[4].plot(T, R["rot_P2_500ps"], "o-", color="#e67e22"); ax[4].set_ylabel("ring P2 correlation at 500 ps"); ax[4].set_title("Ring rotation")
if dens is not None:
    ax[5].plot(Tb, rb, "o", color="#183965"); x1 = np.linspace(300, Tg_rho + 30, 20); x2 = np.linspace(Tg_rho - 30, 500, 20)
    ax[5].plot(x1, np.polyval(p1, x1), "--", color="#c0392b", label=f"glass α = {aG*1e4:.1f}×10⁻⁴ /K")
    ax[5].plot(x2, np.polyval(p2, x2), "--", color="#e67e22", label=f"melt α = {aM*1e4:.1f}×10⁻⁴ /K")
    ax[5].set_ylabel("density (kg/m³)"); ax[5].set_title(f"Expansion; Tg ≈ {Tg_rho:.0f} K"); ax[5].legend(frameon=False, fontsize=10)
for a in ax:
    if a is not ax[1]: a.set_xlabel("T (K)")
    for s in ("top", "right"):
        if a is not ax[2]: a.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig("ramp_properties.png", dpi=180)
print("saved ramp_out/ramp_table.txt and ramp_out/ramp_properties.png")
