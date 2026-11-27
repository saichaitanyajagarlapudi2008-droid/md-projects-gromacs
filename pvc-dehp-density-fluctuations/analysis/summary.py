"""summary.py -- one table + comparison plots for every out_<label>/ folder.
usage: python3 summary.py     (run in the folder that holds out_OPLS-AA/, out_RESP/, ...)"""
import glob, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

kB = 1.380649e-23

def xvg(path):
    if not os.path.exists(path): return None, None
    leg, rows = [], []
    for l in open(path):
        if l.startswith("&"):          # end of the first data set (e.g. rotacf) -- keep only that one
            break
        if l.startswith("@") and "legend" in l and l.split()[1].startswith("s"):
            leg.append(l.split('"')[1])
        elif l.strip() and l[0] not in "@#":
            rows.append([float(x) for x in l.split()])
    return leg, (np.array(rows) if rows else None)

def col(path, name):
    leg, d = xvg(path)
    if d is None or name not in leg: return None
    return d[:, 1 + leg.index(name)]

def rdf_first_peak(path, cnpath, rmin, rmax):
    """First coordination peak inside [rmin, rmax] nm; NaN if there is no real peak (g < 1.05).
    Coordination number = cumulative count at the first minimum after the peak."""
    _, d = xvg(path)
    if d is None: return (np.nan,) * 3
    r, g = d[:, 0], d[:, 1]
    w = np.where((r >= rmin) & (r <= rmax))[0]
    i = w[np.argmax(g[w])]
    if g[i] < 1.05: return (np.nan,) * 3
    span = max(5, int(0.3 / (r[1] - r[0])))
    j = i + np.argmin(g[i:i + span])
    _, c = xvg(cnpath)
    cn = np.interp(r[j], c[:, 0], c[:, 1]) if c is not None else np.nan
    return r[i], g[i], cn

systems = sorted(d[4:] for d in glob.glob("out_*") if os.path.isdir(d))
if not systems: raise SystemExit("no out_<label>/ folders here -- run analyze_all.sh first")
rows, extra = {}, {}
for s in systems:
    o = f"out_{s}/"; R = {}
    rho = col(o + "dens_vol.xvg", "Density"); V = col(o + "dens_vol.xvg", "Volume"); T = col(o + "dens_vol.xvg", "Temperature")
    R["density (kg/m3)"] = rho.mean() if rho is not None else np.nan
    baro = open(o + "barostat.txt").read().strip() if os.path.exists(o + "barostat.txt") else "?"
    if V is not None and T is not None and baro.lower() in ("c-rescale", "parrinello-rahman", "mttk"):
        Vm3 = V * 1e-27
        R["bulk modulus K_T (GPa)"] = kB * T.mean() * Vm3.mean() / Vm3.var() / 1e9
    else:
        R["bulk modulus K_T (GPa)"] = np.nan   # Berendsen gives wrong volume fluctuations
    R["barostat"] = baro
    for pair, nm in [("PVC-DEHP", "PVC-DEHP")]:
        for typ in ("Coul-SR", "LJ-SR"):
            v = col(o + "groupE.xvg", f"{typ}:{nm}")
            R[f"{typ} {pair} per DEHP (kJ/mol)"] = v.mean() / 34 if v is not None else np.nan
    for key, lab, lo, hi in [("Cl_Ocarb", "Cl...O=C", 0.25, 0.6), ("Ocarb_HPVC", "O=C...H(PVC)", 0.2, 0.45),
                             ("Cl_Oester", "Cl...O(ester)", 0.25, 0.6), ("DEHP_DEHP", "DEHP-DEHP COM", 0.4, 1.6)]:
        rp, gp, cn = rdf_first_peak(o + f"rdf_{key}.xvg", o + f"cn_{key}.xvg", lo, hi)
        R[f"g(r) {lab}: peak r (nm)"] = rp; R[f"g(r) {lab}: peak height"] = gp; R[f"g(r) {lab}: coord. no."] = cn
    _, ac = xvg(o + "clust/avclust.xvg"); _, mc = xvg(o + "clust/maxclust.xvg")
    R["DEHP mean cluster size"] = ac[:, 1].mean() if ac is not None else np.nan
    R["DEHP largest cluster"] = mc[:, 1].mean() if mc is not None else np.nan
    _, fv = xvg(o + "freevolume.xvg")
    R["free volume (%)"] = fv[:, 1].mean() if fv is not None else np.nan
    cs = {}
    if os.path.exists(o + "chainshape.dat"):
        for l in open(o + "chainshape.dat"):
            k, v = l.rstrip("\n").split("\t"); cs[k] = float(v)
    for k in ("PVC Rg (nm)", "PVC end-to-end (nm)", "DEHP Rg (nm)"):
        R[k] = cs.get(k, np.nan)
    # rotation: time for P2 correlation to fall to 1/e (or its value at the end)
    _, rc = xvg(o + "rotacf_P2.xvg")
    if rc is not None:
        below = np.where(rc[:, 1] < np.exp(-1))[0]
        R["ring P2 tau_1/e (ps)"] = rc[below[0], 0] if len(below) else np.nan
        R["ring P2 at 1 ns"] = np.interp(1000, rc[:, 0], rc[:, 1])
        extra.setdefault("rot", {})[s] = rc
    # non-Gaussian parameter and van Hove from DEHP COM positions
    _, cm = xvg(o + "dehp_com.xvg")
    if cm is not None:
        t = cm[:, 0] - cm[0, 0]; X = cm[:, 1:].reshape(len(t), -1, 3)
        dt = t[1] - t[0]
        lags = np.unique(np.round(np.logspace(0, np.log10(len(t) // 2), 25)).astype(int))
        a2 = []
        for k in lags:
            d2 = ((X[k:] - X[:-k]) ** 2).sum(-1).ravel()
            a2.append(3 * (d2 ** 2).mean() / (5 * d2.mean() ** 2) - 1)
        a2 = np.array(a2)
        R["non-Gaussian alpha2 max"] = a2.max(); R["alpha2 peak lag (ps)"] = lags[a2.argmax()] * dt
        extra.setdefault("a2", {})[s] = (lags * dt, a2)
        k = max(1, int(round(1000 / dt)))
        if k < len(t):
            extra.setdefault("vh", {})[s] = np.sqrt(((X[k:] - X[:-k]) ** 2).sum(-1).ravel())
    rows[s] = R

keys = list(next(iter(rows.values())).keys())
w = max(len(k) for k in keys) + 2
print("".ljust(w) + "".join(f"{s:>14}" for s in systems))
for k in keys:
    vals = [rows[s].get(k, np.nan) for s in systems]
    print(k.ljust(w) + "".join(f"{v:>14}" if isinstance(v, str) else f"{v:14.4g}" for v in vals))
print("\nnotes: g(r) rows = first contact peak (nan = no peak above 1.05 in the contact range);\n       energies are short-range only (PME reciprocal space is not split by group);"
      "\n       bulk modulus only for C-rescale / Parrinello-Rahman runs (Berendsen -> nan);"
      "\n       RESP started from a LigParGen-equilibrated 300 K structure (not independently equilibrated).")

plt.rcParams.update({"font.size": 12})
fig, axs = plt.subplots(2, 2, figsize=(11, 8))
for ax, (key, lab) in zip(axs.ravel(), [("Cl_Ocarb", "Cl···O=C"), ("Ocarb_HPVC", "O=C···H (PVC)"),
                                         ("Cl_Oester", "Cl···O (ester)"), ("DEHP_DEHP", "DEHP–DEHP (COM)")]):
    for s in systems:
        _, d = xvg(f"out_{s}/rdf_{key}.xvg")
        if d is not None: ax.plot(d[:, 0], d[:, 1], lw=1.8, label=s)
    ax.set_title(lab); ax.set_xlabel("r (nm)"); ax.set_ylabel("g(r)"); ax.set_xlim(0, 1.2 if key != "DEHP_DEHP" else 2.5)
axs[0, 0].legend(frameon=False)
fig.tight_layout(); fig.savefig("rdfs.png", dpi=180)

fig, axs = plt.subplots(1, 3, figsize=(15, 4.5))
for s, (tl, a2) in extra.get("a2", {}).items(): axs[0].semilogx(tl, a2, lw=2, label=s)
axs[0].set_xlabel("lag (ps)"); axs[0].set_ylabel("α₂(t)"); axs[0].set_title("Non-Gaussian parameter (DEHP COM)")
for s, rc in extra.get("rot", {}).items(): axs[1].semilogx(rc[1:, 0], rc[1:, 1], lw=2, label=s)
axs[1].set_xlabel("lag (ps)"); axs[1].set_ylabel("C₂(t)"); axs[1].set_title("Ring orientation P2 correlation")
for s, r in extra.get("vh", {}).items():
    h, e = np.histogram(r, bins=60, density=True); c = 0.5 * (e[1:] + e[:-1])
    axs[2].plot(c, h, lw=2, label=s)
axs[2].set_xlabel("displacement in 1 ns (nm)"); axs[2].set_ylabel("probability density"); axs[2].set_title("Self van Hove, 1 ns lag")
for a in axs: a.legend(frameon=False)
fig.tight_layout(); fig.savefig("dynamics.png", dpi=180)
print("saved rdfs.png, dynamics.png")
