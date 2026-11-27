"""Compare DEHP diffusion across charge sets from gmx msd output.
usage: python3 d_compare.py msd_OPLS-AA.xvg msd_RESP.xvg msd_LigParGen.xvg
For each: log-log slope alpha and D over 10-50 % of the longest lag (same rule as
arrhenius.py), a Fickian flag, and the MSD at fixed lags (a model-free mobility
measure that stays meaningful when the motion is sub-diffusive)."""
import sys, re
import numpy as np
import matplotlib.pyplot as plt

def load(f):
    rows = [l.split()[:2] for l in open(f) if l.strip() and l[0] not in "#@"]
    t, m = np.array(rows, dtype=float).T
    return t - t[0], m

print(f"{'system':<11}{'alpha':>7}{'D (cm2/s)':>13}  status        MSD(100 ps)  MSD(1 ns)  [nm2]")
plt.rcParams.update({"font.size": 15})
fig, ax = plt.subplots(figsize=(9, 5.5))
for f in sys.argv[1:]:
    lab = re.sub(r"^msd_|\.xvg$", "", f.split("/")[-1])
    t, msd = load(f)
    w = (t >= 0.1 * t.max()) & (t <= 0.5 * t.max()) & (msd > 0)
    alpha = np.polyfit(np.log(t[w]), np.log(msd[w]), 1)[0]
    D = np.polyfit(t[w], msd[w], 1)[0] / 6 * 1e-2          # nm2/ps -> cm2/s
    status = "Fickian" if alpha >= 0.9 else "SUB-DIFFUSIVE"
    m100, m1000 = np.interp(100, t, msd), np.interp(1000, t, msd)
    print(f"{lab:<11}{alpha:7.2f}{D:13.3e}  {status:<13}{m100:10.4f}{m1000:11.4f}")
    k = t > 0
    ax.loglog(t[k], msd[k], lw=2, label=f"{lab} (α = {alpha:.2f})")
tg = np.array([10, 1000]); ax.loglog(tg, 1e-3 * tg, "k--", lw=1, label="slope 1")
ax.set_xlabel("Lag time (ps)"); ax.set_ylabel("DEHP MSD (nm²)")
ax.set_title("DEHP mobility at 300 K by charge set")
ax.legend(frameon=False, fontsize=12)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig("msd_compare.png", dpi=200)
print("\nIf a row says SUB-DIFFUSIVE, its D is only an apparent value: compare the MSD columns instead.")
print("saved msd_compare.png")
