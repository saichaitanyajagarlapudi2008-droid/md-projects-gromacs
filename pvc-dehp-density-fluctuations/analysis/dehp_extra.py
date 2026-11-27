"""dehp_extra.py -- DEHP clustering and centre-of-mass positions with MDAnalysis
(replaces gmx clustsize and gmx traj, which failed in GROMACS 2026).
usage (inside an out_<label>/ folder made by analyze_all.sh):
    python3 ../dehp_extra.py <trajectory.xtc> [skip_ps]
needs ref.gro and nojump.xtc in the folder (both written by analyze_all.sh).
writes clust/avclust.xvg, clust/maxclust.xvg (sizes in DEHP molecules) and dehp_com.xvg."""
import sys, os
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

xtc = sys.argv[1]
skip = float(sys.argv[2]) if len(sys.argv) > 2 else 1000.0
CUT = 3.5          # Angstrom: two DEHP molecules are in contact if any atoms are within 0.35 nm
STRIDE_PS = 50.0   # clustering every 50 ps is plenty

os.makedirs("clust", exist_ok=True)

# ---- clustering (wrapped trajectory is fine: capped_distance applies PBC) ----
u = mda.Universe("ref.gro", xtc)
dehp = u.select_atoms("resname UNK")
mol_of_atom = np.searchsorted(np.unique(dehp.resindices), dehp.resindices)
nmol = mol_of_atom.max() + 1
out_av, out_max, last = [], [], -1e9
for ts in u.trajectory:
    if ts.time < skip or ts.time - last < STRIDE_PS:
        continue
    last = ts.time
    pairs = capped_distance(dehp.positions, dehp.positions, max_cutoff=CUT,
                            box=ts.dimensions, return_distances=False)
    a, b = mol_of_atom[pairs[:, 0]], mol_of_atom[pairs[:, 1]]
    keep = a != b
    g = coo_matrix((np.ones(keep.sum()), (a[keep], b[keep])), shape=(nmol, nmol))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    out_av.append((ts.time, sizes.mean())); out_max.append((ts.time, sizes.max()))
np.savetxt("clust/avclust.xvg", out_av, header="time(ps) mean DEHP cluster size (molecules)", fmt="%.3f")
np.savetxt("clust/maxclust.xvg", out_max, header="time(ps) largest DEHP cluster (molecules)", fmt="%.3f")
print(f"clusters: {len(out_av)} frames, {nmol} DEHP; mean size {np.mean([x[1] for x in out_av]):.2f}, "
      f"largest {np.mean([x[1] for x in out_max]):.1f} molecules")

# ---- centre-of-mass positions from the unwrapped (nojump) trajectory --------
u2 = mda.Universe("ref.gro", "nojump.xtc")
d2 = u2.select_atoms("resname UNK")
rows = []
for ts in u2.trajectory:
    if ts.time < skip:
        continue
    com = d2.center_of_mass(compound="residues") / 10.0   # Angstrom -> nm
    rows.append(np.concatenate([[ts.time], com.ravel()]))
np.savetxt("dehp_com.xvg", np.array(rows), fmt="%.4f",
           header="time(ps) then x y z (nm) of each DEHP centre of mass")
print(f"COM: {len(rows)} frames written to dehp_com.xvg")
