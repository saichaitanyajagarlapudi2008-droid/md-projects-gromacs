"""chain_shape.py -- PVC and DEHP shape from the unwrapped trajectory (MDAnalysis).
Replaces gmx polystat's end-to-end, which measured first->last ATOM (a cap H on PVC).
usage (inside out_<label>/):  python3 ../chain_shape.py [skip_ps]
writes chainshape.dat: mean PVC Rg, PVC end-to-end (first->last backbone C), DEHP Rg (nm)."""
import sys
import numpy as np
import MDAnalysis as mda

skip = float(sys.argv[1]) if len(sys.argv) > 1 else 1000.0
STRIDE_PS = 50.0
u = mda.Universe("ref.gro", "nojump.xtc")
pvc = u.select_atoms("resname PVC").residues
dehp = u.select_atoms("resname UNK").residues
# chain ends: first and last carbon (by atom order) of each PVC chain; 'C*' minus 'Cl*'
ends = []
for res in pvc:
    c = res.atoms.select_atoms("name C* and not name Cl*")
    ends.append((c[0].index, c[-1].index))
ends = np.array(ends)
rg_p, ee_p, rg_d, last = [], [], [], -1e9
for ts in u.trajectory:
    if ts.time < skip or ts.time - last < STRIDE_PS:
        continue
    last = ts.time
    rg_p.append(np.mean([r.atoms.radius_of_gyration() for r in pvc]))
    rg_d.append(np.mean([r.atoms.radius_of_gyration() for r in dehp]))
    X = u.atoms.positions
    ee_p.append(np.linalg.norm(X[ends[:, 0]] - X[ends[:, 1]], axis=1).mean())
res = {"PVC Rg (nm)": np.mean(rg_p) / 10, "PVC end-to-end (nm)": np.mean(ee_p) / 10,
       "DEHP Rg (nm)": np.mean(rg_d) / 10}
with open("chainshape.dat", "w") as f:
    for k, v in res.items():
        f.write(f"{k}\t{v:.4f}\n"); print(f"{k}: {v:.3f}")
