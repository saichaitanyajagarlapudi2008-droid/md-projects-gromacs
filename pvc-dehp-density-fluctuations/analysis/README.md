# Analysis scripts

Chain-conformation and DEHP-diffusion analysis for the PVC/DEHP simulations.

| Script | What it does | Input | Output |
| --- | --- | --- | --- |
| `chain_ree.py` | End-to-end distance (Ree) and radius of gyration (Rg) of every PVC chain, frame by frame. Finds the carbon backbone from the `.itp` bonds and unwraps chains across periodic boundaries before measuring. | `.gro`, `.xtc`, chain `.itp`, number of chains | `chain_ree.csv`, `chain_ree_perchain.csv` |
| `ree_vs_T.py` | Converts time to temperature for a linear cooling run and averages Ree and Rg in temperature bins. | `chain_ree.csv` | `ree_rg_vs_T.csv` |
| `run_windows.sh` | MSD of DEHP centres of mass (`gmx msd -mol`) in 20 K windows of the 600 → 300 K slow cool. | cooling `.xtc` and `.tpr` (arguments 1 and 2) | `msd_T*.xvg` |
| `loglog.py` | Log–log MSD slope (α) for one window, to check where the MSD is linear (α = 1). | one `msd_T*.xvg` | slopes on screen, `*_loglog.png` |
| `arrhenius.py` | D from the linear part of each window, flags subdiffusive windows (α < 0.9) as upper bounds, Arrhenius fit. | all `msd_T*.xvg` | table on screen, `arrhenius_checked.png` |

## Example

```
python chain_ree.py system.gro cool.xtc PVC20.itp 16 --stride 250
python ree_vs_T.py chain_ree.csv --t0 600 --rate 6 --bin 10
bash run_windows.sh new_annealing.xtc anneal_40.tpr
python loglog.py msd_T570.xvg
python arrhenius.py
```

Requirements: Python 3, MDAnalysis, NumPy, networkx, pandas, matplotlib; GROMACS for `run_windows.sh`.

Scripts were written with AI assistance, then tested and adapted for this system.
### Analysis scripts added (Nov 2026)

| Script | What it does |
|---|---|
| `plot_density.py` | Slide-ready density vs time plot with running mean and mean ± SD after equilibration |
| `plot_density_T.py` | Density vs temperature from a cooling run: 10 K block averages, two-line Tg fit, fit-range sensitivity table (`python3 plot_density_T.py dens_temp.xvg 500`) |
| `plot_diffusion_slide.py` | Log–log DEHP MSD and Arrhenius plots from the `msd_T*.xvg` windows (D only from windows with α ≥ 0.9) |
| `msd_compare.sh` + `d_compare.py` | DEHP MSD, α and apparent D for the three charge sets (LigParGen, OPLS-AA, RESP) at 300 K |
| `msd_blocks.sh` + `blocks.py` | Block-average check (3 blocks) of the charge-set mobility ranking |
| `analyze_all.sh` + `summary.py` | Per charge set: density, bulk modulus, PVC–DEHP energies (rerun with energy groups), RDFs, free volume, ring rotation, chain shape; one comparison table + plots |
| `dehp_extra.py` | DEHP clustering and centre-of-mass positions (MDAnalysis; replaces `gmx clustsize`/`gmx traj` selections removed in GROMACS 2026) |
| `chain_shape.py` | PVC Rg and end-to-end distance (first to last backbone carbon), DEHP Rg |
| `ramp_props.sh` + `ramp_props.py` | Along the 600 → 300 K cooling run, per 20 K window: free volume, DEHP vs PVC mobility, non-Gaussian α₂, ring rotation, thermal expansion coefficients, Tg from several measures |

Requirements: GROMACS 2026, Python 3 with NumPy, SciPy, Matplotlib and MDAnalysis.

Key results from these analyses: Ea(DEHP translation) ≈ 38 kJ/mol; Ea(ring rotation) ≈ 36–40 kJ/mol; Tg ≈ 341 K (density), ≈ 348 K (mobility), 370 K (α₂ peak and rotation freezing); RESP charges give ~1.5× the PVC–DEHP Coulomb energy of OPLS-AA but no measurable change in density or structure.
