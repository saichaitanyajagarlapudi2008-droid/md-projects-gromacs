#!/bin/bash
# DEHP centre-of-mass MSD for each charge set, from existing trajectories (no new runs).
# Edit the three lines below if your file names differ, then:  bash msd_compare.sh
#   label   trajectory              run input
RUNS=(
  "OPLS-AA   npt_vanilla_tc_3.xtc   npt_vanilla_tc_3.tpr"
  "RESP      npt_resp.xtc           npt_resp.tpr"
  "LigParGen npt_300new_cycle3.xtc  npt_300new_cycle3.tpr"
)
SKIP_PS=${SKIP_PS:-1000}   # drop the first 1 ns of each run (settling after the jump to 300 K)
for r in "${RUNS[@]}"; do
  set -- $r
  echo "== $1: $2"
  gmx msd -f "$2" -s "$3" -mol "diff_$1.xvg" -sel "resname UNK" -b "$SKIP_PS" -o "msd_$1.xvg" > "msd_$1.log" 2>&1 \
    || { echo "   gmx msd failed -- see msd_$1.log"; continue; }
  echo "   -> msd_$1.xvg"
done
python3 d_compare.py msd_OPLS-AA.xvg msd_RESP.xvg msd_LigParGen.xvg
