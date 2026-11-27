#!/bin/bash
# Block check: split each run (after the first 1 ns) into 3 blocks of ~2.33 ns,
# compute the DEHP MSD in each, and compare charge sets block by block.
RUNS=(
  "OPLS-AA   npt_vanilla_tc_3.xtc   npt_vanilla_tc_3.tpr"
  "RESP      npt_resp.xtc           npt_resp.tpr"
  "LigParGen npt_300new_cycle3.xtc  npt_300new_cycle3.tpr"
)
EDGES=(1000 3333 5667 8000)   # ps
for r in "${RUNS[@]}"; do
  set -- $r
  for b in 0 1 2; do
    gmx msd -f "$2" -s "$3" -mol "diff_$1_b$b.xvg" -sel "resname UNK" \
      -b "${EDGES[$b]}" -e "${EDGES[$((b+1))]}" -o "msdblk_$1_b$b.xvg" > "msdblk_$1_b$b.log" 2>&1 \
      && echo "$1 block $b done" || echo "$1 block $b FAILED (see msdblk_$1_b$b.log)"
  done
done
python3 blocks.py
