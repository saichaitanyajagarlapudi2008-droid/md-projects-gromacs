#!/bin/bash
# ramp_props.sh -- properties along the LigParGen cooling ramp, per 20 K window
# (same windows as run_windows.sh). No new simulations.
# usage (in milner):  bash ramp_props.sh [new_annealing.xtc] [anneal_40.tpr]
# needs dens_temp.xvg (Density + Temperature) in milner. Steps whose output already exists are skipped.
HERE=$(pwd)
XTC=$HERE/${1:-new_annealing.xtc}; TPR=$HERE/${2:-anneal_40.tpr}
DEHP='resname DEHP UNK'
PVCC='resname PVC and name "C.*" and not name "Cl.*"'      # PVC backbone carbons
mkdir -p ramp_out && cd ramp_out
run () { local t=$1; shift; "$@" > "log_$t.txt" 2>&1 && echo "   ok    $t" || echo "   FAIL  $t (see ramp_out/log_$t.txt)"; }

run refgro  gmx editconf -f "$TPR" -o ref.gro
run index   gmx select -s "$TPR" -on groups.ndx -select "\"CarbC\" $DEHP and name C0A C0B"
[ -f nojump.xtc ] || run nojump bash -c "echo 0 | gmx trjconv -s '$TPR' -f '$XTC' -pbc nojump -o nojump.xtc"

for Tc in 590 570 550 530 510 490 470 450 430 410 390 370 350 330 310; do
  b=$(( (600 - (Tc + 10)) * 1000 / 6 )); e=$(( (600 - (Tc - 10)) * 1000 / 6 ))
  echo "== T = $Tc K  (${b}-${e} ps)"
  [ -f msd_dehp_T$Tc.xvg ] || run dehp_$Tc gmx msd -s "$TPR" -f "$XTC" -b $b -e $e -mol "diff_T$Tc.xvg" -sel "$DEHP" -o msd_dehp_T$Tc.xvg
  [ -f fv_T$Tc.xvg ] || run fv_$Tc  gmx freevolume -s "$TPR" -f "$XTC" -b $b -e $e -dt 100 -select all -radius 0 -o fv_T$Tc.xvg
  [ -f msd_pvcC_T$Tc.xvg ] || run pvc_$Tc gmx msd -s "$TPR" -f "$XTC" -b $b -e $e -sel "$PVCC" -o msd_pvcC_T$Tc.xvg
  [ -f rot_T$Tc.xvg ] || run rot_$Tc bash -c "echo CarbC | gmx rotacf -s '$TPR' -f nojump.xtc -n groups.ndx -d -P 2 -b $b -e $e -o rot_T$Tc.xvg"
  rm -f \#*\#
done
python3 "$HERE/ramp_props.py"
