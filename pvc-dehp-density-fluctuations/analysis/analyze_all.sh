#!/bin/bash
# ============================================================================
# analyze_all.sh -- every structural/energetic/dynamic property for each charge
# set, from EXISTING trajectories (no new simulations).
# Edit the RUNS block, then:   bash analyze_all.sh        (then: python3 summary.py)
#
#   label | trajectory | run input (.tpr) | energy file (.edr) | topology (.top, for the energy rerun; "-" to skip)
# ============================================================================
RUNS=(
  "OPLS-AA   npt_vanilla_tc_3.xtc   npt_vanilla_tc_3.tpr   npt_vanilla_tc_3.edr   system_vanilla_full.top"
  "RESP      npt_resp.xtc           npt_resp.tpr           npt_resp.edr           resp_system_1634.top"
  "LigParGen npt_300new_cycle3.xtc  npt_300new_cycle3.tpr  npt_300new_cycle3.edr  system_16_34_new.top"
)
SKIP_PS=${SKIP_PS:-1000}      # ignore the first 1 ns of every run
HERE=$(pwd)
# atom names (identical in all three topologies, checked from the tpr dumps)
PVC='resname PVC'; DEHP='resname UNK'
CL='resname PVC and name "Cl.*"'
HPVC='resname PVC and name "H.*"'
OCARB='resname UNK and name O0D O0F'      # carbonyl O (-0.43 in OPLS-AA)
OESTER='resname UNK and name O0C O0E'     # ester (alkoxy) O (-0.33 in OPLS-AA)
CCARB='resname UNK and name C0A C0B'      # the two carbonyl C on the ring: vector = ring orientation

run () { local tag=$1; shift; if "$@" > "log_$tag.txt" 2>&1; then echo "   ok    $tag"; else echo "   FAIL  $tag (see $(pwd)/log_$tag.txt)"; fi; }

for r in "${RUNS[@]}"; do
  set -- $r; L=$1; XTC=$HERE/$2; TPR=$HERE/$3; EDR=$HERE/$4; TOP=$5
  echo "===== $L"
  mkdir -p "out_$L"; cd "out_$L"

  # --- index groups -------------------------------------------------------
  run index gmx select -s "$TPR" -on groups.ndx \
      -select "\"PVC\" $PVC; \"DEHP\" $DEHP; \"CarbC\" $CCARB"

  # --- whole, unwrapped trajectory (needed for COM motion, rotation, chain shape)
  [ -f nojump.xtc ] || run nojump bash -c "echo 0 | gmx trjconv -s '$TPR' -f '$XTC' -pbc nojump -o nojump.xtc"

  # --- 1. density + volume (bulk modulus) + barostat used ------------------
  run energy bash -c "printf 'Density\nVolume\nTemperature\n0\n' | gmx energy -f '$EDR' -b $SKIP_PS -o dens_vol.xvg"
  gmx dump -s "$TPR" 2>/dev/null | awk '/^ *pcoupl /{print $3; exit}' > barostat.txt

  # --- 2. interaction energies by rerun (Coulomb-SR and LJ-SR, group pairs) ---
  if [ "$TOP" != "-" ] && [ -f "$HERE/$TOP" ]; then
    cat > rerun.mdp <<MDP
cutoff-scheme = Verlet
coulombtype   = PME
rcoulomb      = 1.2
fourierspacing= 0.12
vdwtype       = Cut-off
vdw-modifier  = Potential-shift
rvdw          = 1.2
DispCorr      = EnerPres
constraints   = h-bonds
nstcalcenergy = 1
nstenergy     = 1
energygrps    = PVC DEHP
MDP
    gmx editconf -f "$TPR" -o ref.gro > /dev/null 2>&1
    cp "$HERE/$TOP" topol.top
    for f in $(grep -oE '#include *"[^"]+"' "$HERE/$TOP" | sed -E 's/.*"(.+)"/\1/'); do
      [ -f "$HERE/$f" ] && cp "$HERE/$f" .; done
    run rerun_grompp gmx grompp -f rerun.mdp -c ref.gro -p topol.top -n groups.ndx -o rerun.tpr -maxwarn 2
    [ -f rerun.edr ] || run rerun_mdrun gmx mdrun -rerun "$XTC" -s rerun.tpr -deffnm rerun -nb cpu -pme cpu
    run rerun_energy bash -c "printf 'Coul-SR:PVC-PVC\nLJ-SR:PVC-PVC\nCoul-SR:PVC-DEHP\nLJ-SR:PVC-DEHP\nCoul-SR:DEHP-DEHP\nLJ-SR:DEHP-DEHP\n0\n' | gmx energy -f rerun.edr -b $SKIP_PS -o groupE.xvg"
  else
    echo "   skip  energy rerun (no topology given for $L)"
  fi

  # --- 3. radial distribution functions + coordination numbers ------------
  run rdf_Cl_Ocarb   gmx rdf -s "$TPR" -f "$XTC" -b $SKIP_PS -ref "$CL"    -sel "$OCARB"  -o rdf_Cl_Ocarb.xvg   -cn cn_Cl_Ocarb.xvg
  run rdf_Ocarb_HPVC gmx rdf -s "$TPR" -f "$XTC" -b $SKIP_PS -ref "$OCARB" -sel "$HPVC"   -o rdf_Ocarb_HPVC.xvg -cn cn_Ocarb_HPVC.xvg
  run rdf_Cl_Oester  gmx rdf -s "$TPR" -f "$XTC" -b $SKIP_PS -ref "$CL"    -sel "$OESTER" -o rdf_Cl_Oester.xvg  -cn cn_Cl_Oester.xvg
  run rdf_DEHP_DEHP  gmx rdf -s "$TPR" -f "$XTC" -b $SKIP_PS -ref "$DEHP"  -sel "$DEHP" \
                         -selrpos mol_com -seltype mol_com -o rdf_DEHP_DEHP.xvg -cn cn_DEHP_DEHP.xvg

  # --- 4. DEHP clustering + 6. COM positions (MDAnalysis; gmx clustsize/traj fail in 2026)
  run clust_com python3 "$HERE/dehp_extra.py" "$XTC" $SKIP_PS

  # --- 5. free volume (probe radius 0 = geometric free volume) -------------
  run freevolume gmx freevolume -s "$TPR" -f "$XTC" -b $SKIP_PS -dt 100 -select all -radius 0 -o freevolume.xvg

  # --- 7. DEHP rotation: P2 autocorrelation of the ring (C0A-C0B) vector ----
  run rotacf bash -c "echo CarbC | gmx rotacf -s '$TPR' -f nojump.xtc -n groups.ndx -d -P 2 -b $SKIP_PS -o rotacf_P2.xvg"

  # --- 8. chain shape: Rg and end-to-end distance -------------------------
  run polystat_PVC  bash -c "echo PVC  | gmx polystat -s '$TPR' -f nojump.xtc -n groups.ndx -b $SKIP_PS -o polystat_PVC.xvg"
  run polystat_DEHP bash -c "echo DEHP | gmx polystat -s '$TPR' -f nojump.xtc -n groups.ndx -b $SKIP_PS -o polystat_DEHP.xvg"

  rm -f \#*\#   # GROMACS backup files
  cd "$HERE"
done
echo; echo "all done -> python3 summary.py"
