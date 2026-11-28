#!/bin/bash
# Mesh scan cross-check on the P2Sim (E, theta) grid (BkgHistograms.root), 2026-11-28.
# Binaries copied out of the checkout: wires = ddb0fb6, slab no-steel = 1ca036c (same as the main scan).
set -e
cd ~/P2_Geant_Garfield
source scripts/setup_lxplus.sh >/dev/null 2>&1
J=/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/p2spec
O=/eos/user/a/akallits/p2_out/meshscan_p2spec_20261128/g4
mkdir -p $J $O
seed=7000
sub() { seed=$((seed+1)); python3 scripts/submit_condor_p2.py --gases ArIso --scan photon --flavour longlunch --seed $seed "$@" 2>&1 | grep -E "submitted|ERROR|rror"; }
for m in "18 50 wires" "18 60 wires" "18 1000000 slab"; do
  set -- $m
  if [ $3 = wires ]; then EXE=/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/bin_ddb0fb6/mm_sim; tag=mesh${1}x${2}_wires;
  else EXE=/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/bin/mm_sim; tag=mesh${1}x${2}; fi
  M="--exe $EXE --mesh-model $3 --mesh-wire $1 --mesh-open $2 --outdir $O/$tag --nevents 2000000"
  # theta = 0: energies outside the 10-150 keV grid of the main scan
  sub $M --energies 0.2 0.3 --thetas 0 --repeat 5 --priority 20 --jobdir $J/${tag}_t0hi
  sub $M --energies 0.005 0.008 0.5 1.0 --thetas 0 --repeat 2 --priority 19 --jobdir $J/${tag}_t0ext
  # theta = 20, 40 (beam spread 11.43 mm, default)
  sub $M --energies 0.04 0.06 0.08 0.1 0.15 0.2 0.3 --thetas 20 40 --repeat 5 --priority 18 --jobdir $J/${tag}_t2040
  sub $M --energies 0.01 0.02 0.03 --thetas 20 40 --repeat 2 --priority 18 --jobdir $J/${tag}_t2040lo
  # theta = 60: 8 mm spread so the footprint stays inside the 50 mm wire patch
  sub $M --energies 0.04 0.06 0.08 0.1 0.15 0.2 0.3 --thetas 60 --beam-spread 8 --repeat 5 --priority 17 --jobdir $J/${tag}_t60
  sub $M --energies 0.01 0.02 0.03 --thetas 60 --beam-spread 8 --repeat 2 --priority 17 --jobdir $J/${tag}_t60lo
done
