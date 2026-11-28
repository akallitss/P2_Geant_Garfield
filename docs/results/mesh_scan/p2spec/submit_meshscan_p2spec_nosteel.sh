#!/bin/bash
# Resubmit of the no-steel block of submit_meshscan_p2spec.sh: the 1ca036c binary predates
# --mesh-model, so pass no --mesh-model (as the main-scan slab runs did).
set -e
cd ~/P2_Geant_Garfield
source scripts/setup_lxplus.sh >/dev/null 2>&1
J=/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/p2spec
O=/eos/user/a/akallits/p2_out/meshscan_p2spec_20261128/g4
seed=7100
sub() { seed=$((seed+1)); python3 scripts/submit_condor_p2.py --gases ArIso --scan photon --flavour longlunch --seed $seed "$@" 2>&1 | grep -E "submitted|ERROR|rror"; }
tag=mesh18x1000000
EXE=/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/bin/mm_sim
M="--exe $EXE --mesh-wire 18 --mesh-open 1000000 --outdir $O/$tag --nevents 2000000"
sub $M --energies 0.2 0.3 --thetas 0 --repeat 5 --priority 20 --jobdir $J/${tag}_t0hi_b
sub $M --energies 0.005 0.008 0.5 1.0 --thetas 0 --repeat 2 --priority 19 --jobdir $J/${tag}_t0ext_b
sub $M --energies 0.04 0.06 0.08 0.1 0.15 0.2 0.3 --thetas 20 40 --repeat 5 --priority 18 --jobdir $J/${tag}_t2040_b
sub $M --energies 0.01 0.02 0.03 --thetas 20 40 --repeat 2 --priority 18 --jobdir $J/${tag}_t2040lo_b
sub $M --energies 0.04 0.06 0.08 0.1 0.15 0.2 0.3 --thetas 60 --beam-spread 8 --repeat 5 --priority 17 --jobdir $J/${tag}_t60_b
sub $M --energies 0.01 0.02 0.03 --thetas 60 --beam-spread 8 --repeat 2 --priority 17 --jobdir $J/${tag}_t60lo_b
