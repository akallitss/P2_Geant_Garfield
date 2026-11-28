#!/usr/bin/env bash
# run_meshscan.sh <cell> <gasfile> <out> <n_transp> <seed> <n_through> <gain 0|1>
#
# One mesh-scan job (make_meshscan_dag.sh, 2026-11-28): for one COMSOL cell and
# one gas, the transparency (mesh_transparency.cc, the validated settings:
# interface crossings + null-collision steps), then, at the operating points,
# electrons tracked to the pads + ion backflow + field (mesh_through.cc) and
# the gain along drift lines (mesh_gain.cc). Prints MESHSCAN_DONE at the end.
set -e
_bp="$(dirname "$0")/build_prog.sh"
[ -f "$_bp" ] || _bp="${P2_REPO:-$HOME/P2_Geant_Garfield}/scripts/garfield/build_prog.sh"
source "$_bp"
p2_garfield_env
cell=$1; gasfile=$2; out=$3; nt=${4:-5000}; seed=${5:-1}; nth=${6:-0}; gain=${7:-0}
mkdir -p "$(dirname "$out")"
p2_build_prog mesh_transparency
"$exe" transp "$cell" "$gasfile" "$out" "$nt" "$seed" x,null
if [ "$nth" -gt 0 ]; then
    p2_build_prog mesh_through
    "$exe" "$cell" "$gasfile" "$out" "$nth" "$seed"
fi
if [ "$gain" = 1 ]; then
    p2_build_prog mesh_gain
    # no Penning data or no Townsend table for a gas must not fail the job
    "$exe" "$cell" "$gasfile" "$out" 0,0.1,0.2,0.3,0.36,0.4,0.5,0.6,0.7 20 || echo "GAIN_FAILED"
fi
echo MESHSCAN_DONE
