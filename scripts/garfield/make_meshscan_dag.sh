#!/usr/bin/env bash
# make_meshscan_dag.sh -- mesh scan (2026-11-28): what happens to the detector
# if the mesh changes from the measured 18 um wire / 50 um opening to a more
# open one (18/60 is the candidate, to cut the steel and the X-ray background).
#
# Meshes (wire diameter / opening [um]; pitch = wire + opening). Only 18/50 is
# a measured P2 mesh (Alexandra, microscope, 2026-10-09); every other one is a
# hypothetical candidate. All are calendered as in the colleague's model
# (thickness 3.3 r_wire; NOT measured on P2) with the mesh bottom on the 150 um
# pillars: MH = 150 + 1.65 r_wire.
#   new COMSOL cells : 18/45  18/60  18/70  18/80  16/60
#   existing cells   : 18/50 (h2mm_sweep_gap150, + new 750 V/cm),
#                      18/55 (_p73, + 750 V/cm and mesh 430/470 V),
#                      18/48 (_p66), 16/52 (_rw8), 20/48 (_rw10)   [October]
# Per mesh: drift fields $FIELDS at mesh -450 V, and 625 V/cm at mesh -430 and
# -470 V (gain slope). 625 V/cm = SPS DREAM runs, 750 V/cm = SPS VMM runs.
#
# Garfield, one job per cell and gas (run_meshscan.sh), all six P2 gases:
#   transparency  every cell (20000 electrons at 625/750 V/cm, 5000 elsewhere)
#   to the pads + ion backflow + field, and gain: 625 and 750 V/cm, all mesh V
#
# Cells and results that exist are written as DONE nodes: re-run to resume.
#   bash scripts/garfield/make_meshscan_dag.sh      (lxplus, from the repo root)
#   condor_submit_dag -outfile_dir condor_meshscan scripts/garfield/meshscan.dag
set -e
cd "$(dirname "$0")/../.."
FIELDS="${FIELDS:-625 750 450 900 300 1250 150 1800}"
CS=/eos/user/a/akallits/p2_sim/comsol/p2_sps
OUT="${OUT:-/eos/user/a/akallits/p2_out/meshscan_20261128/garfield}"
GASES="${GASES:-ArCO2Iso9352 ArIso ArCF4Iso ArIso9010 NeIso NeIso8515}"
MAXCOMSOL="${MAXCOMSOL:-3}"
mkdir -p condor_meshscan "$OUT"
dag=scripts/garfield/meshscan.dag
echo "# mesh scan DAG, written by make_meshscan_dag.sh $(date -I)" > $dag
echo "MAXJOBS comsol $MAXCOMSOL" >> $dag
seed=1000
prio=1000

mh() { echo "150 + 1.65 * $1" | bc -l | sed 's/0*$//; s/\.$//'; }

# cell NAME DIRTAG PITCH VM RW "fields"
#   NAME    mesh name in the outputs (m<wire>_<opening>)
#   DIRTAG  COMSOL folder h2mm_sweep<DIRTAG>/E<E>
cell() {
    local name=$1 tag=$2 p=$3 vm=$4 rw=$5 fields=$6
    local m; m=$(mh $rw)
    for E in $fields; do
        local c="C${tag}_E$E" have=""
        [ -s "$CS/h2mm_sweep$tag/E$E/potential.txt" ] && have=1
        if [ -z "$have" ]; then
            [ -n "$NOCOMPILE" ] || (cd scripts/comsol && NOSUBMIT=1 MH=$m PITCH=$p VM=$vm RW=$rw TAG=$tag bash make_sweep.sh $E >/dev/null)
            echo "JOB $c mesh_cell.sub DIR scripts/comsol" >> $dag
            echo "VARS $c cls=\"sweep/SolveSweep${tag}_E$E\"" >> $dag
            echo "CATEGORY $c comsol" >> $dag
            echo "RETRY $c 6" >> $dag
            prio=$((prio - 1))
            echo "PRIORITY $c $prio" >> $dag
        fi
        local nt=5000 nth=0 gain=0
        if [ "$E" = 625 ] || [ "$E" = 750 ]; then nt=20000; nth=5000; gain=1; fi
        for g in $GASES; do
            local n="${name}_vm${vm}_E${E}_$g"
            seed=$((seed + 1))
            local done=""
            grep -qs "^MESHSCAN_DONE" "condor_meshscan/$n.out" && done=" DONE"
            echo "JOB G_$n scripts/garfield/meshscan.sub$done" >> $dag
            echo "VARS G_$n cell=\"$CS/h2mm_sweep$tag/E$E\" gas=\"$g\" out=\"$OUT/$n\" name=\"$n\" nt=\"$nt\" seed=\"$seed\" nth=\"$nth\" gain=\"$gain\"" >> $dag
            echo "RETRY G_$n 2" >> $dag
            [ -z "$have" ] && echo "PARENT $c CHILD G_$n" >> $dag
        done
    done
    return 0
}

# the candidate and the measured mesh first, then the others
cell m18_60 _m18_60 78 450 9 "$FIELDS"
cell m18_50 _gap150 68 450 9 "$FIELDS"
cell m18_60 _m18_60_vm430 78 430 9 625
cell m18_60 _m18_60_vm470 78 470 9 625
cell m18_50 _g150_vm430 68 430 9 625
cell m18_50 _g150_vm470 68 470 9 625
cell m18_45 _m18_45 63 450 9 "$FIELDS"
cell m18_70 _m18_70 88 450 9 "$FIELDS"
cell m18_55 _p73 73 450 9 "$FIELDS"
cell m16_60 _m16_60 76 450 8 "$FIELDS"
cell m18_80 _m18_80 98 450 9 "$FIELDS"
for vm in 430 470; do
    cell m18_45 _m18_45_vm$vm 63 $vm 9 625
    cell m18_70 _m18_70_vm$vm 88 $vm 9 625
    cell m18_55 _p73_vm$vm 73 $vm 9 625
    cell m16_60 _m16_60_vm$vm 76 $vm 8 625
    cell m18_80 _m18_80_vm$vm 98 $vm 9 625
done
# October cells, no new field solve: the fields that exist
OLD="625 450 900 300 1250 150 1800"
cell m18_48 _p66 66 450 9 "$OLD"
cell m16_52 _rw8 68 450 8 "$OLD"
cell m20_48 _rw10 68 450 10 "$OLD"
echo "wrote $dag: $(grep -c '^JOB C' $dag) COMSOL, $(grep -c '^JOB G' $dag) Garfield ($(grep -c '^JOB G.* DONE' $dag) done)"
