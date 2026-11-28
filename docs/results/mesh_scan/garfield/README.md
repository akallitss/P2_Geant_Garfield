# Mesh scan, Garfield side: transparency, gain, transit time, ion backflow, field (2026-11-28)

Question (detector team, 2026-11-28): what happens to the detector if the mesh changes from the
measured 18 µm wire / 50 µm opening (68 µm pitch) to 18/60 (78 µm pitch)?
The Geant4 side (photon background) is in `../xray/`, the step to VMM efficiency and timing in
`../detector/`, the summary in `../README.md`.

## What was run

- COMSOL woven-mesh unit cell (`scripts/comsol/`), one solve per mesh, drift field and mesh
  voltage; Garfield++ (pinned 927e5c21 + patch) on each cell. DAG:
  `scripts/garfield/make_meshscan_dag.sh`, HTCondor DAG cluster 13797852 on lxplus, commit a8114f3.
  54 new COMSOL solves, 546 Garfield jobs (one per cell and gas, `run_meshscan.sh`).
- Meshes (wire Ø / opening, µm): **18/50 is the only measured P2 mesh** (Alexandra, microscope,
  2026-10-09). All others are hypothetical candidates: 18/45, 18/48, 18/55, 18/60, 18/70, 18/80,
  16/52, 16/60, 20/48.
- **Assumption:** every mesh is calendered as in the colleague's model (thickness 3.3 × wire
  radius), with its bottom on the 150 µm pillars. The P2 mesh thickness is not measured.
- Mesh −450 V at drift fields 150–1800 V/cm; mesh −430 and −470 V at 625 V/cm. 625 V/cm is the
  SPS DREAM point, 750 V/cm the SPS VMM point.
- Six gases: Ar/CO2/iso 93/5/2 and Ar/CF4/iso 88/10/2 (SPS), Ar/iso 95/5 (cosmic bench),
  Ar/iso 90/10, Ne/iso 95/5, Ne/iso 85/15 (R&D candidates).
- Per job: transparency with the validated settings (`mesh_transparency.cc`, interface crossings,
  null-collision steps; 20 000 electrons at 625/750 V/cm, 5000 elsewhere). At 625/750 V/cm also
  `mesh_through.cc` (new: 5000 electrons tracked to the pads, ion backflow, field around the
  wires) and `mesh_gain.cc` (Townsend integral on 400 drift lines, Penning r 0–0.7).
- Raw outputs: `/eos/user/a/akallits/p2_out/meshscan_20261128/garfield/`; logs in
  `condor_meshscan/` of the lxplus checkout; new field maps in
  `/eos/user/a/akallits/p2_sim/comsol/p2_sps/h2mm_sweep_m<wire>_<opening>[_vm<V>]/E<E>/`.
- Tables here: `meshscan_*.csv` (`collect_meshscan.py`), `summary_operating_points.csv`,
  `gain_vs_mesh.csv`, `field_vs_mesh.csv` and the figures (`scripts/analysis/mesh_scan_garfield.py`).

## Results: 18/60 against 18/50

Mesh −450 V unless said otherwise. Gain ratios are at Penning r = 0.36 (the value fitted to SPS
data); they are relative numbers only (`OPEN_PROBLEMS.md` §0 item 8).

| | Ar/CO2/iso 625 | Ar/CO2/iso 750 | Ar/CF4/iso 625 | Ar/iso 95/5 625 | Ar/iso 95/5 750 | Ne/iso 95/5 625 |
|---|---|---|---|---|---|---|
| transparency 18/50 | 0.9725 ± 0.0012 | 0.9316 ± 0.0018 | 0.9529 ± 0.0015 | 0.9366 ± 0.0017 | 0.8691 | 0.9382 |
| transparency 18/60 | 0.9951 ± 0.0005 | 0.9919 ± 0.0006 | 0.9429 ± 0.0016 | 0.9988 | 0.9922 | 0.9968 |
| gain 18/60 / 18/50, same V | 0.852 | 0.854 | 0.835 | 0.846 | 0.848 | 0.871 |
| signal (T × gain), same V | 0.872 | 0.909 | 0.827 | 0.903 | 0.968 | 0.926 |
| extra mesh voltage for equal gain | +5.2 V | | +5.3 V | +5.2 V | | +4.8 V |
| signal at equal gain (T ratio) | 1.023 | 1.065 | 0.990 | 1.066 | 1.142 | 1.062 |

- **Transparency goes up wherever wires are the loss.** With 18/60 the wire loss is ≤ 0.4 % at
  625 and 750 V/cm in Ar/CO2/iso and ≤ 1.2 % in every gas; the plateau extends to about
  900 V/cm (Ar/CO2/iso 0.980 at 900, 0.917 at 1250; 18/50: 0.859 and 0.710). With 18/50 the SPS VMM point (750 V/cm)
  is already on the falling edge (6.4 % wire loss).
- **Ar/CF4/iso gets slightly worse:** the loss there is CF4 attachment, not the wires, and it
  grows with the opening (4.7 % → 5.7 % → 7.0 % for 18/50, 18/60, 18/80). Interpretation, not
  tested: a wider hole has a longer field-transition region where the electrons have the
  energy to attach.
- **Gain drops by 13–16 % at the same voltage** in every gas, linear in the opening
  (−1.5 % per µm; 18/70: −28 %, 18/80: −39 %; 18/45: +8 %). The field at the pads falls by
  0.8 % (28 510 → 28 280 V/cm). About **+5 V** on the mesh restores it (simulated e-folding
  29–35 V; data give 22–28 V, which would make it +3.5 to +4.5 V).
- **Gain uniformity over the cell** is unchanged for practical purposes: rms of ln G 0.013 →
  0.014 (18/80: 0.019).
- **Ion backflow rises by 22 ± 5 %** at 625 V/cm (gas-averaged ratio; absolute 2.7 % → 3.3 %)
  and 24 ± 4 % at 750 V/cm (3.2 % → 3.9 %). 18/70: +50 %, 18/80: +75–80 %. Field ratio alone
  would give 2.2 % (625) and 2.6 % (750).
- **Transit time through the mesh to the pads is unchanged:** rms 0.33–0.98 ns depending on the
  gas, the same within 0.02 ns for 18/50 and 18/60; the mean shifts by ≤ 0.1 ns.
- **Field at the wires:** the 99.9th-percentile field in the gas around the wires rises by
  2.5 % at the same voltage (57.1 → 58.6 kV/cm), and by about 4 % once the +5 V for equal gain
  is applied. The single largest value on the grid is not usable (mesh-element noise).
- **Thinner wire instead of a wider opening:** 16/60 (29 % less steel than 18/50, against 13 %
  for 18/60) behaves like 18/60 in transparency, gain (−14 %) and backflow. 16/52 keeps the gain
  (−2 %) and still reaches 0.994 in Ar/CO2/iso at 625 V/cm.

## Checks

- **Baseline reproduced:** 18/50, Ar/iso 95/5, 625 V/cm gives 0.9366 ± 0.0017, against
  0.934 ± 0.002 (20 seeds × 1000, `OPEN_PROBLEMS.md` §2 item 7). The October cells rerun here
  agree with the October numbers (18/55 Ar/iso: 0.9867 vs 0.9870).
- **Two programs, independent seeds:** the passing fraction of `mesh_through.cc` agrees with the
  transparency of `mesh_transparency.cc` to ≤ 0.01 in all 176 operating-point jobs.
- **Ion-backflow method:** a 2.5× finer field-line step and a 4× higher ion start point give the
  identical result on the same 3000 electrons (0.0292).
- **Literature** (details in `../literature.md`): measurements with exchangeable meshes (Kuger,
  Ar/CO2 93/7, 600 V/cm) give 95.5 % for 18/45 and 99.3 % for 18/60 relative transparency; here,
  at a lower amplification field, 90.4 % and 99.5 % in Ar/CO2/iso at 625 V/cm. Same direction and
  size. Ion backflow 63 → 78 µm pitch: +25–30 % (Bhattacharya et al., simulated); here +24 %.
- **Not validated: the size of the gain drop.** The only published like-for-like measurement
  (Bhattacharya et al., 63 vs 78 µm pitch, 128 µm gap, Ar/iso 90/10) needed about +33 V for equal
  gain; this simulation gives +8 V for the same pitch change. Two different detectors can differ
  by that much from the gap alone, so the measurement does not decide it, but the voltage penalty
  could be larger than +5 V. It needs a measurement on a test detector.

## Limits

- The simulated transparency edge sits 150–200 V/cm lower than the SPS data
  (`OPEN_PROBLEMS.md` §1). The 18/50 loss at 750 V/cm, and therefore the gain from 18/60
  there, may be overestimated; 625 V/cm is the safer number.
- 18 jobs are missing or have reduced statistics (3000 electrons): 20/48 at 625 V/cm in four
  gases, 18/45 at mesh 470 V, 18/45 at 300 V/cm in two gases. Those jobs exceeded 16–30 GB of
  memory repeatedly; the cause is not understood. None concerns 18/50 or 18/60.
- Discharge probability, mesh sag and handling are not simulated.
- No space charge and no avalanche fluctuations in the gain; one transverse-spread sample per
  avalanche in the backflow.
