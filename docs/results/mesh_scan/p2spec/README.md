# Mesh scan cross-check on the real P2 photon background, energy and angle (2026-11-28)

The first mesh scan (`../xray/`) found no photon-background reduction for 18/60 against
18/50. It used mono-energetic photons at normal incidence, 10–150 keV, folded with the P2Sim
*energy* spectrum only. This directory redoes the fold with what P2Sim actually delivers:
- the 2D (E, θ) rate `h2EnergyTheta_i` of `BkgHistograms.root` (Matthieu Gailliard, P2Sim
  detTest MMP2_v4; md5 6680ecdc9dfff20774c008060aae64d5, the same file on lxplus
  `~/p2_tests/` and locally in `../data/Simulations/background_mattieu_data/`);
- photon energies 5 keV – 1 MeV (the first scan stopped at 150 keV, which left out 15 % of the flux);
- incidence 0, 20, 40 and 60°. The P2Sim median is 17.5° in MM0, and 22 % of the flux is beyond 30°.

## Answer

**The result holds.** 18/60 does not change the photon hit rate in any layer (Ar/iso 95/5,
wire-resolved mesh, hit = n ≥ 1 primary in the drift gas, whole layer):

| layer | 18/50 [MHz] | 18/60 [MHz] | ratio 18/60 to 18/50 | no steel, ratio |
|---|---|---|---|---|
| MM0 | 109.63 ± 0.31 | 110.12 ± 0.28 | **1.0045 ± 0.0039** | 1.0058 ± 0.0038 |
| MM1 | 52.75 ± 0.17 | 52.66 ± 0.19 | **0.9984 ± 0.0048** | 0.9037 ± 0.0043 |
| MM2 | 43.24 ± 0.15 | 43.16 ± 0.14 | **0.9982 ± 0.0046** | 0.9013 ± 0.0044 |

**Compensation, MM0** (MHz; the same pattern holds in MM1 and MM2):

| | mesh steel | pad copper | gas | drift cathode + other |
|---|---|---|---|---|
| 18/50 | 36.48 | 23.33 | 41.25 | 7.33 |
| 18/60 | 33.67 (−2.81) | 26.32 (+2.99) | 41.60 | 7.37 |
| no steel | 0.10 | 59.85 | 41.93 | 7.39 |

- For 18/60 the cancellation holds **band by band**. The change of the total per energy band is
  within ±2.3σ everywhere; the largest is +0.60 ± 0.26 MHz at 0–20 keV in MM0.
- For "no steel" it does not hold band by band. Above 40 keV the copper replaces most of the
  steel, but not all of it, and the hits drop by about 10 %. In MM0 that drop is cancelled by
  +6.8 MHz at 0–20 keV. The net MM0 ratio of 1.006 is therefore a coincidence of two larger
  changes, not a per-band null.
- Same answer at higher thresholds: MM0 ratio 1.005 ± 0.004 for n ≥ 10 and for n ≥ 30.

**MM0 has a line at 10–15 keV:** 1 442 MHz of flux in one 5 keV bin. It gives 46 of the
110 MHz of MM0 hits, and 63 % of those are conversions in the gas. MM1 and MM2 have about 47 MHz
in that bin. This line is most of why MM0 has twice the hit rate of MM1. Where it comes from
has not been looked at.

**Angles raise the absolute rate, not the ratio.** At normal incidence over the same flux,
MM0 18/50 gives 95.0 MHz; with angles it gives 109.6 MHz (+15 %), the same for every mesh.

## Checks

- **Same fold code on the first-scan data** (normal incidence, 10–150 keV, before the new
  runs): ratio 1.0040 ± 0.0027, against 1.0039 ± 0.0027 in `../xray/fold_p2sim_mesh.csv`.
  The code reproduces the earlier fold.
- **Variants of the angle model** (MM0 ratio 18/60 to 18/50): 1.0045 nominal (R linear in θ),
  1.0043 with R linear in 1/cos θ, and 1.0029 at normal incidence only.
- **Pooling:** each (mesh, θ) has a single geometryHash and gitHash. The θ = 0 points pool the
  first-scan files with the new ones, which share the hash. gitDirty = 0, heed = 1 and pixe = 0
  in every file. `problems.txt` is empty.
- **Sanity:** P(n ≥ 1) rises with θ roughly like the path length. At 60° it is 1.5–2.4 × the
  value at normal incidence (1/cos 60° = 2) (`points.csv`).

## Assumptions and limits

- P(E, a) = P0(E) · R(E, a):
  - P0 is the normal-incidence probability, log-log interpolated over 5 keV – 1 MeV;
  - R is P(a)/P(0), linear in a between 0/20/40/60°, linear in log E between the angle energies
    (10–300 keV), and held constant outside them;
  - incidence above 60° (about 2 % of the flux) uses R(60°).
- Not folded:
  - photons that P2Sim records entering from behind (θ < 90°, 5.2 % of MM0, 3.7 % of MM1 and
    3.1 % of MM2), because `--gun-theta` must be < 90°;
  - E > 1 MeV (0.4 %).
- One azimuth (φ = 0, tilt across the layer-0 wires). The wire mesh is not rotationally
  symmetric. No φ = 45° check was run.
- At θ = 60° the beam spread is 8 mm instead of 11.43 mm, so the footprint stays inside the
  50 mm wire patch.
- P2Sim counts photons when they enter the drift gap. Here they are shot from in front of the
  window, so window attenuation is counted twice. This is common to all meshes; it matters for
  absolute rates (mostly below 20 keV), not for ratios.
- Everything else as in `../xray/README.md`: no weave or calendering, G4 stainless steel, and
  only 18/50 is a measured mesh.

## What was run

- Binaries (copied out of the checkout, as in the first scan):
  - wires: commit ddb0fb6, `/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/bin_ddb0fb6/mm_sim`;
  - no steel (slab, `--mesh-open 1e6`): commit 1ca036c, `.../bin/mm_sim`.
- `submit_condor_p2.py --physics heed` (default), with the new `--thetas` option (commit 7915695).
- Submission scripts: `submit_meshscan_p2spec.sh` and `submit_meshscan_p2spec_nosteel.sh` (copies here).
- The first no-steel submission (clusters 13799367–13799372) failed: the 1ca036c binary predates
  `--mesh-model`. It was resubmitted without that flag (clusters 13799387–13799392), as in the
  first scan.
- HTCondor clusters 13799355–13799366 (wires) and 13799387–13799392 (no steel), 2026-11-28:
  - 423 jobs × 2·10⁶ photons, all with return value 0;
  - 40–300 keV at 20/40/60°: 10⁷ per point; 10–30 keV at those angles: 4·10⁶;
  - normal incidence: 200 and 300 keV at 10⁷, 5, 8 and 500 keV and 1 MeV at 4·10⁶.
- Outputs: `/eos/user/a/akallits/p2_out/meshscan_p2spec_20261128/g4/<mesh>/`; job dirs in
  `/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/p2spec/`.
- Fold: `scripts/analysis/mesh_scan_p2spec.py`, run on lxplus with LCG_106 and 300 toys:

```bash
python3 scripts/analysis/mesh_scan_p2spec.py \
    --main /eos/user/a/akallits/p2_out/meshscan_20261128/g4 \
    --new  /eos/user/a/akallits/p2_out/meshscan_p2spec_20261128/g4 \
    --bkg  /afs/cern.ch/user/a/akallits/p2_tests/BkgHistograms.root --out <dir>
```

- Web page: `scripts/analysis/mesh_scan_p2spec_web.py --res docs/results/mesh_scan/p2spec
  --template docs/results/mesh_scan/p2spec/page_template.html --out <cern-site note>`.
  Public note `notes/2026-11-28-a-more-open-mesh-does-not-lower-the-p2-photon-background.html`
  on the cern-site.

Files:
- `fold_p2spec.csv`: per layer, variant and mesh, the rates (n ≥ 1/5/10/30 and per origin
  class) with errors and ratios;
- `points.csv`: every (mesh, E, θ) point;
- `web_data.json`: spectra, per-energy and per-band rates (used by the page);
- `run_log.txt`, `problems.txt`.
