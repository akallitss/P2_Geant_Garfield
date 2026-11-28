# Mesh scan, Geant4 side: photon background and electron signal vs micromesh (2026-11-28)

The detector team asked on 2026-11-28 whether to replace the measured woven stainless-steel
mesh (18 µm wire / 50 µm opening, 68 µm pitch) by a more open one (18/60, 78 µm pitch). The
idea is to cut the steel and so the 40–100 keV photon background. This directory covers the
Geant4 half of the question:
- how much does the photon hit rate in the drift gas change?
- does the 100 MeV electron signal change?

Transparency, gain, timing and ion backflow are done separately with Garfield/COMSOL
(`scripts/garfield/`, DAG `meshscan`). Everything here is the primary-ionisation layer only:
primaries in the drift gas (Heed), with no transparency, gain or electronics.

## Answer

**18/60 does not reduce the photon background.**
- 40–100 keV photon hits per photon, ratio 18/60 to 18/50, Ar/iso 95/5, wire-resolved mesh:
  **1.0014 ± 0.0024** (2·10⁸ photons per mesh).
- The same ratio is 1.0013 ± 0.0024 for n ≥ 10 and 1.0013 ± 0.0024 for n ≥ 30 primaries.
- Folded with the P2Sim spectrum (10–150 keV), the MM0 rate goes from 92.34 ± 0.17 to
  92.70 ± 0.17 MHz (ratio 1.0039 ± 0.0027).
- The old effective-density slab model gives the same answer: 0.9992 ± 0.0028.
- None of the candidates (18/45, 18/70, 16/60) differs from 18/50 by more than 1.2 % (40–100 keV
  band, either model, either gas); the largest is slab 16/60 in Ar/CO2/iso, 1.0114 ± 0.0040.

**Why.** Fewer hits start in the mesh steel: −7.4 ± 0.3 % for 18/60 with the wire model,
where the steel drops by 12.8 %. But electrons from the pad copper underneath now reach the
drift gas through the larger holes, and their hits go up by the same amount. Steel (Z = 26)
and copper (Z = 29) emit about the same number of electrons per area. So the photon hit rate
is set by the electron-emitting surface below the drift gas, whatever that surface is made
of. A more open mesh only swaps Fe/Cr electrons for Cu electrons.

Removing the steel entirely (the no-steel limit):
- wire model: −9.1 % against 18/50 (1.641 vs 1.805 ·10⁻³ per photon). This is the full size
  of what the steel adds, and it needs no mesh at all;
- slab model: +25.1 ± 0.3 %, because the slab, having no holes, also shields the drift gas
  from the pad copper. That is an artefact of the slab.

**Electron signal: unchanged.** For 100 MeV e⁻ at 0°, 10⁵ events per mesh, the drift-gas
primary distribution of every mesh agrees with 18/50:
- KS distance 0.0019–0.0055, p = 0.09–1.00;
- P(n < 10) 1.74–1.86 % (± 0.04) in Ar/iso;
- means equal within ±1.5 % (≤ 2σ).

This is expected: the mesh is downstream of the drift gas for the beam, and electrons
backscattered from it do not show up.

**New finding, beyond the mesh question.** The effective-density slab, used for every
earlier photon number including `rnd2026_heed`, **underestimates the photon hit rate** relative
to a mesh with real holes:
- by 27 % at 40–100 keV (1.312 vs 1.805 ·10⁻³ per photon, 18/50, Ar/iso);
- by 14–28 % in the P2Sim-folded rate per layer (MM0: 79.1 against 92.3 MHz, MM1: 30.2 against
  41.7 MHz, MM2: 24.5 against 33.9 MHz).

The slab is a uniform steel sheet, so it blocks the Cu-pad electrons that, in reality, go
through the holes. *This changes the background numbers; it needs a check by the
person who owns them before anyone quotes it.* The wire model below is still an approximation
(see "Assumptions").

## Results

Ar/iso 95/5, drift gas 3.964 mm, normal incidence. "Band" is the plain mean over the 40, 50,
60, 80 and 100 keV mono-energetic points, with 4·10⁷ photons per point for slab and wires
18/50 and 18/60, and 2·10⁷ for the other wire meshes. Hit means n ≥ k primaries in the drift
gas. Errors are binomial; ratios carry both errors.

### Hit probability per photon, 40–100 keV band [10⁻³]

| mesh | steel [mg/cm²] | model | P(n≥1) | P(n≥10) | P(n≥30) | ratio n≥1 to 18/50 | ratio n≥30 | mesh-origin P(n≥1) | mesh share |
|---|---|---|---|---|---|---|---|---|---|
| 18/45 | 6.463 | wires | 1.7942 ± 0.0042 | 1.7797 | 1.7466 | 0.9941 ± 0.0029 | 0.9937 ± 0.0029 | 0.860 (×1.043) | 0.479 |
| **18/50** | 5.988 | wires | 1.8050 ± 0.0030 | 1.7908 | 1.7577 | 1 | 1 | 0.824 | 0.457 |
| **18/60** | 5.220 | wires | 1.8074 ± 0.0030 | 1.7931 | 1.7600 | **1.0014 ± 0.0024** | 1.0013 ± 0.0024 | 0.763 (×0.926 ± 0.003) | 0.422 |
| 18/70 | 4.627 | wires | 1.8078 ± 0.0042 | 1.7934 | 1.7611 | 1.0016 ± 0.0029 | 1.0020 ± 0.0029 | 0.705 (×0.855) | 0.390 |
| 16/60 | 4.233 | wires | 1.8006 ± 0.0042 | 1.7866 | 1.7541 | 0.9976 ± 0.0029 | 0.9979 ± 0.0029 | 0.709 (×0.861) | 0.394 |
| 18/45 | 6.463 | slab | 1.3072 ± 0.0026 | 1.3011 | 1.2828 | 0.9965 ± 0.0028 | 0.9965 ± 0.0028 | 0.878 (×1.008) | 0.672 |
| **18/50** | 5.988 | slab | 1.3118 ± 0.0026 | 1.3057 | 1.2873 | 1 | 1 | 0.871 | 0.664 |
| **18/60** | 5.220 | slab | 1.3107 ± 0.0026 | 1.3046 | 1.2863 | **0.9992 ± 0.0028** | 0.9992 ± 0.0028 | 0.862 (×0.989 ± 0.003) | 0.657 |
| 18/70 | 4.627 | slab | 1.3129 ± 0.0026 | 1.3068 | 1.2882 | 1.0008 ± 0.0028 | 1.0007 ± 0.0028 | 0.851 (×0.977) | 0.648 |
| 16/60 | 4.233 | slab | 1.3218 ± 0.0026 | 1.3158 | 1.2979 | 1.0076 ± 0.0028 | 1.0082 ± 0.0028 | 0.847 (×0.972) | 0.641 |
| no steel | 0 | — | 1.6407 ± 0.0029 | 1.6334 | 1.6119 | 1.2507 ± 0.0033 (vs slab) | 1.2521 | 0.001 | 0.001 |

Ar/CO2/iso 93/5/2 (SPS gas), band ratio of 18/60 to 18/50:
- wires: 1.0039 ± 0.0047 (5·10⁷ photons per mesh);
- slab: 1.0052 ± 0.0039 (10⁸).

Absolute values are within 1.5 % of Ar/iso: wires 18/50 1.782, slab 18/50 1.297 ·10⁻³. Every
other slab candidate is within +1.1 % of 18/50, and no steel is +26.2 %
(`photon_band_40_100keV.csv`).

### Where the hits come from (wires, Ar/iso, per photon, 10⁻³)

| E | mesh | all | mesh steel (e⁻ + Fe/Cr fluo.) | pad Cu (e⁻ + Cu-K) | gas (beam photon) | drift cathode | other |
|---|---|---|---|---|---|---|---|
| 40 keV | 18/50 | 3.236 | 1.433 | 0.954 | 0.734 | 0.105 | 0.010 |
| 40 keV | 18/60 | 3.237 | 1.324 | 1.066 | 0.730 | 0.107 | 0.011 |
| 60 keV | 18/50 | 1.656 | 0.790 | 0.540 | 0.274 | 0.048 | 0.003 |
| 60 keV | 18/60 | 1.652 | 0.730 | 0.599 | 0.275 | 0.046 | 0.003 |
| 100 keV | 18/50 | 0.841 | 0.363 | 0.265 | 0.130 | 0.055 | 0.028 |
| 100 keV | 18/60 | 0.837 | 0.336 | 0.291 | 0.128 | 0.054 | 0.028 |
| 60 keV | no steel | 1.460 | 0.001 | 1.131 | 0.278 | 0.048 | 0.002 |
| 60 keV | 18/50 slab | 1.163 | 0.824 | 0.016 | 0.273 | 0.050 | 0.001 |

- Gas and drift-cathode hits do not depend on the mesh.
- Mesh-origin hits fall less than the steel. With wires they scale as m^0.48–0.53 in steel
  areal mass m (log-log slope, `scaling_vs_steel_loglog.csv`). With the slab the exponent is
  0.02–0.38.
- At fixed 18 µm wire, the mesh-origin hits fall less than 1/pitch: ×0.926 against 0.872 for
  18/60, and ×0.855 against 0.773 for 18/70. The 16 µm wire gives more mesh-origin hits per
  mg of steel than 18 µm, because thinner wires reabsorb less.
- Sanity check of the wire geometry: pad-Cu hits relative to no steel at 60 keV are 0.48 /
  0.53 / 0.57 / 0.56 for 18/50, 18/60, 18/70 and 16/60. That is 0.88–0.90 × the optical open
  fraction (o/p)² (0.541, 0.592, 0.633, 0.623) for every mesh.

### Folded with P2Sim (Matthieu Gailliard, `BkgHistograms.root`, 10–150 keV), MHz per layer

| layer | 18/50 wires | 18/60 wires | ratio | 18/50 slab | 18/60 slab | ratio | no steel |
|---|---|---|---|---|---|---|---|
| MM0 | 92.34 ± 0.17 | 92.70 ± 0.17 | 1.0039 ± 0.0027 | 79.11 ± 0.16 | 79.47 ± 0.17 | 1.0046 ± 0.0029 | 93.14 |
| MM1 | 41.65 ± 0.09 | 41.62 ± 0.09 | 0.9993 ± 0.0031 | 30.22 ± 0.07 | 30.27 ± 0.07 | 1.0015 ± 0.0034 | 37.26 |
| MM2 | 33.89 ± 0.08 | 33.87 ± 0.07 | 0.9994 ± 0.0032 | 24.51 ± 0.06 | 24.55 ± 0.06 | 1.0015 ± 0.0036 | 30.23 |

- These are n ≥ 1 rates. The n ≥ 10 and n ≥ 30 ratios are within 0.001 of them
  (`fold_p2sim_mesh.csv`).
- The fold covers 39 724 of the 47 120 MHz entering MM0. Photons above 150 keV, and the
  angular spread of the P2Sim photons, are not simulated here; all runs are at normal
  incidence, as in rnd2026.

### Spectrum shape

KS distance of the n spectrum of detected photon events, 18/60 against 18/50, 10–150 keV:
- slab: 0.004–0.011, p = 0.07–0.94;
- wires: 0.006–0.018, p = 0.00–0.39 (p < 0.05 at 15, 40, 100 and 150 keV).

With 10⁴–10⁵ hits per point, a KS of 0.01 is significant. It is consistent with steel
electrons and Fe/Cr-K being swapped for Cu electrons and Cu-K, which have different spectra.
That is a reading, not a separate test. The shift changes no threshold rate: in the 40–100 keV
band the n ≥ 1, 5, 10 and 30 ratios agree to ±0.001.

### Electrons (100 MeV, 0°, 10⁵ per mesh, primaries in the drift gas)

| gas | mesh | mean | median | P(n<5) [%] | P(n<10) [%] | KS vs 18/50 (p) |
|---|---|---|---|---|---|---|
| Ar/iso | 18/45 | 45.33 ± 0.25 | 30 | 0.040 ± 0.006 | 1.81 ± 0.04 | 0.0026 (0.90) |
| Ar/iso | 18/50 | 44.99 ± 0.24 | 30 | 0.033 ± 0.006 | 1.75 ± 0.04 | — |
| Ar/iso | 18/60 | 44.84 ± 0.24 | 30 | 0.041 ± 0.006 | 1.75 ± 0.04 | 0.0019 (1.00) |
| Ar/iso | 18/70 | 44.64 ± 0.24 | 30 | 0.031 ± 0.006 | 1.84 ± 0.04 | 0.0032 (0.70) |
| Ar/iso | 16/60 | 44.97 ± 0.24 | 30 | 0.027 ± 0.005 | 1.79 ± 0.04 | 0.0028 (0.84) |
| Ar/iso | no steel | 44.84 ± 0.24 | 30 | 0.039 ± 0.006 | 1.75 ± 0.04 | 0.0025 (0.91) |
| Ar/iso | 18/50 wires | 44.79 ± 0.24 | 30 | 0.031 ± 0.006 | 1.86 ± 0.04 | — |
| Ar/iso | 18/60 wires | 45.47 ± 0.24 | 30 | 0.027 ± 0.005 | 1.74 ± 0.04 | 0.0037 (0.49) |
| Ar/CO2/iso | 18/50 | 42.99 ± 0.23 | 29 | 0.056 ± 0.007 | 2.65 ± 0.05 | — |
| Ar/CO2/iso | 18/60 | 42.42 ± 0.22 | 28 | 0.052 ± 0.007 | 2.72 ± 0.05 | 0.0045 (0.27) |
| Ar/CO2/iso | others | 43.05–43.49 | 28–29 | 0.048–0.070 | 2.66–2.74 | ≤ 0.0055 (≥ 0.09) |

The mean is dominated by the δ-ray tail, so its ±1.5 % scatter is ≤ 2σ. The low tail, which
sets the VMM inefficiency, agrees within its errors.

### Validation against `rnd2026_heed`

The 18/45 slab is the Geant4 default. With this commit it has the **same geometryHash**
(`e7d7d49a666e0a0c`) as `rnd2026_heed`, which used commit 6fa7f12 (cluster 12558227).
- Photons at 10–150 keV (rnd2026: 10⁶ per point; here 2·10⁶–4·10⁷): P(n ≥ 1) pulls are −1.2 to
  +0.6, except −2.0 at 50 keV. That is 1 of 10 points, which statistics allow.
- KS of the detected-event n spectra: p = 0.13–0.96.
- The P2Sim fold for MM0 is 79.32 ± 0.16 MHz here, against 79.29 MHz in rnd2026_heed.
- Electrons: KS = 0.0069 (p = 0.78); P(n < 10) 1.81 % here vs 1.89 % there (10⁴ events);
  mean 45.3 vs 43.9 (1.8σ of the 10⁴-event reference).

Files: `validation_vs_rnd2026_heed.csv`.

## How the mesh is modelled

Two models, chosen by `mm_sim --mesh-model`:

1. **slab** (default, every earlier production). The woven mesh is a slab of thickness 2d of
   stainless steel (G4_STAINLESS-STEEL, ρ = 8.00 g/cm³) at density ρ·πd/(4p), with
   p = d + opening. The steel per area is that of a plain weave: **ρ·πd²/(2p)**.
2. **wires** (added for this study, commit ddb0fb6).
   - Two crossed layers of straight steel cylinders of diameter d at pitch p, built with
     replicas, so the steel per area is again ρ·πd²/(2p).
   - The mesh has real holes: optical open fraction (o/p)².
   - The rest of the 2d mesh plane is gas.
   - The wires cover a 50 × 50 mm patch around the aim point (`--mesh-region 25`, 735 cells
     for 18/50).
   - Not woven, not calendered.
   - The no-steel limit was run with the slab only. A wire patch with zero cells cannot be
     built, and the two models are the same geometry at zero steel.

| mesh d/opening [µm] | pitch [µm] | slab [µm] | slab fill | steel [mg/cm²] | vs 18/50 | (o/p)² | status |
|---|---|---|---|---|---|---|---|
| 18/45 | 63 | 36 | 0.2244 | 6.463 | 1.079 | 0.510 | old Geant4 default (still the default) |
| 18/50 | 68 | 36 | 0.2079 | 5.988 | 1 | 0.541 | **measured mesh** (Alexandra 2026-10-09, `P2_MODEL.md`) |
| 18/60 | 78 | 36 | 0.1812 | 5.220 | 0.872 | 0.592 | candidate (detector team 2026-11-28) |
| 18/70 | 88 | 36 | 0.1606 | 4.627 | 0.773 | 0.633 | hypothetical |
| 16/60 | 76 | 32 | 0.1653 | 4.233 | 0.707 | 0.623 | hypothetical |
| 18/10⁶ ("no steel") | 10⁶ | 36 | 1.4·10⁻⁵ | 0.0004 | 0.00007 | 1 | limit: slab kept, steel removed |

`mm_sim` prints the steel values in its geometry banner, and they match the formula. For
16 µm wire the mesh plane is 32 µm, so the frame's board-side ring is 4 µm lower (3.996 mm).
The drift gas stays 3.964 mm.

**Assumptions and limits (labelled as such):**
- *Assumption:* the wire model is closer to the real mesh than the slab, because it has the
  real holes. It is still not the real mesh:
  - no weave undulation and no calendering (the COMSOL cell has 29.7 µm at the crossings);
  - wire contact points are not modelled;
  - the wires are 10⁻⁶ thinner than d so they touch but do not overlap their cells.

  The mesh-to-mesh ratios agree between the two very different models, which suggests the
  "no reduction" conclusion is robust. The absolute hit rate is not: slab and wires differ by
  27 %.
- *Assumption:* the steel is G4_STAINLESS-STEEL (Fe/Cr/Ni, 8.00 g/cm³), not the mesh's exact
  alloy. The candidate meshes (18/60, 18/70, 16/60) are nominal values; only 18/50 is
  measured.
- Photons hitting the mesh plane outside the 50 mm wire patch see gas there. In the slab runs,
  0.6–1.2 % of the mesh- or Cu-origin hits (40–150 keV) start outside that square. The bias
  on the wire-model totals is therefore < 0.3 % and common to all meshes.
- Electron escape from the steel depends on low-energy transport at the 1 µm production cut
  of the `P2FineCut` region. In the wire model that region covers the wires, because they are
  daughters of the mesh plane, whose LV is still called `Micromesh`.
- Normal incidence and a 11.43 mm beam spread, as in rnd2026. The P2Sim photons have a median
  incidence of 17° (`archive/NEEDED_INPUTS.md`), and that is not simulated.

## What was run

- `mm_sim` built on lxplus against LCG_106 ("--heed enabled"), gitDirty = 0. The binaries were
  copied out of the checkout so that later rebuilds could not change running jobs:
  - slab runs: commit **1ca036c**, `/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/bin/mm_sim`;
  - wire runs: commit **ddb0fb6**, `.../bin_ddb0fb6/mm_sim`.
- `submit_condor_p2.py --physics heed` (the default: `--heed --no-pixe --pai config`). The
  analysis checked heed = 1, pixe = 0 and gitDirty = 0 in every pooled file.
- Run settings: `-m p2`, drift gas 3.964 mm, normal incidence, beam spread 11.429 mm,
  `--skip-empty` for photons.
- Submission scripts: `/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/submit_meshscan*.sh`.
- **Photon source: the same as `rnd2026_heed`.** Mono-energetic photons at the rnd2026
  energies, then folded with Matthieu Gailliard's P2Sim flux (`hEnergy_i`, MHz per 5 keV, MM0–2)
  over 10–150 keV with log-log interpolation of P(E), as in
  `scripts/analysis/rnd2026_photons_electrons.py`.

Statistics (2·10⁶ photons per job, each job with its own seed):

| | 40, 50, 60, 80, 100, 150 keV, per point | 10–30 keV, per point |
|---|---|---|
| slab, Ar/iso | 4·10⁷ | 2·10⁶ |
| slab, Ar/CO2/iso | 2·10⁷ | 2·10⁶ |
| wires 18/50 and 18/60, Ar/iso | 4·10⁷ | 2·10⁶ |
| wires 18/45, 18/70, 16/60, Ar/iso | 2·10⁷ | 2·10⁶ |
| wires 18/50 and 18/60, Ar/CO2/iso | 10⁷ | 2·10⁶ |

- Electrons: 100 MeV, 0°, 5 × 2·10⁴ per mesh and gas: all slab meshes in both gases, plus
  wires 18/50 and 18/60 in Ar/iso.
- In total 3.3·10⁹ photons and 1.4·10⁶ electrons in 1706 jobs. All terminated normally
  (return value 0, "Job done" in every log).
- Gases: Ar/iso 95/5 (`ArIso`, the production baseline) and Ar/CO2/iso 93/5/2 (`ArCO2Iso9352`,
  the SPS July 2026 gas of runs ≤ 58).
- Outputs: `/eos/user/a/akallits/p2_out/meshscan_20261128/g4/mesh<wire>x<open>[_wires][_r2]/`.
  The `_r2` directories are a second round of the same points with new seeds; the analysis
  pools them.
- Job dirs and logs: `/afs/cern.ch/work/a/akallits/meshscan_g4_jobs/`.
- HTCondor clusters, 2026-11-28:
  - 13797812–13797851, round 1, slab; 13797816, 13797829, 13797837 and 13797846 in that range
    are not mine;
  - 13798167–13798178, round 2, slab;
  - 13798220–13798236, wires; 13798229 is not mine;
  - 13798313–13798314, wires round 2.

## Analysis

`scripts/analysis/mesh_scan_xray.py` (commit 0acbd02), run on lxplus on 2026-11-28:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
python3 scripts/analysis/mesh_scan_xray.py \
    --indir /eos/user/a/akallits/p2_out/meshscan_20261128/g4 \
    --ref /eos/user/a/akallits/p2_sim/rnd2026_heed \
    --bkg /afs/cern.ch/user/a/akallits/p2_tests/BkgHistograms.root --out <outdir>
```

- **Denominator:** RunMeta.thrown summed over the pooled files.
- **Pooling:** files are pooled only with equal geometryHash and gitHash, gitDirty = 0,
  heed = 1 and pixe = 0. Unfinished or unreadable files are skipped and listed in
  `problems.txt`. It is empty in the final run.
- **Hit:** n ≥ k primaries in the drift gas (`nPrimDrift`, Heed), for k = 1, 5, 10, 30.
- **Origin of a hit:** where its dominant ionising chain started (`convVolume`). When that is
  the gas, the origin is where the converting photon was born (`convParentBirthVolume`):
  - "gas (beam photon)": the beam photon itself converted in the gas;
  - "<solid> (e-)": an electron from that solid reached the gas;
  - "<solid> (fluo.)": a fluorescence photon from that solid was absorbed in the gas.
- **Scaling:** log-log slope of P against steel areal mass over the five real meshes.
- **Shape:** KS distance of the n spectrum against 18/50 of the same model.

Files:
- `photon_mesh_scan.csv`: per gas, energy and mesh, with origin columns;
- `photon_band_40_100keV.csv`;
- `scaling_vs_steel_loglog.csv`;
- `fold_p2sim_mesh.csv`;
- `electron_mesh_scan.csv`;
- `validation_vs_rnd2026_heed.csv`;
- `problems.txt`;
- `fig1_mesh_scan_photons.png`: left, 40–100 keV hit probability against steel areal mass
  (all hits and mesh-origin, slab and wires); right, wire model, ratio to 18/50 against energy;
- `fig2_spectra.png`: n spectra at 60 keV per 10⁶ photons (18/50, 18/60, no steel; slab and
  wires), and 100 MeV electrons.
