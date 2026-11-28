# Mesh scan: 18/50 → 18/60 and neighbours (night of 27–28 Nov 2026)

Request (detector team, 2026-11-28): the P2 mesh is 18 µm wire / 50 µm opening (measured). Would
18/60 reduce the steel and so the X-ray background, and what else changes?

**Answer from the simulation: 18/60 does not reduce the photon background. It costs about 15 % of
gain at the same mesh voltage (about +5 V to restore, possibly more) and gains transparency.**

| quantity, 18/60 against 18/50 | result | where |
|---|---|---|
| photon hits per photon, 40–100 keV | ratio 1.0014 ± 0.0024 (Ar/iso); 1.004 ± 0.005 (SPS gas) | `xray/` |
| 100 MeV e⁻ primaries | unchanged (KS p 0.09–1.00) | `xray/` |
| transparency, Ar/CO2/iso, 625 / 750 V/cm | 0.9725 → 0.9951 / 0.9316 → 0.9919 | `garfield/` |
| transparency, Ar/CF4/iso, 625 V/cm | 0.9529 → 0.9429 (more CF4 attachment) | `garfield/` |
| gain at the same mesh voltage | × 0.84–0.87 in all six gases; +5 V for equal gain | `garfield/` |
| ion backflow | +22 ± 5 % (2.7 % → 3.3 % at 625 V/cm) | `garfield/` |
| mesh → pad transit time | unchanged (rms 0.3–1.0 ns) | `garfield/` |
| VMM threshold survival, Ar/CO2/iso 625 / 750 V/cm, same voltage | −3.5 / −2.3 points | `detector/` |
| same, gain restored | +0.6 / +1.6 points | `detector/` |
| time spread after walk correction | unchanged within 0.2 ns | `detector/` |

Only 18/50 is a measured mesh; all others are hypothetical candidates, all assumed calendered as in
the COMSOL model (not measured on P2). Each subfolder README gives scripts, commits, HTCondor
clusters, checks and limits. `literature.md` has the published measurements used for comparison.

Open points:
- The size of the gain drop is not validated (one published pair of detectors needed +33 V for
  63 → 78 µm pitch; the simulation gives +8 V). A test detector would settle it.
- The wire-resolved Geant4 mesh gives a 27 % higher photon hit probability than the slab model
  used for all earlier numbers (`xray/README.md`). To be checked before anyone quotes it.
- Discharges, sag and handling are not simulated.
- `detector/README.md` was written on placeholder inputs; `detector/RESULTS_TABLES.md` and the
  CSVs are from the real Garfield tables.

Summary page: https://alexandra-kallitsopoulou.web.cern.ch/notes/unlisted/2026-11-28-p2-mesh-18-50-to-18-60-simulation.html
