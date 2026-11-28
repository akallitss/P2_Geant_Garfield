# Mesh geometry in bulk Micromegas: what is published (collected 2026-11-28)

Collected by a literature search for the mesh scan (`README.md`). Figure values were read by eye
(±2–5 points on transparency, ±10 % on gain and backflow ratios). There is **no published 18/50
against 18/60 comparison**; the closest are 18/45 against 18/60. No source covers timing, or
photon conversion in the mesh.

| source | meshes and conditions | finding |
|---|---|---|
| Kuger, thesis arXiv:1708.01624 and RD51 slides 2015 (exchangeable-mesh Micromegas, 128 µm gap, Ar/CO2 93/7, E_amp 42–47 kV/cm), **measured** | 18/45, 18/60, 30/50, 30/71 and others | Relative transparency at 600 V/cm: 18/45 95.5 %, 18/60 99.3 %, 30/50 73.6 %, 30/71 100 %. Transparency hardly depends on E_amp (< 2 % over 42–47 kV/cm). Open area alone is not a good predictor: finer wires give lower transparency at equal open area. Their Garfield simulation is a lower limit on the measured transparency. |
| Bhattacharya et al., JINST 9 (2014) C04037, arXiv:1605.02921 (bulk, 18 µm wire, 63 and 78 µm pitch, 128 µm gap, Ar/iso 90/10), **measured** | 18/45 against 18/60 | The 78 µm pitch plateau extends to about 3× higher E_drift/E_amp. Below about 400 V/cm the 78 µm mesh was 4–6 % lower (not explained). **Equal gain needed about +33 V for 78 µm pitch** (e-folding about 31 V for both). Best energy resolution equal (7.7–7.8 % σ at 5.9 keV). |
| Bhattacharya et al., arXiv:1605.02896, simulated pitch comparison | 63 against 78 µm pitch | Ion backflow at equal field ratio 25–30 % higher for 78 µm pitch; about 1 % at field ratio 100–200 measured for 63 µm. |
| Colas, Giomataris, Lepeltier, NIM A 535 (2004) 226, **measured** (electroformed meshes, 100 µm gap) | 500–1500 LPI | Backflow equals the inverse field ratio only if avalanche spread / pitch > 0.5; a 500 LPI mesh (spread/pitch 0.25–0.3) is about 4× above it. P2 meshes (68–78 µm pitch) are far inside the degraded regime. |
| Nikolopoulos et al., JINST 6 (2011) P06011, **measured** (18 µm wire, 63.5 µm pitch, Ar/CO2 85/15) | one mesh | Used for the validation in `../mesh/README.md`. Field-line-only estimates overestimate the transparency by 20 % at 2 kV/cm. |
| Gasik et al., arXiv:2306.07137, **measured** with α particles | 13/22, 15/25, 18/45, 30/80 | Discharge probability per α grows with mesh pitch (less charge sharing between cells). No dependence when the primary charge density is low. |
| Alviggi et al., RD51 2018 slides (unpublished talk) | 18/45, 28/50, 30/71, 30/80, calendered or not | Smaller openings gave a larger stable region; calendered meshes performed better; 18/45 calendered was the best tested. |
| Das et al., arXiv:2602.21238 (bulk, 18/45, 128 µm gap) | one mesh | Signal maximum at E_drift/E_amp = 0.0094 in Ar/iso 95/5. |
| Aune (IRFU), RD51 2016 slides | 18/45 | The stainless mesh is 15–20 % of the CLAS12 Micromegas material budget. Nothing on photon conversion. |

## Against this simulation

- **Transparency: agrees.** Direction and size match Kuger's measurement (here 90.4 % and
  99.5 % for 18/45 and 18/60 in Ar/CO2/iso at 625 V/cm, at a lower amplification field).
- **Ion backflow: agrees** (+24 % here for 63 → 78 µm pitch, +25–30 % published).
- **Gain: does not agree in size.** +8 V here for 63 → 78 µm pitch against +33 V measured by
  Bhattacharya et al. on two different detectors. Open.
- **Low drift field:** Bhattacharya's 78 µm mesh was a few % worse below 400 V/cm; the
  simulation shows no such loss (≥ 0.99 at 150–450 V/cm in Ar/CO2/iso for 18/60).
- **Discharges:** the measurements point to somewhat less stability for a coarser mesh under
  heavily ionising particles. Not simulated here.

Not accessed: Kuger et al., NIM A 824 (2016) 541 (its content is in the thesis); Alviggi et al.,
NIM A 958 (2020) 162359; Chefdeville's thesis; the NSW TDR.
