# Mesh scan -> VMM efficiency and timing: tables (auto-generated)

Script `scripts/analysis/mesh_scan_detector.py`, commit 31fb029, 2026-11-28.
Garfield inputs: **PLACEHOLDER (not the real mesh scan)**.

> **PLACEHOLDER INPUTS.** Only m18_48 / m18_50 / m18_55, built from the orchestrator's October Ar/iso numbers and the m18_50 transparency sweep; every mesh difference below is illustrative. Rerun on the real CSVs before quoting anything.

Efficiency = threshold survival F (fraction of tracks whose pad fires). The SPS detector efficiency is 0.956 x F (DREAM-measured non-threshold losses). Delta = inefficiency(mesh) - inefficiency(m18_50), paired events, error = stat (1 sigma, Heed-event bootstrap). Same V: mesh 450 V, gain ratio from the gain table. Equal gain: gain ratio 1 (mesh voltage retuned by dV). sigma68 = half the central 68 % of the threshold-crossing time (raw / walk-corrected with the hit's own amplitude). KS: two-sample KS distance of the raw time distribution vs m18_50 (and after aligning medians).

## P2 signal (100 MeV e-)

### ArCO2Iso9352, 625 V/cm  (rnd2026_heed mu 150 GeV as e- proxy (ASSUMPTION), primaries thinned x0.935 (heed_mip e-/mu))

m18_50: F = 0.8920 +- 0.0016; d ineff/d lnG = -0.228, d ineff/d lnT = -0.264; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9626 | +0.0302 | 0.8956 | -0.36 +- 0.04 | 0.8889 | +0.31 +- 0.03 | +nan / -0.7 | 0.0635 | 0.0067 | 0.0635 | 34.5 / 14.8 | 104.5 | 0.008 / 0.003 |
| m18_50 | 0.9753 | +0.0000 | 0.8920 | +0.00 +- 0.00 | 0.8920 | +0.00 +- 0.00 | +nan / -0.0 | 0.0606 | 0.0066 | 0.0606 | 34.6 / 14.8 | 105.1 | 0.000 / 0.000 |
| m18_55 | 0.9951 | -0.0769 | 0.8780 | +1.40 +- 0.06 | 0.8974 | -0.54 +- 0.04 | +nan / +1.7 | 0.0768 | 0.0059 | 0.0563 | 35.2 / 14.7 | 106.8 | 0.023 / 0.005 |

### ArCO2Iso9352, 750 V/cm  (rnd2026_heed mu 150 GeV as e- proxy (ASSUMPTION), primaries thinned x0.935 (heed_mip e-/mu))

m18_50: F = 0.8769 +- 0.0016; d ineff/d lnG = -0.248, d ineff/d lnT = -0.276; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned | Delta data-driven same V / equal G [%] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.8761 | +0.0302 | 0.8714 | +0.55 +- 0.06 | 0.8638 | +1.31 +- 0.06 | +nan / -0.7 | 0.0849 | 0.0092 | 0.0849 | 35.9 / 15.7 | 109.6 | 0.009 / 0.003 | +0.34 / +0.96 |
| m18_50 | 0.9182 | +0.0000 | 0.8769 | +0.00 +- 0.00 | 0.8769 | +0.00 +- 0.00 | +nan / -0.0 | 0.0736 | 0.0078 | 0.0736 | 35.7 / 15.6 | 109.0 | 0.000 / 0.000 | +0.00 / +0.00 |
| m18_55 | 0.9839 | -0.0769 | 0.8751 | +0.18 +- 0.07 | 0.8946 | -1.77 +- 0.07 | +nan / +1.7 | 0.0791 | 0.0056 | 0.0578 | 35.7 / 15.4 | 109.4 | 0.006 / 0.003 | +0.16 / -1.31 |

### ArCF4Iso, 625 V/cm  (rnd2026_heed mu 150 GeV as e- proxy (ASSUMPTION), primaries thinned x0.942 (heed_mip e-/mu))

m18_50: F = 0.9093 +- 0.0014; d ineff/d lnG = -0.183, d ineff/d lnT = -0.216; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9318 | +0.0302 | 0.9094 | -0.02 +- 0.04 | 0.9039 | +0.54 +- 0.04 | +nan / -0.7 | 0.0583 | 0.0192 | 0.0583 | 28.6 / 6.9 | 76.2 | 0.004 / 0.004 |
| m18_50 | 0.9550 | +0.0000 | 0.9093 | +0.00 +- 0.00 | 0.9093 | +0.00 +- 0.00 | +nan / -0.0 | 0.0549 | 0.0186 | 0.0549 | 28.7 / 6.9 | 76.2 | 0.000 / 0.000 |
| m18_55 | 0.9911 | -0.0769 | 0.9029 | +0.64 +- 0.05 | 0.9170 | -0.77 +- 0.04 | +nan / +1.7 | 0.0620 | 0.0178 | 0.0500 | 29.4 / 6.9 | 77.6 | 0.021 / 0.008 |

### ArCF4Iso, 750 V/cm  (rnd2026_heed mu 150 GeV as e- proxy (ASSUMPTION), primaries thinned x0.942 (heed_mip e-/mu))

m18_50: F = 0.9086 +- 0.0014; d ineff/d lnG = -0.188, d ineff/d lnT = -0.232; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9196 | +0.0302 | 0.9078 | +0.08 +- 0.05 | 0.9022 | +0.65 +- 0.04 | +nan / -0.7 | 0.0592 | 0.0179 | 0.0592 | 28.9 / 7.0 | 76.8 | 0.003 / 0.003 |
| m18_50 | 0.9470 | +0.0000 | 0.9086 | +0.00 +- 0.00 | 0.9086 | +0.00 +- 0.00 | +nan / -0.0 | 0.0551 | 0.0173 | 0.0551 | 28.9 / 6.9 | 76.8 | 0.000 / 0.000 |
| m18_55 | 0.9896 | -0.0769 | 0.9036 | +0.51 +- 0.06 | 0.9177 | -0.91 +- 0.05 | +nan / +1.7 | 0.0612 | 0.0163 | 0.0491 | 29.5 / 7.0 | 77.9 | 0.018 / 0.007 |

### ArIso, 625 V/cm  (rnd2026_heed e- 100 MeV)

m18_50: F = 0.9055 +- 0.0029; d ineff/d lnG = -0.217, d ineff/d lnT = -0.261; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9136 | +0.0302 | 0.9042 | +0.13 +- 0.05 | 0.8978 | +0.77 +- 0.04 | +nan / -0.7 | 0.0487 | 0.0031 | 0.0487 | 39.0 / 19.7 | 121.1 | 0.003 / 0.003 |
| m18_50 | 0.9430 | +0.0000 | 0.9055 | +0.00 +- 0.00 | 0.9055 | +0.00 +- 0.00 | +nan / -0.0 | 0.0427 | 0.0027 | 0.0427 | 39.1 / 19.6 | 121.1 | 0.000 / 0.000 |
| m18_55 | 0.9888 | -0.0769 | 0.8995 | +0.60 +- 0.06 | 0.9150 | -0.95 +- 0.05 | +nan / +1.7 | 0.0496 | 0.0021 | 0.0347 | 39.3 / 19.5 | 122.1 | 0.013 / 0.004 |

### ArIso, 750 V/cm  (rnd2026_heed e- 100 MeV)

m18_50: F = 0.8819 +- 0.0032; d ineff/d lnG = -0.257, d ineff/d lnT = -0.285; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.7957 | +0.0302 | 0.8655 | +1.64 +- 0.07 | 0.8570 | +2.49 +- 0.08 | +nan / -0.7 | 0.0825 | 0.0065 | 0.0825 | 41.5 / 21.1 | 129.2 | 0.020 / 0.005 |
| m18_50 | 0.8651 | +0.0000 | 0.8819 | +0.00 +- 0.00 | 0.8819 | +0.00 +- 0.00 | +nan / -0.0 | 0.0605 | 0.0042 | 0.0605 | 41.0 / 20.9 | 127.3 | 0.000 / 0.000 |
| m18_55 | 0.9734 | -0.0769 | 0.8946 | -1.27 +- 0.08 | 0.9112 | -2.93 +- 0.09 | +nan / +1.7 | 0.0527 | 0.0022 | 0.0365 | 40.5 / 20.6 | 125.9 | 0.017 / 0.004 |

### ArIso9010, 625 V/cm  (rnd2026_heed e- 100 MeV)

m18_50: F = 0.9348 +- 0.0025; d ineff/d lnG = -0.168, d ineff/d lnT = -0.199; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9879 | +0.0302 | 0.9387 | -0.39 +- 0.04 | 0.9340 | +0.08 +- 0.01 | +nan / -0.7 | 0.0274 | 0.0034 | 0.0274 | 32.2 / 13.9 | 100.6 | 0.013 / 0.003 |
| m18_50 | 0.9920 | +0.0000 | 0.9348 | +0.00 +- 0.00 | 0.9348 | +0.00 +- 0.00 | +nan / -0.0 | 0.0270 | 0.0033 | 0.0270 | 32.5 / 14.0 | 101.5 | 0.000 / 0.000 |
| m18_55 | 0.9984 | -0.0769 | 0.9220 | +1.29 +- 0.06 | 0.9356 | -0.08 +- 0.01 | +nan / +1.7 | 0.0360 | 0.0033 | 0.0261 | 33.1 / 14.0 | 103.9 | 0.032 / 0.007 |

### ArIso9010, 750 V/cm  (rnd2026_heed e- 100 MeV)

m18_50: F = 0.9284 +- 0.0026; d ineff/d lnG = -0.183, d ineff/d lnT = -0.220; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9383 | +0.0302 | 0.9290 | -0.07 +- 0.04 | 0.9234 | +0.50 +- 0.04 | +nan / -0.7 | 0.0328 | 0.0040 | 0.0328 | 33.4 / 14.5 | 103.8 | 0.006 / 0.002 |
| m18_50 | 0.9593 | +0.0000 | 0.9284 | +0.00 +- 0.00 | 0.9284 | +0.00 +- 0.00 | +nan / -0.0 | 0.0301 | 0.0037 | 0.0301 | 33.4 / 14.5 | 104.1 | 0.000 / 0.000 |
| m18_55 | 0.9920 | -0.0769 | 0.9206 | +0.77 +- 0.06 | 0.9349 | -0.66 +- 0.04 | +nan / +1.7 | 0.0365 | 0.0032 | 0.0265 | 33.7 / 14.5 | 105.7 | 0.021 / 0.005 |

### NeIso, 625 V/cm  (rnd2026_heed e- 100 MeV)

m18_50: F = 0.6054 +- 0.0049; d ineff/d lnG = -0.513, d ineff/d lnT = -0.543; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9065 | +0.0302 | 0.6027 | +0.27 +- 0.08 | 0.5869 | +1.85 +- 0.07 | +nan / -0.7 | 0.3561 | 0.0689 | 0.3561 | 44.0 / 21.4 | 149.6 | 0.004 / 0.003 |
| m18_50 | 0.9383 | +0.0000 | 0.6054 | +0.00 +- 0.00 | 0.6054 | +0.00 +- 0.00 | +nan / -0.0 | 0.3347 | 0.0618 | 0.3347 | 44.0 / 21.4 | 149.6 | 0.000 / 0.000 |
| m18_55 | 0.9878 | -0.0769 | 0.5906 | +1.47 +- 0.10 | 0.6308 | -2.54 +- 0.08 | +nan / +1.7 | 0.3664 | 0.0522 | 0.3026 | 44.0 / 21.3 | 150.6 | 0.010 / 0.006 |

### NeIso, 750 V/cm  (rnd2026_heed e- 100 MeV)

m18_50: F = 0.5602 +- 0.0050; d ineff/d lnG = -0.520, d ineff/d lnT = -0.511; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.7927 | +0.0302 | 0.5309 | +2.93 +- 0.10 | 0.5147 | +4.54 +- 0.11 | +nan / -0.7 | 0.4444 | 0.1014 | 0.4444 | 44.1 / 22.0 | 152.4 | 0.012 / 0.004 |
| m18_50 | 0.8632 | +0.0000 | 0.5602 | +0.00 +- 0.00 | 0.5602 | +0.00 +- 0.00 | +nan / -0.0 | 0.3885 | 0.0792 | 0.3885 | 43.9 / 21.7 | 151.3 | 0.000 / 0.000 |
| m18_55 | 0.9730 | -0.0769 | 0.5828 | -2.27 +- 0.11 | 0.6235 | -6.33 +- 0.13 | +nan / +1.7 | 0.3763 | 0.0544 | 0.3120 | 43.9 / 21.3 | 150.6 | 0.013 / 0.007 |

### NeIso8515, 625 V/cm  (rnd2026_heed e- 100 MeV)

m18_50: F = 0.8126 +- 0.0039; d ineff/d lnG = -0.373, d ineff/d lnT = -0.414; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9985 | +0.0302 | 0.8235 | -1.09 +- 0.05 | 0.8124 | +0.03 +- 0.01 | +nan / -0.7 | 0.1066 | 0.0198 | 0.1066 | 36.5 / 14.1 | 122.0 | 0.014 / 0.003 |
| m18_50 | 0.9990 | +0.0000 | 0.8126 | +0.00 +- 0.00 | 0.8126 | +0.00 +- 0.00 | +nan / -0.0 | 0.1064 | 0.0198 | 0.1064 | 36.7 / 14.2 | 123.1 | 0.000 / 0.000 |
| m18_55 | 0.9998 | -0.0769 | 0.7830 | +2.96 +- 0.09 | 0.8131 | -0.05 +- 0.01 | +nan / +1.7 | 0.1375 | 0.0198 | 0.1061 | 37.3 / 14.3 | 125.8 | 0.033 / 0.007 |

### NeIso8515, 750 V/cm  (rnd2026_heed e- 100 MeV)

m18_50: F = 0.8060 +- 0.0040; d ineff/d lnG = -0.375, d ineff/d lnT = -0.393; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9756 | +0.0302 | 0.8141 | -0.81 +- 0.06 | 0.8024 | +0.36 +- 0.03 | +nan / -0.7 | 0.1148 | 0.0215 | 0.1148 | 36.5 / 13.9 | 121.6 | 0.011 / 0.003 |
| m18_50 | 0.9839 | +0.0000 | 0.8060 | +0.00 +- 0.00 | 0.8060 | +0.00 +- 0.00 | +nan / -0.0 | 0.1118 | 0.0211 | 0.1118 | 36.5 / 14.0 | 122.4 | 0.000 / 0.000 |
| m18_55 | 0.9968 | -0.0769 | 0.7815 | +2.45 +- 0.08 | 0.8115 | -0.55 +- 0.04 | +nan / +1.7 | 0.1391 | 0.0204 | 0.1076 | 37.0 / 14.0 | 124.7 | 0.027 / 0.007 |

## SPS 150 GeV muons

### ArCO2Iso9352, 625 V/cm  (rnd2026_heed mu 150 GeV (SPS))

m18_50: F = 0.9091 +- 0.0014; d ineff/d lnG = -0.200, d ineff/d lnT = -0.211; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9626 | +0.0302 | 0.9122 | -0.32 +- 0.04 | 0.9064 | +0.27 +- 0.03 | +nan / -0.7 | 0.0479 | 0.0044 | 0.0479 | 34.0 / 14.7 | 102.5 | 0.008 / 0.003 |
| m18_50 | 0.9753 | +0.0000 | 0.9091 | +0.00 +- 0.00 | 0.9091 | +0.00 +- 0.00 | +nan / -0.0 | 0.0457 | 0.0043 | 0.0457 | 34.1 / 14.7 | 103.0 | 0.000 / 0.000 |
| m18_55 | 0.9951 | -0.0769 | 0.8975 | +1.16 +- 0.06 | 0.9128 | -0.38 +- 0.03 | +nan / +1.7 | 0.0581 | 0.0040 | 0.0425 | 34.8 / 14.7 | 104.8 | 0.024 / 0.006 |

### ArCO2Iso9352, 750 V/cm  (rnd2026_heed mu 150 GeV (SPS))

m18_50: F = 0.8962 +- 0.0015; d ineff/d lnG = -0.219, d ineff/d lnT = -0.268; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned | Delta data-driven same V / equal G [%] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.8761 | +0.0302 | 0.8908 | +0.55 +- 0.05 | 0.8836 | +1.26 +- 0.06 | +nan / -0.7 | 0.0660 | 0.0064 | 0.0660 | 35.7 / 15.4 | 107.5 | 0.007 / 0.003 | +0.34 / +0.96 |
| m18_50 | 0.9182 | +0.0000 | 0.8962 | +0.00 +- 0.00 | 0.8962 | +0.00 +- 0.00 | +nan / -0.0 | 0.0562 | 0.0053 | 0.0562 | 35.5 / 15.4 | 107.0 | 0.000 / 0.000 | +0.00 / +0.00 |
| m18_55 | 0.9839 | -0.0769 | 0.8948 | +0.15 +- 0.06 | 0.9110 | -1.48 +- 0.06 | +nan / +1.7 | 0.0600 | 0.0039 | 0.0436 | 35.5 / 15.3 | 107.3 | 0.005 / 0.003 | +0.16 / -1.31 |

### ArCF4Iso, 625 V/cm  (rnd2026_heed mu 150 GeV (SPS))

m18_50: F = 0.9210 +- 0.0013; d ineff/d lnG = -0.168, d ineff/d lnT = -0.190; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9318 | +0.0302 | 0.9217 | -0.08 +- 0.04 | 0.9165 | +0.45 +- 0.03 | +nan / -0.7 | 0.0485 | 0.0168 | 0.0485 | 28.2 / 6.8 | 74.3 | 0.004 / 0.003 |
| m18_50 | 0.9550 | +0.0000 | 0.9210 | +0.00 +- 0.00 | 0.9210 | +0.00 +- 0.00 | +nan / -0.0 | 0.0458 | 0.0163 | 0.0458 | 28.2 / 6.8 | 74.5 | 0.000 / 0.000 |
| m18_55 | 0.9911 | -0.0769 | 0.9145 | +0.64 +- 0.05 | 0.9274 | -0.65 +- 0.04 | +nan / +1.7 | 0.0510 | 0.0157 | 0.0421 | 28.7 / 6.8 | 75.7 | 0.020 / 0.007 |

### ArCF4Iso, 750 V/cm  (rnd2026_heed mu 150 GeV (SPS))

m18_50: F = 0.9204 +- 0.0014; d ineff/d lnG = -0.174, d ineff/d lnT = -0.197; threshold = 9.7 electrons-after-mesh equivalent at G_ref

| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] | dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] | t median [ns] | KS D raw / aligned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m18_48 | 0.9196 | +0.0302 | 0.9206 | -0.02 +- 0.04 | 0.9151 | +0.54 +- 0.04 | +nan / -0.7 | 0.0491 | 0.0157 | 0.0491 | 28.4 / 6.9 | 75.0 | 0.002 / 0.002 |
| m18_50 | 0.9470 | +0.0000 | 0.9204 | +0.00 +- 0.00 | 0.9204 | +0.00 +- 0.00 | +nan / -0.0 | 0.0456 | 0.0150 | 0.0456 | 28.4 / 6.9 | 75.0 | 0.000 / 0.000 |
| m18_55 | 0.9896 | -0.0769 | 0.9153 | +0.51 +- 0.05 | 0.9285 | -0.81 +- 0.04 | +nan / +1.7 | 0.0502 | 0.0143 | 0.0411 | 28.7 / 6.9 | 76.0 | 0.017 / 0.006 |

## Robustness (ArCO2Iso9352, 750 V/cm, P2 signal; every variant recalibrated on the SPS point)

| variant | G_ref | F(m18_50) | mesh | Delta ineff same V [%] | Delta ineff equal G [%] | model q05/med | thr/median |
|---|---|---|---|---|---|---|---|
| nominal | 3644 | 0.8769 | m18_48 | +0.55 +- 0.06 | +1.31 +- 0.06 | 0.326 | 0.374 |
| nominal | 3644 | 0.8769 | m18_55 | +0.18 +- 0.07 | -1.77 +- 0.07 | 0.326 | 0.374 |
| theta 0.5 | 3680 | 0.8712 | m18_48 | +0.49 +- 0.06 | +1.30 +- 0.06 | 0.315 | 0.369 |
| theta 0.5 | 3680 | 0.8712 | m18_55 | -0.10 +- 0.07 | -1.94 +- 0.07 | 0.315 | 0.369 |
| theta 1 | 3642 | 0.8733 | m18_48 | +0.60 +- 0.06 | +1.32 +- 0.06 | 0.319 | 0.376 |
| theta 1 | 3642 | 0.8733 | m18_55 | +0.11 +- 0.07 | -1.77 +- 0.07 | 0.319 | 0.376 |
| theta 3 | 3596 | 0.8752 | m18_48 | +0.57 +- 0.06 | +1.46 +- 0.06 | 0.333 | 0.379 |
| theta 3 | 3596 | 0.8752 | m18_55 | +0.01 +- 0.06 | -1.79 +- 0.07 | 0.333 | 0.379 |
| sigma_lnG 0.269 | 3400 | 0.8742 | m18_48 | +0.56 +- 0.06 | +1.46 +- 0.06 | 0.326 | 0.401 |
| sigma_lnG 0.269 | 3400 | 0.8742 | m18_55 | -0.01 +- 0.07 | -1.98 +- 0.07 | 0.326 | 0.401 |
| sigma_lnG 0.47 | 3840 | 0.8776 | m18_48 | +0.43 +- 0.05 | +1.24 +- 0.06 | 0.326 | 0.355 |
| sigma_lnG 0.47 | 3840 | 0.8776 | m18_55 | +0.06 +- 0.06 | -1.61 +- 0.06 | 0.326 | 0.355 |
| ENC 0 | 3634 | 0.8762 | m18_48 | +0.47 +- 0.06 | +1.32 +- 0.06 | 0.326 | 0.375 |
| ENC 0 | 3634 | 0.8762 | m18_55 | +0.04 +- 0.07 | -1.80 +- 0.07 | 0.326 | 0.375 |
| ENC 3000 | 3639 | 0.8757 | m18_48 | +0.56 +- 0.06 | +1.33 +- 0.06 | 0.326 | 0.375 |
| ENC 3000 | 3639 | 0.8757 | m18_55 | +0.09 +- 0.07 | -1.78 +- 0.07 | 0.326 | 0.375 |
| target: all VMM loss = threshold | 3125 | 0.8340 | m18_48 | +0.65 +- 0.06 | +1.59 +- 0.06 | 0.326 | 0.436 |
| target: all VMM loss = threshold | 3125 | 0.8340 | m18_55 | +0.11 +- 0.07 | -2.23 +- 0.07 | 0.326 | 0.436 |
| thr x0.5 after calib | 3644 | 0.9771 | m18_48 | +0.21 +- 0.03 | +0.38 +- 0.03 | 0.326 | 0.374 |
| thr x0.5 after calib | 3644 | 0.9771 | m18_55 | -0.07 +- 0.04 | -0.48 +- 0.03 | 0.326 | 0.374 |
| thr x1.5 after calib | 3644 | 0.7437 | m18_48 | +0.69 +- 0.07 | +1.94 +- 0.07 | 0.326 | 0.374 |
| thr x1.5 after calib | 3644 | 0.7437 | m18_55 | +0.14 +- 0.08 | -2.90 +- 0.08 | 0.326 | 0.374 |
| no pillar shadow | 3313 | 0.8757 | m18_48 | +0.50 +- 0.06 | +1.34 +- 0.06 | 0.349 | 0.390 |
| no pillar shadow | 3313 | 0.8757 | m18_55 | +0.08 +- 0.07 | -1.86 +- 0.07 | 0.349 | 0.390 |

## Convergence (ArCO2Iso9352, 750 V/cm)

| variant | mesh | G_ref | F same V | Delta same V [%] | Delta equal G [%] | sigma68 raw / walk [ns] | t median [ns] |
|---|---|---|---|---|---|---|---|
| N 10000 | m18_50 | 3574 | 0.8700 +- 0.0034 | +0.00 +- 0.00 | +0.00 +- 0.00 | 36.17 / 15.71 | 110.69 |
| N 10000 | m18_48 | 3574 | 0.8639 +- 0.0034 | +0.61 +- 0.12 | +1.41 +- 0.12 | 36.55 / 15.63 | 110.96 |
| N 10000 | m18_55 | 3574 | 0.8699 +- 0.0034 | +0.01 +- 0.14 | -1.76 +- 0.13 | 36.01 / 15.43 | 111.12 |
| N 40000 (nominal) | m18_50 | 3644 | 0.8769 +- 0.0016 | +0.00 +- 0.00 | +0.00 +- 0.00 | 35.72 / 15.57 | 108.99 |
| N 40000 (nominal) | m18_48 | 3644 | 0.8714 +- 0.0017 | +0.55 +- 0.06 | +1.31 +- 0.06 | 35.86 / 15.70 | 109.56 |
| N 40000 (nominal) | m18_55 | 3644 | 0.8751 +- 0.0017 | +0.18 +- 0.07 | -1.77 +- 0.07 | 35.74 / 15.39 | 109.39 |
| N 160000 | m18_50 | 3617 | 0.8742 +- 0.0012 | +0.00 +- 0.00 | +0.00 +- 0.00 | 36.08 / 15.60 | 109.66 |
| N 160000 | m18_48 | 3617 | 0.8685 +- 0.0012 | +0.57 +- 0.03 | +1.39 +- 0.03 | 36.33 / 15.64 | 110.23 |
| N 160000 | m18_55 | 3617 | 0.8734 +- 0.0012 | +0.08 +- 0.03 | -1.82 +- 0.03 | 36.11 / 15.44 | 109.98 |
| step 0.1 ns (N 10000) | m18_50 | 3574 | 0.8700 +- 0.0034 | +0.00 +- 0.00 | +0.00 +- 0.00 | 36.17 / 15.71 | 110.69 |
| step 0.1 ns (N 10000) | m18_48 | 3574 | 0.8639 +- 0.0034 | +0.61 +- 0.12 | +1.41 +- 0.12 | 36.55 / 15.63 | 110.96 |
| step 0.1 ns (N 10000) | m18_55 | 3574 | 0.8699 +- 0.0034 | +0.01 +- 0.14 | -1.76 +- 0.13 | 36.01 / 15.43 | 111.12 |
| step 1.0 ns (N 10000) | m18_50 | 3574 | 0.8700 +- 0.0034 | +0.00 +- 0.00 | +0.00 +- 0.00 | 36.17 / 15.71 | 110.69 |
| step 1.0 ns (N 10000) | m18_48 | 3574 | 0.8639 +- 0.0034 | +0.61 +- 0.12 | +1.41 +- 0.12 | 36.55 / 15.63 | 110.96 |
| step 1.0 ns (N 10000) | m18_55 | 3574 | 0.8699 +- 0.0034 | +0.01 +- 0.14 | -1.76 +- 0.13 | 36.02 / 15.43 | 111.12 |
| step 0.5 ns (N 10000, same seed) | m18_50 | 3574 | 0.8700 +- 0.0034 | +0.00 +- 0.00 | +0.00 +- 0.00 | 36.17 / 15.71 | 110.69 |
| step 0.5 ns (N 10000, same seed) | m18_48 | 3574 | 0.8639 +- 0.0034 | +0.61 +- 0.12 | +1.41 +- 0.12 | 36.55 / 15.63 | 110.96 |
| step 0.5 ns (N 10000, same seed) | m18_55 | 3574 | 0.8699 +- 0.0034 | +0.01 +- 0.14 | -1.76 +- 0.13 | 36.01 / 15.43 | 111.12 |

