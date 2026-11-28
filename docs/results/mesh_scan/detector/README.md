# Mesh scan: VMM efficiency and timing at detector level (2026-11-28)

**Status: the method is done and validated. The current numbers use PLACEHOLDER mesh inputs.**
The real Garfield tables (`../garfield/meshscan_{transparency,gain,through}.csv`) were not
available when this was written. Every mesh-to-mesh number in `RESULTS_TABLES.md`,
`mesh_detector_results.csv`, `robustness.csv`, `convergence.csv` and the figures comes from the
placeholder (column `placeholder = 1`, and "[PLACEHOLDER inputs]" in the figure titles). They show
the size of the effects. **Do not quote them.** The calibration and validation against SPS data
(below) do not depend on the placeholder.

To rerun on the real CSVs (writes into this folder; about 1 h on 12 cores):

```bash
python3 scripts/analysis/mesh_scan_detector.py --garfield docs/results/mesh_scan/garfield --out docs/results/mesh_scan/detector
```

You need the Python of `~/miniconda3` (numpy, scipy, matplotlib, uproot, pandas) and the Heed samples in
`~/p2_scratch_meshscan` (or `--heed-dir`; see "Inputs"). `--quick` runs in about 1 min with 3000 events.

- Script: `scripts/analysis/mesh_scan_detector.py`. It imports `vmm/vmm_shaper.py`,
  `vmm/time_resolution.py` and `stage_b/gas.py` and does not change them.
- Commit: see `run_log.txt` / `validation.json`. Date: 2026-11-28.

## The question

The detector team asked (2026-11-28) what it would cost to replace the measured woven mesh
m18_50 (18 µm wire, 50 µm opening) with a more open one. Here the question is turned into VMM
efficiency and hit timing for the P2 signal (100 MeV e⁻). The script compares each mesh with m18_50
in two ways:
- **same V**: mesh at 450 V. The mesh changes both T and the gain.
- **equal gain**: the mesh voltage is retuned so the gain matches m18_50. Only T changes, and the
  script reports the ΔV this takes.

## Model (per pad, one through-going track)

| step | what | source |
|---|---|---|
| primaries | z and electron count of every DriftGas `ClusterTree` row (one row ≈ one Heed electron), production sample `rnd2026_heed` (Geant4 + Heed, `--physics heed`, commit 6fa7f12; RunMeta heed = 1, pixe = 0 checked) | ArIso, ArIso9010, NeIso, NeIso8515: **100 MeV e⁻**, 10 000 events. ArCO2Iso9352, ArCF4Iso: rnd2026_heed has **only 150 GeV µ** (100 000 events). For the e⁻ signal, those µ events are used with their electrons binomially thinned by the heed_mip e⁻/µ ratio (0.935 ArCO2Iso9352, 0.942 ArCF4Iso; `heed_samples.csv`). **ASSUMPTION:** the e⁻/µ difference is a uniform thinning. The heed_mip e⁻ vs µ KS distance is 0.044 in both gases. |
| drift | t = d/v_d + N(0, σ_L√d/v_d), Magboltz attachment (zero in the dry tables) | `stage_b.gas.MagboltzTable`, `stage_b/gas_tables/magboltz_dry_20261008.json` (the same tables as `$P2_DATA/gas_tables/*.gas`) |
| pillars | the track sits at a random point of the pillar lattice. Each electron lands at that point plus transverse diffusion and is lost if it lands on a pillar. | 0.5 mm diameter, 2.000 mm pitch, `docs/P2_GEOMETRY.md` §2 (P2_Mask2.gbr). **ASSUMPTIONS:** square lattice (from count/area); geometric shadow only, with no focusing of electrons onto the pillar |
| mesh | binomial survival with probability T(mesh, gas, E, V). The transit time to the pads is N(t_mean, t_rms). | `meshscan_transparency.csv`, `meshscan_through.csv` (placeholder: see below) |
| gain | Polya θ = 2 per electron (as in `vmm/time_resolution.py`). The mean is G_ref × G(mesh)/G(m18_50), from mean_lnG at Penning r = 0.36, interpolated linearly in r. Per-pad factor exp(σ z) with σ_lnG = 0.39. | `meshscan_gain.csv`; r: `docs/results/gain/penning_r_from_gain.csv` |
| VMM3a | Athena shaper at 200 ns. Every electron enters as a delta charge (linear deposit on a 0.5 ns grid, FFT convolution). The pad fires if peak + ENC·N(0,1) ≥ threshold (ENC 1500 e⁻, a placeholder: ENC on the pads has never been measured). Time is the interpolated threshold crossing plus ENC/slope jitter. | `vmm/vmm_shaper.py`, `vmm/README.md` §6b |
| threshold | run_46 P2_OUT: sdt 224 on chips 14–19, baselines from `part4_numbers.json`, d = 31.9 DAC → **5.67 fC** (nominal route, 0.178 fC/DAC; the via-DREAM route gives 8.13 fC) | `vmm/README.md` §6b |

All meshes share the same random numbers: the same Heed events, diffusion, Polya draws, pillar
positions and survival uniforms. The mesh differences are therefore paired. Their errors are 1σ,
taken from the spread over Heed events, so the replicas of one Heed event are not treated as
independent. Each point has about 40 000 toy events (e⁻: 10 000 Heed events × 4; µ: 40 000 Heed events × 1).

**Efficiency here means threshold survival F**: the fraction of tracks whose pad fires. Tracks that
DREAM also loses (4.4 %: 3.5 % at pillars plus about 1 % other) are outside F. At SPS the detector
efficiency is 0.956 × F. Differences in inefficiency are the same in both conventions to ±4 % relative.

### Which gain-spread number, and why

HANDOVER §1 says "×4 across the chamber". OPEN_PROBLEMS gives std ln G = 0.269, which is the **Fe55
gain map of det1 on the cosmic bench**: 728 pads, a different chamber, read with VMM.

At the SPS calibration point, the measured spread of ln(median DREAM pulse height) over the
53 P2_OUT pads used is **0.40** (0.39 track-weighted), from `dream_padadc_eff_nominal_1_P2_OUT_hist.npz`.
That is the chamber, at the voltages, in the beam spot behind the 85 % / 96 % numbers, so
**σ_lnG = 0.39 is the nominal value**. The variants 0.269 (Fe55) and 0.47 test it. The value 0.47 adds,
in quadrature, the 0.26 per-pad threshold scatter that the data-side fit finds
(`threshold_model_P2_OUT.json`, `perpad.T_relrms`).

## Calibration: what is fitted

One number is fitted: **G_ref** (equivalently threshold/gain). The fit sets m18_50 at the SPS VMM
point (Ar/CO2/iso 93/5/2, 750 V/cm, 450 V, 150 GeV µ) to the measured threshold survival
**F = 0.8528 / 0.9556 = 0.8924**:
- 0.8528 is VMM run_46, P2_OUT, 53 pads.
- 0.9556 is DREAM eff_nominal_1, with the same pads, tracks and fiducial cuts
  (`P2_basket_analysis/.../dream_vmm_comparison/data/threshold_model_P2_OUT.json`).

This is the same factorisation the data-side model uses (eff_VMM = eff_DREAM × fraction above T).

In this placeholder run the m18_50 transparency at 750 V/cm is T = 0.918, from `transparency_sweep_gap150.csv`.

Result: **G_ref = 3.6 × 10³**. This is the effective gain seen by the 200 ns shaper, in the delta-charge
model. It becomes 5.2 × 10³ with the via-DREAM threshold. The DREAM calibration gives
G_eff = 4.0–6.9 × 10³ at the same point (`docs/results/gain/dream_calibration.md`). **The two agree
at the factor-1.5 level that the threshold conversion allows.** The absolute gain is not used anywhere
else.

## Validation against SPS data (nothing below is fitted)

| test | data | model | verdict |
|---|---|---|---|
| threshold / pooled median pulse height | 162/438 = **0.370** (fitted VMM level on DREAM spectra) | **0.374** | agrees |
| threshold / pooled MPV | 0.686 | 0.651 | agrees within 5 % |
| pulse-height shape, pooled over pads, KS distance (`fig_validation.png` left) | – | **0.021** | good |
| single-pad shape, q01 / q05 / q10 / q25 / q75 / q90 of pulse height ÷ median | 0.094 / 0.248 / 0.358 / 0.599 / 1.606 / 2.565 | 0.185 / 0.326 / 0.418 / 0.632 / 1.562 / 2.468 | **model low tail too thin below q10** (see below) |
| VMM mesh scan run_32/33, efficiency vs ΔV (calibrated at 0 V; signal scale per point from the data-side DREAM fit): 0 / −10 / −20 / −30 / −40 / −50 / −60 / −70 V | 0.734 / 0.607 / 0.459 / 0.313 / 0.193 / 0.113 / 0.065 / 0.041 | 0.734 / 0.602 / 0.446 / 0.295 / 0.170 / 0.100 / 0.059 / 0.040 | slope near nominal within 4 %. The model falls 10–15 % (relative) faster at 10–20 % efficiency. |
| same scan, with the 22.4 V e-folding from EFFICIENCY_AUTOPSY | – | 0.542 at −10 V, 0.075 at −40 V | the data's own signal scale implies a ~31 V e-folding (ln T vs ΔV of the data-side fits). 22.4 V is not consistent with this chain. |
| DREAM 96 % point: same chain, threshold at DREAM ZS (27/162 of the VMM level) | DREAM 0.956, of which 3.5 % is pillars (pillar fold) | F = **0.9991** | consistent: DREAM is not threshold-limited. **But** the geometric pillar shadow does not reproduce the 3.5 % of tracks DREAM loses completely at pillars (model 0.1 %). It does reproduce the partial loss: 4.7 % of electrons vs 5.6 % amplitude deficit in the data. |
| DREAM hit time, (MID − OUT)/√2, 68 % half-width, 625 V/cm | **17.0 ns** | **13.4 ns** | model 21 % narrower |
| same, 750 V/cm | **16.2 ns** | **14.1 ns** | model 13 % narrower |
| same, 90 % half-width, 625 / 750 V/cm | 28.0 / 26.5 | 21.7 / 23.1 | model tails thinner |

Notes on the validation:
- The DREAM timing is emulated as in `sps_drift_velocity_check.py`: CR-RC⁴ at 180 ns, ion box,
  16 × 60 ns samples, 30 % leading edge, 200–3500 ADC cut. The comparison uses the full set of
  quantiles (`fig_validation.png`, right).
- The data contain terms the model leaves out: per-channel t0 differences and the gain-dependent
  pulse shape (−11 ns per e-fold for frac30 × σ_lnG 0.39 ≈ 4.3 ns). The quadrature difference
  (10 ns at 625 V/cm, 8 ns at 750 V/cm) is the size of what is missing.
- The data get narrower from 625 to 750 V/cm and the model gets wider (v_d falls, T falls). The
  625 V/cm data may still carry the low-field loss of OPEN_PROBLEMS §1.
- The single-pad low tail in the data is broader below the 10 % quantile. The pillar shadow
  closes about a third of the gap (q05: 0.357 without it, 0.326 with it, data 0.248). The rest is
  probably the full pillar losses that are not modelled, charge sharing at pad edges, and noise
  hits. Its effect on mesh differences is tested two ways:
  1. A data-driven cross-check uses the measured DREAM per-pad spectra cut at the fitted level,
     with the mesh applied as a scale T·G on the mean signal. This is column
     `dineff_datadriven_*` in the ArCO2Iso9352 750 V/cm rows.
  2. The mesh scan above. Near the operating point its slope agrees to 4 %.
- **VMM timing**: no clean VMM single-chamber width exists. The trigger-referenced σ is 22–26 ns
  (P2_MID/OUT at drift 750 V), and the trigger-free estimates are 26.6 / 53.2 ns
  (`vmm_dream_matching/TIMING.md`). The model gives a raw σ68 of 35 ns and 15.5 ns walk-corrected,
  which is consistent with the data only at the factor-1.5 level. At this threshold (0.37 × median)
  the VMM time is dominated by time-walk: raw minus corrected is ~20 ns. The model's absolute VMM
  time is therefore **not validated**. Mesh-to-mesh differences in it are.

## Results (PLACEHOLDER inputs)

All tables, per gas and field, are in **`RESULTS_TABLES.md`** (auto-generated). For each mesh it
gives:
- T, Δln G, F at same V and at equal gain, and Δ inefficiency ± stat;
- ΔV for equal gain;
- P(n after mesh < threshold-equivalent), P(n < 5), P(n < 10);
- σ68 raw and walk-corrected, the median time, and the KS distance raw / median-aligned.

The full rows are in `mesh_detector_results.csv`, efficiency vs threshold (0.25–3 × the SPS
threshold) in `eff_vs_threshold.csv`, and the figures in `fig_*.png`.

How the placeholder was built:
- Only m18_48, m18_50 and m18_55 exist in it.
- m18_50 T(gas, E) comes from `transparency_sweep_gap150.csv`.
- The other meshes scale the m18_50 loss by the Ar/iso 625 V/cm loss ratios from 0.900 / 0.934 / 0.987.
- Δln G = +0.030 / −0.077 (Ar/iso, r = 0.3) is applied to every gas.
- Transit time: 2.0 ± 1.0 ns.

Another placeholder detail: for Ar/iso the m18_50 baseline at 625 V/cm is the sweep value 0.943 (a single
3000-electron run), not 0.934.

### Summary, P2 signal (100 MeV e⁻), SPS VMM settings, PLACEHOLDER mesh inputs

Δ is inefficiency(mesh) − inefficiency(m18_50) in percentage points, ± stat. A negative Δ means
the mesh is better.

| gas, E [V/cm] | T m18_50 | F m18_50 | m18_48: Δ same V / equal G | m18_55: Δ same V / equal G | σ68 raw / walk-corr. m18_50 [ns] | largest KS D of the time distribution vs m18_50 (raw / aligned) |
|---|---|---|---|---|---|---|
| ArCO2Iso9352, 625 | 0.975 | 0.892 | −0.36 ± 0.04 / +0.31 ± 0.03 | +1.40 ± 0.06 / −0.54 ± 0.04 | 34.6 / 14.8 | 0.023 / 0.005 |
| ArCO2Iso9352, 750 | 0.918 | 0.877 | +0.55 ± 0.06 / +1.31 ± 0.06 | +0.18 ± 0.07 / −1.77 ± 0.07 | 35.7 / 15.6 | 0.009 / 0.003 |
| ArCF4Iso, 625 | 0.955 | 0.909 | −0.02 ± 0.04 / +0.54 ± 0.04 | +0.64 ± 0.05 / −0.77 ± 0.04 | 28.7 / 6.9 | 0.021 / 0.008 |
| ArCF4Iso, 750 | 0.947 | 0.909 | +0.08 ± 0.05 / +0.65 ± 0.04 | +0.51 ± 0.06 / −0.91 ± 0.05 | 28.9 / 6.9 | 0.018 / 0.007 |
| ArIso, 625 | 0.943 | 0.906 | +0.13 ± 0.05 / +0.77 ± 0.04 | +0.60 ± 0.06 / −0.95 ± 0.05 | 39.1 / 19.6 | 0.013 / 0.004 |
| ArIso, 750 | 0.865 | 0.882 | +1.64 ± 0.07 / +2.49 ± 0.08 | −1.27 ± 0.08 / −2.93 ± 0.09 | 41.0 / 20.9 | 0.020 / 0.005 |
| ArIso9010, 625 | 0.992 | 0.935 | −0.39 ± 0.04 / +0.08 ± 0.01 | +1.29 ± 0.06 / −0.08 ± 0.01 | 32.5 / 14.0 | 0.032 / 0.007 |
| ArIso9010, 750 | 0.959 | 0.928 | −0.07 ± 0.04 / +0.50 ± 0.04 | +0.77 ± 0.06 / −0.66 ± 0.04 | 33.4 / 14.5 | 0.021 / 0.005 |
| NeIso, 625 | 0.938 | 0.605 | +0.27 ± 0.08 / +1.85 ± 0.07 | +1.47 ± 0.10 / −2.54 ± 0.08 | 44.0 / 21.4 | 0.010 / 0.006 |
| NeIso, 750 | 0.863 | 0.560 | +2.93 ± 0.10 / +4.54 ± 0.11 | −2.27 ± 0.11 / −6.33 ± 0.13 | 43.9 / 21.7 | 0.013 / 0.007 |
| NeIso8515, 625 | 0.999 | 0.813 | −1.09 ± 0.05 / +0.03 ± 0.01 | +2.96 ± 0.09 / −0.05 ± 0.01 | 36.7 / 14.2 | 0.033 / 0.007 |
| NeIso8515, 750 | 0.984 | 0.806 | −0.81 ± 0.06 / +0.36 ± 0.03 | +2.45 ± 0.08 / −0.55 ± 0.04 | 36.5 / 14.0 | 0.027 / 0.007 |

How to read it (the pattern will hold for the real tables, the sizes will not):
- **At equal gain a more open mesh always helps.** Only T changes.
- **At the same voltage**, the gain loss of a more open mesh (Δln G = −0.077 for 18/55 in the
  placeholder) competes with the T gain. The T gain wins only where T is well below 1: Ar/iso and
  Ne/iso 95/5 at 750 V/cm. In cold or isobutane-rich gases the same-V change is a **loss** of up to
  3 points (Ne/iso 85/15).
- **The low tail drives everything.** P(n after mesh < threshold-equivalent of 9.7 electrons) is
  4–8 % in the Ar mixtures and 33–39 % in Ne/iso 95/5 at the SPS gain. The Ne/iso efficiencies are
  low because every gas is run at the SPS gain here. Read Ne as relative only.
- **Timing does not depend on the mesh.** σ68 moves by ≤ 0.8 ns raw and ≤ 0.3 ns walk-corrected.
  The KS distance of the full time distribution vs m18_50 is ≤ 0.033 raw, ≤ 0.008 once the
  mesh-transit offset is aligned. In the placeholder that offset is identical by construction; the
  real `through` table will set it.
- The SPS-muon rows (tag `SPS_mu150GeV`) give the same deltas within 0.3 points.

### Sensitivity coefficients (to propagate the final Garfield numbers yourself)

These are central finite differences at m18_50, same events, equal gain:
- d ineff/d ln G uses ±0.10 in ln G.
- d ineff/d ln T uses T − 0.04, thinning the electrons.

To linear order, Δ inefficiency ≈ c_G·Δln G + c_T·Δln T. With the placeholder rows this reproduces
the full MC to about 10 % of the shift. Example: ArCO2Iso9352 at 750 V/cm, m18_55 equal gain, gives
−1.92 linear vs −1.77 full MC.

| gas | E | c_G = d ineff/d ln G | c_T = d ineff/d ln T | F(m18_50) |
|---|---|---|---|---|
| ArCO2Iso9352 | 625 | −0.228 | −0.264 | 0.892 |
| ArCO2Iso9352 | 750 | −0.248 | −0.276 | 0.877 |
| ArCF4Iso | 625 | −0.183 | −0.216 | 0.909 |
| ArCF4Iso | 750 | −0.188 | −0.232 | 0.909 |
| ArIso | 625 | −0.217 | −0.261 | 0.906 |
| ArIso | 750 | −0.257 | −0.285 | 0.882 |
| ArIso9010 | 625 | −0.168 | −0.199 | 0.935 |
| ArIso9010 | 750 | −0.183 | −0.220 | 0.928 |
| NeIso | 625 | −0.513 | −0.543 | 0.605 |
| NeIso | 750 | −0.520 | −0.511 | 0.560 |
| NeIso8515 | 625 | −0.373 | −0.414 | 0.813 |
| NeIso8515 | 750 | −0.375 | −0.393 | 0.806 |

Notes on the coefficients:
- The m18_50 T of the placeholder enters these values only weakly.
- |c_T| > |c_G| by 5–20 %: losing electrons also widens the relative fluctuation, which losing gain
  does not.
- The VMM mesh scan checks c_G near the operating point to 4 % (above).
- At a lower threshold all coefficients shrink. At 0.5× the SPS threshold, the m18_55 equal-gain Δ
  falls from −1.77 to −0.48 (`robustness.csv`).

### Robustness of the mesh differences (ArCO2Iso9352, 750 V/cm; each variant recalibrated to F = 0.8924)

Full table in `RESULTS_TABLES.md` and `fig_robustness.png`. Δ inefficiency [points]:

| variant | m18_48 same V / equal G | m18_55 same V / equal G |
|---|---|---|
| nominal (θ 2, σ_lnG 0.39, ENC 1500, pillars) | +0.55 / +1.31 | +0.18 / −1.77 |
| Polya θ 0.5 / 1 / 3 | +0.49 / +1.30, +0.60 / +1.32, +0.57 / +1.46 | −0.10 / −1.94, +0.11 / −1.77, +0.01 / −1.79 |
| σ_lnG 0.269 / 0.47 | +0.56 / +1.46, +0.43 / +1.24 | −0.01 / −1.98, +0.06 / −1.61 |
| ENC 0 / 3000 e⁻ | +0.47 / +1.32, +0.56 / +1.33 | +0.04 / −1.80, +0.09 / −1.78 |
| no pillar shadow | +0.50 / +1.34 | +0.08 / −1.86 |
| calibration target 0.8528 (all VMM loss from the threshold) | +0.65 / +1.59 | +0.11 / −2.23 |
| **data-driven** (measured DREAM per-pad spectra, mesh as a signal scale) | +0.34 / +0.96 | +0.16 / −1.31 |
| threshold × 0.5 / × 1.5 after calibration (a physics change, not a nuisance) | +0.21 / +0.38, +0.69 / +1.94 | −0.07 / −0.48, +0.14 / −2.90 |

How robust the deltas are:
- Across the model nuisances (θ, σ_lnG, ENC, pillars), **the equal-gain deltas move by ≤ ±12 %
  relative and the same-V deltas by ≤ ±0.15 points.**
- The calibration convention (target) moves the equal-gain deltas by +20 %.
- The data-driven method gives about 0.73× the model. That method leaves out the larger relative
  fluctuation that comes with thinning, so it is expected to be low.
- **Quote the equal-gain deltas with a −30 % / +20 % systematic.**
- The ordering of meshes and the sign of every Δ are stable in all variants.

### Convergence (`convergence.csv`)

| check | result |
|---|---|
| statistics: N = 10 000 / 40 000 / 160 000 | Δ(m18_55, equal gain) = −1.76 ± 0.13 / −1.77 ± 0.07 / −1.82 ± 0.03; Δ(m18_48, same V) = +0.61 ± 0.12 / +0.55 ± 0.06 / +0.57 ± 0.03, all consistent; G_ref 3574 / 3644 / 3617 (calibration stat ±1 %) |
| time grid 0.1 / 0.5 / 1.0 ns (same events) | efficiencies identical; σ68 moves by ≤ 0.01 ns. The charge is deposited linearly between grid points. |

## Problems and open points

1. **Placeholder inputs.** Every mesh number above must be redone with the real CSVs (command at the
   top).
2. **Simulated T at 750 V/cm** (0.918 in Ar/CO2/iso) sits on the edge that is known to come
   150–200 V/cm too early compared with data (OPEN_PROBLEMS §1). The calibration absorbs this for
   m18_50. The mesh differences at 750 V/cm are differences on that edge, so they may be
   overestimated. Read 625 V/cm as the safer field.
3. **Single-pad low tail.** The model's tail is thinner than DREAM's below q10. The 3.5 % of tracks
   that DREAM loses completely at the pillars are not reproduced by a geometric shadow. Both effects
   are common to all meshes; the data-driven cross-check bounds their effect.
4. **VMM absolute timing is not validated.** There is no clean VMM single-chamber width, and the
   model's raw 35 ns is walk-dominated. The DREAM timing is 13–21 % narrower in the model than in
   the data.
5. **Equal-gain ΔV.** The placeholder has no voltage scan, so ΔV is given only with the data
   e-folding of 22.4 V. The data's own signal scale in the mesh scan suggests about 31 V, and the
   simulation gives 31–35 V, so ΔV is uncertain by ×1.4. The equal-gain mode does not retune T to
   the new voltage; at a few volts that changes E_amp by about 1 %.
6. **µ as an e⁻ proxy** in Ar/CO2/iso and Ar/CF4/iso. The thinning reproduces the heed_mip e⁻ mean.
   The e⁻ low tail in heed_mip is slightly heavier (P(n<10) 2.8 % vs 2.3 % for µ in Ar/CO2/iso).
7. **One pad, normal incidence.** No charge sharing, no angle, no amplification-gap ionization, and
   the delta-charge shaper input (no ion tail).
8. **The pillar lattice** of the gerber (2 mm) differs from the lattice fitted to the data
   (3.0 mm, `pillar_numbers_eff_nominal_1.json`). The geometric numbers use the gerber.

## Files

| file | content |
|---|---|
| `RESULTS_TABLES.md` | all tables, auto-generated |
| `mesh_detector_results.csv` | one row per tag (nominal = P2 e⁻, SPS_mu150GeV) × gas × E × mesh |
| `eff_vs_threshold.csv` | F vs threshold (0.25–3 × 5.67 fC), same V and equal gain |
| `robustness.csv`, `convergence.csv` | nuisance variants and convergence |
| `validation.json` | calibration and validation numbers |
| `heed_samples.csv` | Heed primaries per gas (mean, median, P(n<5), P(n<10)), e⁻/µ ratios |
| `run_log.txt` | full log, including the commit |
| `fig_validation.png` | spectrum, mesh scan, DREAM timing vs SPS |
| `fig_dineff_per_mesh.png`, `fig_eff_vs_threshold.png`, `fig_time_distributions.png`, `fig_robustness.png` | results |

Inputs that are not in git:
- `~/p2_scratch_meshscan/rnd2026_heed/p2_<gas>_3p964mm_<particle>_th0_t0.root`, copied from
  `/eos/user/a/akallits/p2_sim/rnd2026_heed/`.
- `~/p2_scratch_meshscan/heed/heed_<gas>_3.964mm_th0[_muon150GeV].txt`, from `.../p2_sim/heed/`.
- Read-only data products of `../P2_basket_analysis/sps_beam_analysis/`:
  - `dream_vmm_comparison/data/`;
  - `vmm_threshold_tradeoff/gain_step_test.json`.
