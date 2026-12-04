#!/usr/bin/env python3
"""Mesh scan -> detector-level VMM efficiency and timing (2026-11-28).

Question (detector team, 2026-11-28): what does replacing the measured woven mesh
m18_50 (18 um wire / 50 um opening) by a more open one (e.g. m18_60) do to the
VMM3a efficiency and hit timing of the P2 Micromegas, given the Garfield
transparency T and relative gain G per mesh?

Per-pad toy Monte Carlo for one through-going track, one pad:

  1. primaries  Heed electrons from the production sample rnd2026_heed (Geant4 +
                Heed, --physics heed): z of every DriftGas ClusterTree row and its
                nPrimary.  100 MeV e- for ArIso, ArIso9010, NeIso, NeIso8515;
                150 GeV mu for ArCO2Iso9352 and ArCF4Iso (rnd2026_heed has no
                electrons in those two gases; the muon sample is used as the
                electron proxy, checked against heed_mip e-/mu, see README).
  2. drift      t = d / v_d + N(0, sigma_L sqrt(d) / v_d), Magboltz dry table
                (stage_b.gas.MagboltzTable, the JSON stage_b reads); Magboltz
                attachment in the drift gap (zero in these dry tables).
  3. mesh       binomial survival with T(mesh, gas, E_drift, V_mesh) from the
                Garfield table, plus the mesh -> pad transit time
                N(t_mean, t_rms) from the `through` table.
  4. avalanche  Polya (theta) per electron, mean G_ref x G(mesh)/G(m18_50) at the
                same mesh voltage (same-V mode) or x 1 (equal-gain mode); per-pad
                gain factor exp(sigma_lnG z), z ~ N(0,1) (chamber non-uniformity).
  5. VMM3a      Athena closed-form shaper (vmm/vmm_shaper.py) at 200 ns, every
                electron a delta charge; fires if peak + ENC noise >= threshold;
                time = interpolated threshold crossing (+ ENC/slope jitter).

Random numbers are common to all meshes (same events, same diffusion, same
Polya draws, same survival uniforms), so mesh-to-mesh differences are paired
and their statistical errors are much smaller than the efficiencies' own.

Calibration: G_ref (equivalently threshold/gain) is fixed so that m18_50 at the
SPS VMM point (Ar/CO2/iso 93/5/2, 750 V/cm, 450 V, 150 GeV mu) reproduces the
measured VMM threshold survival 0.8528 / 0.9556 (run_46 / DREAM eff_nominal_1,
P2_OUT, same pads and tracks).  Validation against SPS data: DREAM per-pad
spectrum shape, the VMM mesh-scan efficiency curve (run_32/33), the DREAM
MID-OUT hit-time width at 625 and 750 V/cm, and the DREAM 96 % point.

    python3 scripts/analysis/mesh_scan_detector.py                 # everything
    python3 scripts/analysis/mesh_scan_detector.py --garfield <dir> --out <dir>
    python3 scripts/analysis/mesh_scan_detector.py --quick         # small N

Heed samples are read from --heed-dir (default ~/p2_scratch_meshscan, i.e.
copies of $P2_DATA/rnd2026_heed/*th0*.root and $P2_DATA/heed/*.txt).
"""
from __future__ import annotations

import argparse
import csv
import datetime
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "vmm"))
from stage_b.gas import MagboltzTable, DEFAULT_MAGBOLTZ  # noqa: E402
from vmm_shaper import VMMShaper, ELECTRONS_PER_FC  # noqa: E402
from time_resolution import _sigma68, _walk_correct  # noqa: E402

BASKET = REPO.parent / "P2_basket_analysis" / "sps_beam_analysis"

# ----------------------------------------------------------------------------
# Fixed inputs, each with its source
# ----------------------------------------------------------------------------
GAP_MM = 3.964                       # drift gas of the 4 mm frame (RunMeta driftGap_mm)
BASE_MESH = "m18_50"                 # measured mesh, docs/WORKING_RULES.md
PENNING_R = 0.36                     # docs/results/gain/penning_r_from_gain.csv (150 um, 450 V)
VM_NOM = 450.0
# SPS VMM operating point, vmm/README.md 6b and dream_vmm_comparison/data/run_conditions_P2_OUT.json
SPS_GAS, SPS_E, SPS_PARTICLE = "ArCO2Iso9352", 750.0, "muon150GeV"
PEAK_NS = 200.0
EFF_VMM_RUN46 = 0.8528               # threshold_model_P2_OUT.json eff_obs_all (53 pads)
EFF_DREAM_NOM1 = 0.9556              # same pads/tracks, DREAM eff_nominal_1
F_THR_TARGET = EFF_VMM_RUN46 / EFF_DREAM_NOM1   # threshold survival (data-side model), no pillars in the toy
# bulk pillars, docs/P2_GEOMETRY.md 2 (P2_Mask2.gbr, 2026-05-13): 0.5 mm diameter, 2.000 mm pitch
# (count/area 4.08 mm^2 per pillar -> square lattice, ASSUMPTION on the lattice type)
PILLAR_R_MM, PILLAR_PITCH_MM = 0.25, 2.0
# DREAM eff_nominal_1 P2_OUT pillar fold (pillar_numbers_eff_nominal_1.json): plateau far from
# pillars 0.9905, mean 0.9552 (3.5 % pillar deficit); amplitude deficit 5.6 % of the plateau
EFF_DREAM_PLATEAU = 0.9905
PILLAR_EFF_DEFICIT_DATA, PILLAR_AMP_DEFICIT_DATA = 0.0352, 0.0565
# The geometric shadow reproduces the partial losses (amplitude deficit) but not the tracks that
# DREAM loses completely at pillars (3.5 %, field focusing / charging not modelled), so those stay
# in the measured DREAM factor and the target is the same with or without the shadow.
F_TARGET_PILLARS = EFF_VMM_RUN46 / EFF_DREAM_NOM1
# run_46 P2_OUT chips 14-19 all at sdt 224; baselines part4_numbers.json
_BASE_DAC = {14: 201.1, 15: 179.6, 16: 198.5, 17: 186.7, 18: 182.6, 19: 204.3}
D_DAC = float(np.mean([224 - b for b in _BASE_DAC.values()]))   # 31.9 DAC above baseline
THR_FC_NOMINAL = D_DAC * 0.801 / 4.5                            # nominal route, 5.68 fC
THR_FC_VIA_DREAM = D_DAC * 0.9 / (0.196 * 18.0)                 # via-DREAM route, 8.1 fC
DREAM_ZS_OVER_VMM_T = 27.0 / 162.0   # DREAM ZS 27 ADC vs fitted VMM level 162 DREAM ADC
# chamber gain non-uniformity (see README for the choice)
SIGMA_LNG_SPS = 0.39                 # std ln(median DREAM amp), 53 P2_OUT pads, eff_nominal_1
SIGMA_LNG_FE55 = 0.269               # Fe55 det1 cosmic bench, RESULTS_gap_timing.md A2
THETA_NOM = 2.0                      # Polya theta of vmm/time_resolution.py
ENC_NOM = 1500.0                     # e-, placeholder (vmm/README 6b: ENC never measured)
E_FOLD_DATA_V = 22.4                 # VMM mesh scan + gain step, EFFICIENCY_AUTOPSY.md
GASES_P2 = ["ArCO2Iso9352", "ArCF4Iso", "ArIso", "ArIso9010", "NeIso", "NeIso8515"]
FIELDS_P2 = [625.0, 750.0]

PRIMARY_FILES = {
    ("ArIso", "electron100MeV"): "p2_ArIso_3p964mm_electron100MeV_th0_t0.root",
    ("ArIso9010", "electron100MeV"): "p2_ArIso9010_3p964mm_electron100MeV_th0_t0.root",
    ("NeIso", "electron100MeV"): "p2_NeIso_3p964mm_electron100MeV_th0_t0.root",
    ("NeIso8515", "electron100MeV"): "p2_NeIso8515_3p964mm_electron100MeV_th0_t0.root",
    ("ArCO2Iso9352", "muon150GeV"): "p2_ArCO2Iso9352_3p964mm_muon150GeV_th0_t0.root",
    ("ArCF4Iso", "muon150GeV"): "p2_ArCF4Iso_3p964mm_muon150GeV_th0_t0.root",
}
# P2 signal sample per gas: (particle file key, note)
SIGNAL_SAMPLE = {g: ("electron100MeV", "rnd2026_heed e- 100 MeV") for g in
                 ("ArIso", "ArIso9010", "NeIso", "NeIso8515")}
SIGNAL_SAMPLE.update({g: ("muon150GeV", "rnd2026_heed mu 150 GeV as e- proxy (ASSUMPTION)")
                      for g in ("ArCO2Iso9352", "ArCF4Iso")})


# ----------------------------------------------------------------------------
# Primaries
# ----------------------------------------------------------------------------
def load_primaries(heed_dir: Path, gas: str, particle: str):
    """Per event: distance to the mesh [mm] and electrons of every DriftGas row."""
    fn = heed_dir / "rnd2026_heed" / PRIMARY_FILES[(gas, particle)]
    cache = heed_dir / "cache" / (fn.stem + ".npz")
    if cache.exists():
        z = np.load(cache)
        return dict(off=z["off"], d=z["d"], n=z["n"], meta=json.loads(str(z["meta"])))
    import uproot
    f = uproot.open(fn)
    m = f["RunMeta"].arrays(library="np")
    assert int(m["heed"][0]) == 1 and int(m["pixe"][0]) == 0, "not a --physics heed sample"
    mesh_z = float(m["meshZ_mm"][0])
    thrown = int(m["thrown"].sum())
    c = f["ClusterTree"].arrays(["eventID", "z", "nPrimary", "volume"], library="np")
    sel = c["volume"] == "DriftGas"
    ev = c["eventID"][sel].astype(np.int64)
    d = (mesh_z - c["z"][sel]) * float(m["driftSign"][0])
    n = c["nPrimary"][sel].astype(np.int64)
    order = np.argsort(ev, kind="stable")
    ev, d, n = ev[order], d[order], n[order]
    counts = np.bincount(ev, minlength=thrown)
    off = np.concatenate([[0], np.cumsum(counts)])
    meta = dict(file=str(fn.name), gitHash=str(m["gitHash"][0]), heed=int(m["heed"][0]),
                pixe=int(m["pixe"][0]), thrown=thrown, meshZ_mm=mesh_z,
                driftGap_mm=float(m["driftGap_mm"][0]))
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, off=off, d=np.clip(d, 0, None).astype(np.float32),
                        n=n.astype(np.int32), meta=json.dumps(meta))
    return dict(off=off, d=np.clip(d, 0, None).astype(np.float32), n=n.astype(np.int32), meta=meta)


def load_heed_mip(heed_dir: Path, gas: str, muon: bool):
    fn = heed_dir / "heed" / f"heed_{gas}_3.964mm_th0{'_muon150GeV' if muon else ''}.txt"
    a = np.loadtxt(fn, comments="#")
    return a[:, 1].astype(int)


# ----------------------------------------------------------------------------
# Garfield inputs (real CSVs or the placeholder of 2026-11-28)
# ----------------------------------------------------------------------------
def _nn(x):
    return float('nan') if x is None else x


def _read_csv(p):
    with open(p) as f:
        return list(csv.DictReader(f))


class GarfieldTables:
    """T, ln G (at Penning r) and mesh->pad transit per (mesh, gas, E, vm)."""

    def __init__(self, gdir: Path, sweep_csv: Path):
        self.gdir = Path(gdir)
        ft, fg, fth = (self.gdir / f"meshscan_{k}.csv" for k in ("transparency", "gain", "through"))
        self.placeholder = not (ft.exists() and fg.exists())
        self.notes = []
        if self.placeholder:
            self._init_placeholder(sweep_csv)
        else:
            self._init_real(ft, fg, fth)

    # -- placeholder -----------------------------------------------------------
    def _init_placeholder(self, sweep_csv):
        """Orchestrator placeholder (October runs, Ar/iso 95/5, 625 V/cm, 450 V,
        3000 e- each): T 0.900 / 0.934 / 0.987 for 18/48, 18/50, 18/55 and
        ln G(r=0.3) 8.2716 / 8.2414 / 8.1645.  m18_50 T(gas, E) is taken from
        docs/results/mesh/transparency_sweep_gap150.csv (measured mesh, all six
        gases).  Other meshes: the m18_50 loss (1-T) is scaled by the Ar/iso
        625 V/cm loss ratio of that mesh, in every gas and field (ASSUMPTION),
        and the Ar/iso ln G difference is applied to every gas (ASSUMPTION).
        Transit: 2.0 +- 1.0 ns for every mesh (ASSUMPTION, no data)."""
        self.meshes = ["m18_48", "m18_50", "m18_55"]
        t_ar = {"m18_48": 0.900, "m18_50": 0.934, "m18_55": 0.987}
        lng = {"m18_48": 8.2716, "m18_50": 8.2414, "m18_55": 8.1645}
        self._loss_scale = {m: (1 - t_ar[m]) / (1 - t_ar["m18_50"]) for m in self.meshes}
        self._dlng = {m: lng[m] - lng["m18_50"] for m in self.meshes}
        self._sweep = {}
        for r in _read_csv(sweep_csv):
            self._sweep.setdefault(r["gas"], []).append((float(r["E_drift"]), float(r["T_micro"])))
        for g in self._sweep:
            self._sweep[g].sort()
        self.slope_lnG_per_V = {}   # unknown in placeholder
        self.notes.append("PLACEHOLDER inputs (orchestrator values of 2026-11-28 + "
                          "transparency_sweep_gap150.csv for m18_50); not the real mesh scan")

    def _sweep_T(self, gas, E):
        e, t = np.array(self._sweep[gas]).T
        return float(np.interp(E, e, t))

    # -- real ------------------------------------------------------------------
    def _init_real(self, ft, fg, fth):
        self.T = {}
        for r in _read_csv(ft):
            k = (r["mesh"], r["gas"], float(r["vm"]))
            self.T.setdefault(k, []).append((float(r["E"]), float(r["T"]), float(r.get("T_err") or 0)))
        for k in self.T:
            self.T[k].sort()
        lg = {}
        for r in _read_csv(fg):
            k = (r["mesh"], r["gas"], float(r["vm"]), float(r["E"]))
            lg.setdefault(k, []).append((float(r["r"]), float(r["mean_lnG"])))
        self.lnG = {}
        for k, v in lg.items():
            v.sort()
            rr, ll = np.array(v).T
            if len(rr) == 1:
                if abs(rr[0] - PENNING_R) > 0.02:
                    self.notes.append(f"gain {k}: only r={rr[0]}, used as is")
                self.lnG[k] = float(ll[0])
            else:   # ln G is linear in r (geom_gain_lines.txt): interpolate/extrapolate
                p = np.polyfit(rr, ll, 1)
                self.lnG[k] = float(np.polyval(p, PENNING_R))
        self.through = {}
        if fth.exists():
            for r in _read_csv(fth):
                k = (r["mesh"], r["gas"], float(r["vm"]))
                self.through.setdefault(k, []).append(
                    (float(r["E"]), float(r["t_mean"]), float(r["t_rms"])))
            for k in self.through:
                self.through[k].sort()
        else:
            self.notes.append("meshscan_through.csv missing: transit 2.0 +- 1.0 ns (ASSUMPTION)")
        self.meshes = sorted({k[0] for k in self.T})
        if BASE_MESH not in self.meshes:
            raise SystemExit(f"{BASE_MESH} missing from {ft}")
        # ln G slope in V per (mesh, gas, E)
        self.slope_lnG_per_V = {}
        for (m, g, vm, E) in self.lnG:
            pts = sorted((v, l) for (mm, gg, v, ee), l in self.lnG.items()
                         if mm == m and gg == g and ee == E)
            if len(pts) >= 2:
                v, l = np.array(pts).T
                self.slope_lnG_per_V[(m, g, E)] = float(np.polyfit(v, l, 1)[0])

    # -- queries ---------------------------------------------------------------
    def has(self, mesh, gas):
        if self.placeholder:
            return gas in self._sweep
        return any(k[0] == mesh and k[1] == gas for k in self.T)

    def transparency(self, mesh, gas, E, vm=VM_NOM):
        if self.placeholder:
            t50 = self._sweep_T(gas, E)
            return 1.0 - (1.0 - t50) * self._loss_scale[mesh]
        vms = sorted({k[2] for k in self.T if k[0] == mesh and k[1] == gas})
        # the 430/470 V cells exist at 625 V/cm only: use the mesh voltages
        # whose field range covers E (the requested one alone if it does)
        vals, use = [], []
        for v in vms:
            e, t, _ = np.array(self.T[(mesh, gas, v)]).T
            if not e.min() <= E <= e.max():
                continue
            vals.append(float(np.interp(E, e, t)))
            use.append(v)
        if not use:
            return float("nan")
        if vm in use:
            return vals[use.index(vm)]
        return float(np.interp(vm, use, vals)) if len(use) > 1 else vals[0]

    def lng(self, mesh, gas, E, vm=VM_NOM):
        if self.placeholder:
            return self._dlng[mesh]          # relative to m18_50 (only differences used)
        ks = [k for k in self.lnG if k[0] == mesh and k[1] == gas and k[2] == vm]
        if not ks:
            return float("nan")
        Es = np.array([k[3] for k in ks])
        k = ks[int(np.argmin(abs(Es - E)))]   # gain hardly depends on E_drift; nearest
        return self.lnG[k]

    def dlng(self, mesh, gas, E, vm=VM_NOM):
        return self.lng(mesh, gas, E, vm) - self.lng(BASE_MESH, gas, E, vm)

    def slope(self, mesh, gas, E):
        if not self.slope_lnG_per_V:
            return float("nan")
        ks = [k for k in self.slope_lnG_per_V if k[0] == mesh and k[1] == gas]
        if not ks:
            return float("nan")
        Es = np.array([k[2] for k in ks])
        return self.slope_lnG_per_V[ks[int(np.argmin(abs(Es - E)))]]

    def transit(self, mesh, gas, E, vm=VM_NOM):
        if self.placeholder or (mesh, gas, vm) not in self.through:
            return 2.0, 1.0
        e, tm, tr = np.array(self.through[(mesh, gas, vm)]).T
        return float(np.interp(E, e, tm)), float(np.interp(E, e, tr))


# ----------------------------------------------------------------------------
# Toy MC
# ----------------------------------------------------------------------------
class Shaper:
    """Unit-charge VMM response sampled on the time grid (vmm_shaper.VMMShaper)."""

    def __init__(self, step=0.5, t0=-5.0, t1=650.0, peak=PEAK_NS):
        self.step, self.t0 = step, t0
        self.nt = int(round((t1 - t0) / step))
        self.t = t0 + step * np.arange(self.nt)
        sh = VMMShaper(peak, t0, t1, time_step=step)
        h = np.asarray(sh.response([1.0], [0.0], step * np.arange(self.nt)), float)
        self.nfft = 1 << int(math.ceil(math.log2(2 * self.nt)))
        self.H = np.fft.rfft(h, self.nfft)

    def waveforms(self, ev_idx, times, charges, n_ev):
        """Linear (cloud-in-cell) deposit of each electron on the grid, then FFT
        convolution with h.  Returns (n_ev, nt)."""
        x = (times - self.t0) / self.step
        i0 = np.floor(x).astype(np.int64)
        fr = x - i0
        ok = (i0 >= 0) & (i0 + 1 < self.nt)
        e, i0, fr, q = ev_idx[ok], i0[ok], fr[ok], charges[ok]
        idx = e * self.nt + i0
        flat = (np.bincount(idx, q * (1 - fr), minlength=n_ev * self.nt)
                + np.bincount(idx + 1, q * fr, minlength=n_ev * self.nt))
        A = np.fft.rfft(flat.reshape(n_ev, self.nt), self.nfft, axis=1)
        return np.fft.irfft(A * self.H[None, :], self.nfft, axis=1)[:, : self.nt]


class Base:
    """Common random numbers for one (gas, particle, E_drift) point."""

    def __init__(self, prim, gas, E, n_rep, seed, theta=THETA_NOM, gas_table=None,
                 n_max_heed=None, keep_primary=1.0, pillars=True):
        rng = np.random.default_rng(seed)
        off, d, n = prim["off"], prim["d"], prim["n"]
        n_heed = len(off) - 1 if n_max_heed is None else min(n_max_heed, len(off) - 1)
        self.n_heed, self.n_rep = n_heed, n_rep
        self.N = n_heed * n_rep
        tr = (gas_table or MagboltzTable()).for_gas(gas, E)
        self.transport = tr
        # electrons: expand rows by nPrimary, replicate events n_rep times
        rows_ev = np.repeat(np.arange(n_heed), np.diff(off[: n_heed + 1]))
        rd, rn = d[: off[n_heed]], n[: off[n_heed]]
        e_heed = np.repeat(rows_ev, rn)
        e_d = np.repeat(rd, rn).astype(float)
        if keep_primary < 1.0:   # mu -> e- proxy: thin the primaries to the heed_mip e-/mu ratio
            k = np.random.default_rng(seed + 1000).uniform(0, 1, e_d.size) < keep_primary
            e_heed, e_d = e_heed[k], e_d[k]
        self.n_prim_heed = np.bincount(e_heed, minlength=n_heed)
        ev = (np.arange(n_rep)[:, None] * n_heed + e_heed[None, :]).ravel()
        dd = np.tile(e_d, n_rep)
        self.ev, self.heed_of_ev = ev, np.tile(np.arange(n_heed), n_rep)
        v, sl = tr.v_drift_mm_per_ns, tr.sigma_L_mm_per_sqrt_mm
        self.t_drift = dd / v + rng.normal(0, 1, dd.size) * sl * np.sqrt(np.maximum(dd, 1e-6)) / v
        att = np.exp(-dd / tr.attach_length_mm) if np.isfinite(tr.attach_length_mm) else np.ones_like(dd)
        self.u_surv = rng.uniform(0, 1, dd.size) / att      # survive if u_surv < T
        # pillar shadow: track at a random point of the pillar lattice cell, each electron
        # lands at that point + transverse diffusion; lost if it lands on a pillar disc
        # (geometric shadow, no field focusing around the pillar: ASSUMPTION)
        self.pillars = pillars
        if pillars:
            P = PILLAR_PITCH_MM
            pos = rng.uniform(-P / 2, P / 2, (self.N, 2))
            st_ = tr.sigma_T_mm_per_sqrt_mm * np.sqrt(np.maximum(dd, 0.0))
            land = pos[ev] + st_[:, None] * rng.normal(0, 1, (dd.size, 2))
            land = (land + P / 2) % P - P / 2
            self.on_pillar = np.hypot(land[:, 0], land[:, 1]) < PILLAR_R_MM
        else:
            self.on_pillar = np.zeros(dd.size, bool)
        self.z_transit = rng.normal(0, 1, dd.size)
        k = theta + 1.0
        self.polya = rng.gamma(k, 1.0 / k, dd.size)
        self.z_pad = rng.normal(0, 1, self.N)
        self.z_enc = rng.normal(0, 1, self.N)
        self.z_jit = rng.normal(0, 1, self.N)
        self.u_pair = rng.permutation(self.N)

    def run(self, shaper, T, transit, levels=(), chunk=None, keep_wf=False):
        """Waveforms at unit mean gain for transparency T.  Returns peak (unit
        gain), electrons after the mesh, and per requested level array the
        crossing time and slope (NaN where the level is not reached)."""
        tm, trms = transit
        chunk = chunk or max(250, int(2500 * shaper.step / 0.5))
        alive = (self.u_surv < T) & ~self.on_pillar
        ev = self.ev[alive]
        t = self.t_drift[alive] + tm + trms * self.z_transit[alive]
        q = self.polya[alive]
        n_after = np.bincount(ev, minlength=self.N)
        peak = np.zeros(self.N)
        tc = [np.full(self.N, np.nan) for _ in levels]
        sl = [np.full(self.N, np.nan) for _ in levels]
        order = np.argsort(ev, kind="stable")
        ev, t, q = ev[order], t[order], q[order]
        bounds = np.searchsorted(ev, np.arange(0, self.N + chunk, chunk))
        wfs = []
        for c in range(len(bounds) - 1):
            a, b = bounds[c], bounds[c + 1]
            e0 = c * chunk
            ne = min(chunk, self.N - e0)
            if ne <= 0:
                break
            W = shaper.waveforms(ev[a:b] - e0, t[a:b], q[a:b], ne)
            peak[e0:e0 + ne] = W.max(axis=1)
            if levels:
                M = np.maximum.accumulate(W, axis=1)
                for j, L in enumerate(levels):
                    Lc = L[e0:e0 + ne]
                    hit = M[:, -1] >= Lc
                    i = np.argmax(M >= Lc[:, None], axis=1)
                    good = hit & (i > 0)
                    r = np.flatnonzero(good)
                    y0, y1 = W[r, i[r] - 1], W[r, i[r]]
                    fr = (Lc[r] - y0) / np.maximum(y1 - y0, 1e-12)
                    tc[j][e0 + r] = shaper.t[i[r] - 1] + fr * shaper.step
                    sl[j][e0 + r] = (y1 - y0) / shaper.step
            if keep_wf:
                wfs.append(W.astype(np.float32))
        out = dict(peak=peak, n_after=n_after, tc=tc, slope=sl)
        if keep_wf:
            out["wf"] = np.concatenate(wfs)
        return out


def fired(peak, scale, thr, base, enc):
    """peak [unit-gain e-] x scale [gain] x pad factor + ENC noise >= threshold."""
    return peak * scale + enc * base.z_enc >= thr


def pad_factor(base, sigma):
    return np.exp(sigma * base.z_pad)


def calibrate(peak, base, thr, sigma, enc, target):
    """G_ref such that the fired fraction equals target (bisection in ln G)."""
    g = pad_factor(base, sigma)
    lo, hi = math.log(1e2), math.log(1e7)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f = fired(peak, math.exp(mid) * g, thr, base, enc).mean()
        lo, hi = (lo, mid) if f > target else (mid, hi)
    return math.exp(0.5 * (lo + hi))


def timing_stats(t, amp):
    ok = np.isfinite(t) & (np.isfinite(amp) if amp is not None else True)
    t = t[ok]
    a = amp[ok] if amp is not None else None
    if t.size < 50:
        return {}
    q = np.percentile(t, [5, 16, 50, 84, 95])
    wc = _walk_correct(t, a) if a is not None and a.size == t.size else None
    return dict(n_fired=int(t.size), t_median=q[2], t_q05=q[0], t_q95=q[4],
                sigma68=_sigma68(t), rms=float(np.std(t)),
                sigma68_walkcorr=_sigma68(wc) if wc is not None else float("nan"),
                tail_gt_med_plus_50=float(np.mean(t > q[2] + 50.0)))


def ks(a, b):
    from scipy.stats import ks_2samp
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if a.size < 20 or b.size < 20:
        return float("nan"), float("nan")
    r = ks_2samp(a, b)
    return float(r.statistic), float(r.pvalue)


def paired_delta(f_base, f_m, base):
    """Delta inefficiency (mesh - baseline) = mean(f_base - f_mesh), error from
    the spread over Heed events (replicas of one Heed event are correlated)."""
    diff = f_base.astype(float) - f_m.astype(float)
    per = np.bincount(base.heed_of_ev, weights=diff, minlength=base.n_heed) / base.n_rep
    return float(diff.mean()), float(per.std(ddof=1) / math.sqrt(base.n_heed))


def binom_err(p, n):
    return math.sqrt(max(p * (1 - p), 1e-12) / n)


# ----------------------------------------------------------------------------
# DREAM emulation for the hit-time validation (same recipe as
# scripts/analysis/sps_drift_velocity_check.py, reimplemented here: CR-RC^4,
# 180 ns, electron part 1/ln G + ion box of 300 ns, 16 x 60 ns samples at
# random phase, noise 10 ADC, 30 % leading edge of WaveformAnalyzer.cpp)
# ----------------------------------------------------------------------------
def dream_response(dt=1.0, n=3000, tp=180.0, n_shape=4, t_ion=300.0, f_e=1 / 9.8, g_um=150.0):
    t = dt * np.arange(n)
    tau = tp / n_shape
    h = (t / tau) ** n_shape * np.exp(-t / tau)
    s = np.random.default_rng(1).exponential(g_um / 9.8, 4000)
    s = s[s < g_um]
    dur = (1 - s / g_um) * t_ion
    i_ion = np.mean((t[None, :] < dur[:, None]) / dur[:, None], axis=0) * dt
    i = (1 - f_e) * i_ion
    i[0] += f_e
    return np.convolve(i, h)[:n]


def frac30(w, sample_ns=60.0, frac=0.3):
    n, m = w.shape
    imax = w.argmax(axis=1)
    out = np.full(n, np.nan)
    for k in range(n):
        i = imax[k]
        a = w[k, i]
        if 0 < i < m - 1:
            y1, y2, y3 = w[k, i - 1], w[k, i], w[k, i + 1]
            den = y1 - 2 * y2 + y3
            if abs(den) > 1e-9:
                off = 0.5 * (y1 - y3) / den
                a = y2 - 0.25 * (y1 - y3) * off
        lv = frac * a
        j = i
        while j > 0 and w[k, j] > lv:
            j -= 1
        if j + 1 < m and abs(w[k, j + 1] - w[k, j]) > 1e-9:
            out[k] = j + (lv - w[k, j]) / (w[k, j + 1] - w[k, j])
        else:
            out[k] = j + 0.5
    return out * sample_ns


def dream_times(base, T, transit, sigma, amp_med, rng, noise=10.0, t_start=-200.0,
                amp_cut=(200.0, 3500.0)):
    """DREAM 30 % leading-edge time of each event (track at t=0)."""
    tm, trms = transit
    alive = (base.u_surv < T) & ~base.on_pillar
    ev = base.ev[alive]
    t = base.t_drift[alive] + tm + trms * base.z_transit[alive]
    q = base.polya[alive] * pad_factor(base, sigma)[ev]
    dt, nt = 1.0, 3000
    h = dream_response(dt, nt)
    times = np.full(base.N, np.nan)
    chunk = 2000
    Sall = []
    nf = 1 << int(math.ceil(math.log2(2 * nt)))
    Hd = np.fft.rfft(h, nf)
    for e0 in range(0, base.N, chunk):
        ne = min(chunk, base.N - e0)
        m = (ev >= e0) & (ev < e0 + ne)
        hist = np.bincount((ev[m] - e0) * nt + np.clip((t[m] / dt).astype(int), 0, nt - 1),
                           q[m], minlength=ne * nt).reshape(ne, nt)
        W = np.fft.irfft(np.fft.rfft(hist, nf, axis=1) * Hd[None, :], nf, axis=1)[:, :nt]
        phase = rng.uniform(0, 60.0, ne)
        idx = ((t_start + phase[:, None] + 60.0 * np.arange(16)[None, :]) / dt).astype(int)
        S = np.where((idx >= 0) & (idx < nt), W[np.arange(ne)[:, None], np.clip(idx, 0, nt - 1)], 0.0)
        times[e0:e0 + ne] = phase
        Sall.append(S)
    S = np.concatenate(Sall)
    scale = amp_med / np.median(S.max(axis=1))
    S = S * scale + rng.normal(0, noise, S.shape)
    pk = S.max(axis=1)
    keep = (pk >= amp_cut[0]) & (pk <= amp_cut[1])
    tf = np.full(base.N, np.nan)
    tf[keep] = frac30(S[keep]) + t_start + times[keep]
    return tf


# ----------------------------------------------------------------------------
# Studies
# ----------------------------------------------------------------------------
class Study:
    def __init__(self, a):
        self.a = a
        self.out = Path(a.out)
        self.out.mkdir(parents=True, exist_ok=True)
        self.heed_dir = Path(a.heed_dir).expanduser()
        self.gt = GarfieldTables(a.garfield, REPO / "docs/results/mesh/transparency_sweep_gap150.csv")
        self.mag = MagboltzTable()
        self.shaper = Shaper(step=a.step)
        self.prim = {}
        self.thr_e = THR_FC_NOMINAL * ELECTRONS_PER_FC
        self.log = []
        self.res = {}
        self.proxy_keep = {}
        self.pillars = not a.no_pillars
        self.f_target = F_TARGET_PILLARS if self.pillars else F_THR_TARGET

    def P(self, *x):
        s = " ".join(str(v) for v in x)
        print(s, flush=True)
        self.log.append(s)

    def primaries(self, gas, particle):
        k = (gas, particle)
        if k not in self.prim:
            self.prim[k] = load_primaries(self.heed_dir, gas, particle)
        return self.prim[k]

    def base(self, gas, particle, E, seed=1, theta=THETA_NOM, n_rep=None, n_max_heed=None,
             signal=False):
        """signal=True: the P2 100 MeV e- (muon samples thinned to the e-/mu ratio)."""
        prim = self.primaries(gas, particle)
        n_av = len(prim["off"]) - 1
        if n_rep is None:   # aim at a.n_events toy events
            n_rep = max(1, int(round(self.a.n_events / n_av)))
        n_heed = n_max_heed or self.a.n_heed or min(n_av, int(math.ceil(self.a.n_events / n_rep)))
        keep = self.proxy_keep.get(gas, 1.0) if (signal and particle == "muon150GeV") else 1.0
        return Base(prim, gas, E, n_rep, seed, theta=theta, gas_table=self.mag,
                    n_max_heed=n_heed, keep_primary=keep, pillars=self.pillars)

    # -- calibration -----------------------------------------------------------
    def calib(self, theta=THETA_NOM, sigma=SIGMA_LNG_SPS, enc=ENC_NOM, target=None,
              shaper=None, n_rep=None, seed=1, quiet=False):
        target = self.f_target if target is None else target
        b = self.base(SPS_GAS, SPS_PARTICLE, SPS_E, seed=seed, theta=theta, n_rep=n_rep)
        T = self.gt.transparency(BASE_MESH, SPS_GAS, SPS_E)
        r = b.run(shaper or self.shaper, T, self.gt.transit(BASE_MESH, SPS_GAS, SPS_E))
        G = calibrate(r["peak"], b, self.thr_e, sigma, enc, target)
        if not quiet:
            self.P(f"calibration theta={theta} sigma={sigma} enc={enc} target={target:.4f}"
                   f" T={T:.4f}: G_ref={G:.4g}  (thr {THR_FC_NOMINAL:.2f} fC = {self.thr_e:.0f} e-)")
        return G, b, r, T

    def validation(self):
        a = self.a
        V = {}
        G, b, r, T = self.calib()
        V["G_ref"] = G
        V["T_sps"] = T
        g = pad_factor(b, SIGMA_LNG_SPS)
        f_vmm = fired(r["peak"], G * g, self.thr_e, b, ENC_NOM).mean()
        V["F_vmm"] = f_vmm
        V["F_target"] = self.f_target
        # implied absolute gains for the two charge routes
        V["G_ref_via_dream_route"] = G * THR_FC_VIA_DREAM / THR_FC_NOMINAL
        # DREAM 96 % point: same chain, threshold = ZS level
        thr_d = self.thr_e * DREAM_ZS_OVER_VMM_T
        V["F_dream_model"] = fired(r["peak"], G * g, thr_d, b, 0.0).mean()
        V["F_dream_expected"] = 1.0   # DREAM's own 4.4 % loss is all non-threshold (pillars 3.5 %)
        # pillar loss split: events with no electron left by pillars alone, and mean amplitude deficit
        if self.pillars:
            alive_T = b.u_surv < T
            n_T = np.bincount(b.ev[alive_T], minlength=b.N)
            n_TP = np.bincount(b.ev[alive_T & ~b.on_pillar], minlength=b.N)
            V["pillar_frac_electrons_lost"] = float(1 - n_TP.sum() / max(n_T.sum(), 1))
            V["pillar_frac_events_all_lost"] = float(np.mean((n_TP == 0) & (n_T > 0)))
            V["pillar_frac_events_dream_lost"] = float(
                np.mean(fired(r["peak"], G * g, thr_d, b, 0.0) == 0) - np.mean(n_T == 0))
            self.P(f"pillars: electrons lost {V['pillar_frac_electrons_lost']:.4f} (data amp deficit "
                   f"{PILLAR_AMP_DEFICIT_DATA:.4f}); events with every electron on a pillar "
                   f"{V['pillar_frac_events_all_lost']:.4f}; DREAM-threshold loss {1 - V['F_dream_model']:.4f}"
                   f" (data pillar eff deficit {PILLAR_EFF_DEFICIT_DATA:.4f})")
        # threshold / most probable signal
        amp = r["peak"] * G * g
        # pooled most probable value on a linear axis (as threshold_model.Spectra.mpv)
        h, e = np.histogram(amp, bins=np.linspace(0, np.quantile(amp, 0.98), 120))
        k = int(np.argmax(np.convolve(h, np.ones(5) / 5, "same")))
        mpv = 0.5 * (e[k] + e[k + 1])
        V["thr_over_mpv_pooled"] = self.thr_e / mpv
        V["thr_over_median_pooled"] = self.thr_e / float(np.median(amp))
        self.P(f"F_vmm={f_vmm:.4f} target {self.f_target:.4f}; DREAM-threshold model F={V['F_dream_model']:.4f}"
               f" (expected {V['F_dream_expected']:.4f});"
               f" thr/MPV(pooled)={V['thr_over_mpv_pooled']:.3f} (data 162/236 = 0.686);"
               f" thr/median(pooled)={V['thr_over_median_pooled']:.3f} (data 162/438 = 0.370)")
        # --- spectrum shape vs DREAM per-pad spectra
        V["spectrum"] = self.spectrum_check(r, b, G)
        # --- VMM mesh-scan curve
        V["meshscan"] = self.meshscan_check()
        # --- hit-time width vs DREAM MID-OUT
        V["timing"] = self.timing_check()
        # --- VMM timing of the SPS point (model only, no clean data)
        lev = self.thr_e / (G * g)
        rr = b.run(self.shaper, T, self.gt.transit(BASE_MESH, SPS_GAS, SPS_E), levels=[lev])
        tt = rr["tc"][0] + ENC_NOM * b.z_jit / np.maximum(rr["slope"][0] * G * g, 1e-9)
        f = fired(rr["peak"], G * g, self.thr_e, b, ENC_NOM)
        tt[~f] = np.nan
        V["vmm_timing_sps"] = timing_stats(tt, rr["peak"] * G * g)
        self.P("VMM timing at the SPS point (model):", json.dumps(V["vmm_timing_sps"]))
        self.res["validation"] = V
        return V

    def spectrum_check(self, r, b, G):
        """Model peak-amplitude distribution vs the DREAM per-pad spectra of
        eff_nominal_1 (P2_OUT, 53 pads, same operating point)."""
        dd = BASKET / "dream_vmm_comparison" / "data"
        out = {}
        try:
            import pandas as pd
            z = np.load(dd / "dream_padadc_eff_nominal_1_P2_OUT_hist.npz")
            gtab = pd.read_csv(dd / "compare_dream_vmm_P2_OUT.csv")
            gtab = gtab[gtab["use"]].reset_index(drop=True)
            H = z["hist_own"][gtab["di"].to_numpy()].astype(float)
            bw = float(z["amp_bin"])
        except Exception as ex:  # noqa: BLE001
            self.P("spectrum check skipped:", ex)
            return out
        x = (np.arange(H.shape[1]) + 0.5) * bw
        qs = [0.01, 0.05, 0.10, 0.25, 0.75, 0.90]

        def q_of(h, p):
            c = np.cumsum(h) / h.sum()
            return np.interp(p, c, x)
        med = np.array([q_of(h, 0.5) for h in H])
        out["data_sigma_ln_median"] = float(np.std(np.log(med)))
        out["data_perpad_q_over_med"] = {str(p): float(np.median([q_of(h, p) / m for h, m in zip(H, med)]))
                                         for p in qs}
        # model, per pad (no pad spread): amplitude / median
        a0 = r["peak"][r["peak"] > 0]
        out["model_perpad_q_over_med"] = {str(p): float(np.quantile(a0, p) / np.median(a0)) for p in qs}
        # pooled distribution in units of the median; DREAM ZS cut 27 ADC in both
        pooled = H.sum(0)
        dmed = q_of(pooled, 0.5)
        amp = r["peak"] * pad_factor(b, SIGMA_LNG_SPS)
        amp = amp / np.median(amp) * dmed
        amp = amp[amp > 27.0]
        xs = np.linspace(0, 3 * dmed, 300)
        cd = np.interp(xs, np.concatenate([[0], x + bw / 2]), np.concatenate([[0], np.cumsum(pooled)]) / pooled.sum())
        cm = np.searchsorted(np.sort(amp), xs) / amp.size
        out["ks_pooled"] = float(np.max(np.abs(cd - cm)))
        out["plot"] = dict(x=(xs / dmed).tolist(), cdf_data=cd.tolist(), cdf_model=cm.tolist())
        self.P("spectrum: data per-pad q/med", json.dumps({k: round(v, 3) for k, v in out["data_perpad_q_over_med"].items()}))
        self.P("spectrum: model per-pad q/med", json.dumps({k: round(v, 3) for k, v in out["model_perpad_q_over_med"].items()}),
               f"KS pooled {out['ks_pooled']:.3f}, data sigma ln median {out['data_sigma_ln_median']:.3f}")
        return out

    def meshscan_check(self):
        """VMM mesh scan run_32/33 (P2_OUT): eff at each dV against the model
        calibrated on the dV = 0 point and scaled by the signal/threshold factor
        the data-side model measured (gain_step_test.json T values from the
        DREAM per-pad spectra), and by exp(dV/22.4 V)."""
        fn = BASKET / "vmm_threshold_tradeoff" / "gain_step_test.json"
        if not fn.exists():
            return {}
        rows = [m for m in json.load(open(fn))["mesh"] if m["run"] in ("run_32", "run_33")]
        rows.sort(key=lambda m: -m["dv"])
        e0 = rows[0]["meas"]
        b = self.base(SPS_GAS, SPS_PARTICLE, SPS_E)
        T = self.gt.transparency(BASE_MESH, SPS_GAS, SPS_E)
        r = b.run(self.shaper, T, self.gt.transit(BASE_MESH, SPS_GAS, SPS_E))
        e_other = EFF_DREAM_NOM1
        G0 = calibrate(r["peak"], b, self.thr_e, SIGMA_LNG_SPS, ENC_NOM, e0 / e_other)
        g = pad_factor(b, SIGMA_LNG_SPS)
        out = []
        for m in rows:
            s_T = rows[0]["T"] / m["T"] if m["T"] < 2990 else float("nan")
            s_V = math.exp(m["dv"] / E_FOLD_DATA_V)
            pT = fired(r["peak"], G0 * s_T * g, self.thr_e, b, ENC_NOM).mean() * e_other if np.isfinite(s_T) else float("nan")
            pV = fired(r["peak"], G0 * s_V * g, self.thr_e, b, ENC_NOM).mean() * e_other
            out.append(dict(run=m["run"], dv=m["dv"], meas=m["meas"], scale_dataT=s_T,
                            model_scaled_by_dataT=pT, model_efold22=pV))
            self.P(f"meshscan dv={m['dv']:+.0f}: meas {m['meas']:.3f}  model(data scale {s_T:.3f}) {pT:.3f}"
                   f"  model(e-fold 22.4 V) {pV:.3f}")
        return out

    def timing_check(self):
        d = json.load(open(REPO / "docs/results/drift_velocity/hit_times_drift_mesh_scan_1.json"))
        out = {}
        for E, key in ((625.0, "drift_700"), (750.0, "drift_750")):
            b = self.base(SPS_GAS, SPS_PARTICLE, E, seed=3)
            T = self.gt.transparency(BASE_MESH, SPS_GAS, E)
            amp_med = 0.5 * (d[key]["P2_MID"]["amp"]["p50"] + d[key]["P2_OUT"]["amp"]["p50"])
            rng = np.random.default_rng(11)
            tf = dream_times(b, T, self.gt.transit(BASE_MESH, SPS_GAS, E), SIGMA_LNG_SPS, amp_med, rng)
            tf = tf[np.isfinite(tf)]
            n = tf.size // 2
            diff = (tf[:n] - tf[n:2 * n]) / math.sqrt(2)
            qd = d[key]["MID_minus_OUT"]
            qd = {k: v / math.sqrt(2) for k, v in qd.items()}
            qm = dict(zip(["p05", "p16", "p25", "p50", "p75", "p84", "p95"],
                          np.percentile(diff - np.median(diff), [5, 16, 25, 50, 75, 84, 95])))
            w_m = 0.5 * (qm["p84"] - qm["p16"])
            w_d = 0.5 * (qd["p84"] - qd["p16"])
            out[str(E)] = dict(model_w68=w_m, data_w68=w_d, model_q=qm,
                               data_q={k: v - qd["p50"] for k, v in qd.items()},
                               model_w90=0.5 * (qm["p95"] - qm["p05"]), data_w90=0.5 * (qd["p95"] - qd["p05"]))
            self.P(f"timing {E:.0f} V/cm: (MID-OUT)/sqrt2 68% half-width model {w_m:.1f} ns vs data {w_d:.1f} ns;"
                   f" 90% half-width model {out[str(E)]['model_w90']:.1f} vs data {out[str(E)]['data_w90']:.1f}")
        return out

    def datadriven(self):
        """Data-side model (dream_vmm_comparison/threshold_model.py): per-pad
        DREAM spectra of eff_nominal_1 cut at one level T = 162 DREAM ADC,
        weighted by the VMM tracks per pad.  A mesh change is applied as a scale
        s of the mean signal, s = T_mesh/T_50 x G_mesh/G_50 (the change of the
        relative fluctuation is neglected).  Returns eff(s) / eff_DREAM, i.e. in
        the same threshold-survival units as the toy."""
        if hasattr(self, "_dd"):
            return self._dd
        self._dd = None
        try:
            import pandas as pd
            dd = BASKET / "dream_vmm_comparison" / "data"
            z = np.load(dd / "dream_padadc_eff_nominal_1_P2_OUT_hist.npz")
            g = pd.read_csv(dd / "compare_dream_vmm_P2_OUT.csv")
            g = g[g["use"]].reset_index(drop=True)
            H = z["hist_own"][g["di"].to_numpy()].astype(float)
            bw = float(z["amp_bin"])
            T_fit = float(json.load(open(dd / "threshold_model_P2_OUT.json"))["T"])
        except Exception as ex:  # noqa: BLE001
            self.P("data-driven cross-check unavailable:", ex)
            return None
        w = g["n_track_v"].to_numpy(float)
        ed = g["eff_d"].to_numpy(float)
        edges = bw * np.arange(H.shape[1] + 1)
        cum = np.concatenate([np.zeros((H.shape[0], 1)), np.cumsum(H, 1)], 1) / H.sum(1)[:, None]

        def eff(scale):
            Tl = T_fit / scale
            F = 1 - np.array([np.interp(Tl, edges, c) for c in cum])
            return float((w * ed * F).sum() / (w * ed).sum())
        self._dd = eff
        self.P(f"data-driven: eff(1) = {eff(1.0):.4f} (threshold survival, 53 pads, T = {T_fit:.0f} ADC)")
        return eff

    # -- predictions -----------------------------------------------------------
    def predict(self, G, theta=THETA_NOM, sigma=SIGMA_LNG_SPS, enc=ENC_NOM, gases=None, fields=None,
                thr_scale=1.0, tag="nominal", with_timing=True, with_curves=True, n_rep=None,
                meshes=None, signal=True):
        rows, curves, tdist = [], [], {}
        thr = self.thr_e * thr_scale
        for gas in gases or GASES_P2:
            particle, pnote = SIGNAL_SAMPLE[gas]
            if not signal:
                if (gas, "muon150GeV") not in PRIMARY_FILES:
                    continue
                particle, pnote = "muon150GeV", "rnd2026_heed mu 150 GeV (SPS)"
            elif particle == "muon150GeV":
                pnote += f", primaries thinned x{self.proxy_keep.get(gas, 1.0):.3f} (heed_mip e-/mu)"
            for E in fields or FIELDS_P2:
                b = self.base(gas, particle, E, seed=7, theta=theta, n_rep=n_rep, signal=signal)
                g = pad_factor(b, sigma)
                ms = [m for m in (meshes or self.gt.meshes) if self.gt.has(m, gas)]
                if BASE_MESH not in ms:
                    continue
                res = {}
                for mesh in [BASE_MESH] + [m for m in ms if m != BASE_MESH]:
                    T = self.gt.transparency(mesh, gas, E)
                    if not np.isfinite(T):
                        continue
                    dl = self.gt.dlng(mesh, gas, E)
                    tr = self.gt.transit(mesh, gas, E)
                    sV = G * math.exp(dl) * g
                    sE = G * g
                    levels = [thr / sV, thr / sE] if with_timing else []
                    r = b.run(self.shaper, T, tr, levels=levels)
                    out = dict(peak=r["peak"], n_after=r["n_after"], T=T, dlng=dl, tr=tr)
                    for mode, s, j in (("sameV", sV, 0), ("eqG", sE, 1)):
                        f = fired(r["peak"], s, thr, b, enc)
                        out[f"f_{mode}"] = f
                        out[f"nthr_{mode}"] = thr / (G * math.exp(dl if mode == "sameV" else 0.0))
                        if with_timing:
                            t = r["tc"][j] + enc * b.z_jit / np.maximum(r["slope"][j] * s, 1e-9)
                            t[~f] = np.nan
                            out[f"t_{mode}"] = t
                            out[f"a_{mode}"] = np.where(f, r["peak"] * s, np.nan)
                    res[mesh] = out
                b0 = res[BASE_MESH]
                for mesh, o in res.items():
                    row = dict(tag=tag, placeholder=int(self.gt.placeholder), gas=gas, particle=particle,
                               sample=pnote, E=E, mesh=mesh, T=o["T"], dlnG_sameV=o["dlng"],
                               transit_mean=o["tr"][0], transit_rms=o["tr"][1], theta=theta,
                               sigma_lnG=sigma, enc=enc, thr_fC=THR_FC_NOMINAL * thr_scale, G_ref=G,
                               n_events=b.N, n_heed=b.n_heed)
                    sl = self.gt.slope(mesh, gas, E)
                    row["dV_equal_gain_sim"] = -o["dlng"] / sl if np.isfinite(sl) and sl > 0 else float("nan")
                    row["dV_equal_gain_efold22"] = -o["dlng"] * E_FOLD_DATA_V
                    for mode in ("sameV", "eqG"):
                        f = o[f"f_{mode}"]
                        e = float(f.mean())
                        row[f"eff_{mode}"] = e
                        row[f"eff_{mode}_err"] = binom_err(e, b.n_heed)
                        dv, de = paired_delta(b0[f"f_{mode}"], f, b)
                        row[f"dineff_{mode}"] = dv
                        row[f"dineff_{mode}_err"] = de
                        row[f"P_n_lt_thr_{mode}"] = float(np.mean(o["n_after"] < o[f"nthr_{mode}"]))
                        row[f"nthr_equiv_{mode}"] = o[f"nthr_{mode}"]
                        if with_timing:
                            st = timing_stats(o[f"t_{mode}"], o[f"a_{mode}"])
                            for k, v in st.items():
                                row[f"{k}_{mode}"] = v
                            D, p = ks(o[f"t_{mode}"], b0[f"t_{mode}"])
                            row[f"KS_D_{mode}"], row[f"KS_p_{mode}"] = D, p
                            ta, tb = o[f"t_{mode}"], b0[f"t_{mode}"]
                            D2, _ = ks(ta - np.nanmedian(ta), tb - np.nanmedian(tb))
                            row[f"KS_D_aligned_{mode}"] = D2
                    dd = self.datadriven() if (gas == SPS_GAS and E == SPS_E) else None
                    if dd is not None:
                        sT = o["T"] / b0["T"]
                        row["dineff_datadriven_sameV"] = dd(1.0) - dd(sT * math.exp(o["dlng"]))
                        row["dineff_datadriven_eqG"] = dd(1.0) - dd(sT)
                    row["P_n_lt_5"] = float(np.mean(o["n_after"] < 5))
                    row["P_n_lt_10"] = float(np.mean(o["n_after"] < 10))
                    row["mean_n_after"] = float(o["n_after"].mean())
                    row["median_n_after"] = float(np.median(o["n_after"]))
                    rows.append(row)
                    if with_curves:
                        for ts in np.round(np.geomspace(0.25, 3.0, 23), 4):
                            curves.append(dict(tag=tag, gas=gas, E=E, mesh=mesh, thr_scale=ts,
                                               thr_fC=THR_FC_NOMINAL * thr_scale * ts,
                                               eff_sameV=float(fired(o["peak"], G * math.exp(o["dlng"]) * g, thr * ts, b, enc).mean()),
                                               eff_eqG=float(fired(o["peak"], G * g, thr * ts, b, enc).mean())))
                    if with_timing and tag == "nominal":
                        tdist[(gas, E, mesh)] = o["t_sameV"][np.isfinite(o["t_sameV"])]
                # sensitivity coefficients at the baseline mesh
                rows_b = [x for x in rows if x["gas"] == gas and x["E"] == E and x["mesh"] == BASE_MESH and x["tag"] == tag][0]
                f0 = 1 - b0["f_eqG"].mean()
                eps = 0.10
                fp = 1 - fired(b0["peak"], G * math.exp(eps) * g, thr, b, enc).mean()
                fm = 1 - fired(b0["peak"], G * math.exp(-eps) * g, thr, b, enc).mean()
                rows_b["dineff_dlnG"] = (fp - fm) / (2 * eps)
                T0 = b0["T"]
                Tm = T0 - 0.04
                rm = b.run(self.shaper, Tm, b0["tr"])
                fTm = 1 - fired(rm["peak"], G * g, thr, b, enc).mean()
                rows_b["dineff_dlnT"] = (f0 - fTm) / (math.log(T0) - math.log(Tm))
                rows_b["ineff_base"] = f0
                self.P(f"[{tag}] {gas} {E:.0f} V/cm: base eff {1 - f0:.4f}, d ineff/d lnG {rows_b['dineff_dlnG']:+.4f},"
                       f" d ineff/d lnT {rows_b['dineff_dlnT']:+.4f}  "
                       + "  ".join(f"{x['mesh']}: dIneff sameV {x['dineff_sameV']:+.4f}+-{x['dineff_sameV_err']:.4f}"
                                   f" eqG {x['dineff_eqG']:+.4f}+-{x['dineff_eqG_err']:.4f}"
                                   for x in rows if x['gas'] == gas and x['E'] == E and x['tag'] == tag
                                   and x['mesh'] != BASE_MESH))
        return rows, curves, tdist


# ----------------------------------------------------------------------------
def write_csv(path, rows):
    if not rows:
        return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def git_info():
    try:
        h = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], text=True).strip()
        dirty = subprocess.call(["git", "-C", str(REPO), "diff", "--quiet", "--",
                                 "scripts/analysis/mesh_scan_detector.py", "vmm", "stage_b"]) != 0
        return h + ("-dirty(script)" if dirty else "")
    except Exception:  # noqa: BLE001
        return "unknown"


def figures(st, V, rows, curves, tdist, robust):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "axes.facecolor": "white", "figure.facecolor": "white", "font.size": 9})
    out = st.out
    ph = " [PLACEHOLDER inputs]" if st.gt.placeholder else ""
    # 1. validation
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    sp = V.get("spectrum", {})
    if sp:
        ax[0].plot(sp["plot"]["x"], sp["plot"]["cdf_data"], "k-", label="DREAM eff_nominal_1, 53 pads")
        ax[0].plot(sp["plot"]["x"], sp["plot"]["cdf_model"], "k--", label=f"model (KS {sp['ks_pooled']:.3f})")
        ax[0].set_xlabel("pulse height / median")
        ax[0].set_ylabel("cumulative fraction")
        ax[0].set_title("P2_OUT signal spectrum, 450/750 V")
        ax[0].legend(frameon=False)
    ms = V.get("meshscan", [])
    if ms:
        dv = [m["dv"] for m in ms]
        ax[1].semilogy(dv, [m["meas"] for m in ms], "ko", label="VMM run_32/33 P2_OUT")
        ax[1].semilogy(dv, [m["model_scaled_by_dataT"] for m in ms], "k^", mfc="none", label="model, data signal scale")
        ax[1].semilogy(dv, [m["model_efold22"] for m in ms], "k--", label="model, e-fold 22.4 V")
        ax[1].set_xlabel("mesh voltage change [V]")
        ax[1].set_ylabel("VMM efficiency")
        ax[1].set_title("VMM mesh scan (calibrated at 0 V)")
        ax[1].legend(frameon=False)
    tv = V.get("timing", {})
    for E, mk in (("625.0", "o"), ("750.0", "s")):
        if E in tv:
            ks_ = ["p05", "p16", "p25", "p50", "p75", "p84", "p95"]
            p = [5, 16, 25, 50, 75, 84, 95]
            ax[2].plot([tv[E]["data_q"][k] for k in ks_], p, "k" + mk, label=f"SPS {E[:3]} V/cm")
            ax[2].plot([tv[E]["model_q"][k] for k in ks_], p, "k" + mk + "--", mfc="none", label=f"model {E[:3]} V/cm")
    ax[2].set_xlabel("(MID - OUT)/sqrt2 - median [ns]")
    ax[2].set_ylabel("percentile")
    ax[2].set_title("DREAM hit-time difference, Ar/CO2/iso")
    ax[2].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "fig_validation.png", dpi=130)
    plt.close(fig)
    # 2. delta inefficiency per mesh
    nom = [r for r in rows if r["tag"] == "nominal"]
    gases = [g for g in GASES_P2 if any(r["gas"] == g for r in nom)]
    meshes = st.gt.meshes
    fig, axs = plt.subplots(2, 3, figsize=(13, 6.5), sharex=True)
    for ax, gas in zip(axs.ravel(), gases):
        for E, ls in ((625.0, "-"), (750.0, "--")):
            for mode, mk in (("sameV", "o"), ("eqG", "s")):
                rr = [r for r in nom if r["gas"] == gas and r["E"] == E]
                rr.sort(key=lambda r: meshes.index(r["mesh"]))
                x = np.arange(len(rr))
                ax.errorbar(x, [100 * r[f"dineff_{mode}"] for r in rr], [100 * r[f"dineff_{mode}_err"] for r in rr],
                            fmt="k" + mk + ls, mfc="none" if mode == "eqG" else "k", ms=4, lw=0.8,
                            label=f"{E:.0f} V/cm, {'same V' if mode == 'sameV' else 'equal gain'}")
                ax.set_xticks(x)
                ax.set_xticklabels([r["mesh"] for r in rr], rotation=45, fontsize=7)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.set_title(f"{gas} ({'mu sample as e- proxy' if SIGNAL_SAMPLE[gas][0] == 'muon150GeV' else 'e- 100 MeV'})")
        ax.set_ylabel("inefficiency - m18_50 [%]")
    axs[0, 0].legend(frameon=False, fontsize=6)
    fig.suptitle("Change in VMM inefficiency vs m18_50, P2 signal, SPS VMM settings" + ph, fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "fig_dineff_per_mesh.png", dpi=130)
    plt.close(fig)
    # 3. efficiency vs threshold
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.9))
    for ax, gas in zip(axs, ("ArCO2Iso9352", "ArIso")):
        for mesh in meshes:
            c = [x for x in curves if x["gas"] == gas and x["E"] == 750.0 and x["mesh"] == mesh and x["tag"] == "nominal"]
            if c:
                ax.plot([x["thr_fC"] for x in c], [x["eff_sameV"] for x in c], label=mesh, lw=1)
        ax.axvline(THR_FC_NOMINAL, color="0.5", ls=":", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlabel("VMM threshold [fC, nominal route]")
        ax.set_ylabel("efficiency (same V)")
        ax.set_title(f"{gas}, 750 V/cm")
        ax.legend(frameon=False, fontsize=7)
    fig.suptitle("Efficiency vs threshold" + ph, fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "fig_eff_vs_threshold.png", dpi=130)
    plt.close(fig)
    # 4. time distributions
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.9))
    for ax, gas in zip(axs, ("ArCO2Iso9352", "ArIso")):
        for mesh in meshes:
            t = tdist.get((gas, 750.0, mesh))
            if t is not None and t.size:
                ts = np.sort(t)
                ax.plot(ts, np.arange(1, ts.size + 1) / ts.size, label=mesh, lw=1)
        ax.set_xlabel("VMM threshold-crossing time [ns]")
        ax.set_ylabel("cumulative fraction of fired")
        ax.set_title(f"{gas}, 750 V/cm, same V")
        ax.legend(frameon=False, fontsize=7)
    fig.suptitle("Hit-time distributions (raw, track at t = 0)" + ph, fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "fig_time_distributions.png", dpi=130)
    plt.close(fig)
    # 5. robustness
    if robust:
        fig, ax = plt.subplots(figsize=(7, 3.9))
        labels = sorted({r["tag"] for r in robust}, key=lambda s: [x["tag"] for x in robust].index(s))
        for mesh, mk in zip([m for m in meshes if m != BASE_MESH], "os^vD<>ph*"):
            y = [[100 * r["dineff_sameV"] for r in robust if r["tag"] == lab and r["mesh"] == mesh] for lab in labels]
            e = [[100 * r["dineff_sameV_err"] for r in robust if r["tag"] == lab and r["mesh"] == mesh] for lab in labels]
            ax.errorbar(range(len(labels)), [v[0] if v else np.nan for v in y], [v[0] if v else 0 for v in e],
                        fmt=mk, color="k", mfc="none", ms=4, label=mesh)
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, rotation=40, ha="right", fontsize=7)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.set_ylabel("inefficiency - m18_50 [%] (same V)")
        ax.set_title("Robustness, ArCO2Iso9352 750 V/cm (each variant recalibrated)" + ph, fontsize=9)
        ax.legend(frameon=False, fontsize=7)
        fig.tight_layout()
        fig.savefig(out / "fig_robustness.png", dpi=130)
        plt.close(fig)


def tables_md(st, V, rows, robust, conv):
    """Auto-generated markdown tables (RESULTS_TABLES.md), refreshed by every run."""
    ph = st.gt.placeholder
    L = [f"# Mesh scan -> VMM efficiency and timing: tables (auto-generated)", "",
         f"Script `scripts/analysis/mesh_scan_detector.py`, commit {git_info()}, {datetime.date.today()}.",
         f"Garfield inputs: **{'PLACEHOLDER (not the real mesh scan)' if ph else st.gt.gdir}**.", ""]
    if ph:
        L += ["> **PLACEHOLDER INPUTS.** Only m18_48 / m18_50 / m18_55, built from the orchestrator's "
              "October Ar/iso numbers and the m18_50 transparency sweep; every mesh difference below "
              "is illustrative. Rerun on the real CSVs before quoting anything.", ""]
    L += ["Efficiency = threshold survival F (fraction of tracks whose pad fires). The SPS detector "
          "efficiency is 0.956 x F (DREAM-measured non-threshold losses). Delta = inefficiency(mesh) - "
          "inefficiency(m18_50), paired events, error = stat (1 sigma, Heed-event bootstrap). "
          "Same V: mesh 450 V, gain ratio from the gain table. Equal gain: gain ratio 1 (mesh voltage "
          "retuned by dV). sigma68 = half the central 68 % of the threshold-crossing time (raw / walk-"
          "corrected with the hit's own amplitude). KS: two-sample KS distance of the raw time "
          "distribution vs m18_50 (and after aligning medians).", ""]
    nom = [r for r in rows if r["tag"] == "nominal"]
    for tag, title in (("nominal", "P2 signal (100 MeV e-)"), ("SPS_mu150GeV", "SPS 150 GeV muons")):
        rr_all = [r for r in rows if r["tag"] == tag]
        if not rr_all:
            continue
        L += [f"## {title}", ""]
        for gas in GASES_P2:
            for E in FIELDS_P2:
                rr = [r for r in rr_all if r["gas"] == gas and r["E"] == E]
                if not rr:
                    continue
                rr.sort(key=lambda r: st.gt.meshes.index(r["mesh"]))
                b = [r for r in rr if r["mesh"] == BASE_MESH][0]
                L += [f"### {gas}, {E:.0f} V/cm  ({b['sample']})", "",
                      f"m18_50: F = {b['eff_sameV']:.4f} +- {b['eff_sameV_err']:.4f}; "
                      f"d ineff/d lnG = {b.get('dineff_dlnG', float('nan')):+.3f}, "
                      f"d ineff/d lnT = {b.get('dineff_dlnT', float('nan')):+.3f}; "
                      f"threshold = {b['nthr_equiv_sameV']:.1f} electrons-after-mesh equivalent at G_ref", "",
                      "| mesh | T | dlnG (same V) | F same V | Delta ineff same V [%] | F equal G | Delta ineff equal G [%] |"
                      " dV for equal G [V] sim / e-fold 22.4 | P(n<thr) same V | P(n<5) | P(n<10) | sigma68 raw / walk [ns] |"
                      " t median [ns] | KS D raw / aligned |" + (" Delta data-driven same V / equal G [%] |" if "dineff_datadriven_sameV" in b else ""),
                      "|---" * (14 + ("dineff_datadriven_sameV" in b)) + "|"]
                for r in rr:
                    dd = (f" {100 * r['dineff_datadriven_sameV']:+.2f} / {100 * r['dineff_datadriven_eqG']:+.2f} |"
                          if "dineff_datadriven_sameV" in r else "")
                    L.append(f"| {r['mesh']} | {r['T']:.4f} | {r['dlnG_sameV']:+.4f} | {r['eff_sameV']:.4f} | "
                             f"{100 * r['dineff_sameV']:+.2f} +- {100 * r['dineff_sameV_err']:.2f} | {r['eff_eqG']:.4f} | "
                             f"{100 * r['dineff_eqG']:+.2f} +- {100 * r['dineff_eqG_err']:.2f} | "
                             f"{r['dV_equal_gain_sim']:+.1f} / {r['dV_equal_gain_efold22']:+.1f} | "
                             f"{r['P_n_lt_thr_sameV']:.4f} | {r['P_n_lt_5']:.4f} | {r['P_n_lt_10']:.4f} | "
                             f"{r.get('sigma68_sameV', float('nan')):.1f} / {r.get('sigma68_walkcorr_sameV', float('nan')):.1f} | "
                             f"{r.get('t_median_sameV', float('nan')):.1f} | "
                             f"{r.get('KS_D_sameV', float('nan')):.3f} / {r.get('KS_D_aligned_sameV', float('nan')):.3f} |" + dd)
                L.append("")
    if robust:
        L += ["## Robustness (ArCO2Iso9352, 750 V/cm, P2 signal; every variant recalibrated on the SPS point)", "",
              "| variant | G_ref | F(m18_50) | mesh | Delta ineff same V [%] | Delta ineff equal G [%] | model q05/med | thr/median |",
              "|---|---|---|---|---|---|---|---|"]
        for r in robust:
            if r["mesh"] == BASE_MESH:
                continue
            f0 = [x for x in robust if x["tag"] == r["tag"] and x["mesh"] == BASE_MESH][0]["eff_sameV"]
            L.append(f"| {r['tag']} | {r['G_ref']:.0f} | {f0:.4f} | {r['mesh']} | "
                     f"{100 * r['dineff_sameV']:+.2f} +- {100 * r['dineff_sameV_err']:.2f} | "
                     f"{100 * r['dineff_eqG']:+.2f} +- {100 * r['dineff_eqG_err']:.2f} | "
                     f"{r.get('model_q05_over_med', float('nan')):.3f} | {r.get('thr_over_median_pooled', float('nan')):.3f} |")
        L.append("")
    if conv:
        L += ["## Convergence (ArCO2Iso9352, 750 V/cm)", "",
              "| variant | mesh | G_ref | F same V | Delta same V [%] | Delta equal G [%] | sigma68 raw / walk [ns] | t median [ns] |",
              "|---|---|---|---|---|---|---|---|"]
        for r in conv:
            L.append(f"| {r['tag']} | {r['mesh']} | {r['G_ref']:.0f} | {r['eff_sameV']:.4f} +- {r['eff_sameV_err']:.4f} | "
                     f"{100 * r['dineff_sameV']:+.2f} +- {100 * r['dineff_sameV_err']:.2f} | "
                     f"{100 * r['dineff_eqG']:+.2f} +- {100 * r['dineff_eqG_err']:.2f} | "
                     f"{_nn(r.get('sigma68_sameV')):.2f} / {_nn(r.get('sigma68_walkcorr_sameV')):.2f} | "
                     f"{_nn(r.get('t_median_sameV')):.2f} |")
        L.append("")
    (st.out / "RESULTS_TABLES.md").write_text("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--garfield", default=str(REPO / "docs/results/mesh_scan/garfield"))
    ap.add_argument("--out", default=str(REPO / "docs/results/mesh_scan/detector"))
    ap.add_argument("--heed-dir", default=os.environ.get("P2_HEED_SAMPLES", "~/p2_scratch_meshscan"))
    ap.add_argument("--n-events", type=int, default=40000, help="toy events per point (target)")
    ap.add_argument("--n-rep", type=int, default=None, help="toy events per Heed event (default from --n-events)")
    ap.add_argument("--n-heed", type=int, default=None, help="use only the first N Heed events")
    ap.add_argument("--step", type=float, default=0.5, help="time grid step [ns]")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--skip-robust", action="store_true")
    ap.add_argument("--no-pillars", action="store_true", help="drop the pillar shadow (calibrate to 0.8528/0.9556)")
    a = ap.parse_args()
    if a.quick:
        a.n_events, a.n_heed = 3000, 3000
    st = Study(a)
    st.P(f"mesh_scan_detector.py  {datetime.datetime.now():%Y-%m-%d %H:%M}  commit {git_info()}")
    st.P(f"Garfield inputs: {'PLACEHOLDER' if st.gt.placeholder else a.garfield}; meshes {st.gt.meshes}")
    for n in st.gt.notes:
        st.P("note:", n)
    st.P(f"threshold: d = {D_DAC:.1f} DAC -> {THR_FC_NOMINAL:.2f} fC nominal ({THR_FC_VIA_DREAM:.2f} via DREAM);"
         f" F target {F_THR_TARGET:.4f}; Magboltz {DEFAULT_MAGBOLTZ.name}")
    # Heed bookkeeping (which sample per gas)
    heed_tab = []
    for (gas, part), fn in PRIMARY_FILES.items():
        p = st.primaries(gas, part)
        n = np.diff(p["off"]) * 0
        ne = np.bincount(np.repeat(np.arange(len(p["off"]) - 1), np.diff(p["off"])), weights=p["n"],
                         minlength=len(p["off"]) - 1)
        heed_tab.append(dict(gas=gas, particle=part, file=fn, gitHash=p["meta"]["gitHash"], heed=p["meta"]["heed"],
                             pixe=p["meta"]["pixe"], events=len(ne), mean=float(ne.mean()), median=float(np.median(ne)),
                             P_lt_10=float(np.mean(ne < 10)), P_lt_5=float(np.mean(ne < 5))))
        del n
    for gas in ("ArCO2Iso9352", "ArCF4Iso"):
        try:
            e = load_heed_mip(st.heed_dir, gas, False)
            m = load_heed_mip(st.heed_dir, gas, True)
            D, _ = ks(e.astype(float), m.astype(float))
            st.proxy_keep[gas] = float(e.mean() / m.mean())
            heed_tab.append(dict(gas=gas, particle="heed_mip e-100MeV vs mu150GeV", file="heed/*.txt",
                                 proxy_keep=st.proxy_keep[gas],
                                 mean=float(e.mean()), median=float(np.median(e)), P_lt_10=float(np.mean(e < 10)),
                                 P_lt_5=float(np.mean(e < 5)), mu_mean=float(m.mean()), mu_median=float(np.median(m)),
                                 mu_P_lt_10=float(np.mean(m < 10)), KS_e_vs_mu=D))
        except OSError:
            pass
    write_csv(st.out / "heed_samples.csv", heed_tab)
    for h in heed_tab:
        st.P("heed:", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in h.items()}))

    V = st.validation()
    G = V["G_ref"]
    rows, curves, tdist = st.predict(G)
    rows_mu, _, _ = st.predict(G, gases=["ArCO2Iso9352", "ArCF4Iso"], fields=FIELDS_P2, tag="SPS_mu150GeV",
                               with_curves=False, signal=False)
    rows += rows_mu
    write_csv(st.out / "mesh_detector_results.csv", rows)
    write_csv(st.out / "eff_vs_threshold.csv", curves)

    robust = []
    conv = []
    if not a.skip_robust:
        # nuisance variants: each recalibrated on the SPS point, then the mesh deltas
        variants = [("nominal", {}),
                    ("theta 0.5", dict(theta=0.5)), ("theta 1", dict(theta=1.0)), ("theta 3", dict(theta=3.0)),
                    ("sigma_lnG 0.269", dict(sigma=SIGMA_LNG_FE55)), ("sigma_lnG 0.47", dict(sigma=0.47)),
                    ("ENC 0", dict(enc=0.0)), ("ENC 3000", dict(enc=3000.0)),
                    ("target: all VMM loss = threshold", dict(target=EFF_VMM_RUN46)),
                    ("thr x0.5 after calib", dict(thr_scale=0.5)),
                    ("thr x1.5 after calib", dict(thr_scale=1.5))]
        for name, kw in variants + [("no pillar shadow", dict(pillars=False))]:
            if "pillars" in kw:
                st.pillars, st.f_target = False, F_THR_TARGET
            ckw = {k: v for k, v in kw.items() if k in ("theta", "sigma", "enc", "target")}
            pkw = {k: v for k, v in kw.items() if k in ("theta", "sigma", "enc", "thr_scale")}
            Gv, bc, rc, _ = st.calib(**ckw)
            a0 = rc["peak"][rc["peak"] > 0]
            shape = {f"model_q{int(100 * q):02d}_over_med": float(np.quantile(a0, q) / np.median(a0))
                     for q in (0.01, 0.05, 0.10)}
            amp = rc["peak"] * Gv * pad_factor(bc, ckw.get("sigma", SIGMA_LNG_SPS))
            shape["thr_over_median_pooled"] = float(st.thr_e / np.median(amp))
            rr, _, _ = st.predict(Gv, gases=["ArCO2Iso9352"], fields=[750.0], tag=name, with_timing=False,
                                  with_curves=False, **pkw)
            for r in rr:
                r.update(shape)
            robust += rr
            if "pillars" in kw:
                st.pillars, st.f_target = not a.no_pillars, (F_TARGET_PILLARS if not a.no_pillars else F_THR_TARGET)
        write_csv(st.out / "robustness.csv", robust)
        # convergence: statistics (n_rep) and time step
        n_nom = a.n_events
        for name, n_ev, step in ((f"N {n_nom // 4}", n_nom // 4, a.step), (f"N {n_nom} (nominal)", n_nom, a.step),
                                 (f"N {4 * n_nom}", 4 * n_nom, a.step),
                                 (f"step 0.1 ns (N {n_nom // 4})", n_nom // 4, 0.1),
                                 (f"step 1.0 ns (N {n_nom // 4})", n_nom // 4, 1.0),
                                 (f"step {a.step} ns (N {n_nom // 4}, same seed)", n_nom // 4, a.step)):
            st_shaper, st_n = st.shaper, a.n_events
            st.shaper, a.n_events = Shaper(step=step), n_ev
            Gc = st.calib(quiet=True)[0]
            rr, _, _ = st.predict(Gc, gases=["ArCO2Iso9352"], fields=[750.0], tag=name, with_timing=True,
                                  with_curves=False)
            st.shaper, a.n_events = st_shaper, st_n
            for r in rr:
                conv.append({k: r.get(k) for k in ("tag", "mesh", "G_ref", "eff_sameV", "eff_sameV_err", "dineff_sameV",
                                                   "dineff_sameV_err", "dineff_eqG", "dineff_eqG_err", "sigma68_sameV",
                                                   "sigma68_walkcorr_sameV", "t_median_sameV", "n_events")})
            st.P(f"convergence {name}: G_ref {Gc:.4g}")
        write_csv(st.out / "convergence.csv", conv)
    figures(st, V, rows, curves, tdist, robust)
    tables_md(st, V, rows, robust, conv)
    # validation summary
    Vs = {k: v for k, v in V.items() if k not in ("spectrum",)}
    Vs["spectrum"] = {k: v for k, v in V.get("spectrum", {}).items() if k != "plot"}
    meta = dict(date=f"{datetime.date.today()}", commit=git_info(), placeholder=st.gt.placeholder,
                garfield_dir=str(a.garfield), notes=st.gt.notes, n_rep=a.n_rep, step_ns=a.step,
                thr_fC_nominal=THR_FC_NOMINAL, thr_fC_via_dream=THR_FC_VIA_DREAM, F_target=F_THR_TARGET,
                sigma_lnG=SIGMA_LNG_SPS, theta=THETA_NOM, enc=ENC_NOM, penning_r=PENNING_R,
                pillars=st.pillars, F_target_used=st.f_target,
                magboltz=DEFAULT_MAGBOLTZ.name, validation=Vs)
    json.dump(meta, open(st.out / "validation.json", "w"), indent=1, default=float)
    (st.out / "run_log.txt").write_text("\n".join(st.log) + "\n")
    st.P(f"wrote {st.out}")


if __name__ == "__main__":
    main()
