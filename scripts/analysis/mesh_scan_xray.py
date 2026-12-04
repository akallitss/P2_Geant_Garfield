#!/usr/bin/env python3
"""
Mesh scan, Geant4 side: photon-background hit rate and the 100 MeV electron
signal vs the woven micromesh (wire diameter / opening).

Input: the `meshscan_20261128` batch, one sub-directory per mesh
(`mesh<wire>x<open>/`), mono-energetic photons (10-150 keV, normal
incidence, --skip-empty) and 100 MeV electrons, many jobs per point, written
by `submit_condor_p2.py --mesh-wire/--mesh-open --repeat` (production
physics `--physics heed`).

Rules followed (docs/WORKING_RULES.md, docs/OUTPUT_FORMAT.md):
  * denominator = RunMeta.thrown summed over files, never GetEntries();
  * files pooled only when geometryHash, gitHash, heed=1, pixe=0 agree, and
    gitDirty = 0 (anything else is reported and skipped);
  * full distributions: P(n >= k) for several k, the n spectrum per thrown
    photon, a two-sample KS distance against the 18/50 reference;
  * hits split by where the ionising chain started (convVolume) and, for
    chains started in the gas, where the converting photon was born
    (convParentBirthVolume): the mesh share is direct.

"Hit" = nPrimDrift >= k primary electrons in the drift gas (Heed). No
transparency, gain or electronics: primary-ionisation layer only.

Usage (lxplus, LCG_106 view):
    python3 mesh_scan_xray.py --indir /eos/user/a/akallits/p2_out/meshscan_20261128/g4 \
        --ref /eos/user/a/akallits/p2_sim/rnd2026_heed --bkg BkgHistograms.root --out out
"""
import argparse
import collections
import csv
import glob
import os
import re

import numpy as np
import uproot
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.ticker
import matplotlib.pyplot as plt

THRESH = [1, 5, 10, 30]
GAP = "3p964mm"           # drift gas of the 4 mm frame, the only gap here
E_ELEC = 100e3            # keV (100 MeV signal electrons)
REF_MESH = (18.0, 50.0)
RHO_STEEL = 8.00            # g/cm3, G4_STAINLESS-STEEL
GAS_VOLUMES = ("DriftGas", "AmpGas")
BR_G = ["nPrimDrift", "edepDrift", "convVolume", "convParentBirthVolume"]
BR_E = ["nPrimDrift", "edepDrift"]
TAG = re.compile(r"p2_(?P<gas>[A-Za-z0-9]+)_(?P<gap>[0-9p]+mm)_(?P<part>gamma|electron)"
                 r"(?P<e>[0-9p]+)(?P<unit>keV|MeV)_th0")
LABEL = {"ArIso": "Ar/iso 95/5", "ArCO2Iso9352": "Ar/CO2/iso 93/5/2"}


def steel_mg_cm2(wire, opening, model="slab"):
    """Steel areal mass of the effective-density slab (DetectorConstruction):
    thickness 2d, fill pi*d/(4p)  ->  rho*pi*d^2/(2p)."""
    p = wire + opening
    return RHO_STEEL * np.pi * (wire * 1e-4) ** 2 / (2 * p * 1e-4) * 1e3


def mesh_name(w, o, model="slab"):
    n = "no steel" if o > 1e4 else f"{w:g}/{o:g}"
    return n if model == "slab" else f"{n} {model}"


def ref_of(m):
    """The 18/50 mesh of the same model."""
    return (REF_MESH[0], REF_MESH[1], m[2])


def origin(cv, pbv):
    """Origin category of the dominant ionising chain of a hit."""
    def solid(v):
        if v.startswith("Micromesh"):
            return "mesh"
        if v.startswith("DriftCathode"):
            return "drift cathode"
        if v.startswith("PCB") or v.startswith("Pad"):
            return "PCB"
        if v.startswith("Pillar"):
            return "pillars"
        return "other"
    if cv in GAS_VOLUMES:
        if pbv in ("World", "", "OutOfWorld") or pbv in GAS_VOLUMES:
            return "gas (beam photon)"
        return solid(pbv) + " (fluo.)"
    return solid(cv) + " (e-)"


def read_meta(f):
    m = f["RunMeta"].arrays(["thrown", "geometryHash", "gitHash", "gitDirty", "heed",
                             "pixe", "meshWire_um", "meshOpen_um", "gas", "particle",
                             "energy_MeV", "seed"], library="np")
    return m


def collect(paths, branches, label, problems):
    """Pool files of one run point. Returns dict or None."""
    groups = collections.defaultdict(list)
    for p in paths:
        try:
            f = uproot.open(p)
            m = read_meta(f)
        except Exception as ex:                      # truncated / unfinished file
            problems.append(f"{label}: unreadable {os.path.basename(p)} ({ex.__class__.__name__})")
            continue
        if (m["gitDirty"] != 0).any() or (m["heed"] != 1).any() or (m["pixe"] != 0).any():
            problems.append(f"{label}: {os.path.basename(p)} dirty/heed/pixe wrong, skipped")
            continue
        key = (str(m["geometryHash"][0]), str(m["gitHash"][0]))
        groups[key].append((p, f, m))
    if not groups:
        return None
    if len(groups) > 1:
        problems.append(f"{label}: {len(groups)} different (geometryHash, gitHash); "
                        f"using the largest")
    key, items = max(groups.items(), key=lambda kv: len(kv[1]))
    thrown, arrs, seeds = 0, collections.defaultdict(list), []
    for p, f, m in items:
        thrown += int(m["thrown"].sum())
        seeds += list(m["seed"])
        t = f["EventTree"]
        if t.num_entries:
            a = t.arrays(branches, library="np")
            for b in branches:
                arrs[b].append(a[b])
    if len(set(seeds)) != len(seeds):
        problems.append(f"{label}: repeated seeds among pooled files")
    out = {b: (np.concatenate(v) if v else np.array([])) for b, v in arrs.items()}
    m0 = items[0][2]
    out.update(thrown=thrown, nfiles=len(items), geoHash=key[0], gitHash=key[1],
               wire=float(m0["meshWire_um"][0]), open=float(m0["meshOpen_um"][0]))
    return out


def binom(k, n):
    """Binomial estimate and its error (1/n when k = 0)."""
    p = k / n
    return p, (np.sqrt(p * (1 - p) / n) if k else 1.0 / n)


def ratio(a, ea, b, eb):
    r = a / b
    return r, r * np.hypot(ea / a, eb / b)


def scan_dir(d):
    runs = collections.defaultdict(list)
    for p in sorted(glob.glob(os.path.join(d, "p2_*.root"))):
        m = TAG.search(os.path.basename(p))
        if not m or m["gap"] != GAP:       # e.g. rnd2026_heed also has 5 mm files
            continue
        e = float(m["e"].replace("p", ".")) * (1 if m["unit"] == "keV" else 1e3)
        runs[(m["gas"], m["part"], e)].append(p)
    return runs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", required=True)
    ap.add_argument("--ref", default=None, help="rnd2026_heed dir, for validation")
    ap.add_argument("--bkg", default=None, help="BkgHistograms.root (P2Sim flux)")
    ap.add_argument("--out", default="mesh_scan_out")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    problems = []

    # ── read everything ───────────────────────────────────────────────────
    data = {}            # (gas, part, E, (w, o)) -> pooled
    # mesh<w>x<o>/ and later rounds mesh<w>x<o>_r2/ ... pool by run point;
    # collect() still requires equal geometryHash and gitHash
    pooled = collections.defaultdict(list)
    for d in sorted(glob.glob(os.path.join(a.indir, "mesh*"))):
        for (gas, part, e), paths in scan_dir(d).items():
            # mesh18x50, mesh18x50_r2 -> one point; mesh18x50_wires is another model
            md = re.sub(r"_r\d+$", "", os.path.basename(d))
            pooled[(md, gas, part, e)] += paths
    for (md, gas, part, e), paths in sorted(pooled.items()):
        if True:
            lab = f"{md} {gas} {part} {e:g}"
            r = collect(paths, BR_G if part == "gamma" else BR_E, lab, problems)
            if r is None:
                continue
            model = "wires" if md.endswith("_wires") else "slab"
            data[(gas, part, e, (r["wire"], r["open"], model))] = r
    meshes = sorted({k[3] for k in data}, key=lambda m: (m[2] != "slab", -steel_mg_cm2(*m)))
    gases = sorted({k[0] for k in data}, key=lambda g: g != "ArIso")
    energies = sorted({k[2] for k in data if k[1] == "gamma"})

    # ── photons: per point table ──────────────────────────────────────────
    rows, cats = [], set()
    for gas in gases:
        for e in energies:
            for m in meshes:
                ref = data.get((gas, "gamma", e, ref_of(m)))
                r = data.get((gas, "gamma", e, m))
                if r is None:
                    continue
                n, N = r["nPrimDrift"], r["thrown"]
                row = dict(gas=gas, E_keV=e, mesh=mesh_name(*m), wire_um=m[0], open_um=m[1], model=m[2],
                           steel_mg_cm2=round(steel_mg_cm2(*m), 4), thrown=N,
                           nfiles=r["nfiles"], geometryHash=r["geoHash"], gitHash=r["gitHash"])
                for k in THRESH:
                    c = int((n >= k).sum())
                    p, ep = binom(c, N)
                    row[f"n_ge{k}"] = c
                    row[f"P_ge{k}"] = p
                    row[f"err_ge{k}"] = ep
                    if ref is not None:
                        c0 = int((ref["nPrimDrift"] >= k).sum())
                        p0, ep0 = binom(c0, ref["thrown"])
                        rr, er = ratio(p, ep, p0, ep0) if c and c0 else (np.nan, np.nan)
                        row[f"ratio_ge{k}"] = rr
                        row[f"ratio_err_ge{k}"] = er
                det = n >= 1
                og = np.array([origin(cv, pb) for cv, pb in
                               zip(r["convVolume"][det], r["convParentBirthVolume"][det])])
                for c, cnt in collections.Counter(og).items():
                    row[f"orig[{c}]"] = cnt / N
                    cats.add(c)
                mesh_hits = int(np.char.startswith(og.astype(str), "mesh").sum())
                row["P_mesh_origin"], row["err_mesh_origin"] = binom(mesh_hits, N)
                row["mesh_share"] = mesh_hits / max(det.sum(), 1)
                if ref is not None and m[:2] != REF_MESH and det.sum() and (ref["nPrimDrift"] >= 1).sum():
                    ks = stats.ks_2samp(n[det], ref["nPrimDrift"][ref["nPrimDrift"] >= 1])
                    row["KS_vs_18_50"], row["KS_p"] = ks.statistic, ks.pvalue
                rows.append(row)
    cats = sorted(cats)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    fields = [f for f in fields if not f.startswith("orig[")] + [f"orig[{c}]" for c in cats]
    with open(os.path.join(a.out, "photon_mesh_scan.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    def get(gas, e, m):
        for r in rows:
            if r["gas"] == gas and r["E_keV"] == e and (r["wire_um"], r["open_um"], r["model"]) == m:
                return r
        return None

    # ── 40-100 keV band (flat in E, mono points 40,50,60,80,100) ──────────
    band = [e for e in energies if 40 <= e <= 100]
    band_rows = []
    for gas in gases:
        for m in meshes:
            rr = [get(gas, e, m) for e in band]
            if any(r is None for r in rr) or not rr:
                continue
            out = dict(gas=gas, mesh=mesh_name(*m), model=m[2], steel_mg_cm2=round(steel_mg_cm2(*m), 4),
                       thrown_total=sum(r["thrown"] for r in rr))
            for k in THRESH + ["mesh"]:
                key, ek = (f"P_ge{k}", f"err_ge{k}") if k != "mesh" else ("P_mesh_origin", "err_mesh_origin")
                out[f"{key}_band"] = np.mean([r[key] for r in rr])
                out[f"{ek}_band"] = np.sqrt(np.sum([r[ek] ** 2 for r in rr])) / len(rr)
            band_rows.append(out)
    for out in band_rows:
        ref = next((b for b in band_rows if b["gas"] == out["gas"]
                    and b["mesh"] == mesh_name(18, 50, out["model"])), None)
        if ref is None:
            continue
        for k in THRESH + ["mesh"]:
            key, ek = (f"P_ge{k}", f"err_ge{k}") if k != "mesh" else ("P_mesh_origin", "err_mesh_origin")
            if ref[f"{key}_band"] > 0 and out[f"{key}_band"] > 0:
                r_, e_ = ratio(out[f"{key}_band"], out[f"{ek}_band"], ref[f"{key}_band"], ref[f"{ek}_band"])
            else:
                r_, e_ = np.nan, np.nan
            out[f"ratio_{key}_band"], out[f"ratio_err_{key}_band"] = r_, e_
        out["mesh_share_ge1"] = out["P_mesh_origin_band"] / out["P_ge1_band"]
    if band_rows:
        with open(os.path.join(a.out, "photon_band_40_100keV.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in band_rows for k in r)))
            w.writeheader()
            w.writerows(band_rows)

    # ── scaling with steel areal mass: log-log slope over the real meshes ─
    # P ~ m^b. b = 1: proportional to the steel; b = 0: saturated. The
    # no-steel limit is left out of the fit (log 0) and reported separately.
    lin_rows = []
    for gas in gases:
        for model in ("slab", "wires"):
            for e in band:
                pts = [(steel_mg_cm2(*m), get(gas, e, m)) for m in meshes
                       if m[2] == model and m[1] < 1e4]
                pts = [(x, r) for x, r in pts if r is not None]
                if len(pts) < 3:
                    continue
                x = np.log([p[0] for p in pts])
                out = dict(gas=gas, model=model, E_keV=e, n_meshes=len(pts))
                for key, ek in (("P_mesh_origin", "err_mesh_origin"), ("P_ge1", "err_ge1")):
                    y = np.array([p[1][key] for p in pts])
                    ey = np.array([p[1][ek] for p in pts]) / y
                    coef, cov = np.polyfit(x, np.log(y), 1, w=1 / ey, cov="unscaled")
                    chi2 = float((((np.polyval(coef, x) - np.log(y)) / ey) ** 2).sum())
                    out[f"b_{key}"] = coef[0]
                    out[f"b_{key}_err"] = np.sqrt(cov[0, 0])
                    out[f"chi2_{key}"] = chi2
                out["ndf"] = len(x) - 2
                lin_rows.append(out)
    if lin_rows:
        with open(os.path.join(a.out, "scaling_vs_steel_loglog.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(lin_rows[0]))
            w.writeheader()
            w.writerows(lin_rows)

    # ── fold with the P2Sim flux (same recipe as rnd2026_photons_electrons) ─
    fold_rows = []
    if a.bkg and energies:
        bk = uproot.open(a.bkg)
        rng = np.random.default_rng(1)
        for i in range(3):
            h = bk[f"hEnergy_{i}"]
            c_keV = h.axis().centers() * 1e3
            flux = h.values()
            sel = (c_keV >= min(energies)) & (c_keV <= max(energies))
            for gas in gases:
                for m in meshes:
                    rr = [get(gas, e, m) for e in energies]
                    if any(r is None for r in rr):
                        continue
                    E = np.array(energies)
                    out = dict(layer=f"MM{i}", gas=gas, mesh=mesh_name(*m), model=m[2],
                               flux_covered_MHz=float(flux[sel].sum()),
                               flux_total_MHz=float(flux.sum()))
                    for k in THRESH:
                        P = np.array([r[f"P_ge{k}"] for r in rr])
                        eP = np.array([r[f"err_ge{k}"] for r in rr])
                        if (P <= 0).any():
                            continue
                        def fold(Pv):
                            Pi = np.exp(np.interp(np.log(c_keV[sel]), np.log(E), np.log(Pv)))
                            return float((flux[sel] * Pi).sum())
                        toys = [fold(np.clip(P + rng.normal(0, eP), 1e-12, None)) for _ in range(300)]
                        out[f"rate_ge{k}_MHz"] = fold(P)
                        out[f"rate_ge{k}_err"] = float(np.std(toys))
                    fold_rows.append(out)
        for out in fold_rows:
            ref = next((b for b in fold_rows if b["gas"] == out["gas"] and b["layer"] == out["layer"]
                        and b["mesh"] == mesh_name(18, 50, out["model"])), None)
            if ref is None:
                continue
            for k in THRESH:
                if f"rate_ge{k}_MHz" in out and f"rate_ge{k}_MHz" in ref:
                    out[f"ratio_ge{k}"], out[f"ratio_err_ge{k}"] = ratio(
                        out[f"rate_ge{k}_MHz"], out[f"rate_ge{k}_err"],
                        ref[f"rate_ge{k}_MHz"], ref[f"rate_ge{k}_err"])
        if fold_rows:
            with open(os.path.join(a.out, "fold_p2sim_mesh.csv"), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in fold_rows for k in r)))
                w.writeheader()
                w.writerows(fold_rows)

    # ── electrons ─────────────────────────────────────────────────────────
    erows = []
    for gas in gases:
        for m in meshes:
            ref = data.get((gas, "electron", E_ELEC, ref_of(m)))
            r = data.get((gas, "electron", E_ELEC, m))
            if r is None:
                continue
            n, N = r["nPrimDrift"], r["thrown"]
            # every thrown electron should be a row (no --skip-empty); events
            # with no gas cluster count as n = 0
            n_all = np.concatenate([n, np.zeros(max(N - len(n), 0))])
            row = dict(gas=gas, mesh=mesh_name(*m), thrown=N, rows=len(n),
                       mean=float(n_all.mean()), mean_err=float(n_all.std() / np.sqrt(N)),
                       median=float(np.median(n_all)),
                       edep_mean_keV=float(r["edepDrift"].mean() / 1e3))
            for k in (5, 10):
                row[f"P_lt{k}"], row[f"err_lt{k}"] = binom(int((n_all < k).sum()), N)
            if ref is not None and m[:2] != REF_MESH:
                n0 = np.concatenate([ref["nPrimDrift"], np.zeros(max(ref["thrown"] - len(ref["nPrimDrift"]), 0))])
                ks = stats.ks_2samp(n_all, n0)
                row["KS_vs_18_50"], row["KS_p"] = ks.statistic, ks.pvalue
                row["mean_ratio"] = row["mean"] / n0.mean()
            erows.append(row)
    if erows:
        with open(os.path.join(a.out, "electron_mesh_scan.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in erows for k in r)))
            w.writeheader()
            w.writerows(erows)

    # ── validation: 18/45 vs rnd2026_heed (same geometryHash) ─────────────
    vrows = []
    if a.ref:
        for (gas, part, e), paths in sorted(scan_dir(a.ref).items()):
            new = data.get((gas, part, e, (18.0, 45.0, "slab")))
            if new is None:
                continue
            old = collect(paths, BR_G if part == "gamma" else BR_E, f"ref {gas} {part} {e:g}", problems)
            if old is None:
                continue
            row = dict(gas=gas, particle=part, E_keV=e, same_geometryHash=old["geoHash"] == new["geoHash"],
                       thrown_ref=old["thrown"], thrown_new=new["thrown"])
            if part == "gamma":
                for k in (1, 10):
                    p0, e0 = binom(int((old["nPrimDrift"] >= k).sum()), old["thrown"])
                    p1, e1 = binom(int((new["nPrimDrift"] >= k).sum()), new["thrown"])
                    row[f"P_ge{k}_ref"], row[f"P_ge{k}_new"] = p0, p1
                    row[f"pull_ge{k}"] = (p1 - p0) / np.hypot(e0, e1)
                d0, d1 = old["nPrimDrift"][old["nPrimDrift"] >= 1], new["nPrimDrift"][new["nPrimDrift"] >= 1]
            else:
                d0, d1 = old["nPrimDrift"], new["nPrimDrift"]
                row["mean_ref"], row["mean_new"] = d0.mean(), d1.mean()
                row["P_lt10_ref"], row["P_lt10_new"] = (d0 < 10).mean(), (d1 < 10).mean()
            ks = stats.ks_2samp(d0, d1)
            row["KS"], row["KS_p"] = ks.statistic, ks.pvalue
            vrows.append(row)
        if vrows:
            with open(os.path.join(a.out, "validation_vs_rnd2026_heed.csv"), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in vrows for k in r)))
                w.writeheader()
                w.writerows(vrows)

    with open(os.path.join(a.out, "problems.txt"), "w") as fh:
        fh.write("\n".join(problems) + "\n")
    try:
        figures(a, data, rows, band_rows, meshes, gases, energies, get)
    except Exception as ex:
        print(f"figures failed: {ex!r}")
    print(f"{len(rows)} photon points, {len(erows)} electron points, "
          f"{len(problems)} problems (see problems.txt). Output: {a.out}")


def figures(a, data, rows, band_rows, meshes, gases, energies, get):
    # ── figure 1: ratio to 18/50 of P(n>=1) and P(n>=10) vs E, + band vs steel
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 11})
    cols = plt.cm.viridis(np.linspace(0, 0.9, len(meshes)))
    gas0 = gases[0] if gases else None
    if gas0:
        fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
        # left: 40-100 keV mean hit probability vs steel areal mass, per model
        for model, col in (("slab", "k"), ("wires", "tab:red")):
            br = sorted((b for b in band_rows if b["gas"] == gas0 and b["model"] == model),
                        key=lambda b: b["steel_mg_cm2"])
            if not br:
                continue
            x = [b["steel_mg_cm2"] for b in br]
            axs[0].errorbar(x, [b["P_ge1_band"] * 1e3 for b in br],
                            yerr=[b["err_ge1_band"] * 1e3 for b in br], marker="o", ls="-",
                            color=col, capsize=2, label=f"{model}: all hits (n ≥ 1)")
            axs[0].errorbar(x, [b["P_mesh_origin_band"] * 1e3 for b in br],
                            yerr=[b["err_mesh_origin_band"] * 1e3 for b in br], marker="^",
                            ls=":", color=col, capsize=2, label=f"{model}: mesh-origin hits")
        axs[0].set_xlabel("mesh steel areal mass [mg/cm²]")
        axs[0].set_ylabel("hits per photon [10⁻³], mean of 40–100 keV")
        axs[0].set_title(f"{LABEL.get(gas0, gas0)}, 3.96 mm drift gas")
        axs[0].set_ylim(bottom=0)
        axs[0].legend(fontsize=8)
        # right: ratio to 18/50 vs E, wire model if present
        model = "wires" if any(m[2] == "wires" for m in meshes) else "slab"
        mm = [m for m in meshes if m[2] == model and m[:2] != REF_MESH]
        for c, m in zip(plt.cm.viridis(np.linspace(0, 0.85, max(len(mm), 1))), mm):
            E = [e for e in energies if get(gas0, e, m) and "ratio_ge1" in get(gas0, e, m)]
            axs[1].errorbar(E, [get(gas0, e, m)["ratio_ge1"] for e in E],
                            yerr=[get(gas0, e, m)["ratio_err_ge1"] for e in E], marker="o",
                            ms=4, capsize=2, color=c,
                            label=f"{mesh_name(*m[:2])} ({steel_mg_cm2(*m):.2f} mg/cm²)")
        axs[1].axhline(1, color="k", lw=0.8)
        axs[1].set_xscale("log")
        axs[1].set_xticks([10, 20, 40, 60, 100, 150])
        axs[1].xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        axs[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        axs[1].set_xlabel("photon energy [keV]")
        axs[1].set_ylabel("P(n ≥ 1) / P(n ≥ 1) of 18/50")
        axs[1].set_title(f"{model} mesh model, {LABEL.get(gas0, gas0)}")
        axs[1].legend(fontsize=8, title="wire/opening [µm]")
        for ax in axs:
            ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, "fig1_mesh_scan_photons.png"), dpi=130)

        # ── figure 2: n spectrum per thrown photon at 60 keV + electrons ────
        fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
        bins = np.logspace(0, np.log10(4000), 41)
        show = {(18.0, 50.0, "slab"), (18.0, 60.0, "slab"), (18.0, 1e6, "slab"),
                (18.0, 50.0, "wires"), (18.0, 60.0, "wires")}
        e60 = 60.0 if 60.0 in energies else (energies[len(energies) // 2] if energies else None)
        for c, m in zip(cols, meshes):
            r = data.get((gas0, "gamma", e60, m))
            if r is not None and m in show:
                n = r["nPrimDrift"]
                axs[0].hist(n[n >= 1], bins=bins, weights=np.full((n >= 1).sum(), 1e6 / r["thrown"]),
                            histtype="step", color=c, label=mesh_name(*m))
            r = data.get((gas0, "electron", E_ELEC, m))
            if r is not None:
                axs[1].hist(r["nPrimDrift"], bins=np.arange(-0.5, 200, 2), density=True,
                            histtype="step", color=c, label=mesh_name(*m))
        axs[0].set_xscale("log")
        axs[0].set_xlabel("primary electrons in the drift gas")
        axs[0].set_ylabel("events per bin per 10⁶ photons")
        axs[0].set_title(f"photons {e60:g} keV, {LABEL.get(gas0, gas0)}")
        axs[1].set_xlabel("primary electrons in the drift gas")
        axs[1].set_ylabel("fraction per 2 electrons")
        axs[1].set_title(f"100 MeV electrons, {LABEL.get(gas0, gas0)}")
        for ax in axs:
            ax.legend(fontsize=8)
            ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, "fig2_spectra.png"), dpi=130)



if __name__ == "__main__":
    main()
