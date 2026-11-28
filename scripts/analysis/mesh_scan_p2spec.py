#!/usr/bin/env python3
"""Mesh scan cross-check on the real P2 photon background (P2Sim energy AND angle).

The main mesh scan (mesh_scan_xray.py, docs/results/mesh_scan/xray) ran mono-energetic
photons at normal incidence, 10-150 keV, and folded them with the P2Sim energy spectrum
only. This script redoes the fold with what P2Sim actually delivers:

  * the 2D (E, theta) rate h2EnergyTheta_i of BkgHistograms.root (Matthieu Gailliard,
    P2Sim detTest MMP2_v4); incidence = 180 deg - theta;
  * energies 5 keV - 1 MeV (the main scan stopped at 150 keV);
  * incidence 0, 20, 40, 60 deg (new runs, meshscan_p2spec_20261128).

Model of the hit probability:   P(E, a) = P0(E) * R(E, a)
  P0 = normal-incidence P(n>=k), log-log interpolated in E over 5 keV - 1 MeV;
  R  = P(E, a) / P(E, 0), linear in a between the simulated angles and linear in log E
       between the simulated energies, held constant outside them (a > 60 deg: R(60)).
Each origin class (mesh steel, pad copper, gas, drift cathode, other) is folded the same
way, so the folded rates add up to the total.

Not covered (reported, not folded): P2Sim photons entering the drift gap from behind
(theta < 90 deg, 2D underflow, 5.2 % of MM0) and E > 1 MeV (overflow, 0.4 %).

Hit = nPrimDrift >= k (k = 1, 5, 10, 30) primary electrons in the drift gas (Heed).
Errors: binomial per point, propagated to the folds with 300 toys; 18/50 and 18/60 are
independent simulations, so ratio errors combine both.

Usage (lxplus, LCG_106):
  python3 scripts/analysis/mesh_scan_p2spec.py \
      --main /eos/user/a/akallits/p2_out/meshscan_20261128/g4 \
      --new  /eos/user/a/akallits/p2_out/meshscan_p2spec_20261128/g4 \
      --bkg  BkgHistograms.root --out <outdir>
"""
import argparse
import collections
import csv
import glob
import json
import os
import re
import sys

import numpy as np
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mesh_scan_xray import collect, origin, binom   # noqa: E402  same pooling / origin rules

GAS = "ArIso"
THRESH = (1, 5, 10, 30)
MESHES = {  # label: (dir name, model)
    "18/50": "mesh18x50_wires",
    "18/60": "mesh18x60_wires",
    "no steel": "mesh18x1000000",
}
CLASSES = ("mesh steel", "pad copper", "gas", "drift cathode", "other")
TAG = re.compile(r"p2_(?P<gas>[A-Za-z0-9]+)_3p964mm_gamma(?P<e>[0-9p]+)(?P<unit>keV|MeV)"
                 r"_th(?P<th>[0-9p]+)_")
BANDS = [(0, 20), (20, 40), (40, 60), (60, 100), (100, 150), (150, 300), (300, 1001)]  # keV
BR = ["nPrimDrift", "convVolume", "convParentBirthVolume"]


def cls(o):
    if o.startswith("mesh"):
        return "mesh steel"
    if o.startswith("PCB"):
        return "pad copper"
    if o.startswith("gas"):
        return "gas"
    if o.startswith("drift cathode"):
        return "drift cathode"
    return "other"


def scan(dirs):
    runs = collections.defaultdict(list)
    for d in dirs:
        for p in sorted(glob.glob(os.path.join(d, "p2_*.root"))):
            m = TAG.search(os.path.basename(p))
            if not m or m["gas"] != GAS:
                continue
            e = float(m["e"].replace("p", ".")) * (1 if m["unit"] == "keV" else 1e3)
            th = float(m["th"].replace("p", "."))
            runs[(e, th)].append(p)
    return runs


def point(r):
    """P(n>=k) and per-class P(n>=1) of one pooled run point."""
    n, N = r["nPrimDrift"], r["thrown"]
    out = dict(thrown=N, nfiles=r["nfiles"], geoHash=r["geoHash"], gitHash=r["gitHash"])
    for k in THRESH:
        out[f"P{k}"], out[f"e{k}"] = binom(int((n >= k).sum()), N)
    det = n >= 1
    c = collections.Counter(cls(origin(str(a), str(b))) for a, b in
                            zip(r["convVolume"][det], r["convParentBirthVolume"][det]))
    for c_ in CLASSES:
        out[f"P_{c_}"], out[f"e_{c_}"] = binom(c.get(c_, 0), N)
    return out


def read_all(a, problems):
    pts = {}
    for lab, dn in MESHES.items():
        dirs = [os.path.join(a.main, dn), os.path.join(a.main, dn + "_r2"),
                os.path.join(a.new, dn)]
        for (e, th), paths in sorted(scan([d for d in dirs if os.path.isdir(d)]).items()):
            r = collect(paths, BR, f"{lab} {e:g} keV {th:g} deg", problems)
            if r is None or r["thrown"] == 0:
                continue
            pts[(lab, e, th)] = point(r)
            print(f"  {lab:9s} {e:7.1f} keV {th:4.0f} deg  N={r['thrown']:.2e}  "
                  f"P1={pts[(lab, e, th)]['P1']:.4e}  files={r['nfiles']}", flush=True)
    return pts


def ekey(q):
    """Error key of a quantity: P1 -> e1, 'P_mesh steel' -> 'e_mesh steel'."""
    return "e" + q[1:]


class Model:
    """P(E, a) = P0(E) * R(E, a) for one mesh and one quantity."""

    def __init__(self, pts, lab, key, angle_interp="linear"):
        e0 = sorted(e for (l, e, th) in pts if l == lab and th == 0)
        self.E0 = np.array(e0)
        self.P0 = np.array([pts[(lab, e, 0.0)][key] for e in e0])
        self.eP0 = np.array([pts[(lab, e, 0.0)][ekey(key)] for e in e0])
        ths = sorted({th for (l, e, th) in pts if l == lab and th > 0})
        self.th = np.array([0.0] + ths)
        ea = sorted({e for (l, e, th) in pts if l == lab and th > 0
                     and all((lab, e, t) in pts for t in ths) and (lab, e, 0.0) in pts})
        self.Ea = np.array(ea)
        R = np.ones((len(ea), len(self.th)))
        eR = np.zeros_like(R)
        for i, e in enumerate(ea):
            p0 = pts[(lab, e, 0.0)]
            for j, t in enumerate(ths, start=1):
                p = pts[(lab, e, t)]
                ek = ekey(key)
                if p0[key] > 0 and p[key] > 0:
                    R[i, j] = p[key] / p0[key]
                    eR[i, j] = R[i, j] * np.hypot(p[ek] / p[key], p0[ek] / p0[key])
                else:
                    R[i, j], eR[i, j] = (1.0 if p0[key] == 0 else 0.0), 0.0
        self.R, self.eR = R, eR
        self.angle_interp = angle_interp

    def evaluate(self, Ec, inc, P0=None, R=None):
        P0 = self.P0 if P0 is None else P0
        R = self.R if R is None else R
        pos = P0 > 0
        lp = np.interp(np.log(Ec), np.log(self.E0[pos]), np.log(P0[pos]))
        p = np.exp(lp)
        p[(Ec < self.E0[pos][0]) | (Ec > self.E0[pos][-1])] = 0.0   # never extrapolate
        if len(self.Ea) == 0:
            return np.outer(p, np.ones_like(inc))
        # R on (Ea, th) -> (Ec, inc)
        Ri = np.array([np.interp(np.log(Ec), np.log(self.Ea), R[:, j]) for j in range(len(self.th))])
        if self.angle_interp == "linear":
            x, xt = inc, self.th
        else:                                         # linear in path length 1/cos
            x, xt = 1 / np.cos(np.radians(np.minimum(inc, 89))), 1 / np.cos(np.radians(self.th))
        Rg = np.array([np.interp(x, xt, Ri[:, i]) for i in range(len(Ec))])   # (nE, na)
        return p[:, None] * Rg

    def toy(self, rng):
        return (np.clip(self.P0 + rng.normal(0, self.eP0), 0, None),
                np.clip(self.R + rng.normal(0, 1, self.R.shape) * self.eR, 0, None))


def load_bkg(path):
    f = uproot.open(path)
    out = []
    for i in range(3):
        h2 = f[f"h2EnergyTheta_{i}"]
        v = h2.values(flow=True)                      # (nx+2, ny+2)
        ex = h2.axes[0].edges()
        ey = h2.axes[1].edges()
        Ec = 0.5 * (ex[1:] + ex[:-1]) * 1e3           # keV
        thc = 0.5 * (ey[1:] + ey[:-1])
        core = v[1:-1, 1:-1]
        h1 = f[f"hEnergy_{i}"]
        hr = f[f"hEnergy_response_{i}"]
        out.append(dict(
            Ec=Ec, inc=180.0 - thc, w=core,
            flux_total=float(h1.values(flow=True).sum()),
            flux_2d_in=float(core.sum()),
            from_behind=float(v[1:-1, 0].sum() + v[0, 0] + v[-1, 0]),
            overflow_E=float(v[-1, 1:-1].sum()),
            E1=0.5 * (h1.axes[0].edges()[1:] + h1.axes[0].edges()[:-1]) * 1e3,
            flux1=h1.values(), resp1=hr.values(),
            resp_total=float(hr.values(flow=True).sum()),
        ))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--main", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--bkg", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--toys", type=int, default=300)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    problems = []
    pts = read_all(a, problems)

    with open(os.path.join(a.out, "points.csv"), "w", newline="") as fh:
        keys = ["mesh", "E_keV", "inc_deg"] + list(next(iter(pts.values())).keys())
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for (lab, e, th), p in sorted(pts.items()):
            w.writerow(dict(mesh=lab, E_keV=e, inc_deg=th, **p))

    bkg = load_bkg(a.bkg)
    rng = np.random.default_rng(7)
    quantities = [f"P{k}" for k in THRESH] + [f"P_{c}" for c in CLASSES]
    variants = {"nominal": dict(angle=True, interp="linear"),
                "angle linear in 1/cos": dict(angle=True, interp="invcos"),
                "normal incidence only": dict(angle=False, interp="linear")}
    rows, web = [], dict(layers=[], points=[], meta={})
    for i, b in enumerate(bkg):
        Ec, inc, W = b["Ec"], b["inc"], b["w"]
        res = {}
        for vname, v in variants.items():
            for lab in MESHES:
                for q in quantities:
                    m = Model(pts, lab, q, v["interp"])
                    if v["angle"]:
                        Wv = W
                        incv = inc
                    else:
                        Wv = W.sum(1)[:, None]
                        incv = np.array([0.0])
                    rate = float((Wv * m.evaluate(Ec, incv)).sum())
                    toys = [float((Wv * m.evaluate(Ec, incv, *m.toy(rng))).sum())
                            for _ in range(a.toys if vname == "nominal" or q == "P1" else 0)]
                    res[(vname, lab, q)] = (rate, float(np.std(toys)) if toys else np.nan)
        for vname in variants:
            for lab in MESHES:
                row = dict(layer=f"MM{i}", variant=vname, mesh=lab,
                           flux_folded_MHz=b["flux_2d_in"], flux_total_MHz=b["flux_total"],
                           from_behind_MHz=b["from_behind"])
                for q in quantities:
                    r, e = res[(vname, lab, q)]
                    row[f"{q}_MHz"], row[f"{q}_err"] = r, e
                    r0, e0 = res[(vname, "18/50", q)]
                    if r0 > 0 and np.isfinite(e):
                        row[f"{q}_ratio"] = r / r0
                        row[f"{q}_ratio_err"] = (r / r0) * np.hypot(e / r, e0 / r0) if lab != "18/50" else 0.0
                rows.append(row)
        # web: spectra and per-energy hit rates (nominal, MHz per 5 keV bin)
        lay = dict(layer=f"MM{i}", E_keV=list(map(float, Ec)), flux=list(map(float, W.sum(1))),
                   flux1=list(map(float, b["flux1"])), resp_p2sim=list(map(float, b["resp1"])),
                   resp_total_p2sim=b["resp_total"], flux_total=b["flux_total"],
                   from_behind=b["from_behind"], overflow=b["overflow_E"],
                   inc_hist=list(map(float, W.sum(0))), inc_centres=list(map(float, inc)),
                   hits={}, folded={}, bands=[list(bd) for bd in BANDS], band_rates={})
        bidx = [(Ec >= lo) & (Ec < hi) for lo, hi in BANDS]
        for lab in MESHES:
            lay["hits"][lab] = {}
            lay["band_rates"][lab] = {}
            for q in ["P1"] + [f"P_{c}" for c in CLASSES]:
                m = Model(pts, lab, q, "linear")
                perE = (W * m.evaluate(Ec, inc)).sum(1)
                lay["hits"][lab][q] = list(map(float, perE))
                toys = np.array([(W * m.evaluate(Ec, inc, *m.toy(rng))).sum(1) for _ in range(a.toys)])
                lay["band_rates"][lab][q] = [[float(perE[s_].sum()), float(toys[:, s_].sum(1).std())]
                                             for s_ in bidx]
            lay["folded"][lab] = {q: res[("nominal", lab, q)] for q in quantities}
        web["layers"].append(lay)

    with open(os.path.join(a.out, "fold_p2spec.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)
    web["points"] = [dict(mesh=l, E=e, inc=t, **{k: v for k, v in p.items()
                                                  if k.startswith(("P", "e"))})
                     for (l, e, t), p in sorted(pts.items())]
    web["meta"] = dict(gitHashes=sorted({p["gitHash"] for p in pts.values()}),
                       geoHashes={l: sorted({p["geoHash"] for (ll, e, t), p in pts.items() if ll == l})
                                  for l in MESHES})
    with open(os.path.join(a.out, "web_data.json"), "w") as fh:
        json.dump(web, fh)
    with open(os.path.join(a.out, "problems.txt"), "w") as fh:
        fh.write("\n".join(problems) + ("\n" if problems else ""))

    # summary print
    for r in rows:
        if r["variant"] == "nominal":
            print(f"{r['layer']} {r['mesh']:9s} n>=1 {r['P1_MHz']:7.2f} ± {r['P1_err']:.2f} MHz "
                  f"ratio {r.get('P1_ratio', 1):.4f} ± {r.get('P1_ratio_err', 0):.4f} | "
                  + " ".join(f"{c} {r[f'P_{c}_MHz']:.2f}" for c in CLASSES))
    for r in rows:
        if r["variant"] != "nominal" and r["layer"] == "MM0":
            print(f"  [{r['variant']}] MM0 {r['mesh']:9s} {r['P1_MHz']:.2f} ratio {r.get('P1_ratio', 1):.4f}")
    print("problems:", len(problems))


if __name__ == "__main__":
    main()
