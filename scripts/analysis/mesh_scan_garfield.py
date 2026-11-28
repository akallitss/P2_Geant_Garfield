#!/usr/bin/env python3
"""mesh_scan_garfield.py -- tables and figures of the mesh scan (2026-11-28).

    python3 scripts/analysis/mesh_scan_garfield.py [docs/results/mesh_scan/garfield]

Reads the CSVs written by scripts/garfield/collect_meshscan.py
(meshscan_transparency / through / gain / field .csv) and writes, in the same
folder: summary_operating_points.csv, gain_vs_mesh.csv, the figures fig_*.png
and prints the tables.

mesh = m<wire>_<opening> [um]; m18_50 is the measured P2 mesh, all others are
hypothetical candidates. Gain is compared at Penning r = RPEN (fit to data,
docs/results/gain/); only ratios between meshes are meaningful.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RPEN = 0.36
BASE = "m18_50"
GASLAB = {"ArCO2Iso9352": "Ar/CO2/iso 93/5/2", "ArCF4Iso": "Ar/CF4/iso 88/10/2",
          "ArIso": "Ar/iso 95/5", "ArIso9010": "Ar/iso 90/10",
          "NeIso": "Ne/iso 95/5", "NeIso8515": "Ne/iso 85/15"}
SERIES18 = ["m18_45", "m18_48", "m18_50", "m18_55", "m18_60", "m18_70", "m18_80"]
OTHER = ["m16_52", "m16_60", "m20_48"]
COL = {"m18_45": "#7b3294", "m18_48": "#c2a5cf", "m18_50": "#000000", "m18_55": "#74add1",
       "m18_60": "#d73027", "m18_70": "#fc8d59", "m18_80": "#fee090",
       "m16_52": "#1a9850", "m16_60": "#66bd63", "m20_48": "#8c510a"}


def lab(m):
    w, o = m[1:].split("_")
    return f"{w}/{o}" + (" (now)" if m == BASE else "")


def steel(m):
    """steel volume per area [um]: two wire sets, pi d^2/4 per pitch (no crimp)"""
    w, o = (float(x) for x in m[1:].split("_"))
    return 2 * np.pi * w * w / 4 / (w + o)


def main():
    d = Path(sys.argv[1] if len(sys.argv) > 1 else "docs/results/mesh_scan/garfield")
    tr = pd.read_csv(d / "meshscan_transparency.csv")
    th = pd.read_csv(d / "meshscan_through.csv") if (d / "meshscan_through.csv").exists() else None
    gn = pd.read_csv(d / "meshscan_gain.csv") if (d / "meshscan_gain.csv").exists() else None
    fd = pd.read_csv(d / "meshscan_field.csv") if (d / "meshscan_field.csv").exists() else None
    meshes = [m for m in SERIES18 + OTHER if m in set(tr.mesh)]
    gases = [g for g in GASLAB if g in set(tr.gas)]

    # ---- transparency vs drift field, one panel per gas
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5), constrained_layout=True)
    for ax, g in zip(axes.flat, gases):
        for m in meshes:
            s = tr[(tr.mesh == m) & (tr.gas == g) & (tr.vm == 450)].sort_values("E")
            if s.empty:
                continue
            ax.errorbar(s.E, s["T"], yerr=s.T_err, marker="o", ms=3.5, lw=1.4 if m in (BASE, "m18_60") else 0.9,
                        color=COL[m], ls="-" if m.startswith("m18") else "--", label=lab(m))
        ax.axvline(625, color="#999999", lw=0.6)
        ax.axvline(750, color="#999999", lw=0.6)
        ax.set_title(GASLAB[g], fontsize=11)
        ax.set_xlabel("drift field [V/cm]")
        ax.set_ylabel("electron transparency")
        ax.set_ylim(0.3, 1.02)
        ax.set_xscale("log")
    axes.flat[0].legend(fontsize=8, title="wire/opening [µm]", ncol=2)
    fig.suptitle("Mesh transparency vs drift field (mesh −450 V, gap 150 µm; grey lines: 625 and 750 V/cm)")
    fig.savefig(d / "fig_transparency_vs_field.png", dpi=150)
    plt.close(fig)

    # ---- operating-point table
    rows = []
    for g in gases:
        for E in (625, 750):
            for m in meshes:
                r = {"gas": g, "E": E, "mesh": m, "steel_um": round(steel(m), 2)}
                s = tr[(tr.mesh == m) & (tr.gas == g) & (tr.vm == 450) & (tr.E == E)]
                if s.empty:
                    continue
                r.update(T=s["T"].iloc[0], T_err=s.T_err.iloc[0], wire_loss=s.wire.iloc[0],
                         attached=s.attached.iloc[0], rkf=s.rkf.iloc[0])
                if th is not None:
                    s = th[(th.mesh == m) & (th.gas == g) & (th.vm == 450) & (th.E == E)]
                    if not s.empty:
                        r.update(pass_through=s["pass"].iloc[0], t_mean=s.t_mean.iloc[0],
                                 t_rms=s.t_rms.iloc[0], t_q10=s.t_q10.iloc[0],
                                 t_q90=s.t_q90.iloc[0], ibf=s.ibf.iloc[0],
                                 ibf_err=s.ibf_err.iloc[0], xy_rms=s.xy_rms.iloc[0])
                if gn is not None:
                    s = gn[(gn.mesh == m) & (gn.gas == g) & (gn.vm == 450) & (gn.E == E)
                           & (np.isclose(gn.r, RPEN))]
                    if not s.empty:
                        r.update(lnG=s.mean_lnG.iloc[0], sd_lnG=s.sd_lnG.iloc[0],
                                 Eamp=s.Eamp.iloc[0])
                rows.append(r)
    op = pd.DataFrame(rows)
    if "lnG" in op:
        b = op[op.mesh == BASE].set_index(["gas", "E"])
        op["G_ratio"] = [np.exp(r.lnG - b.lnG.get((r.gas, r.E), np.nan)) for r in op.itertuples()]
        op["TG_ratio"] = [r.G_ratio * r.T / b["T"].get((r.gas, r.E), np.nan) for r in op.itertuples()]
    op.to_csv(d / "summary_operating_points.csv", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    print(op.to_string(index=False))

    # ---- gain slope and voltage to recover the gain
    if gn is not None:
        rows = []
        g36 = gn[np.isclose(gn.r, RPEN) & (gn.E == 625)]
        for g in gases:
            bs = g36[(g36.mesh == BASE) & (g36.gas == g)].sort_values("vm")
            if len(bs) < 2:
                continue
            for m in meshes:
                s = g36[(g36.mesh == m) & (g36.gas == g)].sort_values("vm")
                if s.empty or 450 not in set(s.vm):
                    continue
                l450 = s[s.vm == 450].mean_lnG.iloc[0]
                slope = np.polyfit(s.vm, s.mean_lnG, 1)[0] if len(s) >= 2 else np.nan
                dl = l450 - bs[bs.vm == 450].mean_lnG.iloc[0]
                rows.append({"gas": g, "mesh": m, "lnG_450": l450, "G_ratio": np.exp(dl),
                             "dlnG_dV": slope, "efold_V": 1 / slope if slope > 0 else np.nan,
                             "dV_equal_gain": -dl / slope if slope > 0 else np.nan,
                             "sd_lnG": s[s.vm == 450].sd_lnG.iloc[0],
                             "Eamp": s[s.vm == 450].Eamp.iloc[0]})
        gv = pd.DataFrame(rows)
        gv.to_csv(d / "gain_vs_mesh.csv", index=False, float_format="%.5g")
        print(gv.to_string(index=False))

    # ---- summary figure vs opening for the 18 um series at 625 V/cm
    if "lnG" in op and "ibf" in op:
        fig, axes = plt.subplots(2, 3, figsize=(15, 8.5), constrained_layout=True)
        qs = [("T", "electron transparency"), ("G_ratio", f"gain / gain(18/50), same V (r = {RPEN})"),
              ("TG_ratio", "signal (T × gain) / 18/50, same V"), ("ibf", "ion backflow"),
              ("t_rms", "transit-time rms start → pad [ns]"), ("sd_lnG", "rms of ln G over the cell")]
        for ax, (q, yl) in zip(axes.flat, qs):
            for g in gases:
                s = op[(op.gas == g) & (op.E == 625) & op.mesh.isin(SERIES18)].copy()
                s["o"] = [float(m.split("_")[1]) for m in s.mesh]
                s = s.sort_values("o")
                ax.plot(s.o, s[q], marker="o", ms=4, label=GASLAB[g])
            ax.axvline(50, color="k", lw=0.6)
            ax.axvline(60, color="#d73027", lw=0.6)
            ax.set_xlabel("mesh opening [µm] (18 µm wire)")
            ax.set_ylabel(yl)
        axes.flat[0].legend(fontsize=8)
        fig.suptitle("Mesh scan at 625 V/cm, mesh −450 V (black: 18/50 now, red: 18/60 candidate)")
        fig.savefig(d / "fig_summary_vs_opening.png", dpi=150)
        plt.close(fig)

    if fd is not None:
        f = fd[(fd.E == 625)].drop_duplicates(["mesh", "vm"]).sort_values(["vm", "mesh"])
        f.to_csv(d / "field_vs_mesh.csv", index=False)
        print(f[["mesh", "vm", "emax", "e999", "e99", "ez_pad_mean", "ez_pad_rms"]].to_string(index=False))


if __name__ == "__main__":
    main()
