#!/usr/bin/env python3
"""
Exploded view of one P2 wedge chamber for the MPGD 2026 proceedings (figure 1).

The stack is laid out horizontally (beam side on the left) and the readout PCB
shows its 1280 pads coloured by readout connector (10 sections of 128 pads),
taken from the pad mapping of P2_basket_analysis.

    python scripts/model/plot_p2_paper_exploded.py [--out FILE] [--mapping CSV]

Geometry: scripts/model/p2_model.py (gerber frame, apex at the origin). The
pad mapping uses the same frame (pad centres span r = 121-589 mm, 1-59 deg).
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_p2_model as P          # noqa: E402  (also fixes the mplot3d path)
import p2_model as M               # noqa: E402
import matplotlib.pyplot as plt    # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402

REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MAPPING = os.path.join(REPO, "..", "P2_basket_analysis", "Detector_Mapping",
                       "P2_BASKET", "P2_BASKET_mapping.csv")

# layer name prefix -> explode group (front/beam side = small index)
GROUPS = {"FrontWindow": 0, "DriftCathode": 1, "GasFrame": 1, "DriftGas": 1,
          "Micromesh": 2, "AmpGas": 2, "BulkDynamask": 3, "PCB": 3,
          "GasFrameBack": 4, "BackGas": 4, "BackWindow": 5}
SKIP = {"FrontGas", "BackGas", "AmpGas", "DriftGas"}

LABEL_FS = 11
LABELS = [  # (text, group, row: +1 above / -1 below)
    ("front window\n(bulged Mylar)", 0, -1),
    ("drift cathode\n+ gas frame", 1, +1),
    ("micromesh\n(150 µm gap)", 2, -1),
    ("readout PCB (200 µm)\n10 × 128 pads", 3, +1),
    ("carbon back frame", 4, -1),
    ("back window\n(bulged Mylar)", 5, +1),
]


def group_of(name):
    for k in sorted(GROUPS, key=len, reverse=True):
        if name.startswith(k):
            return GROUPS[k]
    return None


def load_pads(path):
    rows = [r for r in csv.DictReader(open(path)) if r["pad_cx"]]
    polys, conn = [], []
    for r in rows:
        a = np.deg2rad(float(r["pad_angle"]))
        w, h = float(r["pad_w"]), float(r["pad_h"])
        loc = np.array([[-w/2, -h/2], [w/2, -h/2], [w/2, h/2], [-w/2, h/2]])
        rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        polys.append(loc @ rot.T + [float(r["pad_cx"]), float(r["pad_cy"])])
        conn.append(int(r["connector_number"]))
    return polys, np.array(conn)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(REPO, "docs", "figures",
                                                  "p2_exploded_paper.png"))
    ap.add_argument("--mapping", default=MAPPING)
    ap.add_argument("--elev", type=float, default=-38)
    ap.add_argument("--azim", type=float, default=60)
    ap.add_argument("--roll", type=float, default=-90)
    ap.add_argument("--explode", type=float, default=420.0)
    ap.add_argument("--zoom", type=float, default=1.15)
    args = ap.parse_args()

    zexag, explode = 4.0, args.explode
    Z = lambda z, g: z * zexag + g * explode
    layers, frames, windows, _ = M.build_stack()
    parts = [L for L in layers + frames + windows if group_of(L.name) is not None]

    fig = plt.figure(figsize=(12, 5.0))
    ax = fig.add_subplot(projection="3d", computed_zorder=False)
    # Draw from the back (group 5) to the front (group 0): the camera looks at
    # the beam-side faces, so the front pieces must be painted last.
    order = sorted(parts, key=lambda L: (-group_of(L.name), -L.z0))
    pads, conn = load_pads(args.mapping)
    colors = plt.cm.tab10.colors
    z_pads = Z(M.build_stack()[0][[L.name for L in layers].index("PCB_Cu_F")].z0, 3)
    for L in order:
        if L.name in SKIP or "Window_Gas" in L.name:
            continue
        g = group_of(L.name)
        alpha = 0.30 if "Window" in L.name else min(max(L.alpha, 0.5), 0.95)
        P.add_prism(ax, L.poly, Z(L.z0, g), Z(L.z0 + L.t, g), L.color, alpha,
                    hole=getattr(L, "hole", None), k=64, lw=0.12)
        if L.name == "PCB_Cu_F":  # pads on the beam-side face of the board
            faces = [np.column_stack([p, np.full(4, z_pads - 0.5)]) for p in pads]
            ax.add_collection3d(Poly3DCollection(
                faces, facecolor=[colors[c] for c in conn], edgecolor="white",
                linewidths=0.08))

    zlo, zhi = Z(-11, 0), Z(20, 5)
    ax.set_xlim(30, 660); ax.set_ylim(-20, 560); ax.set_zlim(zlo, zhi)
    ax.set_box_aspect((630, 580, zhi - zlo), zoom=args.zoom)
    ax.view_init(elev=args.elev, azim=args.azim, roll=args.roll)
    ax.set_axis_off()
    fig.subplots_adjust(left=0, right=1, top=1.0, bottom=0.0)
    for c in ax.collections:
        c.set_clip_on(False)
    fig.canvas.draw()

    # Leaders: each label sits straight above (or below) its own piece; the
    # rows alternate, so two neighbouring labels are never on the same row.
    info = []
    for text, g, row in LABELS:
        poly = max((L.poly for L in parts if group_of(L.name) == g),
                   key=P._poly_area)
        zc = np.mean([Z(L.z0 + L.t/2, g) for L in parts if group_of(L.name) == g])
        pts = np.array([P._fig_xy(fig, ax, x, y, zc)
                        for x, y in P.resample(poly, 160)])
        info.append(pts)
    allp = np.vstack(info)
    ytop, ybot = allp[:, 1].max(), allp[:, 1].min()
    for (text, g, row), pts in zip(LABELS, info):
        xc = np.median(pts[:, 0])
        # the silhouette point facing the label row, near the piece's middle
        side = pts[pts[:, 1] > np.median(pts[:, 1])] if row > 0 else \
            pts[pts[:, 1] < np.median(pts[:, 1])]
        tip = side[np.argmin(np.abs(side[:, 0] - xc) + 0.3 * np.abs(
            side[:, 1] - (ytop if row > 0 else ybot)))]
        ax.annotate(text, xy=tip, xycoords="figure fraction",
                    xytext=(xc, ytop + 0.06 if row > 0 else ybot - 0.06),
                    textcoords="figure fraction", ha="center",
                    va="bottom" if row > 0 else "top", fontsize=LABEL_FS,
                    arrowprops=dict(arrowstyle="-", lw=0.9, color="0.25",
                                    shrinkA=3, shrinkB=2))
    # No bbox_inches="tight": it would re-map the figure-fraction label
    # positions. Save the full canvas and crop the white margin instead.
    fig.savefig(args.out, dpi=250)
    from PIL import Image, ImageChops
    im = Image.open(args.out).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
    m = 20
    im.crop((max(box[0] - m, 0), max(box[1] - m, 0),
             min(box[2] + m, im.width), min(box[3] + m, im.height))).save(args.out)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
