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
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection  # noqa: E402
from matplotlib.path import Path  # noqa: E402
from matplotlib.patches import Rectangle, FancyBboxPatch  # noqa: E402

REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MAPPING = os.path.join(REPO, "..", "P2_basket_analysis", "Detector_Mapping",
                       "P2_BASKET", "P2_BASKET_mapping.csv")

# layer name prefix -> explode group (front/beam side = small index)
GROUPS = {"FrontWindow": 0, "DriftCathode": 1, "GasFrame": 1, "DriftGas": 1,
          "Micromesh": 2, "AmpGas": 2, "BulkDynamask": 3, "PCB": 3,
          "GasFrameBack": 4, "BackGas": 4, "BackWindow": 5}
SKIP = {"FrontGas", "BackGas", "AmpGas", "DriftGas"}

LABEL_FS = 11          # matplotlib size; rescaled in main() so that the text
                       # prints at --print-fs pt once the figure has its width
                       # in the paper (--print-width-pt)
TERMES = "/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyretermes-regular.otf"
LABELS = [  # (text, group, row: +1 above / -1 below)
    ("front window\n(bulged Mylar)", 0, -1),
    ("drift cathode\n+ gas frame", 1, +1),
    ("micromesh, woven and calendered\n18 µm wires, 68 µm pitch", 2, -1),
    ("readout PCB\n10 × 128 pads", 3, +1),
    ("carbon back frame", 4, -1),
    ("back window\n(bulged Mylar)", 5, +1),
]


SILVER = "#c8ccd1"   # aluminised Mylar (drift cathode)
STEEL = "#8a9199"    # stainless-steel mesh
COLOR = {"DriftCathode_Mylar": SILVER, "DriftCathode_Al": SILVER,
         "Micromesh": STEEL}
MESH = dict(wire=1e3 * M.MESH_WIRE, pitch=1e3 * (M.MESH_WIRE + M.MESH_OPEN))  # µm, measured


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


def mesh_grid(poly, step, z):
    """Grid lines (two directions) clipped to the mesh outline, at height z."""
    path = Path(np.asarray(poly))
    p = np.asarray(poly)
    segs = []
    for axis in (0, 1):
        lo, hi = p[:, axis].min(), p[:, axis].max()
        olo, ohi = p[:, 1 - axis].min(), p[:, 1 - axis].max()
        t = np.linspace(olo, ohi, 600)
        for c in np.arange(lo + step / 2, hi, step):
            pts = np.column_stack([np.full_like(t, c), t]) if axis == 0 else \
                np.column_stack([t, np.full_like(t, c)])
            inside = path.contains_points(pts)
            # split into continuous inside runs
            edges = np.flatnonzero(np.diff(np.r_[0, inside.astype(int), 0]))
            for a, b in zip(edges[::2], edges[1::2]):
                if b - a > 1:
                    segs.append([(*pts[a], z), (*pts[b - 1], z)])
    return segs


def draw_weave(ax, n=3):
    """Top view of a plain weave: each wire goes alternately over and under."""
    w, pch = MESH["wire"], MESH["pitch"]
    L = n * pch
    fc, ec = "#a7aeb6", "#30353a"
    for i in range(n):          # horizontal wires (drawn first = under)
        y = (i + 0.5) * pch
        ax.add_patch(Rectangle((0, y - w/2), L, w, fc=fc, ec=ec, lw=0.6))
    for j in range(n):          # vertical wires
        x = (j + 0.5) * pch
        ax.add_patch(Rectangle((x - w/2, 0), w, L, fc=fc, ec=ec, lw=0.6))
    for i in range(n):          # horizontal wire back on top at every other crossing
        for j in range(n):
            if (i + j) % 2 == 0:
                x, y = (j + 0.5) * pch, (i + 0.5) * pch
                ax.add_patch(Rectangle((x - w/2 - 0.8, y - w/2 + 0.6),
                                       w + 1.6, w - 1.2, fc=fc, ec="none",
                                       zorder=3))
                ax.plot([x - w/2 - 0.8, x + w/2 + 0.8], [y - w/2] * 2,
                        color=ec, lw=0.6, zorder=4)
                ax.plot([x - w/2 - 0.8, x + w/2 + 0.8], [y + w/2] * 2,
                        color=ec, lw=0.6, zorder=4)
    ax.set_xlim(0, L); ax.set_ylim(0, L); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("0.25"); sp.set_linewidth(0.9)


def main():
    global LABEL_FS
    args = parse_args()
    if os.path.exists(TERMES):  # Times-like, the font of the JINST text
        from matplotlib import font_manager
        font_manager.fontManager.addfont(TERMES)
        plt.rcParams["font.family"] = "TeX Gyre Termes"
    # Render, measure the cropped width, rescale the font, render again.
    for _ in range(3):
        wpx = render(args)
        printed_scale = args.print_width_pt / (wpx / DPI * 72.0)
        new = args.print_fs / printed_scale
        if abs(new - LABEL_FS) < 0.05:
            break
        LABEL_FS = new
    print(f"labels: {LABEL_FS:.2f} pt in the figure = "
          f"{LABEL_FS * printed_scale:.1f} pt in the paper")


DPI = 500  # ~420 dpi once printed at 0.95 textwidth


def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(REPO, "docs", "figures",
                                                  "p2_exploded_paper.png"))
    ap.add_argument("--mapping", default=MAPPING)
    ap.add_argument("--elev", type=float, default=-38)
    ap.add_argument("--azim", type=float, default=60)
    ap.add_argument("--roll", type=float, default=-90)
    ap.add_argument("--explode", type=float, default=420.0)
    ap.add_argument("--zoom", type=float, default=1.15)
    ap.add_argument("--print-width-pt", type=float, default=0.95 * 430.2,
                    help="width of the figure in the paper [pt] "
                         "(0.95 textwidth of the JINST class)")
    ap.add_argument("--print-fs", type=float, default=11.0,
                    help="label size in the paper [pt]")
    return ap.parse_args()


def render(args):

    zexag, explode = 4.0, args.explode
    Z = lambda z, g: z * zexag + g * explode
    layers, frames, windows, _ = M.build_stack()
    parts = [L for L in layers + frames + windows if group_of(L.name) is not None]

    fig = plt.figure(figsize=(12, 6.0))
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
        if L.name == "Micromesh":
            alpha = 0.75
        P.add_prism(ax, L.poly, Z(L.z0, g), Z(L.z0 + L.t, g),
                    COLOR.get(L.name, L.color), alpha,
                    hole=getattr(L, "hole", None), k=64, lw=0.12)
        if L.name == "Micromesh":  # symbolic weave: a coarse grid, not to scale
            ax.add_collection3d(Line3DCollection(
                mesh_grid(L.poly, 16.0, Z(L.z0, g) - 0.6), colors="#4a4f55",
                linewidths=0.35))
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
    fig.subplots_adjust(left=0, right=1, top=1.0, bottom=0.25)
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
        if g == 2:  # the mesh: a zoom on the weave, then its label
            figw, figh = fig.get_size_inches()
            iw = 0.07
            ih = iw * figw / figh
            top = ybot - 0.035
            iax = fig.add_axes([xc - iw / 2, top - ih, iw, ih])
            draw_weave(iax)
            ax.annotate("", xy=tip, xycoords="figure fraction",
                        xytext=(xc, top), textcoords="figure fraction",
                        arrowprops=dict(arrowstyle="-", lw=0.9, color="0.25",
                                        ls=(0, (3, 2)), shrinkA=0, shrinkB=2))
            fig.text(xc, top - ih - 0.015, text, ha="center", va="top",
                     fontsize=LABEL_FS)
            continue
        ax.annotate(text, xy=tip, xycoords="figure fraction",
                    xytext=(xc, ytop + 0.06 if row > 0 else ybot - 0.06),
                    textcoords="figure fraction", ha="center",
                    va="bottom" if row > 0 else "top", fontsize=LABEL_FS,
                    arrowprops=dict(arrowstyle="-", lw=0.9, color="0.25",
                                    shrinkA=3, shrinkB=2))
    # No bbox_inches="tight": it would re-map the figure-fraction label
    # positions. Save the full canvas and crop the white margin instead.
    fig.savefig(args.out, dpi=DPI)
    from PIL import Image, ImageChops
    im = Image.open(args.out).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
    m = 20
    box = (max(box[0] - m, 0), max(box[1] - m, 0),
           min(box[2] + m, im.width), min(box[3] + m, im.height))
    im.crop(box).save(args.out)
    plt.close(fig)
    print("wrote", args.out)
    return box[2] - box[0]


if __name__ == "__main__":
    main()
