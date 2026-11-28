#!/usr/bin/env python3
"""Build the cern-site page for the mesh-scan photon-background cross-check.

Reads the outputs of mesh_scan_p2spec.py (web_data.json, fold_p2spec.csv) and the first
scan's fold (docs/results/mesh_scan/xray/fold_p2sim_mesh.csv), fills the numbers into the
HTML template and embeds the chart data.

  python3 scripts/analysis/mesh_scan_p2spec_web.py --res docs/results/mesh_scan/p2spec \
      --template <template.html> --out ../cern-site/notes/<page>.html
"""
import argparse
import csv
import json
import os


def r4(x):
    return float(f"{x:.4g}")


def lowline(layers):
    """Sentence on the 10-15 keV line of MM0 (most of its hits)."""
    l0 = layers[0]
    i = max(range(len(l0["E_keV"])), key=lambda j: l0["flux"][j] if l0["E_keV"][j] < 40 else 0)
    e = l0["E_keV"][i]
    h = l0["hits"]["18/50"]
    tot = sum(h["P1"])
    hit, gas = h["P1"][i], h["P_gas"][i]
    f1 = layers[1]["flux"][i]
    return (f"MM0 has a sharp line at {e - 2.5:g}–{e + 2.5:g} keV: {l0['flux'][i]:,.0f} MHz of photons, which "
            f"give {hit:.0f} of its {tot:.0f} MHz of hits ({100 * gas / hit:.0f} % of them photons converting in the gas, "
            f"which do not care about the mesh). MM1 and MM2 see only about {f1:.0f} MHz in that bin, which is most of the reason MM0 has "
            f"about twice their hit rate.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", required=True)
    ap.add_argument("--xray", default="docs/results/mesh_scan/xray")
    ap.add_argument("--template", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    web = json.load(open(os.path.join(a.res, "web_data.json")))
    rows = list(csv.DictReader(open(os.path.join(a.res, "fold_p2spec.csv"))))
    old = list(csv.DictReader(open(os.path.join(a.xray, "fold_p2sim_mesh.csv"))))

    def row(layer, variant, mesh):
        return next(r for r in rows if r["layer"] == layer and r["variant"] == variant and r["mesh"] == mesh)

    def oldrow(mesh):
        return next(r for r in old if r["layer"] == "MM0" and r["gas"] == "ArIso" and r["mesh"] == mesh)

    def rat(r, q="P1"):
        return f"{float(r[q + '_ratio']):.3f} ± {float(r[q + '_ratio_err']):.3f}"

    D = dict(layers=[])
    for lay in web["layers"]:
        Ls = lay["layer"]
        E = lay["E_keV"]
        keep = [i for i, e in enumerate(E) if e <= 1000]
        out = dict(layer=Ls, E=[E[i] for i in keep], flux=[r4(lay["flux"][i]) for i in keep],
                   inc=lay["inc_centres"][::-1], inc_hist=[r4(v) for v in lay["inc_hist"][::-1]],
                   folded=lay["folded"], hits={}, ratio={}, bands=lay["bands"],
                   band_rates=lay["band_rates"])
        for m, h in lay["hits"].items():
            r = row(Ls, "nominal", m)
            out["ratio"][m] = [float(r.get("P1_ratio") or 1), float(r.get("P1_ratio_err") or 0)]
        D["layers"].append(out)

    m0 = {m: row("MM0", "nominal", m) for m in ("18/50", "18/60", "no steel")}
    f = lambda r, q: float(r[q + "_MHz"])
    sub = {
        "MM0_5050": f"{f(m0['18/50'], 'P1'):.1f}", "MM0_5050e": f"{float(m0['18/50']['P1_err']):.1f} MHz",
        "MM0_5060": f"{f(m0['18/60'], 'P1'):.1f}", "MM0_5060e": f"{float(m0['18/60']['P1_err']):.1f} MHz",
        "R0": rat(m0["18/60"]), "R1": rat(row("MM1", "nominal", "18/60")),
        "R2": rat(row("MM2", "nominal", "18/60")),
        "RNS0": f"{float(m0['no steel']['P1_ratio']):.3f}",
        "RNS1": f"{float(row('MM1', 'nominal', 'no steel')['P1_ratio']):.3f}",
        "RNS2": f"{float(row('MM2', 'nominal', 'no steel')['P1_ratio']):.3f}",
        "RNSpct": f"{100 * (float(m0['no steel']['P1_ratio']) - 1):+.1f} %".replace("-", "−"),
        "dSteel": f"{f(m0['18/60'], 'P_mesh steel') - f(m0['18/50'], 'P_mesh steel'):+.1f}".replace("-", "−"),
        "dCu": f"{f(m0['18/60'], 'P_pad copper') - f(m0['18/50'], 'P_pad copper'):+.1f}".replace("-", "−"),
        "R0_10": rat(m0["18/60"], "P10"), "R0_30": rat(m0["18/60"], "P30"),
        "R0_norm": f"{float(row('MM0', 'normal incidence only', '18/60')['P1_ratio']):.3f}",
        "R0_inv": f"{float(row('MM0', 'angle linear in 1/cos', '18/60')['P1_ratio']):.3f}",
        "R0_old": f"{float(oldrow('18/60 wires')['ratio_ge1']):.3f} ± {float(oldrow('18/60 wires')['ratio_err_ge1']):.3f}",
        "R0_slab": f"{float(oldrow('18/60')['ratio_ge1']):.3f} ± {float(oldrow('18/60')['ratio_err_ge1']):.3f}",
        "RNSpct1": f"{100 * (float(row('MM1', 'nominal', 'no steel')['P1_ratio']) - 1):+.1f} %".replace("-", "−"),
        "lowline": lowline(web["layers"]),
        "norm5050": f"{f(row('MM0', 'normal incidence only', '18/50'), 'P1'):.1f}",
        "angpct": f"{100 * (f(m0['18/50'], 'P1') / f(row('MM0', 'normal incidence only', '18/50'), 'P1') - 1):.0f}",
        "behind0": f"{100 * web['layers'][0]['from_behind'] / web['layers'][0]['flux_total']:.1f}",
    }
    html = open(a.template).read()
    for k, v in sub.items():
        html = html.replace("{{" + k + "}}", v)
    assert "{{" not in html, [s[:30] for s in html.split("{{")[1:]]
    html = html.replace("/*DATA*/null", json.dumps(D, separators=(",", ":")))
    open(a.out, "w").write(html)
    print(json.dumps(sub, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
