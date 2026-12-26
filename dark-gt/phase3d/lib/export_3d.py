#!/usr/bin/env python3
"""Phase-3D stage 4: export phased dark contacts with 3D coordinates and draw them on the structure.

Inputs: plain.3dg and phased_contacts.tsv from impute_tracks.py.
Outputs (prefix --out):
  OUT.contacts3d.tsv  qname class dark_src homolog bead_pos x y z   (phased contacts only)
  OUT.png             matplotlib 3D view: grey chromosome backbones + dark contacts coloured by class
  OUT.html            interactive Plotly view (self-contained page; loads plotly.js from its CDN when
                      opened, rotate/zoom/hover).  Skip with --no-html.
For publication renders use dip-c + PyMOL with the colour files from impute_tracks.py, e.g.
  dip-c vis -M -c <class>.colorfile plain.3dg > class.cif   (then colour by B-factor in PyMOL)
"""
import argparse
import json
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

COLORS = ["#2a6f97", "#c44e52", "#55a868", "#8172b3", "#dd8452", "#64b5cd", "#937860", "#da8bc3"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--structure", required=True, help="plain.3dg (from impute_tracks.py)")
    ap.add_argument("--phased", required=True, help="phased_contacts.tsv")
    ap.add_argument("-o", "--out", required=True, help="output prefix")
    ap.add_argument("--no-html", action="store_true")
    ap.add_argument("--title", default="phased dark contacts")
    a = ap.parse_args()
    chain = defaultdict(list)
    xyz = {}
    for ln in open(a.structure):
        h, p, x, y, z = ln.split()[:5]
        xyz[(h, int(p))] = (float(x), float(y), float(z))
        chain[h].append((int(p), float(x), float(y), float(z)))
    rows = []
    for ln in open(a.phased):
        f = ln.rstrip("\n").split("\t")
        if f[0] == "qname" or f[8] not in ("0", "1"):
            continue
        k = (f[9], int(f[10]))
        if k in xyz:
            rows.append((f[0], f[1], f[2], f[9], int(f[10])) + xyz[k])
    with open(f"{a.out}.contacts3d.tsv", "w") as o:
        o.write("qname\tclass\tdark_src\thomolog\tbead_pos\tx\ty\tz\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")
    classes = sorted({r[1] for r in rows})
    col = {c: COLORS[i % len(COLORS)] for i, c in enumerate(classes)}

    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(111, projection="3d")
    for h, pts in chain.items():
        pts.sort()
        ax.plot([p[1] for p in pts], [p[2] for p in pts], [p[3] for p in pts], color="0.75", lw=0.6, zorder=1)
    for c in classes:
        sub = [r for r in rows if r[1] == c]
        ax.scatter([r[5] for r in sub], [r[6] for r in sub], [r[7] for r in sub], s=18, color=col[c],
                   edgecolor="black", linewidth=0.3, label=f"{c} (n={len(sub)})", depthshade=False, zorder=3)
    ax.set_axis_off()
    if classes:
        ax.legend(loc="upper left", fontsize=8, frameon=False)
    ax.set_title(a.title, fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{a.out}.png", dpi=150)

    if not a.no_html:
        traces = []
        for h, pts in sorted(chain.items()):
            traces.append(dict(type="scatter3d", mode="lines", name=h, showlegend=False, hoverinfo="name",
                               x=[p[1] for p in pts], y=[p[2] for p in pts], z=[p[3] for p in pts],
                               line=dict(color="rgb(190,190,190)", width=2)))
        for c in classes:
            sub = [r for r in rows if r[1] == c]
            traces.append(dict(type="scatter3d", mode="markers", name=f"{c} (n={len(sub)})",
                               x=[r[5] for r in sub], y=[r[6] for r in sub], z=[r[7] for r in sub],
                               text=[f"{r[1]} from {r[2]} -> {r[3]}:{r[4]}" for r in sub], hoverinfo="text",
                               marker=dict(size=4, color=col[c], line=dict(color="black", width=0.5))))
        layout = dict(title=a.title, scene=dict(xaxis=dict(visible=False), yaxis=dict(visible=False),
                                                zaxis=dict(visible=False)), margin=dict(l=0, r=0, t=40, b=0))
        html = ("<!DOCTYPE html><html><head><meta charset='utf-8'><title>%s</title>"
                "<script src='https://cdn.plot.ly/plotly-2.35.2.min.js'></script></head>"
                "<body><div id='p' style='width:100%%;height:95vh'></div><script>"
                "Plotly.newPlot('p', %s, %s);</script></body></html>"
                % (a.title, json.dumps(traces, allow_nan=False), json.dumps(layout, allow_nan=False)))
        with open(f"{a.out}.html", "w") as o:
            o.write(html)
    print(f"[export_3d] {len(rows)} phased dark contacts -> {a.out}.contacts3d.tsv/.png"
          + ("" if a.no_html else "/.html"))


if __name__ == "__main__":
    main()
