#!/usr/bin/env python3
"""Plot genome-wide dark-gen tracks (one panel per track) from Dark-GT bedGraphs.

Each track is re-binned to --display-bin, optionally CPM-normalised, and drawn along the concatenated
genome (chromosome boundaries as thin black lines). Anchor-class intervals from the class BED are
shaded in grey so you can see where the dark repeats themselves sit.

Usage
  plot_tracks.py --chrom-sizes ref.fa.fai --class-bed classes.bed --classes classes.tsv \
      --track "alpha HOR=out/sample.alphaHOR_active.bedGraph" --track "HSat2=out/sample.HSat2.bedGraph" \
      --display-bin 1000000 --cpm -o tracks.png
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from classtable import ClassTable, parse_chroms, read_chrom_sizes, xopen  # noqa: E402

COLORS = ["#2a6f97", "#c44e52", "#55a868", "#8172b3", "#dd8452", "#64b5cd", "#937860", "#da8bc3"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chrom-sizes", required=True, help=".fai or chrom.sizes")
    ap.add_argument("--chroms", default=None, help="chromosomes to show (comma list or file); default all in sizes")
    ap.add_argument("--track", action="append", required=True, help="LABEL=path.bedGraph (repeatable)")
    ap.add_argument("--class-bed", default=None, help="class BED (anchor intervals shaded)")
    ap.add_argument("--classes", default=None, help="class table (to know which labels are anchors)")
    ap.add_argument("--display-bin", type=int, default=1_000_000)
    ap.add_argument("--cpm", action="store_true", help="normalise each track to counts per million")
    ap.add_argument("--title", default="")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()

    sizes = read_chrom_sizes(a.chrom_sizes)
    chroms = parse_chroms(a.chroms) or list(sizes)
    off, x = {}, 0
    for c in chroms:
        off[c] = x
        x += sizes[c]
    G = x
    nb = G // a.display_bin + 1

    shade = []
    if a.class_bed and a.classes:
        anchors = set(ClassTable(a.classes).anchors)
        with xopen(a.class_bed) as fh:
            for ln in fh:
                f = ln.split()
                if len(f) >= 4 and f[3] in anchors and f[0] in off:
                    shade.append((off[f[0]] + int(f[1]), off[f[0]] + int(f[2])))

    fig, axes = plt.subplots(len(a.track), 1, figsize=(12, 1.6 * len(a.track) + 0.6), sharex=True, squeeze=False)
    for k, spec in enumerate(a.track):
        lab, path = spec.split("=", 1)
        v = np.zeros(nb)
        with xopen(path) as fh:
            for ln in fh:
                f = ln.split()
                if len(f) < 4 or f[0] not in off or ln.startswith(("#", "track")):
                    continue
                mid = off[f[0]] + (int(f[1]) + int(f[2])) // 2
                v[mid // a.display_bin] += float(f[3])
        if a.cpm and v.sum() > 0:
            v = v / v.sum() * 1e6
        ax = axes[k, 0]
        for s, e in shade:
            ax.axvspan(s / 1e6, e / 1e6, color="0.88", lw=0, zorder=0)
        xs = (np.arange(nb) + 0.5) * a.display_bin / 1e6
        ax.fill_between(xs, v, step="mid", color=COLORS[k % len(COLORS)], lw=0, zorder=2)
        for c in chroms:
            ax.axvline(off[c] / 1e6, color="black", lw=0.6, zorder=3)
        ax.axvline(G / 1e6, color="black", lw=0.6, zorder=3)
        ymax = v.max() if v.max() > 0 else 1
        ax.set_ylim(0, ymax * 1.1)
        ax.set_xlim(0, G / 1e6)
        ax.set_ylabel(("CPM" if a.cpm else "contacts") + f"\n{lab}", fontsize=8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=7, colors="black")
    ax = axes[-1, 0]
    ax.set_xticks([(off[c] + sizes[c] / 2) / 1e6 for c in chroms])
    ax.set_xticklabels([c.replace("chr", "") for c in chroms], fontsize=7)
    ax.set_xlabel(f"genomic position of the unique (genomic) leg  [{a.display_bin / 1e6:g} Mb bins; "
                  "grey = dark repeat arrays]", fontsize=8)
    if a.title:
        axes[0, 0].set_title(a.title, fontsize=10)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
