#!/usr/bin/env python3
"""Plot a dark-dark chromosome x chromosome heatmap, raw and normalised by repeat lengths.

A dark-dark contact needs BOTH ends inside the repeat, so its expected count scales with the product
of the two repeat-array lengths. The normalised panel divides each cell by L_A * L_B (Mb^2), where
L_X = total length of the selected anchor class(es) on chromosome X in the class BED, giving an
array-size-independent interaction propensity. Diagonal (same chromosome) cells are left empty.

Usage
  plot_darkdark.py --matrix out/sample.o95.darkdark.tsv --class-bed classes.bed \
      [--class alphaHOR_active] -o darkdark.png
--class restricts to contacts where both legs are that class (default: all classes pooled, lengths of
all classes that occur in the matrix).
"""
import argparse
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from classtable import chrom_sort_key, parse_chroms, xopen  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matrix", required=True, help="NAME.<level>.darkdark.tsv")
    ap.add_argument("--class-bed", required=True)
    ap.add_argument("--class", dest="cls", default=None, help="restrict to class_a == class_b == CLASS")
    ap.add_argument("--chroms", default=None, help="chromosome order (comma list or file)")
    ap.add_argument("--title", default="")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()

    M = defaultdict(float)
    used = set()
    for ln in open(a.matrix):
        if ln.startswith("#"):
            continue
        ca, cb, x, y, n = ln.rstrip("\n").split("\t")
        if a.cls and not (ca == a.cls and cb == a.cls):
            continue
        used |= {ca, cb}
        if x == y:
            continue
        M[(x, y)] += float(n)
        M[(y, x)] += float(n)
    L = defaultdict(float)
    with xopen(a.class_bed) as fh:
        for ln in fh:
            f = ln.split()
            if len(f) >= 4 and f[3] in used:
                L[f[0]] += (int(f[2]) - int(f[1])) / 1e6
    order = parse_chroms(a.chroms)
    chroms = sorted({k[0] for k in M} | ({c for c in L} if not order else set()), key=chrom_sort_key(order))
    if order:
        chroms = [c for c in order if c in {k[0] for k in M} or L.get(c, 0) > 0]
    n = len(chroms)
    R = np.full((n, n), np.nan)
    N = np.full((n, n), np.nan)
    for i, ci in enumerate(chroms):
        for j, cj in enumerate(chroms):
            if i == j:
                continue
            v = M.get((ci, cj), 0.0)
            R[i, j] = v
            if L.get(ci, 0) > 0 and L.get(cj, 0) > 0:
                N[i, j] = v / (L[ci] * L[cj])
    fig, axes = plt.subplots(1, 2, figsize=(4.2 * 2 + 1.5, 4.2))
    for ax, D, lab in ((axes[0], R, "dark-dark contacts"), (axes[1], N, "contacts per Mb$^2$ (L$_A$·L$_B$)")):
        cmap = plt.get_cmap("Blues").copy()
        cmap.set_bad("white")
        im = ax.imshow(D, cmap=cmap, vmin=0, interpolation="nearest")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(lab, fontsize=8)
        ax.set_xticks(range(n))
        ax.set_xticklabels([c.replace("chr", "") for c in chroms], fontsize=7, rotation=90)
        ax.set_yticks(range(n))
        ax.set_yticklabels([c.replace("chr", "") for c in chroms], fontsize=7)
        for s in ax.spines.values():
            s.set_color("black")
    axes[0].set_title("raw", fontsize=9)
    axes[1].set_title("normalised by repeat lengths", fontsize=9)
    if a.title:
        fig.suptitle(a.title, fontsize=10)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
