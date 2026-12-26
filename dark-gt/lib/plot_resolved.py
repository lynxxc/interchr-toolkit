#!/usr/bin/env python3
"""Plot a chromosome-resolved dark-gen table as a heatmap: rows = dark (repeat) chromosome of origin,
columns = genomic bins of the unique leg along the concatenated genome.

Usage
  plot_resolved.py --resolved out/sample.o95.alphaHOR_active.resolved.tsv --chrom-sizes ref.fa.fai \
      --display-bin 1000000 [--cpm] -o resolved.png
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
from classtable import chrom_sort_key, parse_chroms, read_chrom_sizes  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--resolved", required=True)
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--chroms", default=None)
    ap.add_argument("--display-bin", type=int, default=1_000_000)
    ap.add_argument("--cpm", action="store_true", help="normalise each row (dark chromosome) to CPM")
    ap.add_argument("--title", default="")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    sizes = read_chrom_sizes(a.chrom_sizes)
    chroms = parse_chroms(a.chroms) or list(sizes)
    off, x = {}, 0
    for c in chroms:
        off[c] = x
        x += sizes[c]
    nb = x // a.display_bin + 1
    rows = defaultdict(lambda: np.zeros(nb))
    for ln in open(a.resolved):
        if ln.startswith("#"):
            continue
        dc, gc, b, n = ln.rstrip("\n").split("\t")
        if gc in off:
            rows[dc][(off[gc] + int(b)) // a.display_bin] += float(n)
    dks = sorted(rows, key=chrom_sort_key(chroms))
    if not dks:
        sys.exit("empty resolved table")
    D = np.vstack([rows[d] for d in dks])
    if a.cpm:
        D = D / np.maximum(D.sum(1, keepdims=True), 1) * 1e6
    fig, ax = plt.subplots(figsize=(12, 0.45 * len(dks) + 1.4))
    im = ax.imshow(D, aspect="auto", cmap="Blues", interpolation="nearest",
                   extent=(0, nb * a.display_bin / 1e6, len(dks), 0), vmin=0)
    for c in chroms:
        ax.axvline(off[c] / 1e6, color="black", lw=0.6)
    ax.set_yticks(np.arange(len(dks)) + 0.5)
    ax.set_yticklabels(dks, fontsize=7)
    ax.set_xticks([(off[c] + sizes[c] / 2) / 1e6 for c in chroms])
    ax.set_xticklabels([c.replace("chr", "") for c in chroms], fontsize=7)
    ax.set_ylabel("dark leg: chromosome of origin", fontsize=8)
    ax.set_xlabel("genomic leg position", fontsize=8)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.set_label("CPM" if a.cpm else "contacts", fontsize=8)
    if a.title:
        ax.set_title(a.title, fontsize=10)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
