#!/usr/bin/env python3
"""Step 5d -- genome-wide intergroup maps (and an optional pixel UMAP).

The map is the whole-genome contact-map grid (chromosome by chromosome, every
bin at its true position).  Each inter-chromosomal pixel is coloured by its
intergroup (rainbow over IG-1..IG-N, IG-1 = most genomically concentrated);
pixels with no intergroup -- dropped clusters, or bins with no signal in any
pseudobulk -- are white; intra-chromosomal blocks (outside a trans analysis)
are light grey.  The map is symmetric (both triangles drawn).

Outputs (prefix --out):
  <out>_all.png/.pdf         every intergroup on one map, with legend
  <out>_per_intergroup.png   one small map per intergroup
  <out>_umap.png             (with --umap) 2-D UMAP of the pixel SVD scores,
                             coloured by intergroup; display only, the
                             clustering never uses it
"""
import argparse

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import iglib

INTRA_GREY = 0.82


def base_image(genome):
    T = genome.total_bins
    img = np.ones((T, T, 3))
    for o, n in zip(genome.offs, genome.nbins):
        img[o:o + n, o:o + n] = INTRA_GREY
    return img


def decorate(ax, genome, labels=True, lw=0.4):
    T = genome.total_bins
    for b in list(genome.offs[1:]):
        ax.axhline(b - 0.5, color="black", lw=lw)
        ax.axvline(b - 0.5, color="black", lw=lw)
    ax.set_xlim(-0.5, T - 0.5); ax.set_ylim(T - 0.5, -0.5)
    if labels:
        mids = genome.offs + genome.nbins / 2
        ax.set_xticks(mids); ax.set_yticks(mids)
        ax.set_xticklabels(genome.chroms, rotation=90, fontsize=7)
        ax.set_yticklabels(genome.chroms, fontsize=7)
        ax.tick_params(length=0)
    else:
        ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color("black"); s.set_linewidth(lw * 2)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--intergroups", required=True, help="filter_renumber .npz")
    ap.add_argument("--svd", default=None, help="integrate .npz (for --umap)")
    ap.add_argument("--umap", action="store_true")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args(argv)

    g = np.load(a.intergroups, allow_pickle=False)
    genome = iglib.Genome.from_npz(g)
    ig, keep = g["intergroup"], g["keep_mask"]
    ids = sorted(int(x) for x in np.unique(ig) if x > 0)
    pal = iglib.ig_palette(len(ids))
    co = genome.pixel_coords()
    bA, bB = co["binA"][keep], co["binB"][keep]

    img = base_image(genome)
    for k, c in enumerate(ids):
        m = ig == c
        img[bA[m], bB[m]] = pal[k]
        img[bB[m], bA[m]] = pal[k]
    fig, ax = plt.subplots(figsize=(9, 8))
    ax.imshow(img, interpolation="nearest")
    decorate(ax, genome)
    ax.legend(handles=[Patch(color=pal[k], label=f"IG-{c} ({int((ig == c).sum()):,} px)")
                       for k, c in enumerate(ids)],
              loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              fontsize=8)
    ax.set_title(f"{len(ids)} intergroups ({genome.res / 1e6:g} Mb bins)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}_all.{ext}", dpi=250)
    plt.close(fig)

    ncol = min(4, max(len(ids), 1))
    nrow = int(np.ceil(len(ids) / ncol)) or 1
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.6 * nrow),
                             squeeze=False)
    axes = axes.ravel()
    for k, c in enumerate(ids):
        im = base_image(genome)
        m = ig == c
        im[bA[m], bB[m]] = pal[k]
        im[bB[m], bA[m]] = pal[k]
        axes[k].imshow(im, interpolation="nearest")
        decorate(axes[k], genome, labels=False, lw=0.25)
        axes[k].set_title(f"IG-{c}  n={int(m.sum()):,}", fontsize=9)
    for j in range(len(ids), len(axes)):
        axes[j].axis("off")
    fig.tight_layout()
    fig.savefig(f"{a.out}_per_intergroup.png", dpi=250)
    plt.close(fig)
    iglib.log(f"saved {a.out}_all.png and {a.out}_per_intergroup.png")

    if a.umap:
        if not a.svd:
            raise SystemExit("--umap needs --svd")
        import umap
        sc = np.load(a.svd, allow_pickle=False)["scores"]
        emb = umap.UMAP(n_neighbors=15, min_dist=0.1,
                        random_state=a.seed).fit_transform(sc)
        np.save(f"{a.out}_umap.npy", emb)
        fig, ax = plt.subplots(figsize=(7, 6))
        none = ig < 0
        ax.scatter(emb[none, 0], emb[none, 1], s=1, c="0.85", lw=0,
                   rasterized=True, label="no intergroup")
        for k, c in enumerate(ids):
            m = ig == c
            ax.scatter(emb[m, 0], emb[m, 1], s=1.5, color=pal[k], lw=0,
                       rasterized=True, label=f"IG-{c}")
        ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
        ax.legend(markerscale=6, frameon=False, fontsize=8,
                  loc="center left", bbox_to_anchor=(1.01, 0.5))
        ax.set_title("pixel UMAP (display only)")
        fig.tight_layout()
        fig.savefig(f"{a.out}_umap.png", dpi=200)
        plt.close(fig)
        iglib.log(f"saved {a.out}_umap.png")


if __name__ == "__main__":
    main()
