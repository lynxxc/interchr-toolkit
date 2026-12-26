#!/usr/bin/env python3
"""Step 5a -- intergroup x pseudobulk enrichment matrix and clustered heatmap.

For each intergroup c and pseudobulk s:

    m_c[s] = mean over the intergroup's pixels of the per-pixel z-score Z[s, p]

Z is z-scored per pixel across pseudobulks, so the values are in SD units and
0 means "average for these pixels"; positive = these contacts are relatively
strong in this pseudobulk.  It is computed from the SVD without rebuilding Z:
    m_c = (US) @ ( mean_p scores[p] * sqrt(n-1) / S )
which is exact when all n-1 components are kept and the rank-k approximation
otherwise.

Outputs:
  <out>.tsv   rows IG-1..IG-N, columns pseudobulk ids
  <out>.png / .pdf  seaborn clustermap (correlation distance, average linkage)
              with optional colour strips from manifest annotation columns
"""
import argparse

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

import iglib


def load_matrix(svd_path, ig_path):
    d = np.load(svd_path, allow_pickle=False)
    g = np.load(ig_path, allow_pickle=False)
    ig = g["intergroup"]
    ids = sorted(int(x) for x in np.unique(ig) if x > 0)
    M = iglib.celltype_profiles(d["scores"], d["singular_values"], d["US"], ig, ids)
    return pd.DataFrame(M, index=[f"IG-{i}" for i in ids],
                        columns=[str(x) for x in d["ids"]])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--svd", required=True)
    ap.add_argument("--intergroups", required=True, help="filter_renumber .npz")
    ap.add_argument("--manifest", default=None,
                    help="manifest TSV, for column annotation strips")
    ap.add_argument("--annot-cols", default="",
                    help="comma-separated manifest columns to show as strips")
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args(argv)

    M = load_matrix(a.svd, a.intergroups)
    if M.empty:
        raise SystemExit("no intergroups kept -- nothing to plot")
    M.to_csv(f"{a.out}.tsv", sep="\t", float_format="%.4f")
    iglib.log(f"{M.shape[0]} intergroups x {M.shape[1]} pseudobulks -> {a.out}.tsv")

    col_colors, legends = None, {}
    cols = [c for c in a.annot_cols.split(",") if c]
    if a.manifest and cols:
        man = iglib.read_manifest(a.manifest).set_index("pseudobulk_id")
        strips = {}
        for k, col in enumerate(cols):
            if col not in man.columns:
                raise SystemExit(f"annotation column '{col}' not in manifest")
            vals = man.reindex(M.columns)[col].fillna("NA")
            cats = sorted(vals.unique())
            pal = sns.color_palette("tab10" if k == 0 else "Set2", len(cats))
            lut = dict(zip(cats, pal))
            strips[col] = vals.map(lut)
            legends[col] = lut
        col_colors = pd.DataFrame(strips)

    pal = iglib.ig_palette(M.shape[0])
    row_colors = pd.Series([tuple(c) for c in pal], index=M.index, name="intergroup")
    lim = float(np.nanpercentile(np.abs(M.values), 99)) or 1.0
    cg = sns.clustermap(
        M, cmap="RdBu_r", center=0, vmin=-lim, vmax=lim,
        metric="correlation", method="average",
        row_cluster=M.shape[0] > 2, col_cluster=M.shape[1] > 2,
        row_colors=row_colors, col_colors=col_colors,
        xticklabels=M.shape[1] <= 80, yticklabels=True,
        figsize=(min(24, 5 + 0.18 * M.shape[1]), 3 + 0.4 * M.shape[0]),
        cbar_kws=dict(label="mean z (SD across pseudobulks)"),
        dendrogram_ratio=(0.1, 0.15))
    cg.ax_heatmap.set_xlabel(f"pseudobulk (n={M.shape[1]})")
    handles = []
    for col, lut in legends.items():
        handles.append(plt.Line2D([], [], ls="", label=col))
        for k, v in lut.items():
            handles.append(plt.Line2D([], [], marker="s", ls="", color=v,
                                      markersize=7, label=str(k)))
    if handles:
        cg.fig.legend(handles=handles, loc="center left",
                      bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=8)
    for ext in ("png", "pdf"):
        cg.savefig(f"{a.out}.{ext}", dpi=200, bbox_inches="tight")
    plt.close("all")
    for ig in M.index:
        top = M.loc[ig].sort_values(ascending=False).head(3)
        iglib.log(f"  {ig:>6s}  top: " +
                  ", ".join(f"{k} ({v:+.2f})" for k, v in top.items()))


if __name__ == "__main__":
    main()
