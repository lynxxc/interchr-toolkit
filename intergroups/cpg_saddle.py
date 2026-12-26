#!/usr/bin/env python3
"""Step 5b -- CpG "saddle" per intergroup: do its pixels pair CpG-rich or CpG-poor bins?

1. Every analysis bin gets a CpG density, from a bedGraph (chrom start end
   value, any window size: values are averaged into analysis bins weighted by
   bp overlap) or computed directly from a FASTA (see cpg_density.py).
2. Bins with a value are ranked into --quantiles (20) equal-count quantiles
   (low = CpG-poor ~ B compartment, high = CpG-rich ~ A compartment).
3. For each intergroup, its pixels are counted in a (quantile of leg A) x
   (quantile of leg B) histogram, symmetrised (a pixel has no leg order).
4. Expected = outer(marginal, marginal), where the marginal is the quantile
   distribution of both legs of ALL clustered pixels.  The panel shows
   log2(observed fraction / expected fraction).
5. Corner summaries over the outer Q/5 quantiles: AA (high x high), BB
   (low x low), AB (mean of the two off-diagonal corners); 'call' is the
   largest of the three.  Cells with no pixels are painted with the most
   depleted colour (they are -inf, not 'average').

Outputs: <out>.tsv (per-intergroup corner values) and <out>.png/.pdf.
"""
import argparse
import os
import tempfile

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import iglib


def cpg_per_bin(bedgraph, genome):
    """Overlap-weighted mean of a bedGraph track in each analysis bin (NaN = none)."""
    t = pd.read_csv(bedgraph, sep="\t", header=None, comment="#",
                    usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "v"],
                    dtype={"chrom": str})
    t = t[~t.chrom.str.startswith(("track", "browser"))]
    names = iglib.match_names(t.chrom.unique(), genome)
    inv = {f: genome.cidx[g] for g, f in names.items()}
    t["ci"] = t.chrom.map(inv)
    t = t[t.ci.notna() & np.isfinite(t.v)]
    num = np.zeros(genome.total_bins); den = np.zeros(genome.total_bins)
    res = genome.res
    for ci, s, e, v in zip(t.ci.astype(int), t.start, t.end, t.v):
        b0, b1 = s // res, (e - 1) // res
        for b in range(b0, min(b1, genome.nbins[ci] - 1) + 1):
            ov = min(e, (b + 1) * res) - max(s, b * res)
            if ov > 0:
                num[genome.offs[ci] + b] += v * ov
                den[genome.offs[ci] + b] += ov
    out = np.full(genome.total_bins, np.nan)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--intergroups", required=True, help="filter_renumber .npz")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--cpg", help="CpG bedGraph (chrom start end value)")
    src.add_argument("--fasta", help="genome FASTA; CpG density is computed")
    ap.add_argument("--quantiles", type=int, default=20)
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args(argv)

    g = np.load(a.intergroups, allow_pickle=False)
    genome = iglib.Genome.from_npz(g)
    ig, keep = g["intergroup"], g["keep_mask"]
    if a.fasta:
        import cpg_density
        tmp = tempfile.NamedTemporaryFile(suffix=".bedGraph", delete=False).name
        cpg_density.main(["--fasta", a.fasta, "--window", str(genome.res),
                          "--out", tmp])
        cpg = cpg_per_bin(tmp, genome)
        os.unlink(tmp)
    else:
        cpg = cpg_per_bin(a.cpg, genome)
    pd.DataFrame({**genome.bin_table(), "cpg": cpg}).to_csv(
        f"{a.out}_bins.tsv", sep="\t", index=False, float_format="%.6g")

    Q = a.quantiles
    ok = np.isfinite(cpg)
    q = np.full(genome.total_bins, -1)
    r = pd.Series(cpg[ok]).rank(method="first").to_numpy()
    q[np.flatnonzero(ok)] = np.minimum((r / (len(r) + 1) * Q).astype(int), Q - 1)
    co = genome.pixel_coords()
    qA, qB = q[co["binA"][keep]], q[co["binB"][keep]]
    usable = (qA >= 0) & (qB >= 0)
    iglib.log(f"bins with CpG: {int(ok.sum())}/{genome.total_bins}; usable pixels "
              f"{int(usable.sum()):,}/{len(qA):,}")
    marg = np.bincount(np.concatenate([qA[usable], qB[usable]]), minlength=Q)
    marg = marg / marg.sum()
    exp = np.outer(marg, marg)
    exp = (exp + exp.T) / 2

    ids = sorted(int(x) for x in np.unique(ig) if x > 0)
    if not ids:
        raise SystemExit("no intergroups kept")
    pal = iglib.ig_palette(len(ids))
    ncol = int(np.ceil(np.sqrt(len(ids))))
    nrow = int(np.ceil(len(ids) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.1 * ncol, 3.1 * nrow),
                             squeeze=False)
    axes = axes.ravel()
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(cmap(0.0))
    rows = []
    e = max(1, Q // 5)
    for k, c in enumerate(ids):
        m = usable & (ig == c)
        H = np.zeros((Q, Q))
        np.add.at(H, (qA[m], qB[m]), 1.0)
        H = H + H.T
        with np.errstate(divide="ignore", invalid="ignore"):
            lr = np.log2((H / max(H.sum(), 1)) / exp)
        lr[~np.isfinite(lr)] = np.nan
        AA = np.nanmean(lr[-e:, -e:]); BB = np.nanmean(lr[:e, :e])
        AB = (np.nanmean(lr[-e:, :e]) + np.nanmean(lr[:e, -e:])) / 2
        vals = {"A-A": AA, "B-B": BB, "A-B": AB}
        call = max(vals, key=lambda x: -np.inf if np.isnan(vals[x]) else vals[x])
        rows.append(dict(intergroup=f"IG-{c}", n_pixels=int(m.sum()), AA_log2=AA,
                         BB_log2=BB, AB_log2=AB, call=call))
        lim = min(np.nanmax(np.abs(lr)) if np.isfinite(lr).any() else 1.0, 3.0)
        ax = axes[k]
        im = ax.imshow(lr, origin="lower", cmap=cmap, vmin=-lim, vmax=lim,
                       interpolation="nearest")
        ax.set_title(f"IG-{c}  n={int(m.sum()):,}\n{call} ({vals[call]:+.2f})",
                     fontsize=9, color=pal[k] * 0.8)
        ax.set_xticks([0, Q - 1]); ax.set_xticklabels(["low", "high"], fontsize=7)
        ax.set_yticks([0, Q - 1]); ax.set_yticklabels(["low", "high"], fontsize=7)
        ax.set_xlabel("CpG quantile", fontsize=7)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    for j in range(len(ids), len(axes)):
        axes[j].axis("off")
    fig.suptitle(f"CpG-quantile log2 observed/expected per intergroup ({Q} quantiles)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=200)
    plt.close(fig)
    df = pd.DataFrame(rows)
    df.to_csv(f"{a.out}.tsv", sep="\t", index=False, float_format="%.4f")
    iglib.log(df.to_string(index=False, float_format=lambda v: f"{v:+.3f}"))


if __name__ == "__main__":
    main()
