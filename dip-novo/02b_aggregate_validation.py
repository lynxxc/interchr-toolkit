#!/usr/bin/env python3
"""Dip-Novo step 2b: find phasing switch errors from single-cell contacts.

Inputs are the per-cell tables written by 02a_validate_cells.sh (`inter/` and
`cis/`). Two independent single-cell signals are computed per chromosome:

INTER - block self-consistency (trans contacts).
    In one cell, homolog "a" of chr1 sits next to some chromosomes and
    homolog "b" next to others. So for every (cell, other chromosome k) the
    haplotype skew (h0 - h1)/(h0 + h1) of the contacts made by block j of
    chr1 with chr k is CORRELATED across all correctly phased blocks of chr1.
    For each pair of blocks we take the Pearson correlation of the skew over
    all (cell, k) rows observed in both blocks (>= --min-ovl rows), and for
    each block the median correlation with all other blocks. A block whose
    median is NEGATIVE behaves like the other homolog -> switched block.

INTRA - same-homolog fraction across boundaries (cis contacts, both legs
    phased). Contacts between two loci of one chromosome are almost always
    on the same homolog. For every bin boundary we take all cis contacts that
    straddle it and compute the fraction joining the same haplotype label.
    A switch makes the labels disagree, so the fraction DIPS below --dip
    (default 0.6; >= --min-strad straddling contacts required).

Outputs (<prefix> = --out-prefix):
  candidate_switches.tsv   boundaries with an intra dip and/or an inter sign
                           flip between neighbouring blocks (and optional flips
                           relative to other phasings given with --compare)
  blocks.tsv               per block: inter consistency, same-homolog fraction
                           of the block vs the rest of its chromosome, and the
                           suggested orientation
  suggested_flips.bed      blocks to flip: the chromosome is cut at the intra
                           dips (adjacent dips merged, switch at the lowest
                           fraction), segments alternate orientation and the
                           minority segments are listed. Bin resolution only:
                           refine with compare_phasings.py --refine-bed or a
                           finer --bin rescan before flipping.
  switch_diagnostics.png   per chromosome: bars = inter consistency (red < 0),
                           line = intra same-homolog fraction at boundaries,
                           shading = suggested flips, strips = method flips

Usage:
  02b_aggregate_validation.py --dir OUT/validate_A --bin 2000000 --out-prefix OUT/validate_A/report
        [--snps A.snps.txt.gz --compare B=B.snps.txt.gz]
"""
import argparse
import glob
import os
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import phaselib as pl  # noqa: E402


def natkey(c):
    m = re.match(r"^(chr)?(\d+)$", c)
    return (0, int(m.group(2)), "") if m else (1, 0, c)


def read_tables(pattern, names):
    fs = [f for f in glob.glob(pattern) if os.path.getsize(f)]
    if not fs:
        return pd.DataFrame(columns=names)
    return pd.concat([pd.read_csv(f, sep="\t", header=None, names=names, dtype={names[0]: str})
                      for f in fs], ignore_index=True)


def inter_consistency(inter, chroms, min_ovl):
    inter = inter[inter["c"].isin(chroms) & inter["k"].isin(chroms)].copy()
    inter["tot"] = inter["h0"] + inter["h1"]
    inter = inter[inter["tot"] >= 1]
    inter["skew"] = (inter["h0"] - inter["h1"]) / inter["tot"]
    out = {}
    for c in chroms:
        s = inter[inter["c"] == c]
        if s.empty:
            continue
        s = s.assign(ck=s["cell"].astype(str) + "|" + s["k"])
        piv = s.pivot_table(index="ck", columns="j", values="skew")
        if piv.shape[1] < 2:
            continue
        cor = piv.corr(min_periods=min_ovl)
        d = {}
        for j in cor.columns:
            v = cor[j].drop(index=j)
            d[int(j)] = float(np.nanmedian(v)) if v.notna().any() else np.nan
        out[c] = d
    return out


def cis_matrices(cis, chroms):
    """-> {chrom: (same[nb,nb], cross[nb,nb])} symmetric block-pair counts (diag = within-bin)."""
    out = {}
    for c in chroms:
        s = cis[cis["c"] == c]
        if s.empty:
            continue
        nb = int(max(s["b1"].max(), s["b2"].max())) + 1
        same = np.zeros((nb, nb))
        cross = np.zeros((nb, nb))
        sm = (s["h1"] == s["h2"]).to_numpy()
        for arr, msk in ((same, sm), (cross, ~sm)):
            t = s[msk]
            np.add.at(arr, (t["b1"].to_numpy(), t["b2"].to_numpy()), t["n"].to_numpy())
        same = same + np.triu(same, 1).T
        cross = cross + np.triu(cross, 1).T
        out[c] = (same, cross)
    return out


def boundary_same_frac(same, cross):
    """Fraction of same-homolog contacts among those straddling each boundary m (between bin m and m+1)."""
    nb = same.shape[0]
    res = []
    for m in range(nb - 1):
        s = same[:m + 1, m + 1:].sum()
        x = cross[:m + 1, m + 1:].sum()
        res.append(((s / (s + x)) if s + x else np.nan, int(s + x)))
    return res


def orientation_from_dips(sf, nb, dip, min_strad):
    """Segment the chromosome at switch boundaries and flip the minority segments.

    Consecutive dip boundaries (one switch inside a bin often lowers two
    neighbouring boundaries) are merged and the switch is placed at the lowest
    same-homolog fraction. Segments between switches alternate orientation; the
    parity class covering fewer bins is reported as 'to flip' (-1)."""
    dips = [m for m, (f, n) in enumerate(sf) if not np.isnan(f) and f < dip and n >= min_strad]
    switches, run = [], []
    for m in dips:
        if run and m != run[-1] + 1:
            switches.append(min(run, key=lambda x: sf[x][0]))
            run = []
        run.append(m)
    if run:
        switches.append(min(run, key=lambda x: sf[x][0]))
    s = np.ones(nb)
    for m in switches:          # switch between bin m and m+1 -> everything right of it toggles
        s[m + 1:] *= -1
    if (s < 0).sum() > (s > 0).sum():
        s = -s
    return s


def method_flips(snps, others, B, chroms):
    out = {}
    if not snps or not others:
        return out
    A = pl.load_snps(snps)
    for lab, path in others:
        sh = pl.shared_orientation(A, pl.load_snps(path))
        fs = {}
        for c in chroms:
            if c not in sh:
                continue
            pos, agr = sh[c]
            cons = pl.chrom_consensus(agr)
            b = pos // B
            fs[c] = set()
            for j in np.unique(b):
                m = b == j
                nd = int((agr[m] != cons).sum())
                if nd > m.sum() - nd and m.sum() >= 20:
                    fs[c].add(int(j))
        out[lab] = fs
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True, help="validate_<label> directory from 02a (contains inter/ and cis/)")
    ap.add_argument("--bin", type=int, default=2_000_000, help="bin size used in 02a [2000000]")
    ap.add_argument("--out-prefix", help="output prefix [<dir>/report]")
    ap.add_argument("--min-ovl", type=int, default=30, help="INTER: min shared (cell, other chrom) rows per block pair [30]")
    ap.add_argument("--min-strad", type=int, default=40, help="INTRA: min straddling both-phased contacts per boundary [40]")
    ap.add_argument("--dip", type=float, default=0.6, help="INTRA: same-homolog fraction below this = dip [0.6]")
    ap.add_argument("--snps", help="the phasing that was validated (needed for --compare)")
    ap.add_argument("--compare", action="append", default=[], metavar="LABEL=SNPS",
                    help="other phasing(s) to mark bins flipped relative to --snps (repeatable)")
    ap.add_argument("--chroms", help="comma-separated chromosomes [all seen except chrY/chrM]")
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args()
    B = a.bin
    pre = a.out_prefix or os.path.join(a.dir, "report")

    inter = read_tables(os.path.join(a.dir, "inter", "*.tsv"), ["cell", "c", "j", "k", "h0", "h1"])
    cis = read_tables(os.path.join(a.dir, "cis", "*.tsv"), ["cell", "c", "b1", "h1", "b2", "h2", "n"])
    if a.chroms:
        chroms = a.chroms.split(",")
    else:
        seen = set(cis["c"]) | set(inter["c"])
        chroms = sorted((c for c in seen if not re.match(r"^(chr)?(Y|M|MT)$", c)), key=natkey)
    ncell = len(set(cis["cell"]) | set(inter["cell"]))
    print(f"[aggregate] {ncell} cells, {len(chroms)} chromosomes, bin {B} bp; "
          f"{int(cis['n'].sum()) if len(cis) else 0} both-phased cis contacts")

    cons = inter_consistency(inter, chroms, a.min_ovl)
    mats = cis_matrices(cis, chroms)
    others = [tuple(x.split("=", 1)) for x in a.compare]
    flips = method_flips(a.snps, others, B, chroms)

    cand, blocks, bed = [], [], []
    plotdata = {}
    for c in chroms:
        if c not in mats and c not in cons:
            continue
        same, cross = mats.get(c, (np.zeros((1, 1)), np.zeros((1, 1))))
        nb = max(same.shape[0], max(cons.get(c, {0: 0}).keys()) + 1)
        if same.shape[0] < nb:
            pad = nb - same.shape[0]
            same = np.pad(same, (0, pad))
            cross = np.pad(cross, (0, pad))
        sf = boundary_same_frac(same, cross)
        orient = orientation_from_dips(sf, nb, a.dip, a.min_strad)
        cc = cons.get(c, {})
        plotdata[c] = (nb, cc, sf, orient)
        for m, (f, n) in enumerate(sf):
            cL, cR = cc.get(m, np.nan), cc.get(m + 1, np.nan)
            signflip = (not np.isnan(cL) and not np.isnan(cR) and (cL < 0) != (cR < 0))
            dip = (not np.isnan(f) and f < a.dip and n >= a.min_strad)
            mf = {lab: int(m in fs.get(c, set()) or (m + 1) in fs.get(c, set())) for lab, fs in flips.items()}
            if dip or signflip or any(mf.values()):
                cand.append(dict(chrom=c, boundary_block=m, boundary_bp=(m + 1) * B,
                                 intra_same_frac=round(f, 3) if not np.isnan(f) else np.nan, n_straddle=n,
                                 inter_cons_L=round(cL, 3) if not np.isnan(cL) else np.nan,
                                 inter_cons_R=round(cR, 3) if not np.isnan(cR) else np.nan,
                                 inter_signflip=int(signflip), intra_dip=int(dip),
                                 **{f"{lab}_flip": v for lab, v in mf.items()}))
        for j in range(nb):
            rest = np.ones(nb, bool)
            rest[j] = False
            s_, x_ = same[j, rest].sum(), cross[j, rest].sum()
            blocks.append(dict(chrom=c, block=j, start=j * B, end=(j + 1) * B,
                               inter_consistency=round(cc.get(j, np.nan), 3),
                               same_frac_vs_rest=round(s_ / (s_ + x_), 3) if s_ + x_ else np.nan,
                               n_vs_rest=int(s_ + x_), suggested_flip=int(orient[j] < 0)))
        j = 0
        while j < nb:
            if orient[j] < 0:
                k = j
                while k + 1 < nb and orient[k + 1] < 0:
                    k += 1
                bed.append((c, j * B, (k + 1) * B))
                j = k + 1
            else:
                j += 1

    cdf = pd.DataFrame(cand)
    cdf.to_csv(pre + ".candidate_switches.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(blocks).to_csv(pre + ".blocks.tsv", sep="\t", index=False, na_rep="NA")
    with open(pre + ".suggested_flips.bed", "w") as fo:
        for r in bed:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\tsuggested_flip\n")
    nd = int(cdf["intra_dip"].sum()) if len(cdf) else 0
    ns = int(cdf["inter_signflip"].sum()) if len(cdf) else 0
    print(f"[aggregate] candidate boundaries: {len(cdf)} (intra_dip={nd}, inter_signflip={ns})")
    if len(cdf):
        print(cdf.to_string(index=False))
    print(f"[aggregate] suggested flips (bin resolution): {len(bed)}")
    for r in bed:
        print(f"  {r[0]}:{r[1]}-{r[2]}")
    print(f"[aggregate] wrote {pre}.candidate_switches.tsv / .blocks.tsv / .suggested_flips.bed")

    if a.no_plot or not plotdata:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cs = list(plotdata)
    fig, axes = plt.subplots(len(cs), 1, figsize=(12, 1.7 * len(cs) + 0.8), squeeze=False)
    mb = B / 1e6
    for ax, c in zip(axes[:, 0], cs):
        nb, cc, sf, orient = plotdata[c]
        for j in range(nb):
            if orient[j] < 0:
                ax.axvspan(j * mb, (j + 1) * mb, color="#fdd49e", lw=0, zorder=0)
        xs = sorted(cc)
        ax.bar([(x + 0.5) * mb for x in xs], [cc[x] for x in xs], width=0.85 * mb,
               color=["#b2182b" if cc[x] < 0 else "#2166ac" for x in xs], zorder=2)
        ax.axhline(0, color="black", lw=0.6)
        ax.set_ylim(-1, 1)
        ax.set_xlim(0, nb * mb)
        ax.set_ylabel(c, rotation=0, ha="right", va="center")
        ax2 = ax.twinx()
        xb = [m for m, (f, n) in enumerate(sf) if n >= a.min_strad]
        ax2.plot([(m + 1) * mb for m in xb], [sf[m][0] for m in xb], "-o", color="black", ms=3, lw=1.2, zorder=3)
        ax2.axhline(a.dip, color="grey", lw=0.6, ls=":")
        ax2.set_ylim(0, 1)
        for i, (lab, fs) in enumerate(flips.items()):
            for b in fs.get(c, set()):
                ax.add_patch(plt.Rectangle((b * mb, 1.02 + 0.08 * i), mb, 0.06, color=f"C{i + 4}",
                                           transform=ax.get_xaxis_transform(), clip_on=False, lw=0))
    axes[-1, 0].set_xlabel("position (Mb)")
    fig.suptitle("single-cell phasing validation: bars = inter block consistency (red < 0 = switched), "
                 "line = intra same-homolog fraction at boundaries,\nshading = suggested flips"
                 + (", strips = bins flipped vs " + ", ".join(flips) if flips else ""), fontsize=9)
    fig.tight_layout()
    fig.savefig(pre + ".switch_diagnostics.png", dpi=130, facecolor="white")
    print(f"[aggregate] wrote {pre}.switch_diagnostics.png")


if __name__ == "__main__":
    main()
