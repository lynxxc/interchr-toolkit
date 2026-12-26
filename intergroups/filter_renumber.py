#!/usr/bin/env python3
"""Step 4 -- remove noise clusters and number the surviving intergroups.

A Leiden cluster is DROPPED when any of these holds:

  stripe           hub_partner_frac >= --stripe (0.50).  The hub is the bin
                   used most often by the cluster's pixels; hub_partner_frac is
                   the number of distinct bins the hub is paired with inside the
                   cluster divided by the number of distinct bins used by all
                   clustered pixels.  A stripe (one bin contacting most of the
                   genome, typically one artefactual bin in one sample) scores
                   close to 1; a genuine block or set of blocks stays low.
  salt_and_pepper  contiguity < --min-contig (0.60).  contiguity = fraction of
                   the cluster's pixels that have at least one same-cluster
                   4-neighbour (up/down/left/right) inside the same
                   chromosome-pair block.  Real domains form blocks; noise is
                   scattered.  (Contiguity alone would keep stripes, which are
                   contiguous -- hence both tests.)
  too_small        n_pixels < --min-pixels (3000; tuned for 2.5 Mb bins on a
                   human genome, ~650,000 pixels -- scale it with your pixel
                   count).

Kept clusters are renumbered 1..N by ascending norm_entropy (normalised
Shannon entropy of the cluster's leg->bin usage), so intergroup 1 is the most
genomically concentrated.  Dropped pixels get -1.

Outputs (prefix --out):
  <out>_filter.tsv     one row per Leiden cluster: metrics, keep, reason, intergroup
  <out>.npz            intergroup id per clustered pixel (-1 = none), keep_mask,
                       leiden labels
  <out>_pixels.tsv.gz  kept pixels: chrom1 start1 end1 chrom2 start2 end2 intergroup
"""
import argparse

import numpy as np
import pandas as pd

import iglib


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--svd", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--stripe", type=float, default=0.50)
    ap.add_argument("--min-contig", type=float, default=0.60)
    ap.add_argument("--min-pixels", type=int, default=3000)
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args(argv)

    d = np.load(a.svd, allow_pickle=False)
    genome = iglib.Genome.from_npz(d)
    c = np.load(a.clusters, allow_pickle=False)
    labels, keep = c["labels"], c["keep_mask"]
    assert np.array_equal(keep, d["keep_mask"]), "clusters/svd mismatch"

    met = iglib.apply_filter(iglib.cluster_metrics(labels, genome, keep),
                             a.stripe, a.min_contig, a.min_pixels)
    kept = met[met.keep].sort_values("norm_entropy").reset_index(drop=True)
    newid = {int(r.cluster): i + 1 for i, r in kept.iterrows()}
    met["intergroup"] = met.cluster.map(lambda x: newid.get(int(x), -1))
    met = met.sort_values(["keep", "intergroup", "n_pixels"],
                          ascending=[False, True, False])
    met.to_csv(f"{a.out}_filter.tsv", sep="\t", index=False, float_format="%.4f")

    ig = np.full(len(labels), -1, np.int32)
    for old, new in newid.items():
        ig[labels == old] = new
    np.savez_compressed(f"{a.out}.npz", intergroup=ig, leiden=labels,
                        keep_mask=keep, chroms=d["chroms"], sizes=d["sizes"],
                        res=d["res"])

    co = genome.pixel_coords()
    sel = np.flatnonzero(keep)[ig > 0]
    ch = np.array(genome.chroms)
    res = genome.res
    sizes = genome.sizes
    tab = pd.DataFrame({
        "chrom1": ch[co["chrA"][sel]], "start1": co["locA"][sel] * res,
        "end1": np.minimum((co["locA"][sel] + 1) * res, sizes[co["chrA"][sel]]),
        "chrom2": ch[co["chrB"][sel]], "start2": co["locB"][sel] * res,
        "end2": np.minimum((co["locB"][sel] + 1) * res, sizes[co["chrB"][sel]]),
        "intergroup": ig[ig > 0]})
    tab["_a"], tab["_b"] = co["binA"][sel], co["binB"][sel]
    tab.sort_values(["intergroup", "_a", "_b"]).drop(columns=["_a", "_b"]).to_csv(
        f"{a.out}_pixels.tsv.gz", sep="\t", index=False)

    iglib.log(f"{len(kept)} intergroups kept of {len(met)} clusters; "
              f"{int((ig > 0).sum()):,} of {len(ig):,} pixels assigned")
    cols = ["intergroup", "cluster", "n_pixels", "norm_entropy", "contiguity",
            "hub_partner_frac", "top_chrpair", "reason"]
    iglib.log(met[met.keep][cols].to_string(index=False,
                                            float_format=lambda v: f"{v:.3f}"))
    iglib.log("dropped clusters by reason:\n" +
              met[~met.keep].groupby("reason").size().to_string())


if __name__ == "__main__":
    main()
