#!/usr/bin/env python3
"""Step 3 -- cluster pixels in SVD space with Leiden.

Pixels are clustered on ALL SVD components (not on a UMAP, which distorts
distances and densities):

1. k-nearest-neighbour graph with pynndescent (k=15 plus self, euclidean,
   random_state=42); self matches are dropped;
2. every directed kNN edge is turned into an undirected {lo, hi} pair and
   duplicates are removed;
3. edge weight = exp(-(d / median(d))^2);
4. Leiden (leidenalg, RBConfigurationVertexPartition) at --resolution
   (default 2.0), seed 42, n_iterations=2.

Every pixel gets a label; noise clusters are removed later by
filter_renumber.py.

--sweep "0.5,1,2,4" additionally re-partitions the SAME graph at each listed
resolution and writes a summary table (number of clusters, modularity and how
many clusters would pass the noise filter with the given thresholds), to help
choose a resolution.  The main labels always come from --resolution.

Outputs: clusters .npz (labels, keep_mask, resolution, modularity) and,
with --sweep, <out>.sweep.tsv.
"""
import argparse

import numpy as np
import pandas as pd

import iglib


def build_graph(scores, k=15, seed=42):
    import igraph as ig
    from pynndescent import NNDescent
    n = scores.shape[0]
    iglib.log(f"kNN graph: {n:,} pixels x {scores.shape[1]} dims, k={k}")
    index = NNDescent(scores.astype(np.float32), n_neighbors=k + 1,
                      metric="euclidean", random_state=seed, low_memory=True)
    nbr, dist = index.neighbor_graph
    nbr, dist = nbr[:, 1:], dist[:, 1:]
    src = np.repeat(np.arange(n), nbr.shape[1]).astype(np.int64)
    dst = nbr.ravel().astype(np.int64)
    d = dist.ravel().astype(np.float64)
    lo, hi = np.minimum(src, dst), np.maximum(src, dst)
    ok = lo != hi
    lo, hi, d = lo[ok], hi[ok], d[ok]
    key = lo * np.int64(n) + hi
    order = np.argsort(key, kind="stable")
    key, d = key[order], d[order]
    uniq, first = np.unique(key, return_index=True)
    d = d[first]
    src = uniq // np.int64(n)
    dst = uniq % np.int64(n)
    sigma = np.median(d) or 1.0
    w = np.exp(-(d / sigma) ** 2)
    g = ig.Graph(n=n, edges=np.column_stack([src, dst]).tolist(), directed=False)
    g.es["weight"] = w.tolist()
    iglib.log(f"  {len(src):,} undirected edges (mean degree {2 * len(src) / n:.1f})")
    return g


def leiden(g, resolution, seed=42):
    import leidenalg
    part = leidenalg.find_partition(
        g, leidenalg.RBConfigurationVertexPartition, weights="weight",
        resolution_parameter=resolution, seed=seed, n_iterations=2)
    labels = np.asarray(part.membership, dtype=np.int32)
    mod = g.modularity(part.membership, weights="weight")
    return labels, float(mod)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--svd", required=True, help="integrate.py output .npz")
    ap.add_argument("--resolution", type=float, default=2.0)
    ap.add_argument("--knn", type=int, default=15)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--sweep", default="",
                    help="comma-separated resolutions to summarise (optional)")
    ap.add_argument("--stripe", type=float, default=0.50,
                    help="(sweep summary only) hub_partner_frac cut")
    ap.add_argument("--min-contig", type=float, default=0.60,
                    help="(sweep summary only) contiguity cut")
    ap.add_argument("--min-pixels", type=int, default=3000,
                    help="(sweep summary only) minimum cluster size")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    d = np.load(a.svd, allow_pickle=False)
    scores, keep = d["scores"], d["keep_mask"]
    g = build_graph(scores, a.knn, a.seed)
    labels, mod = leiden(g, a.resolution, a.seed)
    iglib.log(f"Leiden resolution {a.resolution}: {labels.max() + 1} clusters, "
              f"modularity {mod:.4f}")
    np.savez_compressed(a.out, labels=labels, keep_mask=keep,
                        resolution=a.resolution, modularity=mod)
    iglib.log(f"saved {a.out}")

    if a.sweep:
        genome = iglib.Genome.from_npz(d)
        rows = []
        for r in [float(x) for x in a.sweep.split(",") if x.strip()]:
            lab, m = leiden(g, r, a.seed)
            met = iglib.apply_filter(iglib.cluster_metrics(lab, genome, keep),
                                     a.stripe, a.min_contig, a.min_pixels)
            rows.append(dict(resolution=r, n_clusters=int(lab.max() + 1),
                             modularity=m,
                             median_size=float(met.n_pixels.median()),
                             n_kept=int(met.keep.sum()),
                             kept_pixel_frac=float(met.n_pixels[met.keep].sum()
                                                   / len(lab))))
            iglib.log(f"  sweep r={r}: {rows[-1]['n_clusters']} clusters, "
                      f"{rows[-1]['n_kept']} pass the filter")
        sw = pd.DataFrame(rows)
        p = a.out.rsplit(".npz", 1)[0] + ".sweep.tsv"
        sw.to_csv(p, sep="\t", index=False)
        iglib.log(f"saved {p}")


if __name__ == "__main__":
    main()
