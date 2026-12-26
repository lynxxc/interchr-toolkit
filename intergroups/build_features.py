#!/usr/bin/env python3
"""Step 1 -- build one inter-chromosomal feature vector per pseudobulk.

For every pseudobulk listed in the manifest:

1. read the contact matrix at bin size RES as RAW observed counts (no
   balancing / normalisation), autosomes only;
2. take every inter-chromosomal block (all pairs of chromosomes, in natural
   order), flatten each block row-major and concatenate -> one vector;
3. optionally drop shallow pseudobulks: fewer than --min-inter autosomal
   inter-chromosomal contacts (or fewer than --min-cells cells when the
   manifest has an ``n_cells`` column);
4. "tnorm": divide the vector by its own sum, i.e. by the total number of
   autosomal inter-chromosomal contacts.  This removes sequencing depth and the
   cis/trans balance of each library (which differs a lot between assays).

Each chromosome is cut into exactly ceil(length / RES) bins.

Output: an .npz with
  features      (n_pseudobulks x n_pixels) float64, rows sum to 1
  ids           pseudobulk ids (manifest order, shallow ones removed)
  inter_totals  raw inter-chromosomal contact totals
  chroms, sizes, res   the genome geometry
and a TSV report <out>.report.tsv listing kept / dropped pseudobulks.
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import iglib


def _one(args):
    path, chroms, sizes, res = args
    g = iglib.Genome(chroms, sizes, res)
    return iglib.read_inter_vector(path, g)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True,
                    help="TSV: pseudobulk_id, path, [annotation columns]")
    ap.add_argument("--chrom-sizes", required=True,
                    help="chrom.sizes (name<TAB>length); autosomes are used")
    ap.add_argument("--res", type=int, default=2_500_000,
                    help="bin size in bp (default 2500000)")
    ap.add_argument("--chroms", default=None,
                    help="comma-separated chromosome list overriding the "
                         "autosome rule")
    ap.add_argument("--min-inter", type=float, default=1e7,
                    help="drop pseudobulks with fewer autosomal "
                         "inter-chromosomal contacts (default 1e7)")
    ap.add_argument("--min-cells", type=int, default=0,
                    help="drop pseudobulks with fewer cells, if the manifest "
                         "has an n_cells column (default 0 = off)")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--out", required=True, help="output features .npz")
    a = ap.parse_args(argv)

    chroms = a.chroms.split(",") if a.chroms else None
    g = iglib.load_genome(a.chrom_sizes, a.res, chroms=chroms)
    man = iglib.read_manifest(a.manifest)
    iglib.log(f"genome: {len(g.chroms)} chromosomes, {g.total_bins:,} bins at "
              f"{g.res:,} bp -> {g.n_pixels:,} inter-chromosomal pixels")
    iglib.log(f"manifest: {len(man)} pseudobulks")

    if a.min_cells and "n_cells" in man.columns:
        nc = pd.to_numeric(man.n_cells, errors="coerce").fillna(0)
        low = nc < a.min_cells
        for pb in man.pseudobulk_id[low]:
            iglib.log(f"  drop {pb}: fewer than {a.min_cells} cells")
        man = man[~low].reset_index(drop=True)

    for p in man.path:
        if not os.path.exists(p.split("::")[0]):
            raise SystemExit(f"missing contact file: {p}")

    jobs = [(p, g.chroms, g.sizes.tolist(), g.res) for p in man.path]
    if a.threads > 1:
        with ProcessPoolExecutor(a.threads) as ex:
            vecs = list(ex.map(_one, jobs))
    else:
        vecs = [_one(j) for j in jobs]

    tot = np.array([v.sum() for v in vecs])
    keep = tot >= a.min_inter
    rep = pd.DataFrame({"pseudobulk_id": man.pseudobulk_id, "path": man.path,
                        "inter_contacts": tot.astype(np.int64),
                        "kept": keep})
    for pb, t in zip(man.pseudobulk_id[~keep], tot[~keep]):
        iglib.log(f"  drop {pb}: {t:,.0f} inter-chromosomal contacts "
                  f"< {a.min_inter:,.0f}")
    if keep.sum() < 3:
        raise SystemExit(f"only {int(keep.sum())} pseudobulks pass the depth "
                         "gate; need >= 3 (lower --min-inter?)")
    X = np.vstack([v / t for v, t, k in zip(vecs, tot, keep) if k])

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    np.savez_compressed(a.out, features=X,
                        ids=man.pseudobulk_id[keep].to_numpy().astype(str),
                        inter_totals=tot[keep], **g.to_dict())
    rep.to_csv(os.path.splitext(a.out)[0] + ".report.tsv", sep="\t", index=False)
    iglib.log(f"kept {X.shape[0]} of {len(man)} pseudobulks; "
              f"features {X.shape} -> {a.out}")


if __name__ == "__main__":
    main()
