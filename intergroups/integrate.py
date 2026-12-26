#!/usr/bin/env python3
"""Step 2 -- embed every inter-chromosomal pixel by how it varies across cell types.

Input: the tnorm feature matrix X (pseudobulks x pixels) from build_features.py.

1. drop pixels with zero variance across pseudobulks (e.g. bins that are
   unmappable in every sample);
2. z-score every pixel across pseudobulks (StandardScaler) -> Z;
3. TruncatedSVD of Z^T (pixels are the samples, pseudobulks the features),
   n_components = min(max_pcs, n - 1), arpack solver, random_state=42.
   TruncatedSVD rather than PCA because Z is already centred per pixel; PCA
   would re-centre the other axis.

Outputs (.npz):
  scores        (n_kept_pixels x k)  pixel coordinates = V S / sqrt(n - 1)
  US            (n_pseudobulks x k)  pseudobulk side   = Z V
  singular_values, explained_variance_ratio
  keep_mask     boolean over all pixels (True = non-zero variance, clustered)
  ids           pseudobulk ids
  chroms, sizes, res   genome geometry (copied from the features file)
"""
import argparse

import numpy as np
from sklearn.decomposition import TruncatedSVD
from sklearn.preprocessing import StandardScaler

import iglib


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", required=True)
    ap.add_argument("--max-pcs", type=int, default=50)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    d = np.load(a.features, allow_pickle=False)
    X = d["features"]
    if not np.allclose(X.sum(axis=1), 1.0, atol=1e-6):
        raise SystemExit("features are not tnorm (rows must sum to 1)")
    keep = X.var(axis=0) > 0
    iglib.log(f"{X.shape[0]} pseudobulks; keep {int(keep.sum()):,}/{keep.size:,} "
              "non-zero-variance pixels")
    Z = StandardScaler().fit_transform(X[:, keep])
    n = Z.shape[0]
    k = min(a.max_pcs, n - 1)
    svd = TruncatedSVD(n_components=k, algorithm="arpack", random_state=a.seed)
    VS = svd.fit_transform(Z.T)
    S = svd.singular_values_
    scores = VS / np.sqrt(n - 1)
    V = VS / S[None, :]
    US = Z @ V
    iglib.log(f"TruncatedSVD k={k}; explained variance ratio (first 5): "
              f"{np.round(svd.explained_variance_ratio_[:5], 4)}")
    np.savez_compressed(a.out, scores=scores.astype(np.float64), US=US,
                        singular_values=S,
                        explained_variance_ratio=svd.explained_variance_ratio_,
                        keep_mask=keep, ids=d["ids"], chroms=d["chroms"],
                        sizes=d["sizes"], res=d["res"])
    iglib.log(f"saved {a.out}  scores {scores.shape}  US {US.shape}")


if __name__ == "__main__":
    main()
