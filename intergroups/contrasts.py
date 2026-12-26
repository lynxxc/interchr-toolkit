#!/usr/bin/env python3
"""Step 5c -- is an intergroup more active in one group of pseudobulks than another?

"Activity" of a pseudobulk in an intergroup is its value in the enrichment
matrix (enrichment.py): the mean per-pixel z-score over the intergroup's
pixels.  For every intergroup and every contrast, the two sides are compared
with a two-sided t-test (equal variance by default, --welch for Welch's test)
and reported as

    signed_nlp = sign(mean_A - mean_B) * -log10(p)
    delta      = mean_A - mean_B          (SD units)

A contrast is written  NAME:COLUMN:A_VALUES:B_VALUES  where COLUMN is a
manifest column, A_VALUES / B_VALUES are '|'-separated values of that column,
and B_VALUES may be 'rest' (= every other pseudobulk with a non-empty value).
Examples:
    neuron_vs_glia:class:neuron:glia
    inhA_vs_rest:subclass:InhA|InhB:rest

Pseudobulks are not independent samples (they share donors, batches, depth),
so treat p-values as a ranking statistic rather than calibrated evidence.

Outputs: <out>.tsv (long table) and <out>.png/.pdf (intergroup x contrast heatmap).
"""
import argparse

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind

import iglib


def parse_contrast(s):
    parts = s.split(":")
    if len(parts) != 4:
        raise SystemExit(f"bad contrast '{s}' (want NAME:COLUMN:A:B)")
    name, col, A, B = parts
    return name, col, A.split("|"), (None if B == "rest" else B.split("|"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matrix", required=True, help="enrichment.py .tsv")
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--contrast", action="append", required=True,
                    help="NAME:COLUMN:A_VALUES:B_VALUES (repeatable)")
    ap.add_argument("--welch", action="store_true",
                    help="Welch's unequal-variance t-test (default: equal variance)")
    ap.add_argument("--min-group", type=int, default=3,
                    help="skip a contrast if either side has fewer pseudobulks")
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args(argv)

    M = pd.read_csv(a.matrix, sep="\t", index_col=0)
    man = iglib.read_manifest(a.manifest).set_index("pseudobulk_id").reindex(M.columns)
    rows = []
    for spec in a.contrast:
        name, col, A, B = parse_contrast(spec)
        if col not in man.columns:
            raise SystemExit(f"contrast {name}: column '{col}' not in manifest")
        v = man[col]
        sa = v.isin(A).to_numpy()
        sb = (v.notna() & ~v.isin(A)).to_numpy() if B is None else v.isin(B).to_numpy()
        if sa.sum() < a.min_group or sb.sum() < a.min_group:
            iglib.log(f"  skip {name}: n={sa.sum()} vs {sb.sum()}")
            continue
        iglib.log(f"  {name}: A n={sa.sum()} vs B n={sb.sum()}")
        for ig in M.index:
            x = M.loc[ig].to_numpy()
            va, vb = x[sa], x[sb]
            t, p = ttest_ind(va, vb, equal_var=not a.welch)
            delta = float(va.mean() - vb.mean())
            nlp = -np.log10(max(float(p), np.finfo(float).tiny))
            rows.append(dict(contrast=name, intergroup=ig, n_A=int(sa.sum()),
                             n_B=int(sb.sum()), mean_A=float(va.mean()),
                             mean_B=float(vb.mean()), delta=delta, t=float(t),
                             p=float(p), signed_nlp=float(np.sign(delta) * nlp)))
    if not rows:
        raise SystemExit("no contrast had enough pseudobulks on both sides")
    df = pd.DataFrame(rows)
    df.to_csv(f"{a.out}.tsv", sep="\t", index=False, float_format="%.5g")

    piv = df.pivot(index="intergroup", columns="contrast",
                   values="signed_nlp").reindex(M.index)
    piv = piv[[c for c in dict.fromkeys(df.contrast)]]
    lim = float(np.nanmax(np.abs(piv.to_numpy()))) or 1.0
    fig, ax = plt.subplots(figsize=(1.5 * piv.shape[1] + 3, 0.4 * len(piv) + 2))
    im = ax.imshow(piv.to_numpy(), cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    ax.set_xticks(range(piv.shape[1]))
    ax.set_xticklabels(piv.columns, rotation=30, ha="right")
    ax.set_yticks(range(len(piv)))
    ax.set_yticklabels(piv.index)
    for i in range(len(piv)):
        for j in range(piv.shape[1]):
            val = piv.iloc[i, j]
            if np.isfinite(val):
                ax.text(j, i, f"{val:+.1f}", ha="center", va="center", fontsize=7,
                        color="white" if abs(val) > 0.6 * lim else "black")
    fig.colorbar(im, ax=ax, label="signed -log10 p  (+ = higher in A)")
    ax.set_title("intergroup activity contrasts")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=200)
    plt.close(fig)
    iglib.log(f"saved {a.out}.tsv / .png")


if __name__ == "__main__":
    main()
