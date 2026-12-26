"""Shared helpers for comparing two phasings of the same individual.

A phasing is a hickit SNP file (chrom, pos, allele_hap1, allele_hap2). Two
phasings A and B "agree" at a shared SNP when A's hap1 allele equals B's hap1
allele, and "disagree" when it equals B's hap2 allele. Because hap1/hap2
labels are arbitrary per chromosome, every comparison is ANCHORED: the
chromosome-wide majority orientation is taken as the consensus and only
SNPs/bins in the minority orientation count as discordant.
"""
import gzip
from collections import defaultdict

import numpy as np


def load_snps(path):
    """-> {chrom: (pos np.array, a1 list, a2 list)} sorted by pos."""
    d = defaultdict(list)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for ln in fh:
            t = ln.split()
            if len(t) < 4:
                continue
            d[t[0]].append((int(t[1]), t[2], t[3]))
    out = {}
    for c, v in d.items():
        v.sort()
        out[c] = (np.array([x[0] for x in v]), [x[1] for x in v], [x[2] for x in v])
    return out


def shared_orientation(A, B):
    """-> {chrom: (pos array, agree bool array)} over SNPs present in both with the same allele pair."""
    res = {}
    for c in A:
        if c not in B:
            continue
        bmap = {p: (x, y) for p, x, y in zip(*B[c])}
        pos, agr = [], []
        for p, x, y in zip(*A[c]):
            if p not in bmap:
                continue
            bx, by = bmap[p]
            if {x, y} != {bx, by}:
                continue  # different allele pair -> not comparable
            pos.append(p)
            agr.append(x == bx)
        if pos:
            res[c] = (np.array(pos), np.array(agr, dtype=bool))
    return res


def chrom_consensus(agr, mask=None):
    """True if the chromosome-wide majority is 'agree' (optionally only over mask)."""
    a = agr if mask is None or not mask.any() else agr[mask]
    return a.sum() >= (len(a) - a.sum())


def max_subarray(score):
    """Kadane: -> (best_sum, i, j) with score[i..j] inclusive maximal; (0,-1,-1) if all <= 0."""
    best, bi, bj = 0.0, -1, -1
    cur, ci = 0.0, 0
    for k, s in enumerate(score):
        if cur <= 0:
            cur, ci = s, k
        else:
            cur += s
        if cur > best:
            best, bi, bj = cur, ci, k
    return best, bi, bj


def discordant_segments(pos, agr, consensus, min_score=20):
    """Iteratively extract maximal runs of minority-orientation SNPs.

    score = +1 for SNPs disagreeing with the chromosome consensus, -1 otherwise;
    repeatedly take the maximum-scoring subarray (>= min_score), mask it, repeat.
    -> list of (start_idx, end_idx, n_snps, n_minority)."""
    minority = agr != consensus
    score = np.where(minority, 1.0, -1.0)
    segs = []
    while True:
        best, i, j = max_subarray(score)
        if best < min_score:
            break
        segs.append((i, j, j - i + 1, int(minority[i:j + 1].sum())))
        score[i:j + 1] = -1e9  # mask (also prevents merging across it)
    return sorted(segs)


def read_bed(path):
    out = defaultdict(list)
    with open(path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith(("#", "track", "browser")):
                continue
            t = ln.split("\t")
            out[t[0]].append((int(t[1]), int(t[2])))
    return out
