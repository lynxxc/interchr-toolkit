"""Shared helpers for the intergroups pipeline.

This module holds everything that more than one step needs:

* ``Genome``  -- the bin / pixel geometry.  Chromosomes come from a chrom.sizes
  file, are sorted naturally (chr1, chr2, ..., chr10, ...), and each chromosome
  is cut into exactly ``ceil(size / res)`` bins.  An inter-chromosomal *pixel*
  is one (bin on chromosome A, bin on chromosome B) pair with A before B in that
  order.  The feature vector of a pseudobulk is every inter-chromosomal block
  (``itertools.combinations`` over the sorted chromosomes), each block flattened
  row-major (A bins are rows, B bins are columns), concatenated.
* contact readers for ``.hic``, ``.cool`` / ``.mcool`` (through hictkpy) and
  4DN ``.pairs`` / ``.pairs.gz`` text files.  All return RAW observed counts
  (no balancing / normalisation).
* the per-cluster metrics used by the noise filter (entropy, stripe/hub test,
  spatial contiguity), so that the clustering step's resolution sweep and the
  filter step agree by construction.
* small I/O utilities (manifest reading, palette).
"""
from __future__ import annotations

import itertools
import math
import os
from collections import Counter

import numpy as np
import pandas as pd


# --------------------------------------------------------------------- naming
def chrom_sort_key(name: str):
    """Natural chromosome order: 1..22, X, Y, M, then anything else."""
    s = name[3:] if name.lower().startswith("chr") else name
    if s.isdigit():
        return (0, int(s), "")
    special = {"X": 1, "Y": 2, "M": 3, "MT": 3}
    return (1, special.get(s.upper(), 9), s)


def is_autosome(name: str) -> bool:
    s = name[3:] if name.lower().startswith("chr") else name
    return s.isdigit()


def log(msg: str):
    print(msg, flush=True)


# ------------------------------------------------------------------- geometry
class Genome:
    """Bin and inter-chromosomal pixel geometry.

    Attributes
    ----------
    chroms      sorted chromosome names (as in the chrom.sizes file)
    sizes       chromosome lengths (bp)
    res         bin size (bp)
    nbins       bins per chromosome = ceil(size / res)
    offs        global index of each chromosome's first bin
    total_bins  sum(nbins)
    pairs       list of (i, j) chromosome-index pairs, i < j
    block_off   start of each pair's block in the feature vector
    n_pixels    length of the feature vector
    """

    def __init__(self, chroms, sizes, res):
        order = sorted(range(len(chroms)), key=lambda k: chrom_sort_key(chroms[k]))
        self.chroms = [chroms[k] for k in order]
        self.sizes = np.array([int(sizes[k]) for k in order], dtype=np.int64)
        self.res = int(res)
        self.nbins = np.array([int(math.ceil(s / self.res)) for s in self.sizes],
                              dtype=np.int64)
        self.offs = np.concatenate([[0], np.cumsum(self.nbins)[:-1]]).astype(np.int64)
        self.total_bins = int(self.nbins.sum())
        self.cidx = {c: i for i, c in enumerate(self.chroms)}
        self.pairs = list(itertools.combinations(range(len(self.chroms)), 2))
        sizes_blk = [int(self.nbins[i] * self.nbins[j]) for i, j in self.pairs]
        self.block_off = np.concatenate([[0], np.cumsum(sizes_blk)]).astype(np.int64)
        self.n_pixels = int(self.block_off[-1])
        self.pair_index = -np.ones((len(self.chroms), len(self.chroms)), dtype=np.int64)
        for p, (i, j) in enumerate(self.pairs):
            self.pair_index[i, j] = p
        self._coords = None

    # -- per-pixel coordinates ------------------------------------------------
    def pixel_coords(self):
        """dict of per-pixel arrays (length n_pixels):
        chrA, chrB (chromosome index), locA, locB (bin within chromosome),
        binA, binB (global bin index)."""
        if self._coords is None:
            n = self.n_pixels
            chrA = np.empty(n, np.int32); chrB = np.empty(n, np.int32)
            locA = np.empty(n, np.int32); locB = np.empty(n, np.int32)
            for p, (i, j) in enumerate(self.pairs):
                s, e = self.block_off[p], self.block_off[p + 1]
                nb = int(self.nbins[j])
                a, b = np.divmod(np.arange(e - s), nb)
                chrA[s:e] = i; chrB[s:e] = j
                locA[s:e] = a; locB[s:e] = b
            binA = (self.offs[chrA] + locA).astype(np.int64)
            binB = (self.offs[chrB] + locB).astype(np.int64)
            self._coords = dict(chrA=chrA, chrB=chrB, locA=locA, locB=locB,
                                binA=binA, binB=binB)
        return self._coords

    def pixel_index(self, ci, bi, cj, bj):
        """Feature index of pixels given chromosome indices and local bins
        (vectorised; legs are swapped so that ci < cj)."""
        ci = np.asarray(ci); cj = np.asarray(cj)
        bi = np.asarray(bi); bj = np.asarray(bj)
        sw = ci > cj
        ca, cb = np.where(sw, cj, ci), np.where(sw, ci, cj)
        ba, bb = np.where(sw, bj, bi), np.where(sw, bi, bj)
        p = self.pair_index[ca, cb]
        return self.block_off[p] + ba * self.nbins[cb] + bb

    def bin_table(self):
        """DataFrame chrom/start/end for every global bin."""
        rows = []
        for c, s, nb in zip(self.chroms, self.sizes, self.nbins):
            st = np.arange(nb) * self.res
            rows.append(pd.DataFrame({"chrom": c, "start": st,
                                      "end": np.minimum(st + self.res, s)}))
        return pd.concat(rows, ignore_index=True)

    def to_dict(self):
        return dict(chroms=np.array(self.chroms), sizes=self.sizes,
                    res=np.int64(self.res))

    @classmethod
    def from_npz(cls, d):
        return cls([str(c) for c in d["chroms"]], d["sizes"], int(d["res"]))


def load_genome(chrom_sizes, res, chroms=None, autosomes_only=True):
    """Read a chrom.sizes file (name<TAB>length) and build the geometry.

    chroms          optional explicit list of chromosomes to use (overrides the
                    autosome rule)
    autosomes_only  keep only chromosomes whose name (minus a 'chr' prefix) is
                    a number -- drops X, Y, M and unplaced/alt contigs
    """
    t = pd.read_csv(chrom_sizes, sep=r"\s+", header=None, comment="#",
                    usecols=[0, 1], names=["chrom", "size"], dtype={"chrom": str})
    if chroms:
        want = list(chroms)
        missing = [c for c in want if c not in set(t.chrom)]
        if missing:
            raise SystemExit(f"chromosomes not in {chrom_sizes}: {missing}")
        t = t[t.chrom.isin(want)]
    elif autosomes_only:
        t = t[t.chrom.map(is_autosome)]
    if len(t) < 2:
        raise SystemExit("need at least two chromosomes for inter-chromosomal pixels")
    return Genome(t.chrom.tolist(), t["size"].tolist(), res)


def match_names(file_chroms, genome):
    """Map genome chromosome name -> name used inside a contact file.
    Tries the exact name, then adding / removing a 'chr' prefix."""
    fc = set(file_chroms)
    out = {}
    for c in genome.chroms:
        alts = [c, c[3:] if c.startswith("chr") else "chr" + c]
        hit = next((a for a in alts if a in fc), None)
        if hit is not None:
            out[c] = hit
    return out


# -------------------------------------------------------------------- readers
def _read_hictk(path, genome):
    import hictkpy
    res = genome.res
    f = hictkpy.File(path, res)
    fchroms = dict(f.chromosomes())
    names = match_names(list(fchroms), genome)
    missing = [c for c in genome.chroms if c not in names]
    if missing:
        log(f"  WARN {os.path.basename(path)}: chromosomes absent from file, "
            f"treated as empty: {missing}")
    forder = {n: k for k, n in enumerate(fchroms)}
    vec = np.zeros(genome.n_pixels, dtype=np.float64)
    clipped = 0
    for p, (i, j) in enumerate(genome.pairs):
        ci, cj = genome.chroms[i], genome.chroms[j]
        if ci not in names or cj not in names:
            continue
        fi, fj = names[ci], names[cj]
        swap = forder[fi] > forder[fj]
        q1, q2 = (fj, fi) if swap else (fi, fj)
        df = f.fetch(q1, q2, normalization="NONE", join=True).to_df()
        if len(df) == 0:
            continue
        b1 = (df["start1"].to_numpy() // res).astype(np.int64)
        b2 = (df["start2"].to_numpy() // res).astype(np.int64)
        cnt = df["count"].to_numpy(dtype=np.float64)
        if swap:
            b1, b2 = b2, b1
        ok = (b1 < genome.nbins[i]) & (b2 < genome.nbins[j])
        clipped += int((~ok).sum())
        idx = genome.block_off[p] + b1[ok] * genome.nbins[j] + b2[ok]
        np.add.at(vec, idx, cnt[ok])
    if clipped:
        log(f"  WARN {os.path.basename(path)}: {clipped} pixels beyond the "
            "chrom.sizes lengths were ignored (file built on a different assembly?)")
    return vec


def _read_pairs(path, genome, chunksize=2_000_000):
    """4DN .pairs: readID chrom1 pos1 chrom2 pos2 ... ; '#' header lines.
    Positions are 1-based, so bin = (pos - 1) // res."""
    res = genome.res
    # discover chromosome names actually used (header '#chromsize:' or data)
    vec = np.zeros(genome.n_pixels, dtype=np.float64)
    lut = None
    reader = pd.read_csv(path, sep="\t", header=None, comment="#",
                         usecols=[1, 2, 3, 4], names=["c1", "p1", "c2", "p2"],
                         dtype={"c1": str, "c2": str, "p1": np.int64,
                                "p2": np.int64},
                         chunksize=chunksize)
    n_tot = n_used = 0
    for ch in reader:
        n_tot += len(ch)
        if lut is None:
            names = match_names(pd.unique(pd.concat([ch.c1, ch.c2])), genome)
            lut = {fname: genome.cidx[g] for g, fname in names.items()}
        i = ch.c1.map(lut); j = ch.c2.map(lut)
        ok = i.notna() & j.notna()
        i = i[ok].to_numpy(np.int64); j = j[ok].to_numpy(np.int64)
        b1 = (ch.p1[ok].to_numpy() - 1) // res
        b2 = (ch.p2[ok].to_numpy() - 1) // res
        inter = i != j
        i, j, b1, b2 = i[inter], j[inter], b1[inter], b2[inter]
        okb = (b1 >= 0) & (b2 >= 0) & (b1 < genome.nbins[i]) & (b2 < genome.nbins[j])
        i, j, b1, b2 = i[okb], j[okb], b1[okb], b2[okb]
        idx = genome.pixel_index(i, b1, j, b2)
        vec += np.bincount(idx, minlength=genome.n_pixels)
        n_used += len(idx)
    log(f"  {os.path.basename(path)}: {n_tot:,} pairs read, "
        f"{n_used:,} autosomal inter-chromosomal")
    return vec


def read_inter_vector(path, genome):
    """Raw inter-chromosomal feature vector (observed counts, length n_pixels)."""
    low = path.lower()
    if low.endswith((".pairs", ".pairs.gz", ".pairs.bgz")):
        return _read_pairs(path, genome)
    if low.endswith((".hic", ".cool", ".mcool")) or "::" in path:
        return _read_hictk(path, genome)
    raise SystemExit(f"unrecognised contact file type: {path} "
                     "(expected .hic, .cool, .mcool, .pairs or .pairs.gz)")


# ------------------------------------------------------------------- manifest
def read_manifest(path):
    """TSV with columns pseudobulk_id, path, [any annotation columns].
    Relative paths are resolved against the manifest's own directory."""
    m = pd.read_csv(path, sep="\t", dtype=str, comment="#")
    for col in ("pseudobulk_id", "path"):
        if col not in m.columns:
            raise SystemExit(f"manifest {path} lacks a '{col}' column")
    if m.pseudobulk_id.duplicated().any():
        dup = m.pseudobulk_id[m.pseudobulk_id.duplicated()].tolist()
        raise SystemExit(f"duplicate pseudobulk_id in manifest: {dup}")
    base = os.path.dirname(os.path.abspath(path))
    m["path"] = [p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))
                 for p in m.path]
    return m


# -------------------------------------------------------------- cluster metrics
def contiguity(labels, chrA, chrB, locA, locB, nbins):
    """Fraction of each cluster's pixels with >= 1 same-cluster 4-neighbour.

    Neighbours are (locA +/- 1, locB) and (locA, locB +/- 1) inside the SAME
    chromosome-pair block; a neighbour that would fall off the block edge does
    not exist.  Returns {cluster: (contiguity, mean number of same neighbours)}.
    """
    nchr = int(max(chrA.max(), chrB.max())) + 1
    NB = int(nbins.max()) + 2
    def key(ca, cb, a, b):
        return ((ca.astype(np.int64) * nchr + cb) * NB + (a + 1)) * NB + (b + 1)
    k = key(chrA, chrB, locA, locB)
    o = np.argsort(k, kind="stable")
    ks, ls = k[o], labels[o]

    def lab_at(ca, cb, a, b):
        inside = (a >= 0) & (b >= 0) & (a < nbins[ca]) & (b < nbins[cb])
        kk = key(ca, cb, a, b)
        i = np.clip(np.searchsorted(ks, kk), 0, len(ks) - 1)
        return np.where(inside & (ks[i] == kk), ls[i], -(10 ** 9))

    out = {}
    for c in np.unique(labels):
        if c < 0:
            continue
        m = labels == c
        ca, cb, a, b = chrA[m], chrB[m], locA[m], locB[m]
        same = np.zeros(int(m.sum()))
        for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            same += lab_at(ca, cb, a + da, b + db) == c
        out[int(c)] = (float((same > 0).mean()), float(same.mean()))
    return out


def cluster_metrics(labels, genome, keep_mask):
    """Per-cluster table used by the noise filter and the resolution sweep.

    labels     cluster id per clustered pixel (pixels where keep_mask is True)
    keep_mask  boolean over all genome pixels (non-zero-variance pixels)

    Columns
      n_pixels         pixels in the cluster
      norm_entropy     Shannon entropy (bits) of leg->bin usage (each pixel has
                       two legs, binA and binB) divided by
                       log2(min(n_legs, total_bins)); low = few genomic bins
      top_chrpair      most common chromosome pair, and its pixel fraction
      hub_bin          the cluster's most-used bin ("hub")
      hub_pixel_frac   fraction of the cluster's pixels touching the hub
      hub_partner_bins distinct partner bins of the hub inside the cluster
      hub_partner_frac hub_partner_bins / n_used, where n_used is the number of
                       distinct bins used by ANY clustered pixel (all clusters
                       together).  A stripe -- one bin paired with most of the
                       genome -- approaches 1; a focal block stays small.
      contiguity       fraction of pixels with >= 1 same-cluster 4-neighbour
      mean_nbr         mean number of same-cluster 4-neighbours
    """
    co = genome.pixel_coords()
    binA, binB = co["binA"][keep_mask], co["binB"][keep_mask]
    chrA, chrB = co["chrA"][keep_mask], co["chrB"][keep_mask]
    locA, locB = co["locA"][keep_mask], co["locB"][keep_mask]
    labels = np.asarray(labels)
    assert len(labels) == len(binA), (len(labels), len(binA))
    total_bins = genome.total_bins
    n_used = int(np.unique(np.concatenate([binA, binB])).size)
    con = contiguity(labels, chrA, chrB, locA, locB, genome.nbins)
    rows = []
    for c in np.unique(labels):
        if c < 0:
            continue
        m = labels == c
        a, b = binA[m], binB[m]
        npx = int(m.sum())
        legs = np.concatenate([a, b])
        cnt = np.bincount(legs, minlength=total_bins)
        used = cnt[cnt > 0]
        p = used / legs.size
        H = float(-(p * np.log2(p)).sum())
        Hmax = math.log2(min(legs.size, total_bins))
        hub = int(np.argmax(cnt))
        touch = (a == hub) | (b == hub)
        partners = np.where(a[touch] == hub, b[touch], a[touch])
        pc = Counter(zip(chrA[m].tolist(), chrB[m].tolist()))
        (tA, tB), tn = pc.most_common(1)[0]
        hc = int(np.searchsorted(genome.offs, hub, side="right") - 1)
        rows.append(dict(
            cluster=int(c), n_pixels=npx,
            norm_entropy=(H / Hmax if Hmax > 0 else 0.0),
            n_unique_bins=int(used.size),
            top_chrpair=f"{genome.chroms[tA]}-{genome.chroms[tB]}",
            top_chrpair_frac=tn / npx,
            hub_bin=f"{genome.chroms[hc]}:{(hub - genome.offs[hc]) * genome.res}",
            hub_pixel_frac=float(touch.mean()),
            hub_partner_bins=int(np.unique(partners).size),
            hub_partner_frac=float(np.unique(partners).size / max(n_used, 1)),
            contiguity=con[int(c)][0], mean_nbr=con[int(c)][1]))
    return pd.DataFrame(rows)


def apply_filter(df, stripe=0.50, min_contig=0.60, min_pixels=3000):
    """Add keep / reason columns (reason precedence: stripe, too_small,
    salt_and_pepper)."""
    df = df.copy()
    st = df.hub_partner_frac >= stripe
    sp = df.contiguity < min_contig
    sm = df.n_pixels < min_pixels
    df["keep"] = ~(st | sp | sm)
    df["reason"] = np.where(st, "stripe", np.where(sm, "too_small",
                            np.where(sp, "salt_and_pepper", "kept")))
    return df


# -------------------------------------------------------------------- palette
def ig_palette(n):
    """Rainbow over the kept intergroups, indexed by (intergroup id - 1)."""
    import matplotlib.pyplot as plt
    return plt.get_cmap("rainbow")(np.linspace(0, 1, max(int(n), 1)))[:, :3]


def celltype_profiles(scores, sv, US, labels, ids):
    """(len(ids) x n_pseudobulks) matrix of mean per-pixel z per intergroup.

    With Z = U S V^T (Z = pseudobulks x pixels, per-pixel z-scored) and the
    saved pixel scores = V S / sqrt(n-1):
        mean_p Z[:, p] = (US) @ ( mean_p scores[p] * sqrt(n-1) / S )
    This is exact whenever all n-1 components are kept (n <= max_pcs + 1) and
    the rank-k reconstruction otherwise.
    """
    n = US.shape[0]
    out = []
    for c in ids:
        m = labels == c
        v = scores[m].mean(axis=0) * np.sqrt(n - 1) / sv
        out.append(US @ v)
    return np.vstack(out) if out else np.zeros((0, n))
