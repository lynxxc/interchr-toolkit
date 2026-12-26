#!/usr/bin/env python3
"""Simulate all sequencing reads for the Dip-Novo tutorial (deterministic).

Inputs are the committed files ref.fa.gz + truth.phased.vcf.gz. The two
haplotype sequences are built by applying the phased SNPs to the reference
(hap1 = left allele of GT, hap2 = right allele).

Three kinds of reads are produced:

1. PacBio-HiFi-like long reads  (hifi.fq.gz)
   Read lengths ~ log-normal around 15 kb, uniform start, random strand,
   ~0.1% errors (mostly substitutions, a few 1-bp indels). Each haplotype is
   covered --hifi-cov times.

2. Bulk Hi-C read pairs  (hic.R1.fq.gz / hic.R2.fq.gz)
   Leg A uniform on haplotype h; with prob. --hic-trans leg B lies on another
   chromosome (random homolog), otherwise on the same chromosome at a
   distance drawn from P(s) ~ 1/s (log-uniform between 1 kb and the chromosome
   length) and on the SAME homolog with prob. 0.99. 150-bp reads, 0.1% errors.
   Long-range same-homolog contacts are what makes Hi-C useful for phasing.

3. Single-cell dip-C-like read pairs  (cells/cellNN/R1.fq.gz, R2.fq.gz)
   For each cell, every homolog (chr1a, chr1b, ..., chrXb) gets its own random
   3D conformation: a Gaussian random walk of 50-kb beads, squashed into a
   spherical "territory" (radius ~ length^(1/3)); territories are packed at
   random, side by side, inside the nucleus. Contacts are drawn among all bead pairs with
   probability ~ exp(-d^2 / 2 sigma^2), legs placed uniformly inside the
   beads, and each leg becomes a 150-bp read carrying the alleles of ITS
   homolog. Mapped with `bwa mem -5SP`, these behave like real dip-C data:
   a leg is phased only if it overlaps a heterozygous SNP.

Usage:
  python simulate_reads.py --ref ref.fa.gz --vcf truth.phased.vcf.gz --out DIR
         [--hifi-cov 15] [--hic-pairs 600000] [--cells 20] [--contacts 15000]
"""
import argparse
import gzip
import os

import numpy as np

COMP = bytes.maketrans(b"ACGTN", b"TGCAN")


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def build_haps(seqs, vcf):
    haps = {c: [bytearray(s.encode()), bytearray(s.encode())] for c, s in seqs.items()}
    op = gzip.open if vcf.endswith(".gz") else open
    with op(vcf, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            t = ln.rstrip("\n").split("\t")
            c, p, r, alts, gt = t[0], int(t[1]) - 1, t[3], t[4].split(","), t[9].split(":")[0]
            al = [r] + alts
            g = gt.replace("/", "|").split("|")
            for h in (0, 1):
                haps[c][h][p] = ord(al[int(g[h])])
    return haps


def add_errors(seq, rng, sub, ins, dele):
    a = np.frombuffer(bytes(seq), dtype=np.uint8).copy()
    n = len(a)
    m = rng.random(n) < sub
    if m.any():
        a[m] = np.frombuffer(b"ACGT", dtype=np.uint8)[rng.integers(0, 4, m.sum())]
    if ins == 0 and dele == 0:
        return a.tobytes()
    r = rng.random(n)
    keep = r >= dele
    out = a[keep]
    ipos = np.nonzero(rng.random(len(out)) < ins)[0]
    if len(ipos):
        out = np.insert(out, ipos, np.frombuffer(b"ACGT", dtype=np.uint8)[rng.integers(0, 4, len(ipos))])
    return out.tobytes()


def rc(b):
    return b.translate(COMP)[::-1]


def fq(fh, name, seq, q):
    fh.write(b"@" + name.encode() + b"\n" + seq + b"\n+\n" + bytes([q]) * len(seq) + b"\n")


def sim_hifi(haps, rng, cov, out):
    chroms = list(haps)
    n = 0
    with gzip.open(out, "wb", compresslevel=1) as fo:
        for c in chroms:
            L = len(haps[c][0])
            for h in (0, 1):
                target, tot = cov * L, 0
                while tot < target:
                    ln = int(min(max(rng.lognormal(np.log(15000), 0.25), 5000), 30000))
                    s = int(rng.integers(0, max(1, L - ln)))
                    seq = bytes(haps[c][h][s:s + ln])
                    if rng.random() < 0.5:
                        seq = rc(seq)
                    seq = add_errors(seq, rng, 0.0008, 0.0001, 0.0001)
                    fq(fo, f"hifi_{n}", seq, ord("I"))
                    tot += ln
                    n += 1
    return n


def read150(haps, c, h, p, rng, L=150):
    clen = len(haps[c][h])
    p = int(min(max(p - L // 2, 0), clen - L))
    s = bytes(haps[c][h][p:p + L])
    if rng.random() < 0.5:
        s = rc(s)
    return add_errors(s, rng, 0.001, 0, 0)


def sim_hic(haps, rng, npairs, ptrans, out1, out2):
    chroms = list(haps)
    lens = np.array([len(haps[c][0]) for c in chroms], dtype=float)
    w = lens / lens.sum()
    with gzip.open(out1, "wb", compresslevel=1) as f1, gzip.open(out2, "wb", compresslevel=1) as f2:
        for i in range(npairs):
            ci = rng.choice(len(chroms), p=w)
            c = chroms[ci]
            L = int(lens[ci])
            h = int(rng.integers(0, 2))
            pa = int(rng.integers(0, L))
            if rng.random() < ptrans:
                others = [k for k in range(len(chroms)) if k != ci]
                cj = others[int(rng.integers(0, len(others)))]
                c2, h2 = chroms[cj], int(rng.integers(0, 2))
                pb = int(rng.integers(0, int(lens[cj])))
            else:
                c2 = c
                h2 = h if rng.random() < 0.99 else 1 - h
                while True:
                    s = np.exp(rng.uniform(np.log(1000), np.log(L)))
                    pb = int(pa + s if rng.random() < 0.5 else pa - s)
                    if 0 <= pb < L:
                        break
            fq(f1, f"hic_{i}/1", read150(haps, c, h, pa, rng), ord("F"))
            fq(f2, f"hic_{i}/2", read150(haps, c2, h2, pb, rng), ord("F"))


def sim_cell(haps, rng, ncontacts, bead=50000, sigma=0.5, pack=0.8):
    """Return list of (chrom, hap, pos, chrom, hap, pos) contacts for one cell.

    Territories (one per homolog, radius ~ length^(1/3)) are packed at random
    without overlap (centre distance >= pack * (r_i + r_j)) inside the smallest
    nucleus that fits them; smaller `pack` = more intermingling."""
    chains = []  # (chrom, hap, nbeads)
    for c in haps:
        for h in (0, 1):
            chains.append((c, h, int(np.ceil(len(haps[c][0]) / bead))))
    rts = [1.6 * (nb * bead / 6e6) ** (1 / 3) for _, _, nb in chains]
    R = 1.2 * sum(r ** 3 for r in rts) ** (1 / 3)
    order = np.argsort(rts)[::-1]
    while True:  # random sequential packing; grow the nucleus if it does not fit
        ctrs = {}
        for k in order:
            for _ in range(2000):
                c0 = rng.uniform(-R, R, 3)
                if np.linalg.norm(c0) > R - rts[k]:
                    continue
                if all(np.linalg.norm(c0 - ctrs[j]) >= pack * (rts[k] + rts[j]) for j in ctrs):
                    ctrs[k] = c0
                    break
            else:
                break
        if len(ctrs) == len(chains):
            break
        R *= 1.05
    coords, owner = [], []
    for k, (c, h, nb) in enumerate(chains):
        rt = rts[k]
        walk = np.cumsum(rng.normal(0, 0.45, (nb, 3)), axis=0)
        v = walk - walk.mean(0)
        r = np.linalg.norm(v, axis=1, keepdims=True) + 1e-9
        v = v * (rt * np.tanh(r / rt) / r)
        coords.append(v + ctrs[k])
        owner += [(k, i) for i in range(nb)]
    X = np.vstack(coords)
    n = len(X)
    iu, ju = np.triu_indices(n)
    d2 = ((X[iu] - X[ju]) ** 2).sum(1)
    w = np.exp(-d2 / (2 * sigma ** 2))
    w /= w.sum()
    pick = rng.choice(len(w), size=ncontacts, p=w)
    out = []
    for q in pick:
        legs = []
        for b in (iu[q], ju[q]):
            k, i = owner[b]
            c, h, _ = chains[k]
            L = len(haps[c][0])
            p = int(min(i * bead + rng.integers(0, bead), L - 1))
            legs.append((c, h, p))
        out.append((*legs[0], *legs[1]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--vcf", required=True, help="truth phased VCF")
    ap.add_argument("--out", required=True)
    ap.add_argument("--hifi-cov", type=float, default=15, help="HiFi coverage PER haplotype [15]")
    ap.add_argument("--hic-pairs", type=int, default=600000, help="bulk Hi-C read pairs [600000]")
    ap.add_argument("--hic-trans", type=float, default=0.1, help="fraction of inter-chromosomal bulk Hi-C pairs [0.1]")
    ap.add_argument("--cells", type=int, default=20, help="number of single cells [20]")
    ap.add_argument("--contacts", type=int, default=15000, help="contacts per cell [15000]")
    ap.add_argument("--pack", type=float, default=0.8,
                    help="territory packing: min centre distance / (r_i + r_j); smaller = more intermingling [0.8]")
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--skip-bulk", action="store_true", help="only simulate single cells")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    os.makedirs(os.path.join(a.out, "reads"), exist_ok=True)
    haps = build_haps(read_fasta(a.ref), a.vcf)
    if not a.skip_bulk:
        n = sim_hifi(haps, rng, a.hifi_cov, os.path.join(a.out, "reads", "hifi.fq.gz"))
        print(f"[sim] HiFi reads: {n}", flush=True)
        sim_hic(haps, rng, a.hic_pairs, a.hic_trans,
                os.path.join(a.out, "reads", "hic.R1.fq.gz"), os.path.join(a.out, "reads", "hic.R2.fq.gz"))
        print(f"[sim] bulk Hi-C pairs: {a.hic_pairs}", flush=True)
    for ci in range(1, a.cells + 1):
        cell = f"cell{ci:02d}"
        d = os.path.join(a.out, "cells", cell)
        os.makedirs(d, exist_ok=True)
        crng = np.random.default_rng([a.seed, ci])
        cons = sim_cell(haps, crng, a.contacts, pack=a.pack)
        ninter = 0
        with gzip.open(os.path.join(d, "R1.fq.gz"), "wb", compresslevel=1) as f1, \
                gzip.open(os.path.join(d, "R2.fq.gz"), "wb", compresslevel=1) as f2:
            for j, (c1, h1, p1, c2, h2, p2) in enumerate(cons):
                ninter += c1 != c2
                fq(f1, f"{cell}_{j}/1", read150(haps, c1, h1, p1, crng), ord("F"))
                fq(f2, f"{cell}_{j}/2", read150(haps, c2, h2, p2, crng), ord("F"))
        print(f"[sim] {cell}: {len(cons)} contacts, inter-chromosomal {100 * ninter / len(cons):.1f}%", flush=True)


if __name__ == "__main__":
    main()
