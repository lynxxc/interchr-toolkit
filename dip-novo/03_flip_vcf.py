#!/usr/bin/env python3
"""Dip-Novo step 3: correct phasing switches by swapping haplotypes inside regions.

A phasing switch error means that, from some point on, the alleles labelled
hap1 really belong to hap2 (and vice versa). The exact correction is therefore
to swap the two phased alleles of every genotype inside the switched segment:

    GT a|b  ->  b|a        (VCF mode; unphased a/b, homozygous and missing GTs are untouched)
    chrom pos x y  ->  chrom pos y x     (snps.txt mode)

No re-assembly or re-calling is needed, and 100% of the heterozygous sites in
the segment are flipped. Per-allele FORMAT fields (AD, ...) are not
haplotype-ordered and are left as they are.

Regions are BED (0-based, half-open): a site at 1-based POS is flipped when
start < POS <= end. Typical BED sources: compare_phasings.py
<prefix>.refined.bed (SNP-resolution) or 02b <prefix>.suggested_flips.bed (bin
resolution). The same tool can also PLANT a switch for testing (see tutorial).

Usage:
  03_flip_vcf.py --bed flips.bed --vcf in.vcf.gz --out out.vcf.gz      # bgzip + .tbi
  03_flip_vcf.py --bed flips.bed --snps in.snps.txt.gz --out out.snps.txt.gz
"""
import argparse
import bisect
import gzip
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import phaselib as pl  # noqa: E402


class Regions:
    def __init__(self, bed):
        self.r = {}
        for c, iv in pl.read_bed(bed).items():
            iv = sorted(iv)
            self.r[c] = ([s for s, _ in iv], [e for _, e in iv])
        self.hits = {f"{c}:{s}-{e}": 0 for c, (ss, ee) in self.r.items() for s, e in zip(ss, ee)}

    def find(self, c, pos):
        if c not in self.r:
            return None
        ss, ee = self.r[c]
        i = bisect.bisect_left(ss, pos) - 1  # regions with start < pos
        for k in range(i, -1, -1):
            if pos <= ee[k]:
                return f"{c}:{ss[k]}-{ee[k]}"
        return None


def flip_gt(gt):
    if "|" not in gt:
        return gt, False
    g = gt.split("|")
    if len(g) != 2 or g[0] == g[1]:
        return gt, False
    return f"{g[1]}|{g[0]}", True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bed", required=True, help="regions to flip (BED)")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--vcf", help="phased VCF(.gz)")
    g.add_argument("--snps", help="hickit snps.txt(.gz)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    R = Regions(a.bed)
    n_tot = n_flip = 0
    if a.vcf:
        import pysam
        tmp = a.out[:-3] if a.out.endswith(".gz") else a.out
        op = gzip.open if a.vcf.endswith(".gz") else open
        with op(a.vcf, "rt") as fh, open(tmp, "w") as fo:
            for ln in fh:
                if ln.startswith("##"):
                    fo.write(ln)
                    continue
                if ln.startswith("#"):
                    fo.write(f"##dip-novo_flip_vcf=<regions={os.path.basename(a.bed)}>\n")
                    fo.write(ln)
                    continue
                t = ln.rstrip("\n").split("\t")
                n_tot += 1
                reg = R.find(t[0], int(t[1]))
                if reg:
                    for si in range(9, len(t)):  # every sample column
                        v = t[si].split(":")
                        v[0], ch = flip_gt(v[0])
                        if ch:
                            t[si] = ":".join(v)
                            n_flip += 1
                            R.hits[reg] += 1
                fo.write("\t".join(t) + "\n")
        if a.out.endswith(".gz"):
            pysam.tabix_index(tmp, preset="vcf", force=True)  # writes tmp.gz (+ .tbi), removes tmp
    else:
        op = gzip.open if a.snps.endswith(".gz") else open
        wo = gzip.open if a.out.endswith(".gz") else open
        with op(a.snps, "rt") as fh, wo(a.out, "wt") as fo:
            for ln in fh:
                t = ln.rstrip("\n").split("\t")
                n_tot += 1
                reg = R.find(t[0], int(t[1]))
                if reg:
                    t[2], t[3] = t[3], t[2]
                    n_flip += 1
                    R.hits[reg] += 1
                fo.write("\t".join(t) + "\n")
    print(f"[flip] {n_tot} records, {n_flip} haplotype-swapped -> {a.out}", file=sys.stderr)
    for k, v in R.hits.items():
        print(f"[flip]   {k}: {v} sites swapped", file=sys.stderr)


if __name__ == "__main__":
    main()
