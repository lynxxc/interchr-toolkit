#!/usr/bin/env python3
"""Convert a phased VCF into the hickit SNP file `snps.txt.gz`.

Output format (tab-separated, no header, 1-based):
    chrom  pos  allele_on_hap1  allele_on_hap2

Only PHASE-INFORMATIVE sites are kept:
  * the genotype must be phased ('a|b'); unphased 'a/b' is dropped unless the
    VCF is a dipcall VCF (dipcall writes every GT as hap1|hap2 anyway);
  * both haplotypes called (no '.'), heterozygous (a != b);
  * biallelic by default: one allele must be REF (drop 1|2 both-ALT sites;
    --multiallelic keeps them);
  * single-nucleotide alleles only (indels are written to --all-out if given).

Homozygous ALT ('1|1') and half-called ('1|.') sites are dropped on purpose:
they carry no phase information and would inject spurious heterozygous sites
into hickit's phasing.

--blocks largest (useful for read-based phasers such as HapCUT2): keep only
the largest phase block (PS tag) per chromosome, because the relative phase
of different blocks is arbitrary. The default `all` keeps every phased site
(correct for dipcall, whose phasing is chromosome-scale).

Usage:
  vcf_to_snps.py phased.vcf.gz snps.txt.gz [--multiallelic] [--blocks all|largest] [--all-out all.txt.gz]
"""
import argparse
import gzip
import sys
from collections import Counter, defaultdict


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vcf")
    ap.add_argument("out", help="output snps.txt.gz")
    ap.add_argument("--multiallelic", action="store_true", help="also keep both-ALT het sites (1|2)")
    ap.add_argument("--blocks", choices=["all", "largest"], default="all",
                    help="keep all phased sites [all] or only the largest PS block per chromosome")
    ap.add_argument("--allow-unphased", action="store_true",
                    help="treat 'a/b' as 'a|b' (only correct for dipcall-style VCFs)")
    ap.add_argument("--all-out", help="optional: also write all phase-informative sites incl. indels")
    a = ap.parse_args()

    rows = []  # (chrom, pos, a1, a2, ps)
    n_rec = 0
    op = gzip.open if a.vcf.endswith(".gz") else open
    with op(a.vcf, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            n_rec += 1
            t = ln.rstrip("\n").split("\t")
            fmt = t[8].split(":")
            val = t[9].split(":")
            gt = val[0]
            if "|" in gt:
                g = gt.split("|")
            elif "/" in gt and a.allow_unphased:
                g = gt.split("/")
            else:
                continue
            if len(g) != 2 or "." in g or g[0] == g[1]:
                continue
            if not a.multiallelic and g[0] != "0" and g[1] != "0":
                continue
            al = [t[3]] + t[4].split(",")
            try:
                a1, a2 = al[int(g[0])], al[int(g[1])]
            except (IndexError, ValueError):
                continue
            ps = val[fmt.index("PS")] if "PS" in fmt and fmt.index("PS") < len(val) else "."
            rows.append((t[0], int(t[1]), a1, a2, ps))

    if a.blocks == "largest":
        cnt = defaultdict(Counter)
        for c, p, a1, a2, ps in rows:
            if len(a1) == 1 and len(a2) == 1:
                cnt[c][ps] += 1
        best = {c: k.most_common(1)[0][0] for c, k in cnt.items()}
        for c, k in cnt.items():
            print(f"[vcf_to_snps] {c}: {len(k)} phase block(s); keeping PS={best[c]} "
                  f"({k[best[c]]}/{sum(k.values())} SNPs)", file=sys.stderr)
        rows = [r for r in rows if best.get(r[0]) == r[4]]

    nsnp = 0
    with gzip.open(a.out, "wt") as fo:
        for c, p, a1, a2, _ in rows:
            if len(a1) == 1 and len(a2) == 1:
                fo.write(f"{c}\t{p}\t{a1}\t{a2}\n")
                nsnp += 1
    if a.all_out:
        with gzip.open(a.all_out, "wt") as fo:
            for c, p, a1, a2, _ in rows:
                fo.write(f"{c}\t{p}\t{a1}\t{a2}\n")
    print(f"[vcf_to_snps] {a.vcf}: {n_rec} records -> {nsnp} phased het SNPs -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
