#!/usr/bin/env python3
"""Phase-3D stage 0: normalise a phased SNP file for genomic-leg phasing.

Keeps heterozygous bi-allelic SNPs only and UPPERCASES both alleles. Soft-masked references
(lowercase repeats, e.g. T2T-CHM13) often leak lowercase alleles into SNP files; reads are uppercase,
so a case-sensitive comparison would silently fail at those sites and bias the paternal/maternal
balance.

Input (auto-detected):
  * hickit-style phased SNP table:  chrom  pos(1-based)  allele_hap0(pat)  allele_hap1(mat)
  * phased VCF(.gz): GT 0|1 or 1|0 of the first (or --sample) sample; only phased ('|') het SNVs.
Output: chrom pos pat mat (TSV, gz if the name ends in .gz)

Usage: prep_snps.py IN OUT.txt.gz [--sample NAME]
"""
import argparse
import gzip


def op(p, m="rt"):
    return gzip.open(p, m) if p.endswith(".gz") else open(p, m)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--sample", default=None, help="VCF sample column name (default: first sample)")
    a = ap.parse_args()
    n_in = n_out = 0
    is_vcf = ".vcf" in a.inp
    si = 9
    with op(a.inp) as fh, op(a.out, "wt") as o:
        for ln in fh:
            if is_vcf:
                if ln.startswith("##"):
                    continue
                f = ln.rstrip("\n").split("\t")
                if ln.startswith("#"):
                    if a.sample:
                        si = f.index(a.sample)
                    continue
                n_in += 1
                ref, alts = f[3].upper(), f[4].upper().split(",")
                gt = f[si].split(":")[0]
                if "|" not in gt:
                    continue
                g = gt.split("|")
                if len(g) != 2 or g[0] == g[1] or "." in g:
                    continue
                al = [ref] + alts
                p, m = al[int(g[0])], al[int(g[1])]
                chrom, pos = f[0], f[1]
            else:
                f = ln.split()
                if len(f) < 4 or ln.startswith("#"):
                    continue
                n_in += 1
                chrom, pos, p, m = f[0], f[1], f[2].upper(), f[3].upper()
            if p != m and p in "ACGT" and m in "ACGT" and len(p) == 1 and len(m) == 1:
                o.write(f"{chrom}\t{pos}\t{p}\t{m}\n")
                n_out += 1
    print(f"[prep_snps] {n_in} input records -> {n_out} heterozygous uppercase SNPs -> {a.out}")


if __name__ == "__main__":
    main()
