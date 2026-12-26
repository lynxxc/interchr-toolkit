#!/usr/bin/env python3
"""Build the committed Dip-Novo example genome (run once by the maintainers).

What it does
------------
1. Cuts four gap-free slices out of a public GRCh38 FASTA and renames them so
   they look like a tiny human genome:

       chr1 <- GRCh38 chr1:30,000,001-36,000,000   (6 Mb)
       chr2 <- GRCh38 chr2:60,000,001-64,000,000   (4 Mb)
       chr3 <- GRCh38 chr3:40,000,001-43,000,000   (3 Mb)
       chrX <- GRCh38 chrX:70,000,001-73,000,000   (3 Mb)

   The sample is FEMALE (two copies of chrX, no chrY).
2. Simulates a diploid individual on top of it: heterozygous SNPs at a rate
   of ~1/400 bp (random phase 0|1 or 1|0) plus a few homozygous-ALT SNPs
   (~1/4000 bp; these carry no phase information and must be dropped later).
3. Writes
       ref.fa.gz             bgzip-compressed reference slice
       truth.phased.vcf.gz   the true phased genotypes (bgzip + .tbi)
       demo_switch.bed       the phasing switch that the tutorial plants

Everything downstream (HiFi reads, bulk Hi-C reads, single cells) is
simulated deterministically from these files by simulate_reads.py.

Usage:  python make_example.py --grch38 GRCh38.fa --out example_data/dip-novo
(needs samtools-indexed GRCh38 FASTA and pysam)
"""
import argparse
import os

import numpy as np
import pysam

SLICES = [("chr1", "chr1", 30_000_000, 36_000_000),
          ("chr2", "chr2", 60_000_000, 64_000_000),
          ("chr3", "chr3", 40_000_000, 43_000_000),
          ("chrX", "chrX", 70_000_000, 73_000_000)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--grch38", required=True, help="GRCh38 FASTA with .fai")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--het-rate", type=float, default=1 / 400)
    ap.add_argument("--homalt-rate", type=float, default=1 / 4000)
    ap.add_argument("--seed", type=int, default=2024)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    os.makedirs(a.out, exist_ok=True)
    fa = pysam.FastaFile(a.grch38)

    ref_path = os.path.join(a.out, "ref.fa")
    vcf_txt = os.path.join(a.out, "truth.phased.vcf")
    seqs = {}
    with open(ref_path, "w") as fo:
        for name, src, s, e in SLICES:
            seq = fa.fetch(src, s, e).upper()
            assert "N" not in seq, f"slice {src}:{s}-{e} contains N"
            seqs[name] = seq
            fo.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fo.write(seq[i:i + 60] + "\n")

    bases = np.array(list("ACGT"))
    with open(vcf_txt, "w") as fo:
        fo.write("##fileformat=VCFv4.2\n")
        fo.write("##source=dip-novo make_example.py (simulated)\n")
        for name, *_ in SLICES:
            fo.write(f"##contig=<ID={name},length={len(seqs[name])}>\n")
        fo.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fo.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        for name, *_ in SLICES:
            L = len(seqs[name])
            n_het = rng.binomial(L, a.het_rate)
            n_hom = rng.binomial(L, a.homalt_rate)
            pos = rng.choice(np.arange(200, L - 200), size=n_het + n_hom, replace=False)
            kind = np.array([1] * n_het + [2] * n_hom)
            order = np.argsort(pos)
            pos, kind = pos[order], kind[order]
            for p, k in zip(pos, kind):
                r = seqs[name][p]
                alt = rng.choice(bases[bases != r])
                if k == 1:
                    gt = "0|1" if rng.random() < 0.5 else "1|0"
                else:
                    gt = "1|1"
                fo.write(f"{name}\t{p + 1}\t.\t{r}\t{alt}\t60\tPASS\t.\tGT\t{gt}\n")
    pysam.tabix_compress(ref_path, ref_path + ".gz", force=True)  # bgzip
    os.remove(ref_path)
    pysam.tabix_index(vcf_txt, preset="vcf", force=True)  # -> .vcf.gz + .tbi
    with open(os.path.join(a.out, "demo_switch.bed"), "w") as fo:
        fo.write("chr1\t4350000\t6000000\tplanted_switch_demo\n")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
