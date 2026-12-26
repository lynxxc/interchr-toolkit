#!/usr/bin/env python3
"""Compare two phasings (e.g. path A = hifiasm/dipcall vs path B = HapCUT2).

For every heterozygous SNP present in both snps.txt.gz files (same position,
same allele pair) we record whether A's hap1 allele equals B's hap1 allele
("agree") or B's hap2 allele ("disagree").

Per chromosome the MAJORITY orientation is the consensus (hap labels are
arbitrary per chromosome, so a whole-chromosome swap is not an error). Then:

* bin table (default 2 Mb bins): a bin is FLIPPED when its majority is the
  minority orientation of the chromosome and it holds >= --min-snps shared
  SNPs (the original cross-check rule);
* switch statistics: number of orientation changes between consecutive shared
  SNPs (raw switch count; an isolated single-SNP flip counts as 2) and the
  concordance = fraction of SNPs in the consensus orientation;
* discordant segments: maximal runs of minority-orientation SNPs found by the
  maximum-subarray algorithm (score +1 minority / -1 consensus, >= --min-score),
  i.e. long switch errors at SNP resolution (BED);
* optional SNP-level REFINEMENT of coarse regions (--refine-bed, e.g. the
  suggested_flips.bed from step 2): each region is padded by --pad bp, the
  consensus is anchored on SNPs OUTSIDE the regions of that chromosome, and
  the maximum-subarray over the minority run gives the exact interval to flip
  (between the outermost discordant SNPs). Output: <prefix>.refined.bed, ready
  for flip_vcf.py.

Usage:
  compare_phasings.py A.snps.txt.gz B.snps.txt.gz --out-prefix cmp/AvsB [--bin 2000000]
                      [--refine-bed suggested_flips.bed --pad 2000000]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import phaselib as pl  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("snps_a")
    ap.add_argument("snps_b")
    ap.add_argument("--labels", nargs=2, default=["A", "B"])
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--bin", type=int, default=2_000_000, help="bin size in bp [2000000]")
    ap.add_argument("--min-snps", type=int, default=20, help="min shared SNPs for a bin to be called flipped [20]")
    ap.add_argument("--min-score", type=float, default=20, help="min max-subarray score for a discordant segment [20]")
    ap.add_argument("--refine-bed", help="BED of coarse regions to refine at SNP resolution")
    ap.add_argument("--pad", type=int, default=None, help="padding around --refine-bed regions [= --bin]")
    a = ap.parse_args()
    pad = a.bin if a.pad is None else a.pad
    os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)), exist_ok=True)
    la, lb = a.labels

    A, B = pl.load_snps(a.snps_a), pl.load_snps(a.snps_b)
    sh = pl.shared_orientation(A, B)
    refine = pl.read_bed(a.refine_bed) if a.refine_bed else {}

    summ, bins, segs_out, refined = [], [], [], []
    for c in sorted(sh, key=lambda x: (len(x), x)):
        pos, agr = sh[c]
        cons = pl.chrom_consensus(agr)
        minority = agr != cons
        nsw = int((agr[1:] != agr[:-1]).sum())
        nflip = 0
        b = pos // a.bin
        for j in np.unique(b):
            m = b == j
            nd = int(minority[m].sum())
            n = int(m.sum())
            flipped = int(nd > n - nd and n >= a.min_snps)
            nflip += flipped
            bins.append((c, int(j), int(j * a.bin), int((j + 1) * a.bin), n, n - nd, nd, round(nd / n, 4), flipped))
        segs = pl.discordant_segments(pos, agr, cons, a.min_score)
        for i, k, n, nm in segs:
            segs_out.append((c, int(pos[i]) - 1, int(pos[k]), n, nm))
        summ.append((c, len(pos), round(1 - minority.mean(), 5), nsw, nflip, len(segs),
                     "same" if cons else "swapped"))
        # SNP-level refinement of coarse regions
        if c in refine:
            inside = np.zeros(len(pos), bool)
            for s, e in refine[c]:
                inside |= (pos > s) & (pos <= e)
            cons_out = pl.chrom_consensus(agr, ~inside)
            for s, e in refine[c]:
                lo, hi = max(0, s - pad), e + pad
                w = (pos > lo) & (pos <= hi)
                idx = np.nonzero(w)[0]
                if len(idx) == 0:
                    refined.append((c, s, e, "no_shared_snps_kept_coarse", 0, 0))
                    continue
                score = np.where(agr[idx] != cons_out, 1.0, -1.0)
                best, i, k = pl.max_subarray(score)
                if best <= 0:
                    refined.append((c, s, e, "no_discordance_kept_coarse", 0, 0))
                    continue
                # BED interval (rs, re_]: from just after the last concordant SNP before the run
                # to the last discordant SNP; a run touching the window edge extends to that edge
                rs = int(pos[idx[i - 1]]) if i > 0 else lo
                re_ = int(pos[idx[k]]) if k < len(idx) - 1 else hi
                nm = int((agr[idx[i:k + 1]] != cons_out).sum())
                refined.append((c, rs, re_, "refined", k - i + 1, nm))

    pre = a.out_prefix
    with open(pre + ".summary.tsv", "w") as fo:
        fo.write(f"chrom\tn_shared\tconcordance\tn_switches_raw\tn_flipped_bins\tn_discordant_segments\t{lb}_vs_{la}_orientation\n")
        for r in summ:
            fo.write("\t".join(map(str, r)) + "\n")
    with open(pre + ".bins.tsv", "w") as fo:
        fo.write("chrom\tbin\tstart\tend\tn_shared\tn_consensus\tn_minority\tfrac_minority\tflipped\n")
        for r in bins:
            fo.write("\t".join(map(str, r)) + "\n")
    with open(pre + ".discordant_segments.bed", "w") as fo:
        for r in segs_out:
            fo.write("\t".join(map(str, r)) + "\n")
    if a.refine_bed:
        with open(pre + ".refined.bed", "w") as fo:
            for r in refined:
                fo.write("\t".join(map(str, r)) + "\n")

    tot = sum(r[1] for r in summ)
    conc = sum(r[1] * r[2] for r in summ) / tot if tot else float("nan")
    print(f"[compare] {la} vs {lb}: {tot} shared het SNPs, anchored concordance {conc:.4f}, "
          f"flipped {a.bin // 1000}kb bins: {sum(r[4] for r in summ)}, discordant segments: {len(segs_out)}")
    for r in summ:
        print(f"  {r[0]}\tshared={r[1]}\tconc={r[2]}\tswitches={r[3]}\tflipped_bins={r[4]}\tsegments={r[5]}")
    for r in segs_out:
        print(f"  discordant segment {r[0]}:{r[1] + 1}-{r[2]}  ({r[3]} SNPs, {r[4]} minority)")
    for r in refined:
        print(f"  refined {r[0]}:{r[1]}-{r[2]}  [{r[3]}; {r[4]} SNPs in run, {r[5]} discordant]")


if __name__ == "__main__":
    main()
