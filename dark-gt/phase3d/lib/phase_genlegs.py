#!/usr/bin/env python3
"""Phase-3D stage 2: phase genomic legs directly from the reads over heterozygous SNPs.

For every PRIMARY alignment (not secondary/supplementary) with MAPQ >= --min-mapq of a read listed in
the genomic-leg table, the het SNPs inside its reference span are looked up; at each SNP the read base
(CIGAR-aware, base quality >= --min-bq) votes hap0 (pat) or hap1 (mat). Majority -> 0/1; a tie -> '.'.
This direct pileup is used instead of a contact-level phasing tool because dark-gen reads usually have
only ONE unique leg and are dropped by contact-cleaning steps.

The SAM may be the same alignment used by Dark-GT (structure built on the same genome) or a separate
alignment of the same reads to the structure's genome (bridge mode; reads are matched by name).

Input: SAM (.sam, .sam.gz, - for stdin) or BAM (needs pysam).
Output TSV (one line per wanted primary alignment, also those without SNPs, used for bridging):
  qname  chrom  start0  end0  mid  mapq  hap(0/1/.)  n_hap0  n_hap1
Usage: phase_genlegs.py ALN.sam.gz SNPS.txt.gz GENLEGS.tsv OUT.tsv [--min-mapq 30] [--min-bq 20]
"""
import argparse
import bisect
import gzip
import re
import sys
from collections import defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def sam_records(path):
    if path.endswith(".bam"):
        import pysam
        for r in pysam.AlignmentFile(path, "rb"):
            if r.is_unmapped:
                continue
            yield (r.query_name, r.flag, r.reference_name, r.reference_start + 1, r.mapping_quality,
                   r.cigarstring, r.query_sequence or "",
                   pysam.qualities_to_qualitystring(r.query_qualities) if r.query_qualities is not None else "")
        return
    fh = sys.stdin if path == "-" else (gzip.open(path, "rt") if path.endswith(".gz") else open(path))
    for ln in fh:
        if ln[0] == "@":
            continue
        f = ln.split("\t", 11)
        yield (f[0], int(f[1]), f[2], int(f[3]), int(f[4]), f[5], f[9], f[10])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sam")
    ap.add_argument("snps")
    ap.add_argument("genlegs")
    ap.add_argument("out")
    ap.add_argument("--min-mapq", type=int, default=30)
    ap.add_argument("--min-bq", type=int, default=20)
    a = ap.parse_args()
    sp, sa = defaultdict(list), defaultdict(list)
    with gzip.open(a.snps, "rt") if a.snps.endswith(".gz") else open(a.snps) as fh:
        rows = sorted((ln.split()[0], int(ln.split()[1]), ln.split()[2], ln.split()[3]) for ln in fh if ln.strip())
    for c, p, x, y in rows:
        sp[c].append(p)
        sa[c].append((x, y))
    want = set(ln.split("\t")[0] for ln in open(a.genlegs) if ln.strip())
    n = nph = 0
    with open(a.out, "w") as o:
        for q, fl, c, pos, mq, cig, seq, qual in sam_records(a.sam):
            if fl & 0x904 or mq < a.min_mapq or q not in want or cig == "*":
                continue
            # walk CIGAR: aligned (ref, query) blocks
            rp, qp, blocks = pos - 1, 0, []
            for ln_, op_ in CIG.findall(cig):
                L = int(ln_)
                if op_ in "M=X":
                    blocks.append((rp, qp, L))
                    rp += L
                    qp += L
                elif op_ in "DN":
                    rp += L
                elif op_ in "IS":
                    qp += L
            start0, end0 = pos - 1, rp
            v0 = v1 = 0
            ps = sp.get(c)
            if ps:
                lo = bisect.bisect_left(ps, start0 + 1)
                hi = bisect.bisect_right(ps, end0)
                for i in range(lo, hi):
                    r0 = ps[i] - 1
                    for br, bq, L in blocks:
                        if br <= r0 < br + L:
                            k = bq + r0 - br
                            if k < len(seq) and (not qual or qual == "*" or ord(qual[k]) - 33 >= a.min_bq):
                                b = seq[k].upper()
                                pa, ma = sa[c][i]
                                if b == pa:
                                    v0 += 1
                                elif b == ma:
                                    v1 += 1
                            break
            hap = "0" if v0 > v1 else ("1" if v1 > v0 else ".")
            nph += hap != "."
            o.write(f"{q}\t{c}\t{start0}\t{end0}\t{(start0 + end0) // 2 + 1}\t{mq}\t{hap}\t{v0}\t{v1}\n")
            n += 1
    print(f"[phase_genlegs] {n} primary alignments of {len(want)} genomic-leg reads; {nph} phased by SNPs")


if __name__ == "__main__":
    main()
