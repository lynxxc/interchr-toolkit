#!/usr/bin/env python3
"""Helper -- per-bin CpG density from a FASTA, written as a bedGraph.

CpG density of a window = (number of 'CG' dinucleotides whose C lies in the
window) / (number of non-N bases in the window).  Case is ignored (soft-masked
sequence counts).  Windows with less than --min-acgt of their length as
A/C/G/T are skipped (no line written), so assembly gaps never masquerade as
CpG-poor sequence.

CpG density is a convenient A/B-compartment proxy: gene-rich, active (A)
chromatin is CpG-rich.  Use the same bin size as the intergroup analysis, or a
finer one (cpg_saddle.py averages finer tracks into analysis bins).

Example:
    python cpg_density.py --fasta genome.fa --chrom-sizes genome.chrom.sizes \
        --window 2500000 --out cpg_2.5Mb.bedGraph
"""
import argparse
import gzip

import iglib


def fasta_records(path):
    op = gzip.open if path.endswith(".gz") else open
    name, chunks = None, []
    with op(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                name = line[1:].split()[0].decode()
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, b"".join(chunks)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="FASTA (optionally .gz)")
    ap.add_argument("--window", type=int, required=True, help="window size (bp)")
    ap.add_argument("--chrom-sizes", default=None,
                    help="restrict to (and order by) these chromosomes")
    ap.add_argument("--min-acgt", type=float, default=0.5)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    want = None
    if a.chrom_sizes:
        want = [l.split()[0] for l in open(a.chrom_sizes) if l.strip()
                and not l.startswith("#")]
    out = []
    for name, seq in fasta_records(a.fasta):
        if want is not None and name not in want:
            continue
        seq = seq.upper()
        L = len(seq)
        n_win = 0
        for s in range(0, L, a.window):
            e = min(s + a.window, L)
            w = seq[s:e]
            acgt = e - s - w.count(b"N")
            if acgt < a.min_acgt * (e - s) or acgt == 0:
                continue
            # include one base past the window so a CG straddling the right edge
            # is counted in the window holding its C
            cg = seq[s:min(e + 1, L)].count(b"CG")
            out.append((name, s, e, cg / acgt))
            n_win += 1
        iglib.log(f"  {name}: {L:,} bp, {n_win} windows")
    if want is not None:
        rank = {c: i for i, c in enumerate(want)}
        out.sort(key=lambda r: (rank[r[0]], r[1]))
    with open(a.out, "w") as fh:
        for r in out:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.6g}\n")
    iglib.log(f"wrote {len(out)} windows -> {a.out}")


if __name__ == "__main__":
    main()
