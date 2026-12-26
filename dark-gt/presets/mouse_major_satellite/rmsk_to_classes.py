#!/usr/bin/env python3
"""Build a Dark-GT class BED from a RepeatMasker annotation (any genome).

Selects RepeatMasker elements by repeat name (or family) and relabels them with a class name, then
merges elements of the same class that are closer than --merge-gap bp into one array interval.
Typical use (mouse T2T / mm10): major satellite = GSAT_MM, minor satellite = SYNREP_MM / CENSAT_MC.

Input formats
  * RepeatMasker .out / .out.gz (3 header lines; columns: ... query(5) begin(6) end(7) ... repeat(10)
    class/family(11))
  * UCSC rmsk table / BED-like TSV with columns chrom start end name (use --bed)
Usage
  rmsk_to_classes.py genome.fa.out.gz --map GSAT_MM=majorSat --map SYNREP_MM=minorSat \
      --map CENSAT_MC=minorSat > classes.bed
The output is sorted, non-overlapping (overlaps resolved by --map order: earlier = wins).
"""
import argparse
import gzip
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rmsk", help="RepeatMasker .out(.gz) or BED-like file with --bed")
    ap.add_argument("--map", action="append", required=True,
                    help="REPEAT_NAME=class (repeated). Matches repeat name or class/family column")
    ap.add_argument("--bed", action="store_true", help="input is chrom start end name (0-based)")
    ap.add_argument("--merge-gap", type=int, default=1000, help="merge same-class elements closer than this [1000]")
    a = ap.parse_args()
    mp, order = {}, {}
    for i, m in enumerate(a.map):
        k, v = m.split("=", 1)
        mp[k] = v
        order.setdefault(v, i)
    op = gzip.open if a.rmsk.endswith(".gz") else open
    iv = []
    with op(a.rmsk, "rt") as fh:
        for ln in fh:
            f = ln.split()
            if a.bed:
                if len(f) < 4 or ln.startswith(("#", "track")):
                    continue
                c, s, e, names = f[0], int(f[1]), int(f[2]), [f[3]]
            else:
                if len(f) < 11 or not f[0].isdigit():
                    continue
                c, s, e, names = f[4], int(f[5]) - 1, int(f[6]), [f[9], f[10]] + f[10].split("/")
            cl = next((mp[n] for n in names if n in mp), None)
            if cl is not None:
                iv.append((c, s, e, cl))
    iv.sort()
    merged = []
    for c, s, e, cl in iv:
        if merged and merged[-1][0] == c and merged[-1][3] == cl and s - merged[-1][2] <= a.merge_gap:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([c, s, e, cl])
    # resolve overlaps between classes: earlier --map class wins
    merged.sort(key=lambda x: (x[0], x[1]))
    out = []
    for c, s, e, cl in merged:
        if out and out[-1][0] == c and s < out[-1][2]:
            pc, ps, pe, pcl = out[-1]
            if order[cl] < order[pcl]:
                out[-1][2] = s
                if out[-1][2] <= out[-1][1]:
                    out.pop()
            else:
                s = pe
                if s >= e:
                    continue
        out.append([c, s, e, cl])
    w = sys.stdout
    for c, s, e, cl in out:
        if e > s:
            w.write(f"{c}\t{s}\t{e}\t{cl}\n")


if __name__ == "__main__":
    main()
