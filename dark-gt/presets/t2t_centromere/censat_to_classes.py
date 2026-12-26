#!/usr/bin/env python3
"""Convert a T2T-CHM13 cenSat annotation BED (UCSC "censat" track, v2.0/v2.1) into a Dark-GT class BED.

The cenSat 4th column is a structured name, e.g.
    hor_1_5(S1C1/5/19H1L)   active alpha-satellite HOR (the 'L' = live/active suffix)
    hor_9_2(S2C9H1d.1)      inactive HOR             dhor_X_1(...)  divergent HOR
    mon_X_1                 monomeric alpha          hsat2_1_3(A1,B) / hsat3_9_1(B3)  HSat2 / HSat3
    bsat_.. gsat_.. hsat1A_.. hsat1B_.. censat_.. rDNA_13_1  ct_1_1(p_arm) (centromere transition)
Each interval is relabelled with a single class name (column 4):
    alphaHOR_active alphaHOR_inactive alphaHOR_divergent alpha_mono bsat gsat HSat1 HSat1A HSat1B
    HSat2 HSat3 HSat4 HSat5 rDNA ct censat tar other_cen
and adjacent intervals of the same class are merged. Pair the output with classes.tsv in this
directory (active HOR / HSat2 / HSat3 / rDNA = anchors, ct = genome, the rest = exclude).

Usage: censat_to_classes.py censat.bed[.gz] > classes.bed
"""
import argparse
import gzip
import re
import sys


def repclass(lab):
    if lab.startswith("hor_"):
        inner = lab.rsplit("(", 1)[-1].split(")")[0] if "(" in lab else ""
        return "alphaHOR_active" if inner.endswith("L") else "alphaHOR_inactive"
    for pre, cl in (("dhor_", "alphaHOR_divergent"), ("mon_", "alpha_mono"), ("bsat", "bsat"),
                    ("gsat", "gsat"), ("hsat1A", "HSat1A"), ("hsat1B", "HSat1B"), ("hsat1", "HSat1"),
                    ("hsat2", "HSat2"), ("hsat3", "HSat3"), ("hsat4", "HSat4"), ("hsat5", "HSat5"),
                    ("rDNA", "rDNA"), ("ct", "ct"), ("censat", "censat"), ("tar", "tar")):
        if lab.startswith(pre):
            return cl
    return "other_cen"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bed", help="cenSat BED (.gz ok)")
    ap.add_argument("--no-merge", action="store_true", help="do not merge adjacent same-class intervals")
    a = ap.parse_args()
    op = gzip.open if a.bed.endswith(".gz") else open
    rows = []
    with op(a.bed, "rt") as fh:
        for ln in fh:
            if re.match(r"^(#|track|browser)", ln) or not ln.strip():
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            rows.append((f[0], int(f[1]), int(f[2]), repclass(f[3])))
    rows.sort()
    out = []
    for r in rows:
        if out and not a.no_merge and out[-1][0] == r[0] and out[-1][3] == r[3] and out[-1][2] >= r[1]:
            out[-1] = (r[0], out[-1][1], max(out[-1][2], r[2]), r[3])
        else:
            out.append(r)
    w = sys.stdout
    for c, s, e, cl in out:
        w.write(f"{c}\t{s}\t{e}\t{cl}\n")


if __name__ == "__main__":
    main()
