#!/usr/bin/env python3
"""Dip-Novo step 5: per-cell QC table for the 3D structures.

For every <dir>/<cell>/ written by 04_structure.sh it reports
  sex                 auto-detected (or forced) sex
  contacts            contacts after hickit filtering/dedup (contacts.pairs.gz)
  intra_pct           % intra-chromosomal contacts
  leg_phased_frac     fraction of contact legs phased directly by a het SNP
  contact_any_phased  fraction of contacts with >= 1 phased leg
  impute_conf_frac    fraction of contacts whose haplotype is confidently imputed
                      (best of the 4 haplotype combinations >= --impute-thres)
  particles           particles in replicate 1 after clean3
  rms_rmsd            RMS RMSD across replicates from `dip-c align`
                      (structural reproducibility; dip-c distance units)
  pass                rms_rmsd < --max-rmsd   (standard dip-C filter: 1.5)

Usage: 05_qc.py --dir OUT/structures [--max-rmsd 1.5] [--out OUT/structures/qc.tsv]
"""
import argparse
import glob
import gzip
import os
import re


def pairs_stats(path, thres=None):
    n = intra = legs_ph = any_ph = conf = 0
    with gzip.open(path, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            t = ln.rstrip("\n").split("\t")
            n += 1
            intra += t[1] == t[3]
            p1, p2 = t[7] != ".", t[8] != "."
            legs_ph += p1 + p2
            any_ph += p1 or p2
            if thres is not None and len(t) >= 13:
                if max(float(x) for x in t[9:13]) >= thres:
                    conf += 1
    return n, intra, legs_ph, any_ph, conf


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True, help="structures directory from 04_structure.sh")
    ap.add_argument("--max-rmsd", type=float, default=1.5)
    ap.add_argument("--impute-thres", type=float, default=0.75)
    ap.add_argument("--out", help="output TSV [<dir>/qc.tsv]")
    a = ap.parse_args()
    out = a.out or os.path.join(a.dir, "qc.tsv")
    rows = []
    for d in sorted(glob.glob(os.path.join(a.dir, "*", ""))):
        cell = os.path.basename(os.path.normpath(d))
        cp = os.path.join(d, "contacts.pairs.gz")
        if not os.path.exists(cp):
            continue
        sex = open(os.path.join(d, "sex.txt")).read().strip() if os.path.exists(os.path.join(d, "sex.txt")) else "NA"
        n, intra, lp, ap_, _ = pairs_stats(cp)
        ip = os.path.join(d, "impute.pairs.gz")
        conf = pairs_stats(ip, a.impute_thres)[4] if os.path.exists(ip) else 0
        rms = float("nan")
        rf = os.path.join(d, "rms.txt")
        if os.path.exists(rf):
            nums = re.findall(r"RMS RMSD[^0-9.\-]*([0-9.eE+\-]+)", open(rf).read())
            if nums:
                rms = float(nums[-1])
        clean = sorted(glob.glob(os.path.join(d, "3dg", "*.1.clean.3dg")))
        npart = sum(1 for _ in open(clean[0])) if clean else 0
        rows.append(dict(cell=cell, sex=sex, contacts=n,
                         intra_pct=round(100 * intra / n, 2) if n else 0,
                         leg_phased_frac=round(lp / (2 * n), 4) if n else 0,
                         contact_any_phased=round(ap_ / n, 4) if n else 0,
                         impute_conf_frac=round(conf / n, 4) if n else 0,
                         particles=npart, rms_rmsd=round(rms, 4),
                         **{"pass": int(rms == rms and rms < a.max_rmsd)}))
    cols = ["cell", "sex", "contacts", "intra_pct", "leg_phased_frac", "contact_any_phased",
            "impute_conf_frac", "particles", "rms_rmsd", "pass"]
    with open(out, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(str(r[c]) for c in cols) + "\n")
            print("  " + "  ".join(f"{c}={r[c]}" for c in cols))
    npass = sum(r["pass"] for r in rows)
    print(f"[qc] {npass}/{len(rows)} cells pass RMS RMSD < {a.max_rmsd} -> {out}")


if __name__ == "__main__":
    main()
