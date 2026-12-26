#!/usr/bin/env python3
"""Compare Dark-GT outputs on the simulated example data with the simulation truth.

  evaluate.py calls --truth T.truth.tsv.gz --contacts NAME.contacts.tsv.gz --classes classes.tsv
              [--rename bsat=betaSat] [--level o95] [--min recall=0.9 ...] [--json out.json]
      dark-gen recall / precision / chromosome-call accuracy, rDNA aggregate behaviour,
      PCR-duplicate removal, dark-dark recall.
  evaluate.py phase --truth T.truth.tsv.gz --phased phased_contacts.tsv [--min accuracy=0.9 ...]
      haplotype accuracy of direct and final (imputed + cleaned) genomic-leg phasing.
Each --min KEY=VALUE is checked (metric >= VALUE); --max KEY=VALUE checks metric <= VALUE.
Exit status 1 if any check fails.
"""
import argparse
import gzip
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "dark-gt", "lib"))
from classtable import ClassTable  # noqa: E402


def read_truth(path, rename):
    T = {}
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            r = dict(zip(hdr, ln.rstrip("\n").split("\t")))
            for k in ("r1_class", "r2_class"):
                r[k] = rename.get(r[k], r[k])
            T[r["qname"]] = r
    return T


def check(metrics, mins, maxs):
    ok = True
    for spec, op in [(m, ">=") for m in mins] + [(m, "<=") for m in maxs]:
        k, v = spec.split("=")
        val = metrics.get(k)
        good = val is not None and (val >= float(v) if op == ">=" else val <= float(v))
        ok &= good
        print(f"  [{'PASS' if good else 'FAIL'}] {k} = {val} (required {op} {v})")
    return ok


def calls(a):
    CT = ClassTable(a.classes)
    rename = dict(x.split("=") for x in (a.rename or []))
    T = read_truth(a.truth, rename)
    anchors = set(CT.anchors)

    def kind(lab):
        return "dark" if lab in anchors else ("gen" if lab in ("genome", "ct") else "excl")

    def expected_call(cls, chrom):
        wl = CT.resolve.get(cls)
        if wl is None:
            return "AMB"
        return chrom if (wl == "ALL" or chrom in wl) else "AMB"

    truth_dg = {}
    truth_dd = {}
    for q, r in T.items():
        k1, k2 = kind(r["r1_class"]), kind(r["r2_class"])
        if {k1, k2} == {"dark", "gen"}:
            d = "r1" if k1 == "dark" else "r2"
            truth_dg[q] = (r[f"{d}_class"], r[f"{d}_chr"])
        elif k1 == k2 == "dark":
            truth_dd[q] = ((r["r1_class"], r["r1_chr"]), (r["r2_class"], r["r2_chr"]))
    C = {}
    with gzip.open(a.contacts, "rt") as fh:
        hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        for ln in fh:
            r = dict(zip(hdr, ln.rstrip("\n").split("\t")))
            C[r["qname"]] = r
    lv = a.level
    m = {}
    called_dg = {q: r for q, r in C.items() if r["type"].endswith("-gen")}
    nd = [q for q in truth_dg if T[q]["dup"] == "0"]
    hit = [q for q in nd if q in called_dg and called_dg[q]["dark_class"] == truth_dg[q][0]]
    m["darkgen_truth"] = len(nd)
    m["darkgen_called"] = len(called_dg)
    m["darkgen_recall"] = round(len(hit) / max(len(nd), 1), 4)
    good = [q for q, r in called_dg.items() if q in truth_dg and truth_dg[q][0] == r["dark_class"]]
    m["darkgen_precision"] = round(len(good) / max(len(called_dg), 1), 4)
    # chromosome calls
    res_ok = res_n = res_total = amb_ok = amb_n = 0
    per = defaultdict(lambda: [0, 0, 0])
    for q in good:
        cls, chrom = truth_dg[q]
        exp = expected_call(cls, chrom)
        call = called_dg[q][f"call_{lv}"]
        if exp == "AMB":
            amb_n += 1
            amb_ok += call in ("AMB", "None")
        else:
            res_total += 1
            per[cls][0] += 1
            if call not in ("AMB", "None"):
                res_n += 1
                per[cls][1] += 1
                res_ok += call == exp
                per[cls][2] += call == exp
    m["chrcall_rate"] = round(res_n / max(res_total, 1), 4)
    m["chrcall_accuracy"] = round(res_ok / max(res_n, 1), 4)
    if amb_n:
        m["aggregate_class_amb_fraction"] = round(amb_ok / amb_n, 4)
    for cls, (n, c, ok) in per.items():
        m[f"chrcall_rate_{cls}"] = round(c / max(n, 1), 4)
        m[f"chrcall_accuracy_{cls}"] = round(ok / max(c, 1), 4)
    # duplicates: each planted group (original + copies) must keep exactly one contact
    groups = defaultdict(list)
    for q, r in T.items():
        if r["dup"] == "1" and q in truth_dg:
            groups[r["dupof"]].append(q)
    g_ok = g_n = 0
    for orig, dups in groups.items():
        mem = [orig] + dups
        if all(x in called_dg for x in mem):
            g_n += 1
            g_ok += sum(called_dg[x]["dup"] == "0" for x in mem) == 1
    in_group = {x for o, d in groups.items() for x in [o] + d}
    fd = [q for q in called_dg if q not in in_group and called_dg[q]["dup"] == "1"]
    m["dup_groups_tested"] = g_n
    m["dup_groups_correct_fraction"] = round(g_ok / max(g_n, 1), 4)
    m["false_dup_fraction"] = round(len(fd) / max(len(called_dg), 1), 4)
    # dark-dark
    dd_n = dd_ok = 0
    for q, ((c1, h1), (c2, h2)) in truth_dd.items():
        if T[q]["dup"] != "0":
            continue
        e1, e2 = expected_call(c1, h1), expected_call(c2, h2)
        if "AMB" in (e1, e2) or (c1 == c2 and e1 == e2):
            continue
        dd_n += 1
        r = C.get(q)
        if r and r["type"] == "dark-dark":
            got = sorted([(r["dark_class"], r[f"call_{lv}"]), (r["part_class"], r[f"part_call_{lv}"])])
            dd_ok += got == sorted([(c1, e1), (c2, e2)])
    m["darkdark_truth"] = dd_n
    m["darkdark_recall"] = round(dd_ok / max(dd_n, 1), 4)
    return m


def phase(a):
    T = read_truth(a.truth, {})
    m = {}
    n = d_n = d_ok = f_n = f_ok = 0
    for ln in open(a.phased):
        f = ln.rstrip("\n").split("\t")
        if f[0] == "qname":
            continue
        r = T.get(f[0])
        if r is None:
            continue
        n += 1
        g = "r1" if r["r1_class"] in ("genome", "ct") else "r2"
        th = {"pat": "0", "mat": "1"}[r[f"{g}_hom"]]
        if f[5] in ("0", "1"):
            d_n += 1
            d_ok += f[5] == th
        if f[8] in ("0", "1"):
            f_n += 1
            f_ok += f[8] == th
    m["contacts"] = n
    m["direct_phased_fraction"] = round(d_n / max(n, 1), 4)
    m["direct_accuracy"] = round(d_ok / max(d_n, 1), 4)
    m["final_phased_fraction"] = round(f_n / max(n, 1), 4)
    m["final_accuracy"] = round(f_ok / max(f_n, 1), 4)
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("calls")
    c.add_argument("--truth", required=True)
    c.add_argument("--contacts", required=True)
    c.add_argument("--classes", required=True)
    c.add_argument("--rename", action="append")
    c.add_argument("--level", default="o95")
    p = sub.add_parser("phase")
    p.add_argument("--truth", required=True)
    p.add_argument("--phased", required=True)
    for s in (c, p):
        s.add_argument("--min", action="append", default=[])
        s.add_argument("--max", action="append", default=[])
        s.add_argument("--json", default=None)
        s.add_argument("--label", default="")
    a = ap.parse_args()
    m = calls(a) if a.cmd == "calls" else phase(a)
    print(f"== {a.label or a.cmd}: " + "  ".join(f"{k}={v}" for k, v in m.items()))
    if a.json:
        json.dump(m, open(a.json, "w"), indent=1)
    sys.exit(0 if check(m, a.min, a.max) else 1)


if __name__ == "__main__":
    main()
