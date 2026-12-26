#!/usr/bin/env python3
"""Dark-GT step 3: aggregate per-cell Dark-GT calls into pseudobulk tracks and cell x feature matrices.

Single-cell rule: each cell is called separately with single-cell PCR-duplicate removal
(darkgt_call.py --dupdist 100) and only THEN are cells summed. Pooling reads first and deduplicating
the pool would wrongly collapse independent contacts from different cells.

Input: a cell table (TSV, no header or header 'cell<TAB>prefix'): cell_id <TAB> prefix, where prefix
is the darkgt_call.py output prefix for that cell (OUTDIR/NAME). A missing second column means
<cells_dir>/<cell_id>/<cell_id> (--cells-dir).

Outputs (prefix --out):
  OUT.cell_metrics.tsv                 one row per cell: all stats.tsv metrics
  OUT.<class>.bedGraph                 pseudobulk total dark-gen track (sum of cells, raw counts)
  OUT.<class>.cpm.bedGraph             same, CPM = value / sum(values) * 1e6
  OUT.<level>.<class>.resolved.tsv     pseudobulk chromosome-resolved table (sum of cells)
  OUT.<level>.darkdark.tsv             pseudobulk dark-dark table
  OUT.<class>.cells_x_bins.tsv.gz      cells x genomic bins (--matrix-bin) of total dark-gen counts
  OUT.<class>.cells_x_bins.cpm.tsv.gz  same, CPM per cell (row sums to 1e6)
  OUT.<level>.<class>.cells_x_darkchr.tsv  cells x called dark chromosome (inter-chromosomal dark-gen)
"""
import argparse
import gzip
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from classtable import ClassTable, chrom_sort_key, parse_chroms, parse_levels  # noqa: E402


def read_cells(path, cells_dir):
    cells = []
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if not f[0] or f[0].startswith("#") or (f[0] == "cell" and len(f) > 1 and f[1] == "prefix"):
                continue
            pre = f[1] if len(f) > 1 and f[1] else os.path.join(cells_dir or ".", f[0], f[0])
            cells.append((f[0], pre))
    return cells


def read_bg(path):
    out = []
    if os.path.exists(path):
        for ln in open(path):
            f = ln.split()
            if len(f) >= 4 and not ln.startswith(("#", "track")):
                out.append((f[0], int(f[1]), int(f[2]), float(f[3])))
    return out


def read_long(path, ncol):
    out = []
    if os.path.exists(path):
        for ln in open(path):
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) >= ncol:
                out.append(f)
    return out


def num(x):
    return int(x) if float(x).is_integer() else round(float(x), 6)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cells", required=True, help="cell table: cell_id [TAB prefix]")
    ap.add_argument("--cells-dir", default=None, help="default root when the prefix column is absent")
    ap.add_argument("-c", "--classes", required=True, help="class table used for calling")
    ap.add_argument("--levels", default="o95=0.95,o80=0.80", help="levels used for calling")
    ap.add_argument("--chroms", default=None, help="chromosome order (comma list or .fai)")
    ap.add_argument("--matrix-bin", type=int, default=1_000_000, help="bin size of the cells x bins matrix [1e6]")
    ap.add_argument("-o", "--out", required=True, help="output prefix")
    a = ap.parse_args()

    CT = ClassTable(a.classes)
    lvn = list(parse_levels(a.levels))
    ck = chrom_sort_key(parse_chroms(a.chroms))
    cells = read_cells(a.cells, a.cells_dir)
    if not cells:
        sys.exit("no cells in cell table")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    # ---- metrics ----
    met = {}
    keys = []
    missing = []
    for cid, pre in cells:
        p = f"{pre}.stats.tsv"
        if not os.path.exists(p):
            missing.append(cid)
            continue
        d = {}
        for ln in open(p):
            k, v = ln.rstrip("\n").split("\t")[:2]
            if k == "metric":
                continue
            d[k] = v
            if k not in keys:
                keys.append(k)
        met[cid] = d
    if missing:
        sys.stderr.write(f"[aggregate] WARNING {len(missing)} cells without stats (skipped): {missing[:5]}\n")
    cells = [(c, p) for c, p in cells if c in met]
    keys = sorted(keys)
    with open(f"{a.out}.cell_metrics.tsv", "w") as o:
        o.write("cell\t" + "\t".join(keys) + "\n")
        for cid, _ in cells:
            o.write(cid + "\t" + "\t".join(met[cid].get(k, "0") for k in keys) + "\n")

    for cls in CT.anchors:
        # ---- pseudobulk total + CPM ----
        bulk = Counter()
        mat = defaultdict(Counter)
        width = None
        for cid, pre in cells:
            for c, s, e, v in read_bg(f"{pre}.{cls}.bedGraph"):
                width = width or (e - s)
                bulk[(c, s, e)] += v
                mat[cid][(c, s // a.matrix_bin)] += v
        tot = sum(bulk.values()) or 1
        with open(f"{a.out}.{cls}.bedGraph", "w") as o, open(f"{a.out}.{cls}.cpm.bedGraph", "w") as oc:
            for (c, s, e) in sorted(bulk, key=lambda x: (ck(x[0]), x[1])):
                v = bulk[(c, s, e)]
                o.write(f"{c}\t{s}\t{e}\t{num(v)}\n")
                oc.write(f"{c}\t{s}\t{e}\t{v / tot * 1e6:.4f}\n")
        feats = sorted({k for cid in mat for k in mat[cid]}, key=lambda x: (ck(x[0]), x[1]))
        fn = [f"{c}:{b * a.matrix_bin}-{(b + 1) * a.matrix_bin}" for c, b in feats]
        with gzip.open(f"{a.out}.{cls}.cells_x_bins.tsv.gz", "wt") as o, \
                gzip.open(f"{a.out}.{cls}.cells_x_bins.cpm.tsv.gz", "wt") as oc:
            o.write("cell\t" + "\t".join(fn) + "\n")
            oc.write("cell\t" + "\t".join(fn) + "\n")
            for cid, _ in cells:
                row = [mat[cid].get(k, 0) for k in feats]
                s = sum(row)
                o.write(cid + "\t" + "\t".join(str(num(x)) for x in row) + "\n")
                oc.write(cid + "\t" + "\t".join(f"{(x / s * 1e6) if s else 0:.2f}" for x in row) + "\n")
        # ---- resolved ----
        if CT.resolvable(cls):
            for lv in lvn:
                rb = Counter()
                per = defaultdict(Counter)
                for cid, pre in cells:
                    for dc, gc, b, n in read_long(f"{pre}.{lv}.{cls}.resolved.tsv", 4):
                        rb[(dc, gc, int(b))] += int(n)
                        if dc != gc:
                            per[cid][dc] += int(n)
                with open(f"{a.out}.{lv}.{cls}.resolved.tsv", "w") as o:
                    o.write("#dark_chr\tgen_chr\tbin_start\tcount\n")
                    for k in sorted(rb, key=lambda x: (ck(x[0]), ck(x[1]), x[2])):
                        o.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{rb[k]}\n")
                dchrs = sorted({d for cid in per for d in per[cid]}, key=ck)
                with open(f"{a.out}.{lv}.{cls}.cells_x_darkchr.tsv", "w") as o:
                    o.write("cell\t" + "\t".join(dchrs) + "\n")
                    for cid, _ in cells:
                        o.write(cid + "\t" + "\t".join(str(per[cid].get(d, 0)) for d in dchrs) + "\n")
    for lv in lvn:
        dd = Counter()
        for cid, pre in cells:
            for ca, cb, x, y, n in read_long(f"{pre}.{lv}.darkdark.tsv", 5):
                dd[(ca, cb, x, y)] += int(n)
        with open(f"{a.out}.{lv}.darkdark.tsv", "w") as o:
            o.write("#class_a\tclass_b\tchr_a\tchr_b\tcount\n")
            for k in sorted(dd):
                o.write("\t".join(k) + f"\t{dd[k]}\n")
    sys.stderr.write(f"[aggregate] {len(cells)} cells -> {a.out}.*\n")


if __name__ == "__main__":
    main()
