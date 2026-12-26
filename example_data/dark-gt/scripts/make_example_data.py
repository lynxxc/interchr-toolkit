#!/usr/bin/env python3
"""Generate the Dark-GT example data set (public reference slices + simulated reads with truth).

Mini reference: five mini-chromosomes stitched from public T2T-CHM13v2.0 slices (coordinates in
ref/manifest.tsv): unique arm sequence around 300 kb pieces of the chrX / chr17 / chr9 active
alpha-satellite HOR arrays, chr1 HSat2, chr9 HSat3, a chr13 rDNA piece and a chr13 beta-satellite
piece (used by the "bring your own repeat" example). The chrX piece keeps its natural boundary
(centromere-transition 'ct' sequence, monomeric alpha / HSat4 / gamma satellite, then the active HOR).

Simulation (all with a fixed seed)
  * Hi-C read pairs = two 150 bp reads, one per contact leg, random strand, 0.2% substitutions.
    Genomic legs are placed only in non-repeat-masked (uppercase) unique sequence; dark legs fully
    inside one repeat interval.
  * Heterozygous SNPs (1 per ~700 bp of unique sequence); every leg carries the alleles of its
    homolog (pat / mat).
  * bulk: 30,000 pairs mixing dark-gen, dark-dark, gen-gen and excluded-satellite pairs, plus exact
    PCR duplicates of ~8% of dark-gen pairs.
  * cells 1-5 (dip-C-like): a random-walk 3D structure per cell (two homologs per chromosome, 20 kb
    particles); contacts are drawn between particles close in 3D, so dark-gen contacts cluster in
    the genome like real ones; ~10% near-duplicate dark-gen pairs (genomic leg shifted 0-60 bp).
  * cell_meth: like a cell but bisulfite-converted the snm3C way (R1 G->A, R2 C->T, CpG protected).
Truth tables (truth/*.truth.tsv.gz): qname type dup dupof r1_class r1_chr r1_pos r1_hom r2_class ...
(pos = 0-based read start on the mini reference).

Usage: make_example_data.py --t2t chm13v2.0.fa --censat censat_v21.bed --outdir example_data/dark-gt
"""
import argparse
import gzip
import os
import random
import sys

import numpy as np
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "dark-gt", "presets", "t2t_centromere"))
from censat_to_classes import repclass  # noqa: E402

RL = 150
RES = 20000
ANCHOR = {"alphaHOR_active", "HSat2", "HSat3", "rDNA"}
GENOME = {"genome", "ct"}
# mini chromosome -> list of (src_chr, start, end) pieces (0-based half-open, T2T-CHM13v2.0)
LAYOUT = [
    ("chr1", [("chr1", 20_000_000, 21_000_000), ("chr1", 135_000_000, 135_300_000), ("chr1", 200_000_000, 201_000_000)]),
    ("chr9", [("chr9", 100_000_000, 101_000_000), ("chr9", 46_000_000, 46_300_000), ("chr9", 60_000_000, 60_300_000),
              ("chr9", 120_000_000, 121_000_000)]),
    ("chr13", [("chr13", 30_000_000, 31_000_000), ("chr13", 9_627_520, 9_796_372), ("chr13", 7_000_000, 7_200_000),
               ("chr13", 60_000_000, 61_000_000)]),
    ("chr17", [("chr17", 40_000_000, 41_000_000), ("chr17", 25_000_000, 25_300_000), ("chr17", 60_000_000, 61_000_000)]),
    ("chrX", [("chrX", 56_900_000, 58_120_000), ("chrX", 100_000_000, 101_000_000)]),
]
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def rc(s):
    return s.translate(COMP)[::-1]


class Genome:
    def __init__(self, a, rng):
        fa = pysam.FastaFile(a.t2t)
        cen = {}
        for ln in open(a.censat):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 4 and not ln.startswith(("#", "track")):
                cen.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[3]))
        self.seq, self.bed, self.manifest = {}, [], []
        for name, pieces in LAYOUT:
            parts, off = [], 0
            for c, s, e in pieces:
                parts.append(fa.fetch(c, s, e))
                self.manifest.append((name, off, off + e - s, c, s, e))
                for bs, be, lab in cen.get(c, []):
                    os_, oe = max(bs, s), min(be, e)
                    if oe > os_:
                        self.bed.append((name, off + os_ - s, off + oe - s, lab))
                off += e - s
            self.seq[name] = "".join(parts)
        self.bed.sort()
        self.chroms = [n for n, _ in LAYOUT]
        # per-base class arrays (0 genome, else index into labels)
        self.labels = ["genome"]
        self.cls = {}
        for c in self.chroms:
            arr = np.zeros(len(self.seq[c]), dtype=np.int16)
            self.cls[c] = arr
        for c, s, e, lab in self.bed:
            k = repclass(lab)
            if k == "ct":
                continue
            if k not in self.labels:
                self.labels.append(k)
            self.cls[c][s:e] = self.labels.index(k)
        # valid read starts
        self.gen_ok, self.rep_ok = {}, {}
        for c in self.chroms:
            s = self.seq[c]
            up = np.frombuffer(s.encode(), dtype=np.uint8)
            good = (up >= 65) & (up <= 90) & (self.cls[c] == 0) & (up != ord("N"))
            cs = np.concatenate([[0], np.cumsum(good)])
            n = len(s) - RL
            win = cs[RL:RL + n] - cs[:n]
            self.gen_ok[c] = win == RL
            # repeat windows: whole read in one class
            cl = self.cls[c]
            same = np.concatenate([[0], np.cumsum(cl[1:] != cl[:-1])])
            self.rep_ok[c] = (same[RL - 1:RL - 1 + n] == same[:n]) & (cl[:n] != 0)
        self.rng = rng
        # repeat intervals per class (merged runs)
        self.runs = []
        for c in self.chroms:
            cl = self.cls[c]
            i = 0
            while i < len(cl):
                j = i
                while j < len(cl) and cl[j] == cl[i]:
                    j += 1
                if cl[i] != 0 and j - i > 1000:
                    self.runs.append((c, i, j, self.labels[cl[i]]))
                i = j

    def label(self, c, p):
        return self.labels[self.cls[c][p]]

    def rand_gen(self, c=None, lo=None, hi=None, tries=200):
        for _ in range(tries):
            cc = c or self.rng.choice(self.chroms)
            a = max(0, lo) if lo is not None else 0
            b = min(hi if hi is not None else len(self.seq[cc]), len(self.seq[cc]) - RL - 1)
            if b <= a:
                return None
            p = self.rng.randrange(a, b)
            if self.gen_ok[cc][p]:
                return cc, p
        return None

    def rand_in_run(self, run, lo=None, hi=None, tries=200):
        c, s, e, _ = run
        a, b = max(s, lo if lo is not None else s), min(e - RL, hi if hi is not None else e - RL)
        for _ in range(tries):
            if b <= a:
                return None
            p = self.rng.randrange(a, b)
            if self.rep_ok[c][p]:
                return c, p
        return None


def make_snps(G, rng, density=1 / 700):
    snps = {}
    for c in G.chroms:
        s = G.seq[c]
        n = int(len(s) * density)
        pos = sorted(set(rng.randrange(0, len(s)) for _ in range(n)))
        d = {}
        for p in pos:
            if G.cls[c][p] != 0 or s[p].upper() not in "ACGT":
                continue
            ref = s[p]
            alt = rng.choice([x for x in "ACGT" if x != ref.upper()])
            alt = alt.lower() if ref.islower() else alt
            d[p] = (ref, alt) if rng.random() < 0.5 else (alt, ref)    # (pat, mat)
        snps[c] = d
    return snps


def read_seq(G, snps, c, p, hom, strand, rng, err=0.002):
    s = list(G.seq[c][p:p + RL].upper())
    sd = snps.get(c, {})
    for i in range(RL):
        a = sd.get(p + i)
        if a:
            s[i] = a[0 if hom == "pat" else 1].upper()
    for i in range(RL):
        if rng.random() < err:
            s[i] = rng.choice([x for x in "ACGT" if x != s[i]])
    s = "".join(s)
    return rc(s) if strand == "-" else s


def bisulfite(seq, mode):
    """mode 'CT': C->T except C in CpG; 'GA': G->A except G in CpG (read coordinates)."""
    s = list(seq)
    n = len(s)
    for i in range(n):
        if mode == "CT" and s[i] == "C" and not (i + 1 < n and s[i + 1] == "G"):
            s[i] = "T"
        elif mode == "GA" and s[i] == "G" and not (i > 0 and s[i - 1] == "C"):
            s[i] = "A"
    return "".join(s)


def leg_type(G, c, p):
    lab = G.label(c, p)
    return "dark" if lab in ANCHOR else ("gen" if lab in GENOME else "excl")


def pair_type(t1, t2):
    k = tuple(sorted((t1, t2)))
    return {("dark", "gen"): "dark-gen", ("dark", "dark"): "dark-dark", ("gen", "gen"): "gen-gen",
            ("dark", "excl"): "dark-excl", ("excl", "gen"): "excl-gen", ("excl", "excl"): "excl-excl"}[k]


class Writer:
    def __init__(self, prefix, truth, meth=False):
        self.rows = []
        self.prefix, self.truth, self.meth = prefix, truth, meth

    def add(self, legs, dup=0, dupof="."):
        self.rows.append((legs, dup, dupof))

    def flush(self, G, snps, rng):
        rng.shuffle(self.rows)
        f1 = gzip.open(self.prefix + "_R1.fq.gz", "wt", compresslevel=9)
        f2 = gzip.open(self.prefix + "_R2.fq.gz", "wt", compresslevel=9)
        tr = gzip.open(self.truth, "wt")
        tr.write("qname\ttype\tdup\tdupof\tr1_class\tr1_chr\tr1_pos\tr1_hom\tr2_class\tr2_chr\tr2_pos\tr2_hom\n")
        q = "F" * RL
        for legs, dup, dupof in self.rows:
            qn = legs["qname"]
            (c1, p1, h1, s1), (c2, p2, h2, s2) = legs["l1"], legs["l2"]
            r1 = legs.get("seq1") or read_seq(G, snps, c1, p1, h1, s1, rng)
            r2 = legs.get("seq2") or read_seq(G, snps, c2, p2, h2, s2, rng)
            legs["seq1"], legs["seq2"] = r1, r2
            if self.meth:
                r1, r2 = bisulfite(r1, "GA"), bisulfite(r2, "CT")
            f1.write(f"@{qn}\n{r1}\n+\n{q}\n")
            f2.write(f"@{qn}\n{r2}\n+\n{q}\n")
            tp = pair_type(leg_type(G, c1, p1), leg_type(G, c2, p2))
            tr.write(f"{qn}\t{tp}\t{dup}\t{dupof}\t{G.label(c1, p1)}\t{c1}\t{p1}\t{h1}\t{G.label(c2, p2)}\t{c2}\t{p2}\t{h2}\n")
        f1.close(); f2.close(); tr.close()


def sim_bulk(G, snps, rng, out, n=30000, dupfrac=0.08):
    W = Writer(f"{out}/reads/bulk", f"{out}/truth/bulk.truth.tsv.gz")
    dark = [r for r in G.runs if r[3] in ANCHOR]
    excl = [r for r in G.runs if r[3] not in ANCHOR]
    hom = lambda: rng.choice(("pat", "mat"))  # noqa: E731
    std = lambda: rng.choice("+-")  # noqa: E731
    mix = [("dark-gen", 0.36), ("dark-dark", 0.12), ("gen-gen", 0.40), ("dark-excl", 0.06), ("excl-gen", 0.06)]
    k = 0
    darkgen = []
    while k < n:
        t = rng.choices([m for m, _ in mix], [w for _, w in mix])[0]
        if t == "dark-gen":
            a, b = G.rand_in_run(rng.choice(dark)), G.rand_gen()
        elif t == "dark-dark":
            a, b = G.rand_in_run(rng.choice(dark)), G.rand_in_run(rng.choice(dark))
        elif t == "gen-gen":
            a = G.rand_gen()
            b = G.rand_gen(a[0], a[1] - 300000, a[1] + 300000) if (a and rng.random() < 0.6) else G.rand_gen()
        elif t == "dark-excl":
            a, b = G.rand_in_run(rng.choice(dark)), G.rand_in_run(rng.choice(excl))
        else:
            a, b = G.rand_in_run(rng.choice(excl)), G.rand_gen()
        if a is None or b is None:
            continue
        if rng.random() < 0.5:
            a, b = b, a
        legs = dict(qname=f"bulk_{k:06d}", l1=(a[0], a[1], hom(), std()), l2=(b[0], b[1], hom(), std()))
        W.add(legs)
        if t == "dark-gen":
            darkgen.append(legs)
        k += 1
    for j, legs in enumerate(rng.sample(darkgen, int(len(darkgen) * dupfrac))):
        d = dict(legs)
        d["qname"] = f"bulk_dup{j:05d}"
        d["_src"] = legs
        W.add(d, 1, legs["qname"])
    # duplicates must be read-identical copies: generate originals first
    orig = [r for r in W.rows if r[1] == 0]
    for legs, _, _ in orig:
        legs["seq1"] = read_seq(G, snps, *legs["l1"], rng)
        legs["seq2"] = read_seq(G, snps, *legs["l2"], rng)
    for legs, dup, _ in W.rows:
        if dup:
            legs["seq1"], legs["seq2"] = legs["_src"]["seq1"], legs["_src"]["seq2"]
    W.flush(G, snps, rng)
    print(f"bulk: {len(W.rows)} pairs ({len(W.rows) - n} duplicates)")


def make_structure(G, rng):
    """OU random walk per homolog, 20 kb particles. Returns list of (hom, chrom, pos, xyz)."""
    nr = np.random.default_rng(rng.randrange(1 << 30))
    beads = []
    for c in G.chroms:
        for h in ("pat", "mat"):
            center = nr.normal(0, 3.5, 3)
            x = center + nr.normal(0, 1.5, 3)
            for b in range(len(G.seq[c]) // RES + 1):
                x = x + nr.normal(0, 0.55, 3) - 0.03 * (x - center)
                beads.append((f"{c}({h})", c, b * RES, x.copy()))
    return beads


def sim_cell(G, snps, rng, out, name, meth=False, n_dg=320, n_dd=90, n_gg=2600, n_de=40, sigma=1.2, dupfrac=0.10):
    beads = make_structure(G, rng)
    X = np.array([b[3] for b in beads])
    if not meth:
        with gzip.open(f"{out}/phase3d/{name}.20k.3dg.gz", "wt") if name == "cell1" else open(os.devnull, "w") as o:
            for h, c, p, x in beads:
                o.write(f"{h}\t{p}\t{x[0]:.4f}\t{x[1]:.4f}\t{x[2]:.4f}\n")
    dark_beads = [i for i, b in enumerate(beads)
                  if any(G.label(b[1], min(b[2] + o, len(G.seq[b[1]]) - 1)) in ANCHOR for o in (2000, 10000, 18000))]
    excl_beads = [i for i, b in enumerate(beads)
                  if any(G.label(b[1], min(b[2] + o, len(G.seq[b[1]]) - 1)) not in ANCHOR | GENOME for o in (2000, 10000, 18000))]
    W = Writer(f"{out}/reads/cells/{name}", f"{out}/truth/{name}.truth.tsv.gz", meth=meth)

    def partner(i):
        d2 = ((X - X[i]) ** 2).sum(1)
        w = np.exp(-d2 / (2 * sigma ** 2))
        w[i] = 0
        return int(rng.choices(range(len(beads)), weights=w)[0])

    def pos_in(i, want):
        h, c, p0, _ = beads[i]
        lo, hi = p0, p0 + RES
        if want == "gen":
            r = G.rand_gen(c, lo, hi, tries=60)
        else:
            runs = [r for r in G.runs if r[0] == c and r[1] < hi and r[2] > lo and
                    ((r[3] in ANCHOR) == (want == "dark"))]
            r = G.rand_in_run(rng.choice(runs), lo, hi, tries=60) if runs else None
        return (r[0], r[1], h.split("(")[1][:3]) if r else None

    k = 0
    darkgen = []
    for t, n in (("dark-gen", n_dg), ("dark-dark", n_dd), ("gen-gen", n_gg), ("dark-excl", n_de)):
        made = 0
        while made < n:
            if t == "gen-gen":
                i = rng.randrange(len(beads))
                a = pos_in(i, "gen")
            else:
                i = rng.choice(dark_beads)
                a = pos_in(i, "dark")
            if a is None:
                continue
            j = partner(i) if t != "dark-excl" else min(excl_beads, key=lambda e: ((X[e] - X[i]) ** 2).sum()
                                                         + rng.random() * 4)
            b = pos_in(j, {"dark-gen": "gen", "dark-dark": "dark", "gen-gen": "gen", "dark-excl": "excl"}[t])
            if b is None:
                continue
            l1, l2 = (a[0], a[1], a[2], rng.choice("+-")), (b[0], b[1], b[2], rng.choice("+-"))
            if rng.random() < 0.5:
                l1, l2 = l2, l1
            legs = dict(qname=f"{name}_{k:05d}", l1=l1, l2=l2)
            W.add(legs)
            if t == "dark-gen":
                darkgen.append(legs)
            k += 1
            made += 1
    # near-duplicates: same molecule end on the dark side, genomic leg shifted by 0-60 bp
    for j, legs in enumerate(rng.sample(darkgen, int(len(darkgen) * dupfrac))):
        gi = 0 if leg_type(G, legs["l1"][0], legs["l1"][1]) == "gen" else 1
        key = ("l1", "l2")[gi]
        c, p, h, s = legs[key]
        sh = rng.randrange(0, 61)
        if not G.gen_ok[c][min(p + sh, len(G.gen_ok[c]) - 1)]:
            sh = 0
        d = dict(qname=f"{name}_dup{j:04d}", l1=legs["l1"], l2=legs["l2"])
        d[key] = (c, p + sh, h, s)
        W.add(d, 1, legs["qname"])
    W.flush(G, snps, rng)
    print(f"{name}: {len(W.rows)} pairs")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--t2t", required=True, help="T2T-CHM13v2.0 FASTA with .fai")
    ap.add_argument("--censat", required=True, help="cenSat v2.1 BED")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    out = a.outdir
    for d in ("ref", "reads/cells", "truth", "phase3d", "custom"):
        os.makedirs(f"{out}/{d}", exist_ok=True)
    G = Genome(a, rng)
    with gzip.open(f"{out}/ref/mini_t2t.fa.gz", "wt", compresslevel=9) as o:
        for c in G.chroms:
            s = G.seq[c]
            o.write(f">{c}\n")
            for i in range(0, len(s), 80):
                o.write(s[i:i + 80] + "\n")
    with open(f"{out}/ref/mini_t2t.chrom.sizes", "w") as o:
        for c in G.chroms:
            o.write(f"{c}\t{len(G.seq[c])}\n")
    with open(f"{out}/ref/manifest.tsv", "w") as o:
        o.write("mini_chr\tmini_start\tmini_end\tsrc_chr(T2T-CHM13v2.0)\tsrc_start\tsrc_end\n")
        for r in G.manifest:
            o.write("\t".join(map(str, r)) + "\n")
    with open(f"{out}/ref/mini_t2t.censat.bed", "w") as o:
        for c, s, e, lab in G.bed:
            o.write(f"{c}\t{s}\t{e}\t{lab}\n")
    # custom repeat example: beta satellite as the anchor, every other satellite excluded
    with open(f"{out}/custom/my_repeats.bed", "w") as o:
        for c, s, e, lab in G.bed:
            k = repclass(lab)
            if k == "ct":
                continue
            o.write(f"{c}\t{s}\t{e}\t{'betaSat' if k == 'bsat' else 'otherSat'}\n")
    with open(f"{out}/custom/my_classes.tsv", "w") as o:
        o.write("# label\trole\tresolve\tdescription\n")
        o.write("betaSat\tanchor\tALL\tbeta satellite arrays (my repeat of interest)\n")
        o.write("otherSat\texclude\t.\tall other satellites: neither anchor nor genomic partner\n")
    snps = make_snps(G, rng)
    with gzip.open(f"{out}/phase3d/snps.phased.txt.gz", "wt") as o:
        for c in G.chroms:
            for p in sorted(snps[c]):
                pa, ma = snps[c][p]
                o.write(f"{c}\t{p + 1}\t{pa}\t{ma}\n")
    print("SNPs:", sum(len(v) for v in snps.values()))
    sim_bulk(G, snps, rng, out)
    for i in range(1, 6):
        sim_cell(G, snps, rng, out, f"cell{i}")
    sim_cell(G, snps, rng, out, "cell_meth", meth=True)
    with open(f"{out}/cells.tsv", "w") as o:
        for i in range(1, 6):
            o.write(f"cell{i}\n")


if __name__ == "__main__":
    main()
