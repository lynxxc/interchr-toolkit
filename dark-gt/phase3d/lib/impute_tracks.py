#!/usr/bin/env python3
"""Phase-3D stage 3: assign each dark-gen contact to a homolog, impute, clean, and build per-bead tracks.

Inputs
  --genlegs   qname class dark_src gen_chr gen_pos            (extract_genlegs.py)
  --phased    qname chrom start0 end0 mid mapq hap n0 n1      (phase_genlegs.py)
  --structure a haplotype-resolved .3dg (homolog pos x y z); homolog names chrN(pat)/chrN(mat) or
              hickit-style chrNa/chrNb (a = pat = hap0, b = mat = hap1)
Algorithm
  1. Join. Each genomic leg is matched (by read name) to its primary alignment on gen_chr - the one
     covering gen_pos, or (with --bridge, when the phasing SAM is on the structure genome) the
     highest-MAPQ alignment on gen_chr, whose midpoint then becomes the structure-frame position.
     The leg's DIRECT haplotype is that alignment's SNP vote (0/1/.).
  2. Per-source 1D imputation. Contacts are grouped by (class, dark source, gen_chr), so a repeat
     array is phased only with its own votes. Along the genome, contact bins (--res) closer than
     --impute-gap form a stretch; each bin gets the majority of its direct votes (tie = none) and the
     stretch takes the majority over its voting bins (tie or no votes = unresolved '.'). Every contact
     in the stretch receives the stretch haplotype (IMPUTED haplotype).
  3. Cleaning (dip-C style). On the pooled set of imputed beads (gen_chr, homolog, bin), pass 1 keeps
     beads with >= --c1 other beads of the SAME chromosome and homolog within --r1 bp; pass 2 (on the
     survivors) keeps beads with >= --c2 others within --r2 bp. Contacts on removed beads become '.'.
  4. Tracks. Each phased contact is placed on the nearest particle of its homolog in the structure.
Outputs (in --outdir)
  plain.3dg                 structure with homologs renamed chrN(pat)/chrN(mat)
  phased_contacts.tsv       qname class dark_src gen_chr gen_pos direct_hap imputed_hap clean final_hap homolog bead_pos
  <class>.bead_counts.tsv   homolog bead_pos count          (phased contacts per particle)
  <class>.colorfile         homolog bead_pos count          (dip-c vis -c colour file; only contacting beads)
  <class>.total.dense.txt   chrom bin count over all structure loci, homolog-agnostic (dip-c color -c)
  phasing_summary.tsv       counts per class (contacts, direct-phased, imputed, after cleaning)
"""
import argparse
import bisect
import os
from collections import Counter, defaultdict

HOM = {"0": "pat", "1": "mat"}


def norm_hom(t):
    if "(" in t:
        return t
    if t.endswith("a"):
        return t[:-1] + "(pat)"
    if t.endswith("b"):
        return t[:-1] + "(mat)"
    return t + "(pat)"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genlegs", required=True)
    ap.add_argument("--phased", required=True)
    ap.add_argument("--structure", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--res", type=int, default=20000, help="structure particle resolution (bp) [20000]")
    ap.add_argument("--impute-gap", type=int, default=500000, help="max gap within a stretch (bp) [500000]")
    ap.add_argument("--r1", type=float, default=1e6)
    ap.add_argument("--c1", type=int, default=1)
    ap.add_argument("--r2", type=float, default=1e7)
    ap.add_argument("--c2", type=int, default=2)
    ap.add_argument("--no-clean", action="store_true")
    ap.add_argument("--no-impute", action="store_true", help="use direct SNP haplotypes only")
    ap.add_argument("--bridge", action="store_true",
                    help="take the genomic position from the phasing alignment (structure genome)")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    RES, GAP = a.res, a.impute_gap

    # ---- structure ----
    parts = defaultdict(list)
    xyz = {}
    import gzip
    opn = gzip.open if a.structure.endswith(".gz") else open
    with opn(a.structure, "rt") as fh, open(f"{a.outdir}/plain.3dg", "w") as o:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.split()
            h = norm_hom(f[0])
            p = int(f[1])
            parts[h].append(p)
            xyz[(h, p)] = tuple(map(float, f[2:5]))
            o.write(f"{h}\t{p}\t{f[2]}\t{f[3]}\t{f[4]}\n")
    for h in parts:
        parts[h].sort()

    def nearest(h, pos):
        P = parts.get(h)
        if not P:
            return None
        i = bisect.bisect_left(P, pos)
        cand = [P[j] for j in (i - 1, i) if 0 <= j < len(P)]
        best = min(cand, key=lambda x: abs(x - pos))
        return best if abs(best - pos) <= RES else None

    # ---- phasing table ----
    al = defaultdict(list)
    for ln in open(a.phased):
        q, c, s, e, m, mq, h, n0, n1 = ln.rstrip("\n").split("\t")
        al[(q, c)].append((int(s), int(e), int(m), int(mq), h))

    # ---- join ----
    con = []      # [qname, cls, src, gc, pos, direct]
    for ln in open(a.genlegs):
        q, cls, src, gc, gp = ln.rstrip("\n").split("\t")
        gp = int(gp)
        cands = al.get((q, gc), [])
        hit = None
        if a.bridge:
            if cands:
                hit = max(cands, key=lambda x: x[3])
                gp = hit[2]
            else:
                continue          # cannot place on the structure genome
        else:
            cov = [x for x in cands if x[0] <= gp <= x[1] + 1]
            hit = cov[0] if cov else (min(cands, key=lambda x: abs(x[2] - gp)) if cands else None)
        con.append([q, cls, src, gc, gp, hit[4] if hit else "."])

    # ---- per-source imputation ----
    imp = {}
    if a.no_impute:
        for i, r in enumerate(con):
            imp[i] = r[5]
    else:
        groups = defaultdict(list)
        for i, r in enumerate(con):
            groups[(r[1], r[2], r[3])].append(i)
        for key, idx in groups.items():
            bins = defaultdict(list)
            for i in idx:
                bins[con[i][4] // RES].append(i)
            bv = {}
            for b, ii in bins.items():
                n0 = sum(con[i][5] == "0" for i in ii)
                n1 = sum(con[i][5] == "1" for i in ii)
                if n0 != n1:
                    bv[b] = "0" if n0 > n1 else "1"
            sb = sorted(bins)
            stretch = [sb[0]]
            stretches = []
            for b in sb[1:]:
                if (b - stretch[-1]) * RES <= GAP:
                    stretch.append(b)
                else:
                    stretches.append(stretch)
                    stretch = [b]
            stretches.append(stretch)
            for st in stretches:
                v = [bv[b] for b in st if b in bv]
                c0, c1 = v.count("0"), v.count("1")
                cons = "0" if c0 > c1 else ("1" if c1 > c0 else ".")
                for b in st:
                    for i in bins[b]:
                        imp[i] = cons

    # ---- cleaning ----
    def bead_of(i):
        h = imp[i]
        if h not in HOM:
            return None
        hom = f"{con[i][3]}({HOM[h]})"
        bp = nearest(hom, con[i][4])
        return (con[i][3], HOM[h], bp) if bp is not None else None

    beads = {i: bead_of(i) for i in range(len(con))}
    keep = {b for b in beads.values() if b is not None}
    if not a.no_clean:
        def survivors(keys, R, C):
            pos = defaultdict(list)
            for gc, hom, b in keys:
                pos[(gc, hom)].append(b)
            for k in pos:
                pos[k].sort()
            out = set()
            for gc, hom, b in keys:
                P = pos[(gc, hom)]
                n = bisect.bisect_right(P, b + R) - bisect.bisect_left(P, b - R) - 1
                if n >= C:
                    out.add((gc, hom, b))
            return out
        keep = survivors(survivors(keep, a.r1, a.c1), a.r2, a.c2)

    # ---- outputs ----
    summ = defaultdict(Counter)
    counts = defaultdict(Counter)
    with open(f"{a.outdir}/phased_contacts.tsv", "w") as o:
        o.write("qname\tclass\tdark_src\tgen_chr\tgen_pos\tdirect_hap\timputed_hap\tclean\tfinal_hap\thomolog\tbead_pos\n")
        for i, r in enumerate(con):
            b = beads[i]
            ok = b is not None and b in keep
            fh_ = imp[i] if ok else "."
            hom = f"{r[3]}({HOM[fh_]})" if fh_ in HOM else "."
            bp = b[2] if ok else "."
            o.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{imp[i]}\t{'pass' if ok else 'fail'}\t{fh_}\t{hom}\t{bp}\n")
            s = summ[r[1]]
            s["contacts"] += 1
            s["direct_phased"] += r[5] in HOM
            s["imputed_phased"] += imp[i] in HOM
            s["final_phased"] += fh_ in HOM
            if ok:
                counts[r[1]][(hom, bp)] += 1
    loci = sorted({(h.split("(")[0], p) for h in parts for p in parts[h]})
    for cls, cnt in counts.items():
        with open(f"{a.outdir}/{cls}.bead_counts.tsv", "w") as o, open(f"{a.outdir}/{cls}.colorfile", "w") as oc:
            o.write("homolog\tbead_pos\tcount\n")
            for (h, p), n in sorted(cnt.items()):
                o.write(f"{h}\t{p}\t{n}\n")
                oc.write(f"{h}\t{p}\t{n}\n")
        tot = Counter()
        for (h, p), n in cnt.items():
            tot[(h.split("(")[0], p)] += n
        with open(f"{a.outdir}/{cls}.total.dense.txt", "w") as o:
            for c, p in loci:
                o.write(f"{c}\t{p}\t{tot.get((c, p), 0)}\n")
    with open(f"{a.outdir}/phasing_summary.tsv", "w") as o:
        o.write("class\tcontacts\tdirect_phased\timputed_phased\tfinal_phased\n")
        for cls in sorted(summ):
            s = summ[cls]
            o.write(f"{cls}\t{s['contacts']}\t{s['direct_phased']}\t{s['imputed_phased']}\t{s['final_phased']}\n")
    tot = Counter()
    for s in summ.values():
        tot.update(s)
    print(f"[impute_tracks] contacts={tot['contacts']} direct={tot['direct_phased']} "
          f"imputed={tot['imputed_phased']} final(after cleaning)={tot['final_phased']}")


if __name__ == "__main__":
    main()
