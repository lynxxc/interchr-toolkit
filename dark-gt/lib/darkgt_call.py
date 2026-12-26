#!/usr/bin/env python3
"""Dark-GT step 2b: call dark contacts from classified Hi-C alignments.

A "dark" contact is a Hi-C contact in which at least one leg lies in a repetitive region that normal
Hi-C pipelines throw away (MAPQ 0 multimappers). Dark-GT keeps those legs, decides which repeat
CLASS they come from (e.g. active alpha-satellite HOR, HSat2, rDNA, or any repeat family you define),
and - when possible - which CHROMOSOME the repeat copy belongs to.

Input: the output of classify_aln.awk (one line per alignment, read names consecutive):
    qname mate atype rname pos mapq AS class qstart qend

Algorithm (per read pair)
1. Legs. Each mate is one leg. Its position is the primary alignment (genomic coordinate =
   primary pos + aligned read length / 2). Its CLASS is the highest-priority anchor class (class-table
   order) found on the primary or any supplementary alignment of that mate. If no anchor class is
   present the leg is 'excl' when the primary/supplementary hits an 'exclude' class, else 'gen'.
2. Arm + chromosome of origin ("outs" rule). The anchor alignment's ARM = all alignments of that mate
   (primary, supplementary and secondary) that overlap the anchor's part of the read more than any
   other primary/supplementary piece AND carry the same class. For each stringency level L (default
   o95 = 0.95, o80 = 0.80) collect the chromosomes of arm alignments with AS >= L * best AS:
       exactly one chromosome -> that chromosome is called
       more than one          -> AMB (ambiguous)
       none                   -> None
   A call outside the class's resolve whitelist (or any call when resolve = none) becomes AMB.
3. Fork.
   dark-dark  both legs dark. Counted per level in a chromosome x chromosome table when both legs
              are confidently called and differ in class or chromosome (same class + same chromosome
              = intra, tallied only). Never deduplicated (both ends repetitive).
   dark-gen   one dark leg + one genomic leg with MAPQ >= --mapq, on an allowed chromosome, outside
              the optional blacklist. Partner legs in 'exclude' classes are rejected.
              -> per-class TOTAL track (all calls incl. AMB) and per-level RESOLVED track
                 (dark chromosome x genomic bin) for classes with a resolve rule.
   gen-gen    neither leg dark; tallied as cis/trans for QC (both MAPQ >= --mapq).
4. PCR duplicates (dark-gen only). The genomic leg is uniquely mappable, so duplicates are removed
   greedily on its midpoint: within a class, contacts on the same genomic chromosome whose midpoints
   are <= --dupdist bp from the last kept contact are duplicates (1 for bulk, 100 for single cells,
   negative = off). TOTAL tracks are deduplicated with key (genomic chr); RESOLVED tracks with key
   (called dark chr, genomic chr). The per-contact table flags duplicates in its 'dup' column.

Outputs (prefix OUTDIR/NAME)
  NAME.contacts.tsv.gz            one row per dark-gen / dark-dark contact (see header)
  NAME.<class>.bedGraph           total dark-gen track per anchor class (genomic bin, count)
  NAME.<level>.<class>.resolved.tsv  dark_chr gen_chr bin_start count (resolvable classes)
  NAME.<level>.darkdark.tsv       class_a class_b chr_a chr_b count
  NAME.stats.tsv                  metric <tab> value (pairs, forks, raw/unique counts, dup %, ...)
"""
import argparse
import gzip
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from classtable import ClassTable, IntervalSet, chrom_sort_key, parse_chroms, parse_levels, xopen  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", default="-", help="classify_aln.awk output (file, .gz, or - for stdin)")
    ap.add_argument("-c", "--classes", required=True, help="class table TSV (label role resolve)")
    ap.add_argument("-n", "--name", required=True, help="sample / cell name (output prefix)")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--chroms", default=None,
                    help="allowed chromosomes: comma list or a file (.fai, chrom.sizes, one per line). "
                         "Default: all chromosomes")
    ap.add_argument("--bin", type=int, default=50000, help="track bin size in bp [50000]")
    ap.add_argument("--mapq", type=int, default=30, help="min MAPQ of a genomic leg [30]")
    ap.add_argument("--levels", default="o95=0.95,o80=0.80",
                    help="near-best (outs) stringency levels, name=fraction,... [o95=0.95,o80=0.80]")
    ap.add_argument("--dupdist", type=int, default=1,
                    help="PCR-duplicate distance on the genomic leg (bp): 1 bulk, 100 single cell, "
                         "<0 disables [1]")
    ap.add_argument("--blacklist", default=None, help="optional BED; genomic legs inside are dropped")
    a = ap.parse_args()

    CT = ClassTable(a.classes)
    LEVELS = parse_levels(a.levels)
    CHROMS = parse_chroms(a.chroms)
    CHRSET = set(CHROMS) if CHROMS else None
    BL = IntervalSet(a.blacklist) if a.blacklist else None
    BIN, MAPQ, DUP = a.bin, a.mapq, a.dupdist
    os.makedirs(a.outdir, exist_ok=True)
    P = os.path.join(a.outdir, a.name)

    def allowed(c):
        return CHRSET is None or c in CHRSET

    S = Counter()
    dd = {lv: Counter() for lv in LEVELS}          # ((clsA,clsB),(chrA,chrB)) -> n
    dg = defaultdict(list)                          # cls -> [(qname, darkchr, darkmid, calls tuple, genchr, genmid)]
    cf = gzip.open(f"{P}.contacts.tsv.gz", "wt")
    lvn = list(LEVELS)
    cf.write("#qname\ttype\tdark_class\tdark_chr\tdark_mid\t" + "\t".join(f"call_{l}" for l in lvn)
             + "\tpart_class\tpart_chr\tpart_mid\t" + "\t".join(f"part_call_{l}" for l in lvn) + "\tdup\n")

    def leg_summary(alns):
        # alns: (atype, rname, mapq, AS, pos, label, qs, qe)
        prim = next((x for x in alns if x[0] == "prim"), None)
        if prim is None:
            return None
        mid = prim[4] + max(prim[7] - prim[6], 1) // 2
        leg = dict(kind=None, cls=None, chr=prim[1], mid=mid, mapq=prim[2], calls={}, best=None)
        anchor = cls = None
        for lab in CT.anchors:                       # priority order
            prim_in = prim[5] == lab
            supps = [x for x in alns if x[0] == "supp" and x[5] == lab]
            if prim_in or supps:
                cls = lab
                anchor = prim if prim_in else max(supps, key=lambda x: x[3] if x[3] is not None else -1)
                break
        if cls is None:
            excl = CT.role_of(prim[5]) == "exclude" or any(
                CT.role_of(x[5]) == "exclude" for x in alns if x[0] == "supp")
            leg["kind"] = "excl" if excl else "gen"
            return leg
        leg["kind"], leg["cls"] = "dark", cls
        pieces = [x for x in alns if x[0] in ("prim", "supp")]

        def best_piece(x):
            bo, bp = 0, None
            for p in pieces:
                o = min(x[7], p[7]) - max(x[6], p[6])
                if o > bo:
                    bo, bp = o, p
            return bp
        arm = [x for x in alns if x[3] is not None and x[5] == cls and best_piece(x) is anchor]
        if not arm:
            leg["kind"] = "excl"
            return leg
        best = max(x[3] for x in arm)
        leg["best"] = best
        wl = CT.resolve.get(cls)
        for lv, frac in LEVELS.items():
            cs = {x[1] for x in arm if x[3] >= frac * best and allowed(x[1])}
            call = next(iter(cs)) if len(cs) == 1 else ("AMB" if cs else None)
            if call not in (None, "AMB") and (wl is None or (wl != "ALL" and call not in wl)):
                call = "AMB"
            leg["calls"][lv] = call
        return leg

    def fmt(c):
        return "None" if c is None else c

    def process(qname, rows):
        legs = {"R1": [], "R2": []}
        for r in rows:
            if r[0] in legs:
                legs[r[0]].append(r[1:])
        L1, L2 = leg_summary(legs["R1"]), leg_summary(legs["R2"])
        if not L1 or not L2:
            return
        S["pairs"] += 1
        k1, k2 = L1["kind"], L2["kind"]
        if k1 == "dark" and k2 == "dark":
            S["dark_dark"] += 1
            S[f"dark_dark_{'-'.join(sorted((L1['cls'], L2['cls'])))}"] += 1
            for lv in LEVELS:
                c1, c2 = L1["calls"][lv], L2["calls"][lv]
                if c1 in (None, "AMB") or c2 in (None, "AMB"):
                    S[f"dark_dark_amb_{lv}"] += 1
                elif L1["cls"] == L2["cls"] and c1 == c2:
                    S[f"dark_dark_intra_{lv}"] += 1
                else:
                    (ca, a1), (cb, b1) = sorted(((L1["cls"], c1), (L2["cls"], c2)))
                    dd[lv][((ca, cb), (a1, b1))] += 1
                    S[f"dark_dark_called_{lv}"] += 1
            cf.write(f"{qname}\tdark-dark\t{L1['cls']}\t{L1['chr']}\t{L1['mid']}\t"
                     + "\t".join(fmt(L1["calls"][l]) for l in lvn)
                     + f"\t{L2['cls']}\t{L2['chr']}\t{L2['mid']}\t"
                     + "\t".join(fmt(L2["calls"][l]) for l in lvn) + "\t0\n")
            return
        if k1 != "dark" and k2 != "dark":
            S["gen_gen_seen"] += 1
            if k1 == "gen" and k2 == "gen" and L1["mapq"] >= MAPQ and L2["mapq"] >= MAPQ \
                    and allowed(L1["chr"]) and allowed(L2["chr"]):
                S["gen_gen_hiq"] += 1
                S["gen_gen_cis" if L1["chr"] == L2["chr"] else "gen_gen_trans"] += 1
            return
        dk, gn = (L1, L2) if k1 == "dark" else (L2, L1)
        cls = dk["cls"]
        if gn["kind"] == "excl":
            S[f"dark_excl_rejected_{cls}"] += 1
            return
        if gn["mapq"] < MAPQ:
            S[f"dark_gen_lowmapq_{cls}"] += 1
            return
        if not allowed(gn["chr"]):
            S[f"dark_gen_offchrom_{cls}"] += 1
            return
        if BL is not None and (gn["chr"], gn["mid"]) in BL:
            S[f"dark_gen_blacklisted_{cls}"] += 1
            return
        dg[cls].append((qname, dk["chr"], dk["mid"], tuple(dk["calls"][l] for l in lvn), gn["chr"], gn["mid"]))

    # ---- stream ----
    cur, buf = None, []
    with xopen(a.input) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            if f[0] != cur:
                if cur is not None:
                    process(cur, buf)
                cur, buf = f[0], []
            try:
                as_ = int(f[6])
            except ValueError:
                as_ = None
            # (mate, atype, rname, mapq, AS, pos, label, qs, qe)
            buf.append((f[1], f[2], f[3], int(f[5]), as_, int(f[4]), f[7], int(f[8]), int(f[9])))
        if cur is not None:
            process(cur, buf)

    # ---- dedup dark-gen on the genomic leg, build tracks, write contacts ----
    def greedy(items):
        """items: list of (genmid, idx). Returns set of kept idx (keeps first of each cluster)."""
        keep, last = set(), None
        for m, i in sorted(items):
            if DUP < 0 or last is None or m - last > DUP:
                keep.add(i)
                last = m
        return keep

    tot = {c: Counter() for c in CT.anchors}
    res = {c: {lv: Counter() for lv in LEVELS} for c in CT.anchors}
    for cls in CT.anchors:
        rows = dg.get(cls, [])
        S[f"dark_gen_raw_{cls}"] = len(rows)
        groups = defaultdict(list)
        for i, r in enumerate(rows):
            groups[r[4]].append((r[5], i))
        kept = set()
        for g in groups.values():
            kept |= greedy(g)
        S[f"dark_gen_uniq_{cls}"] = len(kept)
        S[f"dark_gen_dup_pct_{cls}"] = round(100.0 * (len(rows) - len(kept)) / len(rows), 3) if rows else 0.0
        for i in kept:
            r = rows[i]
            tot[cls][(r[4], r[5] // BIN)] += 1
        if CT.resolvable(cls):
            for li, lv in enumerate(lvn):
                g2 = defaultdict(list)
                for i, r in enumerate(rows):
                    call = r[3][li]
                    if call not in (None, "AMB"):
                        g2[(call, r[4])].append((r[5], i))
                n = ninter = nraw = 0
                for (call, gc), items in g2.items():
                    nraw += len(items)
                    for i in greedy(items):
                        res[cls][lv][(call, gc, rows[i][5] // BIN)] += 1
                        n += 1
                        ninter += call != gc
                S[f"dark_gen_resolved_raw_{cls}_{lv}"] = nraw
                S[f"dark_gen_resolved_{cls}_{lv}"] = n
                S[f"dark_gen_resolved_inter_{cls}_{lv}"] = ninter
                S[f"dark_gen_resolved_intra_{cls}_{lv}"] = n - ninter
        for i, r in enumerate(rows):
            cf.write(f"{r[0]}\t{cls}-gen\t{cls}\t{r[1]}\t{r[2]}\t" + "\t".join(fmt(x) for x in r[3])
                     + f"\tgenome\t{r[4]}\t{r[5]}\t" + "\t".join("." for _ in lvn)
                     + f"\t{0 if i in kept else 1}\n")
    cf.close()

    ck = chrom_sort_key(CHROMS)
    for cls in CT.anchors:
        with open(f"{P}.{cls}.bedGraph", "w") as o:
            for (c, b) in sorted(tot[cls], key=lambda x: (ck(x[0]), x[1])):
                o.write(f"{c}\t{b * BIN}\t{(b + 1) * BIN}\t{tot[cls][(c, b)]}\n")
        if CT.resolvable(cls):
            for lv in lvn:
                with open(f"{P}.{lv}.{cls}.resolved.tsv", "w") as o:
                    o.write("#dark_chr\tgen_chr\tbin_start\tcount\n")
                    for (dc, gc, b) in sorted(res[cls][lv], key=lambda x: (ck(x[0]), ck(x[1]), x[2])):
                        o.write(f"{dc}\t{gc}\t{b * BIN}\t{res[cls][lv][(dc, gc, b)]}\n")
    for lv in lvn:
        with open(f"{P}.{lv}.darkdark.tsv", "w") as o:
            o.write("#class_a\tclass_b\tchr_a\tchr_b\tcount\n")
            for ((ca, cb), (x, y)), n in sorted(dd[lv].items()):
                o.write(f"{ca}\t{cb}\t{x}\t{y}\t{n}\n")
    for k in ("pairs", "dark_dark", "gen_gen_hiq", "gen_gen_cis", "gen_gen_trans"):
        S[k] += 0
    S["param_bin"], S["param_mapq"], S["param_dupdist"] = BIN, MAPQ, DUP
    with open(f"{P}.stats.tsv", "w") as o:
        o.write("metric\tvalue\n")
        for k in sorted(S):
            o.write(f"{k}\t{S[k]}\n")
    msg = " ".join(f"{c}:{S[f'dark_gen_raw_{c}']}->{S[f'dark_gen_uniq_{c}']}" for c in CT.anchors)
    sys.stderr.write(f"[dark-gt call] {a.name}: pairs={S['pairs']} dark-gen raw->dedup {msg} "
                     f"dark-dark={S['dark_dark']} gen-gen(hiq)={S['gen_gen_hiq']}\n")


if __name__ == "__main__":
    main()
