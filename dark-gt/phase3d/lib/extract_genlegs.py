#!/usr/bin/env python3
"""Phase-3D stage 1: extract the genomic legs of dark-gen contacts from a Dark-GT contacts table.

Reads NAME.contacts.tsv.gz written by darkgt_call.py and keeps '<class>-gen' rows that are not PCR
duplicates (dup == 0). The dark SOURCE of each contact is the chromosome called at --level
(e.g. 'chr9'); unresolved contacts (AMB/None or classes with resolve = none) get the source 'AMB'.
Each (class, source) is imputed separately in stage 3, so a contact is never phased with votes from
a different repeat array.

Output TSV: qname  class  dark_src  gen_chr  gen_pos
--inter-only drops contacts whose dark source equals the genomic chromosome (for AMB sources: the
chromosome the dark read mapped to). A repeat touching its OWN chromosome contacts both homologs at
the same positions, which imputation cannot separate.
Usage: extract_genlegs.py NAME.contacts.tsv.gz OUT.tsv [--level o95] [--classes A,B] [--inter-only]
       [--dupdist N]   (re-deduplicate on (class, source, gen_chr) instead of using the dup column)
"""
import argparse
import gzip
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("contacts")
    ap.add_argument("out")
    ap.add_argument("--level", default="o95")
    ap.add_argument("--classes", default=None, help="comma list of classes to keep (default all)")
    ap.add_argument("--inter-only", action="store_true", help="drop contacts whose dark source == gen chr")
    ap.add_argument("--dupdist", type=int, default=None,
                    help="re-deduplicate genomic legs within N bp per (class, source, gen_chr)")
    a = ap.parse_args()
    keep_cls = set(a.classes.split(",")) if a.classes else None
    rows = []
    with gzip.open(a.contacts, "rt") as fh:
        hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        cc = ix.get(f"call_{a.level}")
        if cc is None:
            raise SystemExit(f"level {a.level} not in contacts header {hdr}")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if not f[1].endswith("-gen"):
                continue
            cls = f[ix["dark_class"]]
            if keep_cls and cls not in keep_cls:
                continue
            if a.dupdist is None and f[ix["dup"]] != "0":
                continue
            call = f[cc]
            src = call if call not in ("AMB", "None", ".") else "AMB"
            gc, gp = f[ix["part_chr"]], int(f[ix["part_mid"]])
            # inter-only: resolved sources are compared by their called chromosome; unresolved (AMB)
            # sources by the chromosome the dark read was mapped to (e.g. rDNA touching its own
            # acrocentric would otherwise mix both homologs of that chromosome)
            if a.inter_only and (src == gc or (src == "AMB" and f[ix["dark_chr"]] == gc)):
                continue
            rows.append((f[0], cls, src, gc, gp))
    if a.dupdist is not None:
        g = defaultdict(list)
        for r in rows:
            g[(r[1], r[2], r[3])].append(r)
        rows = []
        for k, lst in g.items():
            last = None
            for r in sorted(lst, key=lambda x: x[4]):
                if last is None or r[4] - last > a.dupdist:
                    rows.append(r)
                    last = r[4]
    with open(a.out, "w") as o:
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")
    print(f"[extract_genlegs] {len(rows)} genomic legs -> {a.out}")


if __name__ == "__main__":
    main()
