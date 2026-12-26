"""Shared helpers for Dark-GT: class table, chromosome lists, interval lookup.

Class table (TSV, '#' comments allowed), one row per BED class label:

    label              role     resolve       [description ...]
    alphaHOR_active    anchor   ALL           active alpha-satellite HOR array
    HSat3              anchor   chr9,chrY     only chr9 and chrY calls are trusted
    rDNA               anchor   none          shared by several chromosomes -> aggregate only
    alpha_mono         exclude  .             repetitive, but not used as an anchor
    ct                 genome   .             unique sequence inside the annotation -> genome

role
  anchor   a "dark" repeat class that is analysed (contacts are called with it as the dark leg).
           Anchor priority = order of the anchor rows in the table (first = highest priority).
  exclude  repetitive sequence that is neither an anchor nor a valid genomic partner.
  genome   treated exactly like unannotated (unique) genome.
resolve (anchors only)
  ALL         the chromosome of origin may be any chromosome (decided by the near-best rule).
  chrA,chrB   only these chromosomes are trusted; a call to any other chromosome becomes AMB.
  none        never chromosome-resolved (total/aggregate track only).
Labels found in the BED but missing from the table are treated as 'exclude' (safe default) and
reported once on stderr.
"""
import gzip
import sys
from bisect import bisect_right

ROLES = ("anchor", "exclude", "genome")


def xopen(path, mode="rt"):
    if path in ("-", "/dev/stdin"):
        return sys.stdin
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


class ClassTable:
    def __init__(self, path):
        self.role = {}
        self.resolve = {}
        self.anchors = []          # priority order
        self.desc = {}
        self._warned = set()
        with xopen(path) as fh:
            for ln in fh:
                ln = ln.rstrip("\n")
                if not ln.strip() or ln.lstrip().startswith("#"):
                    continue
                f = ln.split("\t") if "\t" in ln else ln.split()
                if f[0] == "label" and len(f) > 1 and f[1] == "role":
                    continue           # header line
                if len(f) < 2:
                    raise ValueError(f"class table {path}: need at least label and role: {ln!r}")
                lab, role = f[0], f[1].lower()
                if role not in ROLES:
                    raise ValueError(f"class table {path}: role must be one of {ROLES}: {ln!r}")
                res = f[2] if len(f) > 2 else "."
                self.role[lab] = role
                self.desc[lab] = " ".join(f[3:]) if len(f) > 3 else ""
                if role == "anchor":
                    self.anchors.append(lab)
                    r = res.strip()
                    if r.upper() == "ALL":
                        self.resolve[lab] = "ALL"
                    elif r.lower() in ("none", ".", "", "-"):
                        self.resolve[lab] = None
                    else:
                        self.resolve[lab] = set(x for x in r.split(",") if x)
        if not self.anchors:
            raise ValueError(f"class table {path}: no 'anchor' class defined")
        self.priority = {lab: i for i, lab in enumerate(self.anchors)}

    def role_of(self, label):
        """'.' (unannotated) -> genome; unknown labels -> exclude."""
        if label == "." or label == "":
            return "genome"
        r = self.role.get(label)
        if r is None:
            if label not in self._warned:
                sys.stderr.write(f"[dark-gt] class '{label}' not in class table -> treated as 'exclude'\n")
                self._warned.add(label)
            return "exclude"
        return r

    def resolvable(self, label):
        return self.resolve.get(label) is not None


def parse_levels(s):
    """'o95=0.95,o80=0.80' -> {'o95':0.95,'o80':0.80} (insertion order kept)."""
    out = {}
    for tok in s.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = float(v)
        else:
            v = float(tok)
            out["o%02d" % round(v * 100)] = v
    if not out:
        raise ValueError("no outs levels given")
    return out


def parse_chroms(arg):
    """None/'' -> None (all chromosomes allowed). A file (.fai / chrom.sizes / one per line) or a
    comma-separated list -> ordered list."""
    if not arg:
        return None
    import os
    if os.path.exists(arg):
        out = []
        with xopen(arg) as fh:
            for ln in fh:
                ln = ln.strip()
                if ln and not ln.startswith("#"):
                    out.append(ln.split()[0])
        return out
    return [x for x in arg.split(",") if x]


def chrom_sort_key(order):
    idx = {c: i for i, c in enumerate(order or [])}

    def key(c):
        if c in idx:
            return (0, idx[c], c)
        s = c[3:] if c.startswith("chr") else c
        return (1, int(s), "") if s.isdigit() else (2, 0, s)
    return key


class IntervalSet:
    """Non-overlapping intervals per chrom (0-based half-open) with O(log n) point lookup."""

    def __init__(self, path=None, with_label=False):
        self.d = {}
        if path:
            iv = {}
            with xopen(path) as fh:
                for ln in fh:
                    if ln.startswith(("#", "track", "browser")) or not ln.strip():
                        continue
                    p = ln.rstrip("\n").split("\t")
                    if len(p) < 3:
                        continue
                    lab = p[3] if (with_label and len(p) > 3) else None
                    iv.setdefault(p[0], []).append((int(p[1]), int(p[2]), lab))
            for c, lst in iv.items():
                lst.sort()
                self.d[c] = ([a for a, _, _ in lst], [b for _, b, _ in lst], [l for _, _, l in lst])

    def find(self, c, pos0):
        """label (or True) of the interval containing 0-based pos0, else None."""
        if c not in self.d:
            return None
        st, en, lab = self.d[c]
        i = bisect_right(st, pos0) - 1
        if i >= 0 and en[i] > pos0:
            return lab[i] if lab[i] is not None else True
        return None

    def __contains__(self, item):
        c, pos0 = item
        return self.find(c, pos0) is not None


def read_chrom_sizes(path):
    out = {}
    with xopen(path) as fh:
        for ln in fh:
            f = ln.split()
            if len(f) >= 2 and not ln.startswith("#"):
                out[f[0]] = int(f[1])
    return out
