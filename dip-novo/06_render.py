#!/usr/bin/env python3
"""Dip-Novo step 6 (optional): render a cleaned dip-C structure.

Two outputs:
  <prefix>.png      quick matplotlib view (no extra software): every particle
                    drawn as a backbone line coloured by chromosome, the two
                    homologs of a chromosome in a darker/lighter shade, plus a
                    central cross-section slab (|z| < --slab) to show the
                    interior organisation.
  <prefix>.cif      (with --cif) mmCIF colour-coded by chromosome for PyMOL,
                    built with `dip-c color -n chr.txt` + `dip-c vis`. The
                    _struct_conn seq ids are fixed so that PyMOL draws the
                    backbone: open with
                        pymol -d 'set connect_mode, 4' -d 'load <prefix>.cif'
                    then `show sticks` and `spectrum b, rainbow`.

Usage: 06_render.py structure.clean.3dg --out-prefix OUT/render/cell01 [--cif] [--slab 1.0]
"""
import argparse
import os
import re
import subprocess
import tempfile
from collections import defaultdict

import numpy as np


def natkey(c):
    m = re.match(r"^(chr)?(\d+)$", c)
    return (0, int(m.group(2)), "") if m else (1, 0, c)


def load_3dg(path):
    d = defaultdict(list)
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            t = ln.split()
            d[t[0]].append((int(t[1]), float(t[2]), float(t[3]), float(t[4])))
    return {k: np.array(sorted(v)) for k, v in d.items()}


def fix_cif(inp, out):
    """dip-c CIF: _atom_site seq_id is 0 but _struct_conn uses 1 -> rewrite the latter to 0."""
    in_conn, header = False, []
    with open(inp) as src, open(out, "w") as dst:
        for line in src:
            s = line.strip()
            if s == "loop_":
                in_conn, header = False, []
                dst.write(line)
                continue
            if s.startswith("_struct_conn."):
                in_conn = True
                header.append(s)
                dst.write(line)
                continue
            if in_conn and s and not s.startswith(("_", "#", "loop_")):
                f = line.split()
                for col in ("_struct_conn.ptnr1_label_seq_id", "_struct_conn.ptnr2_label_seq_id"):
                    if col in header and header.index(col) < len(f):
                        f[header.index(col)] = "0"
                dst.write("  ".join(f) + "\n")
                continue
            if in_conn and (not s or s.startswith(("#", "_"))):
                in_conn = False
            dst.write(line)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("structure", help="cleaned .3dg (chrN(pat)/chrN(mat) names)")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--slab", type=float, default=1.0, help="half-thickness of the cross-section slab [1.0]")
    ap.add_argument("--cif", action="store_true", help="also write a PyMOL-ready mmCIF (needs dip-c)")
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)), exist_ok=True)
    S = load_3dg(a.structure)
    base = sorted({re.sub(r"\((pat|mat)\)$", "", k) for k in S}, key=natkey)
    allxyz = np.vstack([v[:, 1:] for v in S.values()])
    ctr = allxyz.mean(0)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import colors as mcolors
    cmap = plt.get_cmap("tab10") if len(base) <= 10 else plt.get_cmap("turbo", len(base))
    fig = plt.figure(figsize=(11, 5.2))
    ax3 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)
    for k in sorted(S, key=lambda x: natkey(re.sub(r"\((pat|mat)\)$", "", x))):
        b = re.sub(r"\((pat|mat)\)$", "", k)
        col = np.array(mcolors.to_rgb(cmap(base.index(b))))
        col = col * 0.65 if k.endswith("(mat)") else col
        v = S[k][:, 1:] - ctr
        # break the line where consecutive particles are not adjacent (removed by clean3)
        loci = S[k][:, 0]
        step = np.median(np.diff(loci)) if len(loci) > 1 else 1
        breaks = np.nonzero(np.diff(loci) > 1.5 * step)[0] + 1
        for seg in np.split(np.arange(len(v)), breaks):
            ax3.plot(v[seg, 0], v[seg, 1], v[seg, 2], color=col, lw=0.6)
            m = np.abs(v[seg, 2]) < a.slab
            ax2.scatter(v[seg, 0][m], v[seg, 1][m], s=3, color=col, lw=0)
    for ax in (ax3,):
        ax.set_axis_off()
    ax3.set_title("whole structure (colour = chromosome; darker = (mat))", fontsize=9)
    ax2.set_aspect("equal")
    ax2.set_title(f"central slab |z| < {a.slab}", fontsize=9)
    ax2.set_xticks([])
    ax2.set_yticks([])
    handles = [plt.Line2D([], [], color=cmap(i), lw=3, label=c) for i, c in enumerate(base)]
    ax2.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(a.out_prefix + ".png", dpi=150, facecolor="white")
    print(f"[render] wrote {a.out_prefix}.png")

    if a.cif:
        with tempfile.TemporaryDirectory() as td:
            chrtxt = os.path.join(td, "chr.txt")
            with open(chrtxt, "w") as fo:
                fo.write("\n".join(base) + "\n")
            color = os.path.join(td, "color")
            with open(color, "w") as fo:
                subprocess.run(["dip-c", "color", "-n", chrtxt, a.structure], check=True, stdout=fo)
            raw = os.path.join(td, "raw.cif")
            with open(raw, "w") as fo:
                subprocess.run(["dip-c", "vis", "-c", color, a.structure], check=True, stdout=fo)
            fix_cif(raw, a.out_prefix + ".cif")
        print(f"[render] wrote {a.out_prefix}.cif  (PyMOL: set connect_mode, 4 BEFORE loading)")


if __name__ == "__main__":
    main()
