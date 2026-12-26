#!/usr/bin/env python3
"""Generate the synthetic example data set for the intergroups tutorial.

Everything here is SIMULATED -- no real sequencing data is used.

Genome: 8 autosomes (chr1..chr8) with lengths loosely modelled on the first
eight human chromosomes divided by four, plus a chrX that the pipeline must
ignore.  At 1 Mb bins this gives 392 autosomal bins and 66,935
inter-chromosomal pixels.

Pseudobulks: 36 "cell types" in four classes (NeuronA, NeuronB, Glia,
Vascular; 9 each) plus one deliberately shallow pseudobulk that the depth
gate should drop.  Contacts per inter-chromosomal pixel are Poisson with mean

    depth_s * v_a * v_b * (1 + effect_s(pixel))

where v is a fixed per-bin "visibility" (mappability/GC-like bias that cancels
in the per-pixel z-score), and the first 2 bins of chr8 are unmappable
(always zero -- they become zero-variance pixels).  Planted structures:

  P1  4 segments (chr1, chr3, chr5, chr7), all pairwise blocks; up in NeuronA
  P2  4 segments (chr2, chr4, chr6, chr8); up in Glia
  P3  3 segments (chr1, chr4, chr6); up in both neuron classes, down in Vascular
  P4  4 segments (chr2, chr3, chr5, chr7); up in Vascular
  STRIPE   chr2 bins 20-21 x every bin on every other chromosome; up 3x in ONE
           pseudobulk only (a typical single-sample artefact) -> must be
           removed by the stripe (hub_partner_frac) rule
  SCATTER  700 random pixels; up in NeuronB -> must be removed by the
           contiguity rule

Intra-chromosomal contacts (distance-decay) are written too so the files look
like normal Hi-C, but they are not used by the analysis.

Outputs (in this folder):
  genome.chrom.sizes, manifest.tsv, cpg_500kb.bedGraph,
  pseudobulks/*.cool (34), pseudobulks/*.hic (1), pseudobulks/*.pairs.gz (2),
  truth_pixels.tsv.gz (planted pixel -> label), truth_summary.tsv
"""
import argparse
import gzip
import itertools
import math
import os

import numpy as np
import pandas as pd

CHROMS = {"chr1": 62_300_000, "chr2": 60_600_000, "chr3": 50_100_000,
          "chr4": 48_200_000, "chr5": 45_400_000, "chr6": 42_700_000,
          "chr7": 40_000_000, "chr8": 36_300_000}
CHRX = ("chrX", 39_000_000)
RES = 1_000_000
CLASSES = ["NeuronA", "NeuronB", "Glia", "Vascular"]
N_PER = 9
# planted intergroups: segments (chrom, first bin, last bin exclusive)
PLANTED = {
    "P1": [("chr1", 5, 17), ("chr3", 20, 32), ("chr5", 10, 22), ("chr7", 26, 38)],
    "P2": [("chr2", 30, 44), ("chr4", 5, 19), ("chr6", 25, 39), ("chr8", 20, 34)],
    "P3": [("chr1", 40, 60), ("chr4", 25, 45), ("chr6", 2, 17)],
    "P4": [("chr3", 38, 50), ("chr5", 30, 44), ("chr7", 5, 20), ("chr2", 48, 58)],
}
# class profile (amplitude multiplies it): effect = amp * profile[class] * jitter
PROFILE = {
    "P1": (0.8, {"NeuronA": 1.0, "NeuronB": 0.25, "Glia": 0.0, "Vascular": 0.0}),
    "P2": (0.7, {"NeuronA": 0.0, "NeuronB": 0.0, "Glia": 1.0, "Vascular": 0.2}),
    "P3": (0.5, {"NeuronA": 0.8, "NeuronB": 1.0, "Glia": 0.2, "Vascular": -0.5}),
    "P4": (0.8, {"NeuronA": 0.0, "NeuronB": 0.0, "Glia": 0.3, "Vascular": 1.0}),
    "SCATTER": (0.8, {"NeuronA": 0.0, "NeuronB": 1.0, "Glia": 0.0, "Vascular": 0.0}),
}
STRIPE_BINS = ("chr2", 20, 22)
STRIPE_SAMPLE = "Glia_04"
N_SCATTER = 700
DARK = ("chr8", 0, 2)
MEAN_INTER = 300.0       # mean counts per inter-chromosomal pixel (deep files);
                         # >=300 needed for >=0.95 precision on all 4 planted IGs
REF_INTER = 40.0         # reference depth for the absolute-depth samples below


def geometry():
    names = list(CHROMS)
    nb = {c: math.ceil(s / RES) for c, s in CHROMS.items()}
    offs = dict(zip(names, np.concatenate([[0], np.cumsum([nb[c] for c in names])[:-1]])))
    pairs = list(itertools.combinations(names, 2))
    rows = []
    for a, b in pairs:
        ia, ib = np.meshgrid(np.arange(nb[a]), np.arange(nb[b]), indexing="ij")
        rows.append(pd.DataFrame({"chrom1": a, "bin1": ia.ravel(),
                                  "chrom2": b, "bin2": ib.ravel()}))
    px = pd.concat(rows, ignore_index=True)
    return names, nb, offs, px


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--mean-inter", type=float, default=MEAN_INTER,
                    help="mean counts per inter-chromosomal pixel in deep files")
    a = ap.parse_args()
    import hictkpy

    rng = np.random.default_rng(a.seed)
    out = a.outdir
    pbdir = os.path.join(out, "pseudobulks")
    os.makedirs(pbdir, exist_ok=True)
    names, nb, offs, px = geometry()
    npx = len(px)
    print(f"{len(names)} autosomes, {sum(nb.values())} bins, {npx:,} inter pixels")

    with open(os.path.join(out, "genome.chrom.sizes"), "w") as fh:
        for c, s in CHROMS.items():
            fh.write(f"{c}\t{s}\n")
        fh.write(f"{CHRX[0]}\t{CHRX[1]}\n")

    # ---- per-bin visibility ---------------------------------------------------
    vis = {c: np.exp(rng.normal(0, 0.2, nb[c])) for c in names}
    vis[DARK[0]][DARK[1]:DARK[2]] = 0.0
    v1 = np.empty(npx); v2 = np.empty(npx)
    for c in names:
        m1 = (px.chrom1 == c).to_numpy(); m2 = (px.chrom2 == c).to_numpy()
        v1[m1] = vis[c][px.bin1.to_numpy()[m1]]
        v2[m2] = vis[c][px.bin2.to_numpy()[m2]]
    base = v1 * v2

    # ---- truth labels ---------------------------------------------------------
    label = np.array([""] * npx, dtype=object)
    key = {}
    for k, (c1, b1, c2, b2) in enumerate(zip(px.chrom1, px.bin1, px.chrom2, px.bin2)):
        key[(c1, b1, c2, b2)] = k

    def pix(c1, b1, c2, b2):
        if names.index(c1) > names.index(c2):
            c1, b1, c2, b2 = c2, b2, c1, b1
        return key[(c1, b1, c2, b2)]

    for ig, segs in PLANTED.items():
        for (c1, s1, e1), (c2, s2, e2) in itertools.combinations(segs, 2):
            assert c1 != c2
            for b1 in range(s1, e1):
                for b2 in range(s2, e2):
                    k = pix(c1, b1, c2, b2)
                    assert label[k] == "", f"overlap at {c1}:{b1} {c2}:{b2}"
                    label[k] = ig
    sc, ss, se = STRIPE_BINS
    for b in range(ss, se):
        for c2 in names:
            if c2 == sc:
                continue
            for b2 in range(nb[c2]):
                k = pix(sc, b, c2, b2)
                if label[k] == "":
                    label[k] = "STRIPE"
    dark = base == 0
    free = np.flatnonzero((label == "") & ~dark)
    label[rng.choice(free, N_SCATTER, replace=False)] = "SCATTER"
    label[(label != "") & dark] = ""   # unmappable pixels carry no signal
    lab_idx = {g: np.flatnonzero(label == g) for g in
               ["P1", "P2", "P3", "P4", "STRIPE", "SCATTER"]}
    for g, ix in lab_idx.items():
        print(f"  {g:8s} {len(ix):6,} pixels")

    # ---- pseudobulks ----------------------------------------------------------
    pbs = []
    for cl in CLASSES:
        for i in range(1, N_PER + 1):
            pbs.append(dict(pseudobulk_id=f"{cl}_{i:02d}", cls=cl))
    pbs.append(dict(pseudobulk_id="Glia_shallow", cls="Glia"))
    fmt = {p["pseudobulk_id"]: "cool" for p in pbs}
    fmt["NeuronA_09"] = "hic"
    fmt["NeuronB_09"] = "pairs"
    fmt["Vascular_09"] = "pairs"
    depth_scale = {p["pseudobulk_id"]: rng.uniform(0.7, 1.4) for p in pbs}
    k = REF_INTER / a.mean_inter                 # keep these fixed in absolute depth
    depth_scale["Glia_shallow"] = 0.008 * k      # ~20k contacts -> dropped
    depth_scale["NeuronB_09"] = 0.12 * k         # shallower .pairs file (~0.3M contacts)
    depth_scale["Vascular_09"] = 0.12 * k

    chroms_all = dict(CHROMS)
    chroms_all[CHRX[0]] = CHRX[1]
    nbx = math.ceil(CHRX[1] / RES)
    man_rows = []
    for p in pbs:
        pid, cl = p["pseudobulk_id"], p["cls"]
        mult = np.ones(npx)
        for g, (amp, prof) in PROFILE.items():
            eff = amp * prof[cl] * (1 + rng.normal(0, 0.15))
            mult[lab_idx[g]] *= max(1 + eff, 0.05)
        if pid == STRIPE_SAMPLE:
            mult[lab_idx["STRIPE"]] *= 3.0
        lam = a.mean_inter * depth_scale[pid] * base * mult
        inter = rng.poisson(lam)

        # intra-chromosomal blocks with distance decay (not used by the analysis)
        intra = []
        for c in names + [CHRX[0]]:
            n = nb.get(c, nbx)
            i, j = np.triu_indices(n)
            vv = vis.get(c, np.ones(n))
            mu = 1500.0 * a.mean_inter / REF_INTER * depth_scale[pid] * vv[i] * vv[j] / (1 + (j - i)) ** 1.1
            intra.append(pd.DataFrame({"chrom1": c, "bin1": i, "chrom2": c,
                                       "bin2": j, "count": rng.poisson(mu)}))
        # a little chrX trans signal, which must be ignored
        xa = pd.DataFrame({"chrom1": "chr1", "bin1": rng.integers(0, nb["chr1"], 2000),
                           "chrom2": CHRX[0], "bin2": rng.integers(0, nbx, 2000),
                           "count": 5})
        df = pd.concat([px.assign(count=inter)] + intra + [xa], ignore_index=True)
        df = df.groupby(["chrom1", "bin1", "chrom2", "bin2"], as_index=False,
                        sort=False)["count"].sum()
        df = df[df["count"] > 0]
        order = {c: k for k, c in enumerate(chroms_all)}
        df = df.sort_values(["chrom1", "bin1", "chrom2", "bin2"],
                            key=lambda s: s.map(order) if s.dtype == object else s)
        tot_inter = int(inter.sum())
        f = fmt[pid]
        if f in ("cool", "hic"):
            path = os.path.join(pbdir, f"{pid}.{f}")
            if os.path.exists(path):
                os.remove(path)
            pix_df = pd.DataFrame({
                "chrom1": df.chrom1.to_numpy(), "start1": df.bin1.to_numpy() * RES,
                "end1": [min((b + 1) * RES, chroms_all[c]) for c, b in
                         zip(df.chrom1, df.bin1)],
                "chrom2": df.chrom2.to_numpy(), "start2": df.bin2.to_numpy() * RES,
                "end2": [min((b + 1) * RES, chroms_all[c]) for c, b in
                         zip(df.chrom2, df.bin2)],
                "count": df["count"].to_numpy().astype(np.int32)})
            if f == "cool":
                w = hictkpy.cooler.FileWriter(path, chroms_all, RES)
            else:
                w = hictkpy.hic.FileWriter(path, chroms_all, RES)
            w.add_pixels(pix_df)
            w.finalize()
        else:
            path = os.path.join(pbdir, f"{pid}.pairs.gz")
            with gzip.open(path, "wt", compresslevel=9) as fh:
                fh.write("## pairs format v1.0\n")
                fh.write("#shape: upper triangle\n")
                for c, s in chroms_all.items():
                    fh.write(f"#chromsize: {c} {s}\n")
                fh.write("#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n")
                rep = np.repeat(np.arange(len(df)), df["count"].to_numpy())
                c1 = df.chrom1.to_numpy()[rep]; c2 = df.chrom2.to_numpy()[rep]
                lim1 = np.array([chroms_all[c] for c in df.chrom1])[rep]
                lim2 = np.array([chroms_all[c] for c in df.chrom2])[rep]
                p1 = df.bin1.to_numpy()[rep] * RES + rng.integers(1, RES + 1, len(rep))
                p2 = df.bin2.to_numpy()[rep] * RES + rng.integers(1, RES + 1, len(rep))
                p1 = np.minimum(p1, lim1); p2 = np.minimum(p2, lim2)
                st = np.array(["+", "-"])
                s1 = st[rng.integers(0, 2, len(rep))]; s2 = st[rng.integers(0, 2, len(rep))]
                # same chromosome: keep pos1 <= pos2 (upper triangle)
                same = c1 == c2
                lo = np.where(same, np.minimum(p1, p2), p1)
                hi = np.where(same, np.maximum(p1, p2), p2)
                lines = [".\t%s\t%d\t%s\t%d\t%s\t%s" % t
                         for t in zip(c1, lo, c2, hi, s1, s2)]
                fh.write("\n".join(lines) + "\n")
        man_rows.append(dict(pseudobulk_id=pid,
                             path=os.path.relpath(path, out),
                             cell_class=cl,
                             lineage="neuron" if cl.startswith("Neuron") else "non-neuron",
                             true_inter_contacts=tot_inter))
        print(f"  {pid:14s} {f:5s} inter contacts {tot_inter:>10,}", flush=True)
    pd.DataFrame(man_rows).to_csv(os.path.join(out, "manifest.tsv"), sep="\t",
                                  index=False)

    # ---- truth table ----------------------------------------------------------
    t = px.assign(label=label)
    t = t[t.label != ""].copy()
    t["start1"] = t.bin1 * RES
    t["start2"] = t.bin2 * RES
    t[["chrom1", "start1", "chrom2", "start2", "label"]].to_csv(
        os.path.join(out, "truth_pixels.tsv.gz"), sep="\t", index=False)
    summ = pd.DataFrame([dict(label=g, n_pixels=len(ix),
                              expected=("removed (stripe)" if g == "STRIPE" else
                                        "removed (salt_and_pepper)" if g == "SCATTER"
                                        else "kept intergroup"))
                         for g, ix in lab_idx.items()])
    summ.to_csv(os.path.join(out, "truth_summary.tsv"), sep="\t", index=False)

    # ---- CpG bedGraph at 500 kb (A-like segments CpG-rich, B-like poor) -------
    rich = {"P1": True, "P3": True, "P2": False}
    rows = []
    for c in names:
        n = math.ceil(CHROMS[c] / 500_000)
        val = 0.010 + 0.0015 * np.convolve(rng.normal(0, 1, n + 6),
                                           np.ones(7) / 7, "valid")[:n]
        for ig, segs in PLANTED.items():
            for k, (sc_, s, e) in enumerate(segs):
                if sc_ != c:
                    continue
                hi = rich.get(ig, k % 2 == 0)    # P4: alternate rich / poor
                val[2 * s:2 * e] = (0.016 if hi else 0.005) + rng.normal(0, 4e-4, 2 * (e - s))
        for i in range(n):
            if c == DARK[0] and i < 2 * DARK[2]:
                continue                          # unmappable -> no value
            rows.append((c, i * 500_000, min((i + 1) * 500_000, CHROMS[c]), val[i]))
    with open(os.path.join(out, "cpg_500kb.bedGraph"), "w") as fh:
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.5f}\n")
    print("done")


if __name__ == "__main__":
    main()
