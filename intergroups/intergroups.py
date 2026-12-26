#!/usr/bin/env python3
"""Run the whole intergroups pipeline from one YAML config.

    python intergroups/intergroups.py run --config intergroups/config.example.yaml
    python intergroups/intergroups.py run --config my.yaml --steps cluster,filter
    python intergroups/intergroups.py run --config my.yaml --from enrichment
    python intergroups/intergroups.py steps          # list the steps

Steps (each is also a standalone script with --help):
  features    build_features.py  per-pseudobulk tnorm inter-chromosomal vectors
  integrate   integrate.py       per-pixel z-score + TruncatedSVD
  cluster     cluster.py         kNN graph + Leiden (optional resolution sweep)
  filter      filter_renumber.py stripe / contiguity / size filter, renumber 1..N
  enrichment  enrichment.py      intergroup x pseudobulk matrix + heatmap
  cpg         cpg_saddle.py      CpG-quantile saddle per intergroup (if cpg given)
  contrasts   contrasts.py       group-vs-group t-tests (if contrasts given)
  maps        plot_maps.py       genome-wide maps (+ optional pixel UMAP)

Relative paths in the config are resolved against the current working
directory (run from the repository root); relative paths inside the manifest
are resolved against the manifest's own folder.
"""
import argparse
import os
import shlex
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import yaml  # noqa: E402

STEPS = ["features", "integrate", "cluster", "filter", "enrichment", "cpg",
         "contrasts", "maps"]


def _get(cfg, sect, key, default=None):
    v = (cfg.get(sect) or {}).get(key, default)
    return default if v is None else v


def build_commands(cfg):
    out = cfg.get("outdir", "intergroups_out")
    P = lambda name: os.path.join(out, name)  # noqa: E731
    feats, svd, clus, igp = P("features.npz"), P("svd.npz"), P("clusters.npz"), P("intergroups")
    cmds = {}
    f = ["--manifest", cfg["manifest"], "--chrom-sizes", cfg["chrom_sizes"],
         "--res", str(int(float(cfg.get("res", 2_500_000)))),
         "--min-inter", str(float(_get(cfg, "features", "min_inter", 1e7))),
         "--min-cells", str(int(_get(cfg, "features", "min_cells", 0))),
         "--threads", str(int(cfg.get("threads", 1))), "--out", feats]
    ch = _get(cfg, "features", "chroms")
    if ch:
        f += ["--chroms", ",".join(ch) if isinstance(ch, list) else str(ch)]
    cmds["features"] = ("build_features", f)
    cmds["integrate"] = ("integrate", [
        "--features", feats, "--max-pcs", str(_get(cfg, "integrate", "max_pcs", 50)),
        "--seed", str(_get(cfg, "integrate", "seed", 42)), "--out", svd])
    flt = ["--stripe", str(_get(cfg, "filter", "stripe", 0.5)),
           "--min-contig", str(_get(cfg, "filter", "min_contig", 0.6)),
           "--min-pixels", str(_get(cfg, "filter", "min_pixels", 3000))]
    sweep = _get(cfg, "cluster", "sweep", "")
    if isinstance(sweep, list):
        sweep = ",".join(str(x) for x in sweep)
    c = ["--svd", svd, "--resolution", str(_get(cfg, "cluster", "resolution", 2.0)),
         "--knn", str(_get(cfg, "cluster", "knn", 15)),
         "--seed", str(_get(cfg, "cluster", "seed", 42)), "--out", clus]
    if sweep:
        c += ["--sweep", str(sweep)] + flt
    cmds["cluster"] = ("cluster", c)
    cmds["filter"] = ("filter_renumber", ["--svd", svd, "--clusters", clus] + flt
                      + ["--out", igp])
    ann = _get(cfg, "enrichment", "annot_cols", [])
    cmds["enrichment"] = ("enrichment", [
        "--svd", svd, "--intergroups", igp + ".npz", "--manifest", cfg["manifest"],
        "--annot-cols", ",".join(ann) if isinstance(ann, list) else str(ann),
        "--out", P("enrichment")])
    bg, fa = _get(cfg, "cpg", "bedgraph"), _get(cfg, "cpg", "fasta")
    if bg or fa:
        cmds["cpg"] = ("cpg_saddle", [
            "--intergroups", igp + ".npz"] + (["--cpg", bg] if bg else ["--fasta", fa])
            + ["--quantiles", str(_get(cfg, "cpg", "quantiles", 20)),
               "--out", P("cpg_saddle")])
    con = cfg.get("contrasts") or []
    if con:
        args = ["--matrix", P("enrichment.tsv"), "--manifest", cfg["manifest"]]
        for s in con:
            args += ["--contrast", s]
        if cfg.get("contrast_welch"):
            args.append("--welch")
        cmds["contrasts"] = ("contrasts", args + ["--out", P("contrasts")])
    m = ["--intergroups", igp + ".npz", "--svd", svd, "--out", P("map")]
    if _get(cfg, "maps", "umap", False):
        m.append("--umap")
    cmds["maps"] = ("plot_maps", m)
    return cmds


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run the pipeline")
    r.add_argument("--config", required=True)
    r.add_argument("--steps", default=None, help="comma-separated subset")
    r.add_argument("--from", dest="start", default=None, help="start at this step")
    r.add_argument("--dry-run", action="store_true", help="print commands only")
    sub.add_parser("steps", help="list steps")
    a = ap.parse_args()
    if a.cmd == "steps":
        print("\n".join(STEPS))
        return
    with open(a.config) as fh:
        cfg = yaml.safe_load(fh)
    for k in ("manifest", "chrom_sizes"):
        if k not in cfg:
            raise SystemExit(f"config lacks '{k}'")
    os.makedirs(cfg.get("outdir", "intergroups_out"), exist_ok=True)
    cmds = build_commands(cfg)
    todo = STEPS
    if a.steps:
        todo = [s.strip() for s in a.steps.split(",")]
    elif a.start:
        todo = STEPS[STEPS.index(a.start):]
    for s in todo:
        if s not in STEPS:
            raise SystemExit(f"unknown step {s}; choose from {STEPS}")
        if s not in cmds:
            print(f"\n=== {s}: skipped (not configured) ===", flush=True)
            continue
        mod, args = cmds[s]
        print(f"\n=== {s} ===\n$ python {os.path.join('intergroups', mod + '.py')} "
              + " ".join(shlex.quote(x) for x in args), flush=True)
        if a.dry_run:
            continue
        t0 = time.time()
        __import__(mod).main(args)
        print(f"--- {s} done in {time.time() - t0:.1f} s", flush=True)
    print("\nall requested steps finished", flush=True)


if __name__ == "__main__":
    main()
