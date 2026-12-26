#!/usr/bin/env bash
# End-to-end test of the intergroups tutorial on the committed synthetic data.
# Run from the repository root with the interchr-toolkit env active:
#     bash tests/test_intergroups.sh
# Checks: readers (.cool/.hic/.pairs.gz) reproduce the simulated contact totals,
# the depth gate drops the shallow pseudobulk, the four planted intergroups are
# recovered (>=90% recall and precision each, ARI >= 0.9), the stripe and the
# scattered noise cluster are removed by the filter, and the downstream
# enrichment / CpG saddle / contrast results match the simulation.
set -euo pipefail
PYTHON="${PYTHON:-python}"
ROOT="$(pwd)"
[[ -f intergroups/intergroups.py ]] || { echo "run from the repository root"; exit 2; }
OUT="${TEST_OUTDIR:-$(mktemp -d "${TMPDIR:-/tmp}/test_intergroups.XXXXXX")}"
mkdir -p "$OUT"
echo "output: $OUT"

sed "s#^outdir:.*#outdir: $OUT#" intergroups/config.example.yaml > "$OUT/config.yaml"
t0=$(date +%s)
bash intergroups/run_intergroups.sh "$OUT/config.yaml" 2>&1 | tee "$OUT/run.log"
echo "pipeline wall time: $(( $(date +%s) - t0 )) s"

# tiny FASTA for the CpG helper: known answer
printf ">c1\nACGTCGNNNN\nCGCGAAAAAA\n>c2\nNNNNNNNNNNNNNNNNNNNN\n" > "$OUT/tiny.fa"
"$PYTHON" intergroups/cpg_density.py --fasta "$OUT/tiny.fa" --window 10 --out "$OUT/tiny.bedGraph" > /dev/null

"$PYTHON" - "$OUT" <<'PY'
import sys, os, numpy as np, pandas as pd
from sklearn.metrics import adjusted_rand_score
out = sys.argv[1]
ex = "example_data/intergroups"
fails, oks = [], []
def check(cond, msg):
    (oks if cond else fails).append(msg)
    print(("PASS  " if cond else "FAIL  ") + msg)

# --- readers + depth gate --------------------------------------------------
man = pd.read_csv(f"{ex}/manifest.tsv", sep="\t")
rep = pd.read_csv(f"{out}/features.report.tsv", sep="\t")
m = man.merge(rep, on="pseudobulk_id")
check((m.inter_contacts == m.true_inter_contacts).all(),
      "inter-chr totals read from .cool/.hic/.pairs.gz equal the simulated totals")
check(set(rep.pseudobulk_id[~rep.kept]) == {"Glia_shallow"},
      "depth gate drops exactly the shallow pseudobulk")
f = np.load(f"{out}/features.npz")
sys.path.insert(0, "intergroups")
import iglib
Gc = iglib.load_genome(f"{ex}/genome.chrom.sizes", 1_000_000)
check(Gc.chroms == [f"chr{i}" for i in range(1, 9)] and Gc.total_bins == 390,
      f"chrX excluded; 8 autosomes, 390 bins of 1 Mb (got {Gc.total_bins})")
check(f["features"].shape == (36, Gc.n_pixels) and Gc.n_pixels == 66237,
      f"feature matrix 36 x 66237 (got {f['features'].shape})")

# --- recovery of planted intergroups ---------------------------------------
truth = pd.read_csv(f"{ex}/truth_pixels.tsv.gz", sep="\t")
pred = pd.read_csv(f"{out}/intergroups_pixels.tsv.gz", sep="\t")
k = ["chrom1", "start1", "chrom2", "start2"]
j = truth.merge(pred[k + ["intergroup"]], on=k, how="left")
j["intergroup"] = j.intergroup.fillna(-1).astype(int)
best = {}
for g in ["P1", "P2", "P3", "P4"]:
    s = j[j.label == g]
    ig = s.intergroup.value_counts().idxmax()
    rec = (s.intergroup == ig).mean()
    prec = ((pred.intergroup == ig).sum() and
            (s.intergroup == ig).sum() / (pred.intergroup == ig).sum())
    best[g] = ig
    check(ig > 0 and rec >= 0.9 and prec >= 0.9,
          f"{g} recovered as IG-{ig}: recall {rec:.3f}, precision {prec:.3f}")
check(len(set(best.values())) == 4, "the four planted groups map to four distinct intergroups")
for g, why in (("STRIPE", "stripe"), ("SCATTER", "salt_and_pepper")):
    s = j[j.label == g]
    frac = (s.intergroup < 0).mean()
    check(frac >= 0.9, f"{g}: {frac:.1%} of its pixels are in no kept intergroup")
flt = pd.read_csv(f"{out}/intergroups_filter.tsv", sep="\t")
check((flt.reason == "stripe").any(), "filter reports a 'stripe' cluster")
check((flt.reason == "salt_and_pepper").any(), "filter reports a 'salt_and_pepper' cluster")
# ARI over all clustered pixels: planted label vs intergroup (0 = background/none)
allpx = pred[k + ["intergroup"]]
lab = truth[truth.label.isin(["P1", "P2", "P3", "P4"])]
# build full pixel list from the features geometry
G = iglib.Genome.from_npz(f)
co = G.pixel_coords()
full = pd.DataFrame({"chrom1": np.array(G.chroms)[co["chrA"]], "start1": co["locA"] * G.res,
                     "chrom2": np.array(G.chroms)[co["chrB"]], "start2": co["locB"] * G.res})
igz = np.load(f"{out}/intergroups.npz")
full = full[igz["keep_mask"]]
full = full.merge(lab[k + ["label"]], on=k, how="left").merge(allpx, on=k, how="left")
ari = adjusted_rand_score(full.label.fillna("bg"), full.intergroup.fillna(0).astype(int))
check(ari >= 0.9, f"adjusted Rand index (planted vs recovered, all pixels) = {ari:.3f}")
n_ig = int(flt.intergroup.max())
check(n_ig == 4, f"exactly 4 intergroups kept (got {n_ig})")

# --- downstream -------------------------------------------------------------
M = pd.read_csv(f"{out}/enrichment.tsv", sep="\t", index_col=0)
cls = man.set_index("pseudobulk_id").cell_class.reindex(M.columns)
for g, want in (("P1", "NeuronA"), ("P2", "Glia"), ("P4", "Vascular")):
    top = M.loc[f"IG-{best[g]}"].groupby(cls.values).mean().idxmax()
    check(top == want, f"enrichment: IG for {g} is highest in {want} (got {top})")
cs = pd.read_csv(f"{out}/cpg_saddle.tsv", sep="\t").set_index("intergroup")
for g, want in (("P1", "A-A"), ("P2", "B-B"), ("P4", "A-B")):
    got = cs.loc[f"IG-{best[g]}", "call"]
    check(got == want, f"CpG saddle: IG for {g} is {want} (got {got})")
con = pd.read_csv(f"{out}/contrasts.tsv", sep="\t")
v = con[(con.contrast == "glia_vs_rest") & (con.intergroup == f"IG-{best['P2']}")].signed_nlp.iloc[0]
check(v > 5, f"contrast glia_vs_rest for P2's IG: signed -log10p = {v:+.1f} (> 5)")
v = con[(con.contrast == "vascular_vs_rest") & (con.intergroup == f"IG-{best['P3']}")].signed_nlp.iloc[0]
check(v < -3, f"contrast vascular_vs_rest for P3's IG: signed -log10p = {v:+.1f} (< -3)")
for fn in ("map_all.png", "map_per_intergroup.png", "map_umap.png", "enrichment.png",
           "cpg_saddle.png", "contrasts.png"):
    check(os.path.getsize(f"{out}/{fn}") > 1000, f"{fn} written")
sw = pd.read_csv(f"{out}/clusters.sweep.tsv", sep="\t")
check(len(sw) == 4 and int(sw.set_index("resolution").loc[2.0, "n_kept"]) == 4,
      "resolution sweep table written (4 resolutions; 4 kept at resolution 2)")

# --- CpG helper ---------------------------------------------------------------
bg = pd.read_csv(f"{out}/tiny.bedGraph", sep="\t", header=None)
# c1:0-10 'ACGTCGNNNN' + next base 'C': CG x2 over 6 ACGT; c1:10-20 'CGCGAAAAAA': 2/10; c2 all N skipped
check(len(bg) == 2 and abs(bg.iloc[0, 3] - 2 / 6) < 1e-4 and abs(bg.iloc[1, 3] - 0.2) < 1e-4,
      "cpg_density.py gives the known CpG densities on a toy FASTA")

print(f"\n{len(oks)} passed, {len(fails)} failed")
if fails:
    print("FAILED checks:\n  " + "\n  ".join(fails))
    sys.exit(1)
print("PASS: test_intergroups")
PY
