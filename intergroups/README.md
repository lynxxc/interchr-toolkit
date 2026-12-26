# intergroups — co-varying inter-chromosomal contacts across cell types

`intergroups` finds sets of **inter-chromosomal Hi-C pixels** that rise and
fall together across many cell types. You give it one contact map per cell type
(a *pseudobulk*: the merged contacts of all cells of that type). It returns
**intergroups**: clusters of (bin on chromosome A, bin on chromosome B) pairs
whose contact frequency co-varies across the pseudobulks. It also gives you each
intergroup's cell-type profile, its CpG (A/B) character, group-vs-group
statistics and genome-wide maps.

```
pseudobulk contact maps ─► per-pixel vectors ─► z-score + SVD ─► kNN + Leiden
   (.hic/.cool/.pairs)       (tnorm, trans only)                    │
                                                                    ▼
      maps · enrichment · CpG saddle · contrasts ◄─ renumber ◄─ noise filter
```

## The algorithm in plain words

1. **Features** (`build_features.py`). Each pseudobulk's contact matrix is read
   at bin size `res` (default 2.5 Mb) as raw observed counts. Only autosomes are
   used. Every chromosome is cut into `ceil(length / res)` bins. Every
   inter-chromosomal block (all chromosome pairs, natural order) is flattened
   row by row, and the blocks are joined into one long vector per pseudobulk.
   The vector is then divided by its own sum, i.e. by the total number of
   autosomal inter-chromosomal contacts ("tnorm"). This removes sequencing depth
   and differences in cis/trans ratio between libraries. Pseudobulks with too
   few inter-chromosomal contacts are dropped (`min_inter`).
2. **Integration** (`integrate.py`). Stack the vectors (pseudobulks × pixels),
   drop pixels that never vary (e.g. unmappable bins), and z-score each pixel
   across pseudobulks. Then run a truncated SVD with up to 50 components on the
   transposed matrix. Each pixel now has a short coordinate vector that says
   *in which cell types its contacts are relatively strong*.
3. **Clustering** (`cluster.py`). Build a k-nearest-neighbour graph on those
   coordinates (k = 15, pynndescent), weight edges by
   `exp(-(d / median d)^2)`, and partition it with Leiden (RBConfiguration,
   resolution 2.0). Clustering uses all SVD components, not a UMAP.
4. **Noise filter and numbering** (`filter_renumber.py`). Every cluster gets
   three tests:
   * **stripe**: one bin (the *hub*) paired with much of the genome. This is the
     usual sign of one artefactual bin in one sample. `hub_partner_frac` =
     (distinct bins paired with the hub inside the cluster) / (distinct bins
     used by *all* clustered pixels). The cluster is dropped if this is ≥ 0.50.
   * **salt-and-pepper**: real domains form blocks, noise is scattered.
     `contiguity` = fraction of the cluster's pixels that have at least one
     same-cluster neighbour (up, down, left or right) inside the same
     chromosome-pair block. The cluster is dropped if this is < 0.60.
   * **size**: the cluster is dropped if it has fewer than `min_pixels` pixels.

   The survivors are renumbered **IG-1 … IG-N** by ascending normalised entropy
   of their bin usage, so IG-1 is the most genomically concentrated.
5. **Downstream**
   * `enrichment.py`: the mean per-pixel z-score of each intergroup in each
     pseudobulk (SD units), shown as a clustered heatmap. This matrix is "the
     cell-type profile" of an intergroup.
   * `cpg_saddle.py`: rank the bins by CpG density (an A/B compartment proxy)
     into 20 quantiles. For each intergroup, histogram its pixels by
     (quantile of leg A, quantile of leg B), divide by the expectation from all
     pixels, and plot the log2 ratio. Corner averages are reported as A-A
     (CpG-rich × CpG-rich), B-B and A-B.
   * `contrasts.py`: t-test the enrichment values between two groups of
     pseudobulks that you define from manifest columns. Reported as
     signed −log10 p and Δ (SD).
   * `plot_maps.py`: whole-genome maps with every inter-chromosomal pixel
     coloured by its intergroup (white = none, grey = intra-chromosomal). There
     is one map with all intergroups, one panel per intergroup, and an optional
     pixel UMAP (for display only).

## Installation

```bash
conda env create -f environment.yml      # from the repository root
conda activate interchr-toolkit
```

Every script runs with `python intergroups/<script>.py --help`.

## Inputs

| input | format |
|---|---|
| **manifest** | TSV with a header. Required columns: `pseudobulk_id` and `path`. Any other columns (cell class, lineage, region, age…) are annotations for heatmap strips and contrasts. An optional `n_cells` column enables `min_cells`. Relative paths are resolved against the manifest's folder. |
| **contact files** | `.hic` (Juicer), `.cool`, or `.mcool` (read with hictkpy at `res`; that resolution must exist in the file), or 4DN `.pairs` / `.pairs.gz` (columns `readID chr1 pos1 chr2 pos2 …`, 1-based positions). Files of different types can be mixed. Raw counts are used, never balanced values. |
| **chrom.sizes** | `name<TAB>length`. Only autosomes (names that are a number, with or without `chr`) are used, unless `features.chroms` lists chromosomes explicitly. Names are matched to the contact files with or without the `chr` prefix. |
| **CpG track** (optional) | bedGraph `chrom start end value` at any window size (averaged into analysis bins, weighted by bp overlap), **or** a genome FASTA. To make a bedGraph from a FASTA, run `python intergroups/cpg_density.py --fasta genome.fa --window 2500000 --chrom-sizes genome.chrom.sizes --out cpg.bedGraph`. |

## Outputs (`outdir/`)

| file | content |
|---|---|
| `features.npz`, `features.report.tsv` | tnorm feature matrix; per-pseudobulk inter-chromosomal totals and kept/dropped |
| `svd.npz` | pixel scores, pseudobulk scores (`US`), singular values, `keep_mask` (non-zero-variance pixels) |
| `clusters.npz`, `clusters.sweep.tsv` | Leiden labels; optional resolution sweep (clusters, modularity, number passing the filter) |
| `intergroups_filter.tsv` | one row per Leiden cluster: `n_pixels, norm_entropy, top_chrpair, hub_bin, hub_partner_frac, contiguity, keep, reason, intergroup` |
| `intergroups.npz` | intergroup id per clustered pixel (−1 = none) |
| **`intergroups_pixels.tsv.gz`** | the answer: `chrom1 start1 end1 chrom2 start2 end2 intergroup` for every kept pixel |
| `enrichment.tsv/.png/.pdf` | intergroup × pseudobulk mean z matrix and clustered heatmap |
| `cpg_saddle.tsv/.png/.pdf`, `cpg_saddle_bins.tsv` | per-intergroup AA/BB/AB log2 O/E and call; per-bin CpG |
| `contrasts.tsv/.png/.pdf` | per contrast × intergroup: n, means, Δ, t, p, signed −log10 p |
| `map_all.png/.pdf`, `map_per_intergroup.png`, `map_umap.png` | genome-wide maps and pixel UMAP |

## Tutorial (synthetic example, about 3 minutes on 4 CPUs)

The example data in `example_data/intergroups/` are fully **simulated** by
`make_example_data.py`:

* 8 autosomes plus a chrX that must be ignored. At 1 Mb bins this gives 392
  bins and 66,935 inter-chromosomal pixels.
* 37 pseudobulks in four classes (NeuronA, NeuronB, Glia, Vascular, 9 each),
  plus one shallow pseudobulk. There are 34 `.cool` files, one `.hic` and two
  `.pairs.gz`.
* Background Poisson contacts with a per-bin bias. The first 2 Mb of chr8 are
  unmappable.
* Planted structures:

| planted | pixels | design | expected outcome |
|---|---|---|---|
| P1 | 864 | blocks among 4 segments (chr1/3/5/7), up in NeuronA, CpG-rich | kept intergroup, A-A |
| P2 | 1176 | blocks among 4 segments (chr2/4/6/8), up in Glia, CpG-poor | kept intergroup, B-B |
| P3 | 1000 | 3 segments, up in both neuron classes, down in Vascular | kept intergroup |
| P4 | 968 | 4 segments, up in Vascular, mixed CpG | kept intergroup, A-B |
| STRIPE | ~660 | chr2 bins 20–21 × every other chromosome, 3× up in one pseudobulk | removed: `stripe` |
| SCATTER | 700 | random pixels, up in NeuronB | removed: `salt_and_pepper` |

Run it from the repository root:

```bash
conda activate interchr-toolkit
bash intergroups/run_intergroups.sh intergroups/config.example.yaml
# same thing:  python intergroups/intergroups.py run --config intergroups/config.example.yaml
```

What you should see:

* **features**: `drop Glia_shallow: ... inter-chromosomal contacts < 100,000`,
  then `kept 36 of 37 pseudobulks; features (36, 66935)`.
* **integrate**: `keep 66,151/66,935 non-zero-variance pixels`. The pixels
  touching the unmappable chr8 bins are removed.
* **cluster**: a few hundred Leiden clusters. Almost all of them are background
  noise.
* **filter**: `4 intergroups kept`. The printed table lists IG-1…IG-4, each with
  ~900–1200 pixels and contiguity > 0.9. Dropped clusters are mostly
  `salt_and_pepper` (background and SCATTER), plus one `stripe` (the chr2 hub,
  `hub_partner_frac` ≈ 0.85).
* **enrichment**: the top pseudobulks of each IG are NeuronA*, Glia*, Neuron*
  or Vascular*, matching P1–P4.
* **cpg**: P1 → A-A, P2 → B-B, P4 → A-B.
* **contrasts**: e.g. `glia_vs_rest` is strongly positive for the Glia
  intergroup, and `vascular_vs_rest` is negative for P3.
* Figures: `results/intergroups_example/map_all.png` shows four coloured block
  patterns on a white background.

Re-run single steps after changing parameters:

```bash
bash intergroups/run_intergroups.sh my.yaml --from filter        # re-filter + downstream
bash intergroups/run_intergroups.sh my.yaml --steps cpg,maps
bash intergroups/run_intergroups.sh my.yaml --dry-run            # print the commands
```

The automated check is `bash tests/test_intergroups.sh`. It runs the tutorial
and asserts recall and precision ≥ 0.9 for every planted group, ARI ≥ 0.9,
removal of STRIPE and SCATTER, and the expected enrichment, CpG and contrast
results.

To regenerate the example data (needs hictkpy):
`python example_data/intergroups/make_example_data.py`.

## Parameters

| config key | CLI flag | default | meaning |
|---|---|---|---|
| `res` | `--res` | 2,500,000 | bin size (bp) |
| `features.min_inter` | `--min-inter` | 1e7 | minimum autosomal inter-chromosomal contacts per pseudobulk (example: 1e5) |
| `features.min_cells` | `--min-cells` | 0 (off) | minimum `n_cells` (manifest column) |
| `features.chroms` | `--chroms` | autosomes | explicit chromosome list |
| `integrate.max_pcs` | `--max-pcs` | 50 | SVD components (capped at n − 1) |
| `cluster.knn` | `--knn` | 15 | neighbours in the kNN graph |
| `cluster.resolution` | `--resolution` | 2.0 | Leiden resolution (higher = more, smaller clusters) |
| `cluster.sweep` | `--sweep` | none | resolutions to summarise in `clusters.sweep.tsv` |
| `*.seed` | `--seed` | 42 | random seeds (SVD, kNN, Leiden, UMAP) |
| `filter.stripe` | `--stripe` | 0.50 | drop if `hub_partner_frac` ≥ this |
| `filter.min_contig` | `--min-contig` | 0.60 | drop if `contiguity` < this |
| `filter.min_pixels` | `--min-pixels` | 3000 | drop smaller clusters (example: 200) |
| `cpg.quantiles` | `--quantiles` | 20 | CpG rank quantiles |
| `contrasts` | `--contrast` | — | `NAME:COLUMN:A|A2:B` (B may be `rest`) |
| `contrast_welch` | `--welch` | false | Welch instead of equal-variance t-test |
| `maps.umap` | `--umap` | false | also draw a pixel UMAP |
| `threads` | `--threads` | 1 | parallel file readers |

## Tips and gotchas

* **Scale `min_pixels` with your pixel count.** The production value of 3000
  was chosen for 2.5 Mb bins on the human autosomes (~650,000 pixels, ~1,150
  bins). At 1 Mb the pixel count grows about 6-fold. Look at
  `clusters.sweep.tsv` and the `too_small` rows of `intergroups_filter.tsv`
  before you settle on a value.
* **Depth gate.** Shallow pseudobulks add noise to every pixel's z-score. The
  default (1e7 inter-chromosomal contacts) assumes 2.5 Mb bins on a human
  genome; check the `inter_contacts` column of `features.report.tsv`.
* **Chromosome names.** `chr1` and `1` are matched automatically. If the file
  was built on a different assembly than your chrom.sizes, out-of-range pixels
  are reported and ignored.
* **Pseudobulks are not independent samples.** They share donors, batches and
  depth, so treat contrast p-values as a ranking statistic.
* **Raw counts only.** Balancing would remove part of the signal and mixes
  poorly with tnorm, so `.hic` / `.cool` files are always read with
  normalisation `NONE`.
* **Memory.** The feature matrix is n_pseudobulks × n_pixels in float64. At
  2.5 Mb human that is ~5 MB per pseudobulk (400 pseudobulks ≈ 2 GB). Leiden
  on ~650k pixels needs ~10–20 GB RAM and runs for tens of minutes.
* **Unmappable bins.** Bins with no contacts in any pseudobulk are dropped
  from clustering (zero variance). They are drawn white at their true
  position, so map coordinates stay genome-accurate.
* **UMAP is for display.** Clusters come from the full SVD space, so the
  UMAP can show overlapping intergroups that are well separated in the
  clustering space.
