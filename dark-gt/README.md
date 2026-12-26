# Dark-GT: calling Hi-C contacts of "dark" repetitive DNA

Standard Hi-C pipelines discard every read that does not map uniquely (MAPQ 0). That throws away all
contacts made by large tandem-repeat arrays (centromeric alpha satellite, HSat2/3, rDNA, mouse major
satellite, ...), which is why they look like empty "dark" stripes in contact maps. **Dark-GT** keeps
those reads and calls:

* **dark-gen contacts**: one leg inside a repeat array (the *dark* leg), the other in unique genome
  (the *genomic* leg). These give a 4C-like track per repeat class: which parts of the genome touch
  the repeat.
* **dark-dark contacts**: both legs in repeats, e.g. centromere-centromere contacts between chromosomes.
* The **chromosome of origin** of the repeat leg whenever the repeat copy is chromosome-specific
  (e.g. active alpha-satellite HORs), using a near-best multimapping rule.

It runs on bulk Hi-C / dip-C libraries **and** single cells (dip-C, and bisulfite snm3C-seq), works for
**any repeat annotation you supply**, and can place the phased dark contacts of one cell onto its
haplotype-resolved 3D genome structure.

```
FASTQ ─01 minibwa map (keep multimappers)─▶ SAM ─02 classify + call (+PCR dedup)─▶ tracks / tables
                                                     │ single cells: one call per cell
                                                     └─03 aggregate─▶ pseudobulk + cells × features
                                          04 plots          phase3d: SNP-phase genomic legs ─▶ 3D structure
```

## Contents

| file | what |
|---|---|
| `01_index_map.sh` | build the minibwa index; map bulk, single-cell or snm3C (bisulfite) read pairs |
| `02_call.sh` | classify alignments by repeat class and call contacts (`lib/classify_aln.awk` + `lib/darkgt_call.py`) |
| `03_aggregate_sc.sh` | sum per-cell calls into pseudobulk tracks, CPM tracks, cells × features matrices |
| `04_plot.sh` | track plot, chromosome-resolved heatmap, dark-dark heatmap |
| `config.example.sh` | every parameter, with defaults |
| `presets/t2t_centromere/` | T2T-CHM13 centromere preset: class table, cenSat v2.1 BED, converter, ready-made class BED |
| `presets/mouse_major_satellite/` | mouse major/minor satellite class table + RepeatMasker converter |
| `phase3d/` | phase dark contacts with SNPs and paint them on a dip-C 3D structure |
| `slurm/sc_map_call_array.sbatch` | generic array job for many cells (edit the partition placeholder) |

## Installation

From the repository root:

```bash
conda env create -f environment.yml && conda activate interchr-toolkit
bash install_tools.sh && export PATH=$PWD/bin:$PATH      # provides minibwa
```

## The algorithm in plain words

**1. Mapping.** Reads are mapped with `minibwa map --hic -c 1000 -N 300 --outn 300`. `--hic` maps the
two mates independently and splits chimeric reads into primary + supplementary pieces; `-N/--outn 300`
keeps up to 300 near-best secondary alignments (needed to judge where a repeat read *could* come from);
`-c 1000` keeps seeds that occur many times inside large arrays. For snm3C-seq the bisulfite mode is used
with the mates in swapped order (see Tips).

**2. Classification.** Every alignment gets the class label of the repeat interval at its position
(binary search in your class BED). Positions outside all intervals are unique genome.

**3. Legs.** Each mate is one leg, positioned at its primary alignment (start + half the aligned length).
A leg is *dark* if its primary or a supplementary alignment falls in an **anchor** class (if several,
the one listed first in the class table wins). Legs hitting an **exclude** class are discarded as partners.

**4. Chromosome of origin ("outs" rule).** The dark leg's *arm* is every alignment (incl. secondaries) that
covers the same part of the read and has the same class. With best alignment score `AS*`, Dark-GT
collects the chromosomes of arm alignments with `AS >= 0.95·AS*` (level `o95`) and `AS >= 0.80·AS*`
(`o80`): one chromosome → called; several → `AMB`. Calls outside the class's `resolve` list (or any
call for `resolve = none`) become `AMB`. `o95` is the default analysis level; `o80` is stricter
(a call survives only if no other chromosome is within 20% of the best score).

**5. Forks.**
`dark-gen` (genomic leg MAPQ ≥ 30, not in an excluded repeat, not blacklisted) → a total track per class
(all contacts, including AMB) and a chromosome-resolved table (called contacts only).
`dark-dark` → chromosome × chromosome table of confidently called pairs that differ in class or chromosome.
`gen-gen` → cis/trans tally for QC.

**6. PCR duplicates.** Only dark-gen contacts are deduplicated, on the *genomic* leg (the dark leg is
repetitive, so its coordinate means little): contacts of the same class on the same chromosome whose
genomic midpoints lie within `DUPDIST` bp of the last kept one are duplicates. `DUPDIST = 1` for bulk,
`100` for single cells (as in hickit). Single cells are deduplicated **one cell at a time, before**
aggregation. Dark-dark contacts are never deduplicated.

## Inputs

| input | format |
|---|---|
| reference FASTA | the genome *with the repeat arrays assembled* (for human: T2T-CHM13v2.0) |
| Hi-C reads | paired FASTQ (bulk library, or one pair of files per cell) |
| class BED | `chrom start end class_label` (0-based, non-overlapping; extra columns ignored) |
| class table | TSV `label role resolve [description]` (see below) |
| blacklist (optional) | BED of artifact regions; genomic legs inside are dropped |

**Class table.** One row per class label used in the BED:

| column | values |
|---|---|
| `role` | `anchor` = analysed dark class (priority = row order); `exclude` = repetitive, neither anchor nor genomic partner; `genome` = treat as unique genome |
| `resolve` (anchors) | `ALL` = any chromosome may be called; `chrA,chrB` = only these chromosomes are trusted; `none` = never chromosome-resolved |

Labels in the BED that are missing from the table are treated as `exclude` (with a warning).

## Outputs (`02_call.sh` → `$OUTDIR/call/NAME/NAME.*`)

| file | content |
|---|---|
| `NAME.contacts.tsv.gz` | one row per dark-gen / dark-dark contact: `qname type dark_class dark_chr dark_mid call_o95 call_o80 part_class part_chr part_mid part_call_o95 part_call_o80 dup` (`type` = `<class>-gen` or `dark-dark`; for dark-gen the partner is the genomic leg; `dup` = 1 for PCR duplicates) |
| `NAME.<class>.bedGraph` | total dark-gen track of the class: genomic bin (`BIN`, 50 kb) and deduplicated count |
| `NAME.<level>.<class>.resolved.tsv` | `dark_chr gen_chr bin_start count` (classes with a resolve rule) |
| `NAME.<level>.darkdark.tsv` | `class_a class_b chr_a chr_b count` |
| `NAME.stats.tsv` | `metric value`: pairs, fork counts, `dark_gen_raw_<class>` / `dark_gen_uniq_<class>` / `dark_gen_dup_pct_<class>`, resolved inter/intra counts, rejected partners, gen-gen cis/trans |

`03_aggregate_sc.sh` → `PREFIX.cell_metrics.tsv`, `PREFIX.<class>.bedGraph` (sum of cells),
`PREFIX.<class>.cpm.bedGraph`, `PREFIX.<level>.<class>.resolved.tsv`, `PREFIX.<level>.darkdark.tsv`,
`PREFIX.<class>.cells_x_bins[.cpm].tsv.gz` (cells × `MATRIX_BIN` genomic bins) and
`PREFIX.<level>.<class>.cells_x_darkchr.tsv` (cells × called dark chromosome, inter-chromosomal contacts).

Tracks are raw counts; normalise downstream (the aggregate step writes CPM = value / track sum × 10⁶).

## Tutorial on the example data

The example (`example_data/dark-gt/`) is a 11.8 Mb **mini reference** stitched from public
T2T-CHM13v2.0 slices (`ref/manifest.tsv`): 300 kb of the active alpha-HOR arrays of chrX, chr17 and chr9,
chr1 HSat2, chr9 HSat3, a chr13 rDNA piece and a chr13 beta-satellite piece, each embedded in ~2 Mb of
unique arm sequence. Reads are **simulated** with known truth (`truth/`): a bulk library with planted PCR
duplicates, five dip-C-like single cells drawn from random 3D structures, one snm3C-like bisulfite cell,
heterozygous SNPs and the 3D structure of cell1. The generator is `example_data/dark-gt/scripts/make_example_data.py`.
Run everything from the repository root (≈2 min on 4 CPUs; `tests/test_dark-gt.sh` runs all steps
below and checks the results).

### Step 0 - class BED from the T2T centromere preset

```bash
mkdir -p dark-gt_out
python3 dark-gt/presets/t2t_centromere/censat_to_classes.py \
    example_data/dark-gt/ref/mini_t2t.censat.bed > dark-gt_out/mini_t2t.classes.bed
cut -f4 dark-gt_out/mini_t2t.classes.bed | sort | uniq -c
```
The converter turns cenSat names (`hor_X_1(S3CXH1L)`, `hsat2_1_6(A2,A1,B)`, `ct_X_1(p_arm)`, ...) into
class labels. With `presets/t2t_centromere/classes.tsv` the anchors are `alphaHOR_active` (any
chromosome), `HSat2` (chr1, chr16 trusted), `HSat3` (chr9, chrY trusted) and `rDNA` (aggregate only);
inactive/divergent HOR, monomeric alpha, beta/gamma satellite, HSat1/4/5 etc. are excluded; the
centromere-transition sequence `ct` counts as genome. For the full genome use the shipped
`presets/t2t_centromere/chm13v2.0_darkgt_classes.bed.gz`.

### Step 1 - index and map

```bash
CFG=dark-gt/config.example.sh
bash dark-gt/01_index_map.sh $CFG index
bash dark-gt/01_index_map.sh $CFG map bulk bulk \
    example_data/dark-gt/reads/bulk_R1.fq.gz example_data/dark-gt/reads/bulk_R2.fq.gz
```
→ `dark-gt_out/sam/bulk.sam.gz` (+ `bulk.maplog`, ~100% of reads mapped). Keep the SAM unsorted: the
caller needs the records of each read name together.

### Step 2 - call dark contacts (bulk)

```bash
bash dark-gt/02_call.sh $CFG bulk dark-gt_out/sam/bulk.sam.gz bulk
column -t dark-gt_out/call/bulk/bulk.stats.tsv | grep -E 'dark_gen_(raw|uniq|dup)|dark_dark$|gen_gen'
```
Expect ~11,000 dark-gen contacts across the four classes (e.g. `dark_gen_raw_alphaHOR_active` 5482 →
`dark_gen_uniq_alphaHOR_active` 5036, i.e. ~8% PCR duplicates), ~3,600 dark-dark pairs and ~11,000
high-quality gen-gen pairs. Look at
`bulk.o95.alphaHOR_active.resolved.tsv`: each contact is attributed to chrX, chr17 or chr9 alpha.
rDNA has a total track but no resolved table (`resolve = none`).

Check against the truth:
```bash
python3 example_data/dark-gt/scripts/evaluate.py calls --truth example_data/dark-gt/truth/bulk.truth.tsv.gz \
    --contacts dark-gt_out/call/bulk/bulk.contacts.tsv.gz --classes dark-gt/presets/t2t_centromere/classes.tsv
```
Expected: dark-gen recall ≈ 0.95 (the rest are genomic legs with MAPQ < 30), precision 1.0,
chromosome-call rate and accuracy 1.0 for alpha HOR / HSat2 / HSat3, all rDNA contacts AMB,
99.5% of planted duplicate groups reduced to exactly one contact (0.2% false duplicates),
dark-dark recall 1.0.

### Step 3 - single cells

```bash
for i in 1 2 3 4 5; do
  bash dark-gt/01_index_map.sh $CFG map sc cell$i \
      example_data/dark-gt/reads/cells/cell${i}_R1.fq.gz example_data/dark-gt/reads/cells/cell${i}_R2.fq.gz
  bash dark-gt/02_call.sh $CFG cell$i dark-gt_out/sam/cell$i.sam.gz sc      # DUPDIST = 100
done
bash dark-gt/03_aggregate_sc.sh $CFG example_data/dark-gt/cells.tsv dark-gt_out/sc/pseudobulk
```
`sc` mode deduplicates each cell with `DUPDIST = 100`, which also removes the simulated
near-duplicates whose genomic leg is shifted by up to 60 bp (bulk mode, `DUPDIST = 1`, would keep them).
Per cell the evaluation gives recall 0.92-0.98 and precision 1.0; 1-3% of genuine contacts are
collapsed as duplicates because the simulated cells pack ~300 dark-gen contacts into a 12 Mb genome
(far denser than a real cell).
Outputs: `dark-gt_out/sc/pseudobulk.*` - per-cell metrics, pseudobulk and CPM tracks, and the
`cells_x_bins` / `cells_x_darkchr` matrices (5 rows) ready for clustering or plotting. For hundreds of
cells use `slurm/sc_map_call_array.sbatch`.

**snm3C-seq (bisulfite) cells** need a bisulfite index and the `meth` mapping mode:
```bash
INDEX=dark-gt_out/index/mini_t2t.meth.mbi bash dark-gt/01_index_map.sh $CFG index --meth
INDEX=dark-gt_out/index/mini_t2t.meth.mbi bash dark-gt/01_index_map.sh $CFG map meth cell_meth \
    example_data/dark-gt/reads/cells/cell_meth_R1.fq.gz example_data/dark-gt/reads/cells/cell_meth_R2.fq.gz
bash dark-gt/02_call.sh $CFG cell_meth dark-gt_out/sam/cell_meth.sam.gz sc
```
In the example the bisulfite cell maps as well as the dip-C cells (recall 0.97, chromosome calls 1.0);
on real data bisulfite conversion lowers sequence complexity, so expect somewhat more ambiguous
repeat reads.

### Step 4 - figures

```bash
bash dark-gt/04_plot.sh $CFG dark-gt_out/call/bulk/bulk
bash dark-gt/04_plot.sh $CFG dark-gt_out/sc/pseudobulk
```
→ `figures/<name>.tracks.png` (CPM tracks of every class along the genome, grey = repeat arrays),
`<name>.o95.<class>.resolved.png` (dark chromosome × genomic position) and `<name>.o95.darkdark.png`
(raw and normalised by the product of the two repeat-array lengths, L_A·L_B, because a dark-dark contact
needs both ends inside the arrays). In the example the simulated contacts are uniform, so the tracks
are flat; on real data they show which genomic regions touch each repeat.

### Step 5 - bring your own repeat

Any repeat family works: write a BED with your class labels and a class table. The example labels the
chr13 beta-satellite array `betaSat` (an anchor) and every other satellite `otherSat` (excluded):
```bash
cat example_data/dark-gt/custom/my_classes.tsv
CLASS_BED=example_data/dark-gt/custom/my_repeats.bed CLASS_TABLE=example_data/dark-gt/custom/my_classes.tsv \
  bash dark-gt/02_call.sh $CFG bulk_custom dark-gt_out/sam/bulk.sam.gz bulk
```
No re-mapping is needed: the same SAM is re-classified. With the centromere preset these beta-satellite
contacts were rejected (beta satellite = exclude); now they are called as `betaSat-gen` and attributed
to chr13. Rules of thumb for your own annotation:
* label **all** repeats that should not act as a unique partner as `exclude`, otherwise multimapping
  reads in them are simply lost to the MAPQ filter (harmless) or, worse, counted as genome if they get
  MAPQ ≥ 30;
* use `resolve = none` for families whose copies are near-identical between chromosomes, a whitelist for
  families that are only chromosome-specific in some places, `ALL` for chromosome-specific arrays;
* annotations from RepeatMasker can be converted with `presets/mouse_major_satellite/rmsk_to_classes.py`
  (`--map REPNAME=class`).

### Step 6 - dark contacts on a 3D structure (phase3d)

For a single cell with a haplotype-resolved 3D structure (dip-C `.3dg`, homologs `chrN(pat)` /
`chrN(mat)` or hickit-style `chrNa`/`chrNb`) and phased heterozygous SNPs, `phase3d` decides which
homolog each dark-gen contact's genomic leg belongs to and places it on the structure:

```bash
CONTACTS=dark-gt_out/call/cell1/cell1.contacts.tsv.gz PHASE_SAM=dark-gt_out/sam/cell1.sam.gz \
OUT=dark-gt_out/phase3d/cell1 INTER_ONLY=1 IMPUTE_GAP=100000 CLEAN_R1=200000 CLEAN_R2=1000000 \
  bash dark-gt/phase3d/run_phase3d.sh dark-gt/phase3d/config.example.sh
python3 example_data/dark-gt/scripts/evaluate.py phase --truth example_data/dark-gt/truth/cell1.truth.tsv.gz \
    --phased dark-gt_out/phase3d/cell1/phased_contacts.tsv
```
Stages:
0. **SNPs**: keep heterozygous SNPs, uppercase alleles (soft-masked references leak lowercase alleles
   that would never match read bases; the example SNP file contains some on purpose).
1. **Genomic legs** of dark-gen contacts (PCR duplicates already removed); the dark *source* is the
   chromosome called at `LEVEL` (`AMB` when unresolved).
2. **Direct phasing**: each genomic-leg read votes pat/mat at the het SNPs it covers (primary alignment,
   MAPQ ≥ 30, base quality ≥ 20; ties unresolved).
3. **Per-source imputation and cleaning**: per (class, source, genomic chromosome), contact bins closer
   than `IMPUTE_GAP` (500 kb) form a stretch that takes its majority haplotype; then beads without
   same-homolog support are removed (≥1 neighbour within 1 Mb, then ≥2 within 10 Mb).
4. **Export**: `dark3d.contacts3d.tsv` (contacts with x, y, z), `dark3d.png` (static 3D view),
   `dark3d.html` (interactive, rotatable; loads plotly.js from its CDN when opened), plus per-class
   `*.colorfile`, `*.bead_counts.tsv`, `*.total.dense.txt` for dip-C/PyMOL rendering
   (`dip-c vis -M -c alphaHOR_active.colorfile plain.3dg > alpha.cif`).

`INTER_ONLY=1` keeps inter-chromosomal contacts only: a repeat array touching its *own* chromosome
contacts both homologs at the same genomic positions, so imputation cannot separate them (for
unresolved sources such as rDNA the chromosome the dark read mapped to is used).
The mini chromosomes are only ~2 Mb long, so the tutorial scales the imputation gap and cleaning
windows down (`IMPUTE_GAP=100000 CLEAN_R1=200000 CLEAN_R2=1000000`); for a human genome keep the
defaults (500 kb; 1 Mb / 10 Mb). Expected: 89 inter-chromosomal dark-gen legs, 25% phased directly by
SNPs (100% correct), 33% after imputation + cleaning (100% correct). With the human-scale windows on
this tiny genome more contacts are phased (~64%) but only ~89% correctly, because stretches then span
whole chromosomes and mix homologs.

If the structure was built on a different assembly than the one used for dark calls (e.g. dark calls
on T2T-CHM13, structure on GRCh38), map the same reads to the structure genome, set
`PHASE_SAM=<that SAM>`, use SNPs in structure coordinates and set `BRIDGE=1`; reads are matched by name,
no liftover needed.

## Parameters

| variable (config) | default | meaning |
|---|---|---|
| `MB_N` | 300 | secondary alignments kept by minibwa (`-N`, `--outn`); 10 is enough for mouse satellites |
| `MB_C` | 1000 | minibwa max seed occurrences |
| `MB_EXTRA` | – | extra minibwa options; minibwa only reports secondaries within 80% of the best score (`--outs 0.8`), so add `--outs=<x>` if you use a level below 0.8 |
| `CLASSIFY_MODE` | point | `point` = class at alignment start (fast, production); `span` = class covering most of the aligned span |
| `BIN` | 50000 | track bin size |
| `MAPQ` | 30 | minimum MAPQ of the genomic leg |
| `LEVELS` | `o95=0.95,o80=0.80` | near-best fractions for chromosome calls |
| `DUPDIST_BULK` / `DUPDIST_SC` | 1 / 100 | PCR-duplicate distance on the genomic leg (negative = off) |
| `CHROMS` | all | allowed chromosomes (comma list or .fai); e.g. human `chr1,...,chr22,chrX,chrY` |
| `BLACKLIST` | – | artifact BED for genomic legs (e.g. T2T exclude ranges) |
| `MATRIX_BIN` | 200 kb (example) | bin of the single-cell cells × bins matrix (~1 Mb for human) |
| `DISPLAY_BIN` | 100 kb (example) | plot bin (~1 Mb for human) |
| phase3d `RES` | 20000 | structure particle size |
| phase3d `IMPUTE_GAP` | 500000 | maximal gap inside an imputation stretch |
| phase3d `CLEAN_R1/C1`, `CLEAN_R2/C2` | 1 Mb/1, 10 Mb/2 | cleaning passes |
| phase3d `MIN_MAPQ` / `MIN_BQ` | 30 / 20 | phasing filters |

All Python tools have `--help` and can be run directly (`dark-gt/lib/*.py`, `dark-gt/phase3d/lib/*.py`).

## Tips and gotchas

* **Reference**: use an assembly in which the arrays exist (T2T). On GRCh38 the centromeres are models
  and most satellites are absent; dark calls there are not meaningful.
* **snm3C file order**: minibwa `--meth` expects the first FASTQ to be C→T converted and the second G→A.
  snm3C/snmC-seq2 reads are the opposite (R1 G→A, R2 C→T), so `01_index_map.sh map meth` passes **R2
  first**. Mapping in native order gives mostly noise. Do not use methylation calls from such a swapped run.
* **Do not sort the SAM** before calling (records of a read must stay together), and do not filter
  secondary alignments.
* **Single cells**: never pool reads and deduplicate the pool; call each cell, then aggregate.
* **HSat2/HSat3 chromosome calls**: the preset only trusts chr1/chr16 (HSat2) and chr9/chrY (HSat3), where
  the arrays are distinctive. Set `resolve` to `ALL` to see every call (and judge them yourself).
* **Enzyme choice**: AT-rich satellites can lack the recognition site of your restriction enzyme
  (e.g. mouse major satellite has almost no GATC); low dark yields may be a library property.
* **Runtime**: the caller streams; memory scales with the number of dark-gen contacts (kept for
  deduplication). A 100 M-pair human library takes a few hours on 3 CPUs; map with 8–16 threads.
* The total track counts AMB contacts too; for chromosome-specific questions use the resolved table.
