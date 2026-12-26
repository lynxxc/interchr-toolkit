# Dip-Novo: de novo phasing → single-cell validation → haplotype-resolved 3D genomes

Dip-Novo builds haplotype-resolved single-cell 3D genome structures (dip-C) for
any diploid individual, without parental data or a pre-existing phased panel:

1. **Phase the genome de novo** from bulk long reads (PacBio HiFi) + bulk Hi-C,
   by either of two independent routes:
   - **path A – assembly**: hifiasm (Hi-C phasing mode) → two haplotype
     assemblies → dipcall → phased VCF;
   - **path B – read-based**: HiFi and Hi-C reads aligned to the reference →
     heterozygous SNVs → HapCUT2 (`--hic 1`) → phased VCF.
2. **Validate the phasing with the single cells themselves.** Inside one
   nucleus each homolog is a separate physical object, so (i) contacts between
   two loci of a chromosome almost always join the same homolog and (ii) all
   correctly phased segments of a homolog share the same inter-chromosomal
   neighbours. A switch error breaks both patterns; Dip-Novo scans the genome
   for these breaks.
3. **Correct** switches exactly by swapping the haplotypes of every
   heterozygous site in the switched segment (optionally located to SNP
   resolution by comparing paths A and B).
4. **Build 3D structures** per cell with hickit (haplotype imputation + 3D
   modelling over several replicates) and dip-c (cleaning, alignment).
5. **QC** structures by replicate reproducibility (RMS RMSD).

```
HiFi + Hi-C ─┬─ 01_phase_hifiasm.sh  (A) ─┐
             └─ 01b_phase_hapcut2.sh (B) ─┴─ compare_phasings.py
                                  │
single cells (aln.sam.gz) ── 02a_validate_cells.sh ── 02b_aggregate_validation.py
                                  │        candidate_switches.tsv, suggested_flips.bed
                  compare_phasings.py --refine-bed  (SNP-level boundary, optional)
                                  │
                         03_flip_vcf.py  → corrected VCF → vcf_to_snps.py → snps.txt.gz
                                  │
              04_structure.sh → 05_qc.py → 06_render.py (optional)
```

## Installation

```bash
conda env create -f environment.yml      # from the repo root
conda activate interchr-toolkit
bash install_tools.sh                    # hickit, hickit.js, dipcall -> ./bin
export PATH=$PWD/bin:$PATH
```
Tools used: `hifiasm`, `run-dipcall` (dipcall kit), `minimap2`, `bwa`,
`samtools`, `bcftools`, `extractHAIRS`/`HAPCUT2` (HapCUT2), `hickit`,
`hickit.js`, `dip-c` (pip package `run-dipc`), Python 3 with numpy, pandas,
matplotlib, pysam.

## Inputs

| input | format | notes |
|---|---|---|
| reference | FASTA (+`.fai`, bwa index made on demand) | the SAME reference the single cells are mapped to; chromosome names must be `chr1..`, `chrX`, `chrY` (or `1..`, `X`, `Y`) |
| HiFi reads | FASTQ(.gz), comma-separated list allowed | ~15-30x per haplotype for a real genome |
| bulk Hi-C | paired FASTQ(.gz), one R1/R2 pair per library | any restriction enzyme; list each library separately |
| single cells | `cells.tsv`: `cell_id <TAB> path/to/aln.sam.gz` | dip-C/Hi-C reads mapped with `bwa mem -5SP` |
| sex | `male`/`female` (phasing); `auto` allowed for structures | male needs `PAR_BED` (pseudo-autosomal regions of the reference) |

All settings live in one bash config file (copy `config.example.sh`).

## Outputs

| file | content |
|---|---|
| `phaseA_hifiasm/snps.txt.gz`, `phaseB_hapcut2/snps.txt.gz` | hickit SNP files: `chrom  pos(1-based)  allele_hap1  allele_hap2` (tab, no header; phased het SNVs only) |
| `phaseA_hifiasm/<SAMPLE>.dip.vcf.gz`, `phaseB_hapcut2/<SAMPLE>.hapcut2.phased.vcf.gz` | phased VCFs |
| `compare/<x>.summary.tsv`, `.bins.tsv`, `.discordant_segments.bed`, `.refined.bed` | A-vs-B concordance per chromosome / bin, discordant runs, SNP-resolution switch intervals |
| `validate_<label>/report.candidate_switches.tsv` | bin boundaries with an intra-chromosomal dip and/or inter-chromosomal sign flip |
| `validate_<label>/report.blocks.tsv`, `.suggested_flips.bed`, `.switch_diagnostics.png` | per-block evidence, bin-resolution flips, diagnostic figure |
| `structures/<cell>/3dg/<res>.<rep>.clean.3dg` | cleaned 3D structure per replicate: `chrom(hap) locus x y z` |
| `structures/<cell>/contacts.pairs.gz`, `impute.pairs.gz`, `impute.con.gz` | phased contacts, imputed contacts, confident contacts |
| `structures/qc.tsv` | per-cell contacts, phased fractions, RMS RMSD, pass flag |

## Tutorial (simulated example, ~15 min on 4 CPUs)

The example is a tiny 16-Mb **female** "genome" made of four slices of the
public GRCh38 reference (renamed `chr1`, `chr2`, `chr3`, `chrX`) with simulated
heterozygous SNPs (~1 per 400 bp). Reads are simulated from the two true
haplotypes: HiFi (15x per haplotype), bulk Hi-C (600k pairs) and 20 single
cells, each with its own random 3D conformation per homolog (polymer squashed
into a territory; territories packed side by side) from which contacts
(~15k per cell, 5-25% inter-chromosomal) are drawn by spatial proximity. All commands are run
from the repository root.

### Step 0 – create the example data

```bash
bash example_data/dip-novo/prepare_example.sh work/dip-novo 4
```
Writes `work/dip-novo/{ref,reads,cells}/` and `work/dip-novo/cells.tsv`
(20 cells, each with an `aln.sam.gz` mapped by `bwa mem -5SP`). The committed
files are only `ref.fa.gz`, `truth.phased.vcf.gz`, `demo_switch.bed` and the
two generator scripts (`make_example.py` made the committed files from GRCh38;
`simulate_reads.py` makes all reads deterministically).

`dip-novo/config.example.sh` already points to these paths (`WORK=work/dip-novo`).

### Step 1A – phasing by assembly (hifiasm + dipcall)

```bash
bash dip-novo/01_phase_hifiasm.sh dip-novo/config.example.sh
```
Runs `hifiasm -o example --h1 hic.R1 --h2 hic.R2 hifi.fq.gz`, converts the
`*.hic.hap{1,2}.p_ctg.gfa` to FASTA, runs `run-dipcall` (`-x PAR.bed` for
males) and converts the phased VCF with `vcf_to_snps.py`. Expect 4 contigs
per haplotype (one per chromosome) and ~40,000 phased het SNPs in
`work/dip-novo/out/phaseA_hifiasm/snps.txt.gz` (~5 min). The example config
passes `HIFIASM_OPTS="-f0 -r1"` (no 16-GB k-mer Bloom filter, one correction
round) because the genome is tiny and the reads are clean; use the hifiasm
defaults (`HIFIASM_OPTS=""`) for a real genome.

### Step 1B – phasing by HapCUT2 (independent alternative)

```bash
bash dip-novo/01b_phase_hapcut2.sh dip-novo/config.example.sh
```
Aligns HiFi (`minimap2 -ax map-hifi`) and Hi-C (`bwa mem -5SP`), calls het
SNVs with `bcftools mpileup -X pacbio-ccs | bcftools call -mv` (biallelic,
heterozygous, QUAL ≥ 20; or set `HET_VCF` to use your own caller), then per
chromosome:
```
extractHAIRS --pacbio 1 --new_format 1 --ep 1 ... (HiFi)
extractHAIRS --hic 1 --new_format 1 --maxIS 40000000 ... (Hi-C)
HAPCUT2 --nf 1 --hic 1 --fragments hifi+hic.frags --VCF het.vcf --outvcf 1
```
Only the largest phase block per chromosome is kept (`HAPCUT2_BLOCKS`),
because the relative phase of separate blocks is arbitrary.

Either path alone gives a usable `snps.txt.gz`. Running both lets you
cross-check them:

```bash
python dip-novo/compare_phasings.py \
    work/dip-novo/out/phaseA_hifiasm/snps.txt.gz work/dip-novo/out/phaseB_hapcut2/snps.txt.gz \
    --labels A B --bin 1000000 --out-prefix work/dip-novo/out/compare/A_vs_B
```
Expected: concordance > 0.99 on every chromosome and no flipped bins (the
simulation is clean). On real data, flipped bins mark places where at least
one method made a switch error; the single cells decide which (step 2).

### Demo only – plant a switch error

The simulated assembly is essentially error-free, so for the demonstration we
introduce one switch in phasing A: everything on chr1 after 4.35 Mb gets its
haplotypes swapped (exactly the error an assembler makes when it joins the
wrong haplotypes). `03_flip_vcf.py` is the same tool we will use to fix it.

```bash
O=work/dip-novo/out
python dip-novo/03_flip_vcf.py --bed example_data/dip-novo/demo_switch.bed \
    --vcf $O/phaseA_hifiasm/example.dip.vcf.gz --out $O/A_planted.vcf.gz
python dip-novo/vcf_to_snps.py $O/A_planted.vcf.gz $O/A_planted.snps.txt.gz --allow-unphased
```
On your own data skip this and validate `phaseA_hifiasm/snps.txt.gz` directly.

### Step 2 – validate the phasing with the single cells

```bash
bash dip-novo/02a_validate_cells.sh dip-novo/config.example.sh $O/A_planted.snps.txt.gz planted
python dip-novo/02b_aggregate_validation.py --dir $O/validate_planted --bin 1000000 \
    --snps $O/A_planted.snps.txt.gz --compare hapcut2=$O/phaseB_hapcut2/snps.txt.gz
```
02a phases every cell with the candidate SNPs (`hickit.js sam2seg -v`,
`hickit`, no imputation) and counts, per bin, haplotype-resolved trans and cis
contacts. 02b combines all cells and prints the candidate table; expect one
strong candidate on chr1 at the 4-5 Mb boundary:

```
chrom boundary_block boundary_bp intra_same_frac n_straddle ... intra_dip hapcut2_flip
chr1  2              3000000     0.597           1299       ... 1         0
chr1  3              4000000     0.368           1475       ... 1         1
chr1  4              5000000     0.598           1421       ... 1         1
```
(Correctly phased boundaries elsewhere have same-homolog fractions of 0.9+.)
`intra_same_frac` is the fraction of straddling cis contacts that join the
same haplotype label (≈0.9+ when correct; drops below 0.6 at a switch);
`inter_cons_L/R` are the block self-consistencies on either side (negative =
the block behaves like the other homolog). `report.suggested_flips.bed`
contains the bin-resolution segment to flip (`chr1 4000000 6000000`), and
`report.switch_diagnostics.png` shows the evidence along every chromosome.
Neighbouring boundaries (3 Mb, 5 Mb) may also dip slightly below 0.6, because
long-range contacts straddle several boundaries; 02b merges such a run of
adjacent dips into ONE switch placed at the lowest same-homolog fraction. In
this small simulation the inter-chromosomal consistency is weak (few cells,
only three partner chromosomes), so trust the intra-chromosomal dip; with
hundreds of real cells both signals are informative.

**Choosing the bin size.** Production uses 2-Mb bins genome-wide (`BIN`) and
re-scans suspicious regions at 500 kb (`02a ... <label> 500000` with a new
label, then 02b with `--bin 500000`). The tiny example uses 1 Mb.

### Step 3 – locate the switch precisely and correct it

Bins only locate the switch to ±1 bin. If a second phasing is available, the
exact switch point is found by comparing the two inside the suggested region
(maximum-subarray over the run of SNPs whose orientation is opposite to the
chromosome consensus, anchored on SNPs outside the suggested regions):

```bash
python dip-novo/compare_phasings.py $O/A_planted.snps.txt.gz $O/phaseB_hapcut2/snps.txt.gz \
    --labels A_planted B --bin 1000000 --refine-bed $O/validate_planted/report.suggested_flips.bed \
    --out-prefix $O/compare/planted_vs_B
cat $O/compare/planted_vs_B.refined.bed     # chr1  4349540  7000000  refined  4143  4143
python dip-novo/03_flip_vcf.py --bed $O/compare/planted_vs_B.refined.bed \
    --vcf $O/A_planted.vcf.gz --out $O/A_corrected.vcf.gz
python dip-novo/vcf_to_snps.py $O/A_corrected.vcf.gz $O/A_corrected.snps.txt.gz --allow-unphased
```
The refined interval starts right after the last correctly phased SNP
(4,349,540; the first switched SNP is at 4,350,166) and runs to the end of the
padded window (beyond the chromosome end, which is harmless). Without a second
phasing, flip `report.suggested_flips.bed` directly (bin resolution) or after
a finer re-scan. Always re-validate:

```bash
bash dip-novo/02a_validate_cells.sh dip-novo/config.example.sh $O/A_corrected.snps.txt.gz corrected
python dip-novo/02b_aggregate_validation.py --dir $O/validate_corrected --bin 1000000
```
Expected: no `intra_dip` candidates left (the corrected SNP file is identical
to the original, un-planted phasing A).

### Step 4 – 3D structures

```bash
head -2 work/dip-novo/cells.tsv > work/dip-novo/cells.struct.tsv   # 2 cells for the demo
bash dip-novo/04_structure.sh dip-novo/config.example.sh $O/A_corrected.snps.txt.gz work/dip-novo/cells.struct.tsv
```
Per cell: sex auto-detection (female here: no chrY reads) → phased segments
(`chronly -y` for female; `chronly | bedflt PAR` for male) → contacts →
haplotype imputation (`hickit -u`) → `impute.con.gz` (posterior ≥ 0.75) →
`NREP` replicates of
`hickit -s<rep> -M -i impute.pairs.gz -Sr1m -c1 -r10m -c2 -b4m -b1m -O 1m.<rep>.3dg -b200k -O ... -D5 -b50k -O ...`
→ rescale by `#unit`, rename `a/b` → `(pat)/(mat)` → `dip-c clean3 -q 0.09` →
`dip-c align` over replicates. The example uses 3 replicates and a ladder
ending at 50 kb (`RESOLUTIONS`) and drops the initial `-b4m` stage (4-Mb
beads would leave the 3-Mb example chromosomes with a single bead, on which
hickit fails); production uses `-b4m`, 5 replicates and a ladder ending at 20 kb.

### Step 5 – QC

```bash
python dip-novo/05_qc.py --dir $O/structures --max-rmsd 1.5
```
Expected for the example: ~14k contacts per cell, ~31% of legs phased
directly, ~70% of contacts haplotype-imputed with confidence, ~580 particles
per structure and RMS RMSD ~0.7-1.1 (replicates agree). Keep cells with
RMS RMSD < 1.5.

### Step 6 – look at a structure (optional)

```bash
python dip-novo/06_render.py $O/structures/cell01/3dg/50k.1.clean.3dg --out-prefix $O/render/cell01 --cif
```
Writes a matplotlib overview (`cell01.png`: whole structure + central slab,
coloured by chromosome) and, with `--cif`, a PyMOL-ready mmCIF (PyMOL is not
part of the environment; open with `set connect_mode, 4` set before loading).

The whole tutorial is run, with assertions, by `bash tests/test_dip-novo.sh`
(~15 min on 4 CPUs; set `DIPNOVO_TEST_WORK=<dir>` to choose the work
directory, default `work/test_dip-novo`).

## Parameters

| parameter (config / CLI) | default (production) | example | meaning |
|---|---|---|---|
| `SEX` | – | female | male → dipcall `-x PAR_BED`, hickit haploid X/Y; `auto` (structures only): male if chrY ≥ 200 reads and chrY/chrX ≥ 0.05 |
| `HIFIASM_OPTS` | "" | `-f0 -r1` | extra hifiasm options (example: tiny genome, clean reads) |
| `HAPCUT2_BLOCKS` | largest | largest | keep largest HapCUT2 phase block per chromosome, or `all` |
| `MULTIALLELIC` | 0 | 0 | also keep both-ALT (`1|2`) het SNVs |
| `BIN` / `--bin` | 2000000 | 1000000 | validation bin size (re-scan at 500000) |
| `MIN_OVL` / `--min-ovl` | 30 | 30 | min shared (cell, other chrom) rows for a block-pair correlation |
| `MIN_STRAD` / `--min-strad` | 40 | 40 | min straddling both-phased cis contacts at a boundary |
| `DIP_FRAC` / `--dip` | 0.6 | 0.6 | same-homolog fraction below which a boundary is a switch |
| `--min-snps` (compare) | 20 | 20 | min shared SNPs for a bin to count as flipped |
| `--min-score` (compare) | 20 | 20 | min max-subarray score for a discordant segment |
| `IMPUTE_THRES` | 0.75 | 0.75 | haplotype posterior for `impute.con.gz` |
| `NREP` | 5 | 3 | 3D replicates per cell |
| `HK3D_PRE` | `-Sr1m -c1 -r10m -c2 -b4m` | `-Sr1m -c1 -r10m -c2` | hickit options before the resolution ladder |
| `RESOLUTIONS` | `1m 200k 50k 20k` | `1m 200k 50k` | resolution ladder, last = final structure |
| `D5_RESOLUTIONS` | `50k 20k` | `50k` | resolutions preceded by `-D5` (drop contacts inconsistent with the previous 3D model) |
| `CLEAN3_Q` | 0.09 | 0.09 | `dip-c clean3 -q` |
| `MAX_RMSD` | 1.5 | 1.5 | QC threshold on RMS RMSD |

## Tips and gotchas

- **dipcall helpers:** `run-dipcall` finds `k8`, `htsbox`, `minimap2` ...
  next to its own real location; `01_phase_hifiasm.sh` therefore calls it
  through `readlink -f`, so a symlink in `bin/` is fine.
- **Same reference everywhere.** Phase against exactly the reference the
  single cells are mapped to; otherwise SNP positions do not match and
  `sam2seg` phases nothing. A correctly matched SNP file phases roughly
  20-30% of contact legs directly in real human dip-C data.
- **Homozygous and half-called sites are dropped** by `vcf_to_snps.py`
  (`1|1`, `1|.`): they carry no phase information and would inject spurious
  heterozygous sites.
- **Hap labels are arbitrary per chromosome.** A whole-chromosome swap between
  two phasings is not an error; all comparisons are anchored on the
  chromosome-wide majority.
- **Read the evidence, not just the flags.** Inter-chromosomal consistency is
  noisy near centromeres and in satellite-rich regions (few phased contacts);
  trust a candidate when the intra-chromosomal dip agrees, and re-scan at
  500 kb before flipping complex regions. In a real genome a "correct island"
  can sit inside a switched region; flip only the intervals the cells support.
- **Neither method is always right.** When paths A and B disagree, the single
  cells adjudicate (`--compare` marks method-flipped bins in the candidate
  table and plot).
- **Male samples:** set `SEX=male` and `PAR_BED` (e.g. `hs38.PAR.bed` from the
  dipcall kit for GRCh38). Never run the female path (`chronly -y`) on a male:
  it splits chrX into two homologs and drops chrY.
- **(pat)/(mat)** in structure files is dip-c's naming for haplotype 1/2; it
  is the true parent of origin only if your phasing was anchored to parental
  data.
- **Runtime/memory for a real human genome:** hifiasm ~32 CPUs/250 GB/1-2 days;
  dipcall ~16 CPUs/128 GB/hours; HapCUT2 per chromosome ~4 CPUs/48 GB; 3D
  modelling ~1 CPU/16 GB/several hours per cell at 20 kb (run cells as a job
  array, e.g. one `04_structure.sh` call per chunk of `cells.tsv`).
