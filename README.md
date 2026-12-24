# interchr-toolkit
<img width="300" height="300" alt="gh_bunny_logo_circle" src="https://github.com/user-attachments/assets/f7d6641f-182f-4353-babd-4c7172251e3e" />

Welcome! Here are three user-friendly tools for studying inter-chromosomal genome organization from Hi-C / dip-C data:

| Tool | What it does | Folder |
|---|---|---|
| **Intergroups** | Unsupervised clustering of inter-chromosomal contact *pixels* (bin pairs on different chromosomes) by how their contact frequency co-varies across many cell-type pseudobulks. Each cluster ("intergroup") is a set of inter-chromosomal bin pairs that rise and fall together across cell types. | [`intergroups/`](intergroups/) |
| **Dip-Novo** | De novo haplotype phasing of a diploid genome (hifiasm + dipcall assembly path, or HapCUT2 read-based path) → single-cell dip-C validation and correction of phasing switches → haplotype-resolved single-cell 3D genome structures. | [`dip-novo/`](dip-novo/) |
| **Dark-GT** | Calls "dark" contacts — Hi-C contacts where one leg lies in a repetitive, normally unmappable region (any repeat class you supply; centromeric alpha-satellite HOR, HSat2/3 and rDNA shipped as a preset) and the other leg in unique genome — resolves the repeat leg's chromosome of origin, dedups, and builds tracks and matrices for bulk and single-cell data, from FASTQ mapping through to phasing dark contacts onto haplotype-resolved 3D structures. | [`dark-gt/`](dark-gt/) |

Each tool has its own README with the full algorithm description, input/output formats and parameter tables.
This page is the quick-start tutorial.

---

## 0. Installation (once)

Requirements: Linux x86-64, conda (or mamba), git, a C compiler + make + zlib (for hickit/minibwa).

```bash
git clone https://github.com/lynxxc/interchr-toolkit.git
cd interchr-toolkit

# Python + bioinformatics dependencies (samtools, bwa, hifiasm, HapCUT2, pysam, leidenalg, dip-c, ...)
conda env create -f environment.yml
conda activate interchr-toolkit

# Compiled tools: hickit, minibwa, dipcall  ->  ./bin
bash install_tools.sh
export PATH=$PWD/bin:$PATH
```

All tutorials below run from the repository root on the bundled example data (public reference slices +
simulated reads/contacts), each in minutes on a laptop-class machine. On an HPC cluster, run them inside an
interactive or batch job.

To check everything at once:

```bash
bash tests/run_all.sh        # runs every tutorial end-to-end and prints PASS/FAIL per tool
```

---

## 1. Intergroups — co-varying inter-chromosomal contacts

**Input:** one contact matrix per cell-type pseudobulk (`.hic`, `.cool`/`.mcool`, or 4DN `.pairs.gz`), a
manifest TSV (`id`, `path`, optional annotation columns such as `class`), and a `chrom.sizes` file.

**Algorithm:** every pseudobulk → vector of all autosomal inter-chromosomal pixels at a fixed bin size,
divided by its own inter-chromosomal total → z-score each pixel across pseudobulks → truncated SVD (50
components) → kNN graph of pixels → Leiden clustering → noise filter (drops stripes from a single hub
bin, salt-and-pepper clusters and tiny clusters) → kept clusters renumbered IG-1…IG-N by ascending
entropy → cell-type enrichment, CpG (A/B-like) saddles, group contrasts and genome-wide maps.

```bash
conda activate interchr-toolkit
# Step 1 - look at the example: 37 simulated pseudobulks (.cool/.hic/.pairs) with 4 planted intergroups
head example_data/intergroups/manifest.tsv
# Step 2 - run the whole pipeline (features -> integrate -> cluster -> filter -> enrichment/cpg/contrasts/maps)
bash intergroups/run_intergroups.sh intergroups/config.example.yaml
# Step 3 - inspect the results
column -t results/intergroups_example/intergroups_filter.tsv | head     # kept IG-1..IG-4 + why others were dropped
ls results/intergroups_example/*.png                                    # map_all.png, per-IG maps, enrichment heatmap, saddles
# Step 4 - re-run part of the pipeline after editing parameters
bash intergroups/run_intergroups.sh intergroups/config.example.yaml --from filter
```

Expected: 4 intergroups kept, matching the 4 planted pixel sets, with the decoy stripe and scatter removed.
For your data copy `config.example.yaml`, point it at your manifest and genome, and use the
recommended human settings noted in the file (2.5 Mb bins, `min_pixels: 3000`).
Full details: [`intergroups/README.md`](intergroups/README.md).

---

## 2. Dip-Novo — phasing → single-cell validation → 3D genomes

**Input:** HiFi reads + bulk Hi-C reads of one individual (for phasing), and per-cell dip-C alignments
(`aln.sam.gz` from `bwa mem -5SP`) for validation and structures.

**Algorithm:** (1A) hifiasm Hi-C-phased assembly → dipcall → phased SNPs, and/or (1B) HiFi + Hi-C
read alignment → het SNV calls → HapCUT2 (`--hic`) → phased SNPs; (2) every single cell is phased with
the candidate SNPs and haplotype-resolved contacts are pooled per genomic bin: a phasing switch shows up
as a drop in the fraction of cis contacts that stay on the same haplotype across a boundary, and as
blocks whose trans contacts behave like the other homolog; (3) switches are located to the SNP by
comparing the two phasings, and the VCF is corrected by swapping haplotypes in the region; (4) hickit
imputes haplotypes and builds 3D models in several replicates, dip-C cleans and aligns them, and cells
whose replicates agree (RMS RMSD < 1.5) pass QC.

```bash
conda activate interchr-toolkit; export PATH=$PWD/bin:$PATH
CFG=dip-novo/config.example.sh; O=work/dip-novo/out
# Step 0 - simulate reads for a tiny public-reference genome + 20 single cells (~2 min)
bash example_data/dip-novo/prepare_example.sh work/dip-novo 4
# Step 1 - phase two independent ways, then compare
bash dip-novo/01_phase_hifiasm.sh  $CFG          # A: hifiasm + dipcall
bash dip-novo/01b_phase_hapcut2.sh $CFG          # B: HapCUT2
python dip-novo/compare_phasings.py $O/phaseA_hifiasm/snps.txt.gz $O/phaseB_hapcut2/snps.txt.gz \
    --labels A B --bin 1000000 --out-prefix $O/compare/A_vs_B
# (demo only) plant a switch error in phasing A so there is something to find
python dip-novo/03_flip_vcf.py --bed example_data/dip-novo/demo_switch.bed \
    --vcf $O/phaseA_hifiasm/example.dip.vcf.gz --out $O/A_planted.vcf.gz
python dip-novo/vcf_to_snps.py $O/A_planted.vcf.gz $O/A_planted.snps.txt.gz --allow-unphased
# Step 2 - validate with the single cells
bash dip-novo/02a_validate_cells.sh $CFG $O/A_planted.snps.txt.gz planted
python dip-novo/02b_aggregate_validation.py --dir $O/validate_planted --bin 1000000 \
    --snps $O/A_planted.snps.txt.gz --compare hapcut2=$O/phaseB_hapcut2/snps.txt.gz
# Step 3 - refine the switch to SNP level and correct it
python dip-novo/compare_phasings.py $O/A_planted.snps.txt.gz $O/phaseB_hapcut2/snps.txt.gz \
    --labels A_planted B --bin 1000000 --refine-bed $O/validate_planted/report.suggested_flips.bed \
    --out-prefix $O/compare/planted_vs_B
python dip-novo/03_flip_vcf.py --bed $O/compare/planted_vs_B.refined.bed \
    --vcf $O/A_planted.vcf.gz --out $O/A_corrected.vcf.gz
python dip-novo/vcf_to_snps.py $O/A_corrected.vcf.gz $O/A_corrected.snps.txt.gz --allow-unphased
# Step 4 - 3D structures (2 cells for the demo), Step 5 - QC, Step 6 - render
head -2 work/dip-novo/cells.tsv > work/dip-novo/cells.struct.tsv
bash dip-novo/04_structure.sh $CFG $O/A_corrected.snps.txt.gz work/dip-novo/cells.struct.tsv
python dip-novo/05_qc.py --dir $O/structures --max-rmsd 1.5
python dip-novo/06_render.py $O/structures/cell01/3dg/50k.1.clean.3dg --out-prefix $O/render/cell01 --cif
```

Expected: A and B agree (>0.99), the planted chr1 switch is flagged at the 4–5 Mb boundary and refined
to chr1:4,349,540, the corrected SNPs pass re-validation, and both structures pass QC (RMS RMSD ≈ 0.7–1.1).
`config.example.sh` lists the recommended settings for a real human sample next to each example value.
Full details: [`dip-novo/README.md`](dip-novo/README.md).

---

## 3. Dark-GT — dark (repetitive) contacts, any repeat, bulk or single cell

**Input:** Hi-C / dip-C / snm3C FASTQs, a reference FASTA, and a **class BED** (`chrom start end label`)
plus a **class table** that says, for each label, whether it is an `anchor` (repeat you want contacts
for), `exclude` (repetitive, ignore) or `genome` (counts as unique sequence), and whether its
chromosome of origin can be resolved (`ALL`, a chromosome whitelist, or `none`). A T2T-CHM13
centromere preset (active alpha-satellite HOR, HSat2, HSat3, rDNA) is included.

**Algorithm:** minibwa maps each mate independently, keeping near-best multimappers → each alignment is
labelled with its repeat class → per read pair, a repeat ("dark") leg and a unique genomic leg form a
dark-gen contact; the dark leg's chromosome of origin is called only if all alignments scoring within
95% (o95) or 80% (o80) of the best fall on one chromosome → PCR duplicates are collapsed on the unique
genomic leg (1 bp bulk, 100 bp single cell) → tracks, chromosome-resolved tables and dark-dark matrices.
`phase3d` then phases each contact's genomic leg by heterozygous SNPs, imputes haplotypes along the
genome per dark source, and places the contacts on a haplotype-resolved 3D structure.

```bash
conda activate interchr-toolkit; export PATH=$PWD/bin:$PATH
CFG=dark-gt/config.example.sh; mkdir -p dark-gt_out
# Step 0 - class BED from the centromere preset (mini T2T reference of public slices)
python3 dark-gt/presets/t2t_centromere/censat_to_classes.py \
    example_data/dark-gt/ref/mini_t2t.censat.bed > dark-gt_out/mini_t2t.classes.bed
# Step 1 - index + map (bulk)
bash dark-gt/01_index_map.sh $CFG index
bash dark-gt/01_index_map.sh $CFG map bulk bulk example_data/dark-gt/reads/bulk_R1.fq.gz example_data/dark-gt/reads/bulk_R2.fq.gz
# Step 2 - call dark contacts
bash dark-gt/02_call.sh $CFG bulk dark-gt_out/sam/bulk.sam.gz bulk
# Step 3 - single cells: map + call per cell, then aggregate to CPM tracks and cells x feature matrices
for i in 1 2 3 4 5; do
  bash dark-gt/01_index_map.sh $CFG map sc cell$i example_data/dark-gt/reads/cells/cell${i}_R1.fq.gz example_data/dark-gt/reads/cells/cell${i}_R2.fq.gz
  bash dark-gt/02_call.sh $CFG cell$i dark-gt_out/sam/cell$i.sam.gz sc
done
bash dark-gt/03_aggregate_sc.sh $CFG example_data/dark-gt/cells.tsv dark-gt_out/sc/pseudobulk
# Step 4 - figures
bash dark-gt/04_plot.sh $CFG dark-gt_out/call/bulk/bulk
# Step 5 - bring your own repeat (no re-mapping needed)
CLASS_BED=example_data/dark-gt/custom/my_repeats.bed CLASS_TABLE=example_data/dark-gt/custom/my_classes.tsv \
  bash dark-gt/02_call.sh $CFG bulk_custom dark-gt_out/sam/bulk.sam.gz bulk
# Step 6 - dark contacts on a 3D structure
CONTACTS=dark-gt_out/call/cell1/cell1.contacts.tsv.gz PHASE_SAM=dark-gt_out/sam/cell1.sam.gz \
OUT=dark-gt_out/phase3d/cell1 INTER_ONLY=1 IMPUTE_GAP=100000 CLEAN_R1=200000 CLEAN_R2=1000000 \
  bash dark-gt/phase3d/run_phase3d.sh dark-gt/phase3d/config.example.sh
```

snm3C (bisulfite) cells use `01_index_map.sh ... index --meth` and `map meth` (see the tool README).
Each step can be checked against the simulated truth with `example_data/dark-gt/scripts/evaluate.py`
(dark-gen recall ≈ 0.95, precision 1.0; chromosome calls 100% correct for alpha HOR / HSat2 / HSat3).
Full details, output formats and the "bring your own repeat" guide: [`dark-gt/README.md`](dark-gt/README.md).

---

## Repository layout

```
environment.yml        conda environment (Python + samtools, bwa, minimap2, hifiasm, HapCUT2, bcftools, dip-c, ...)
install_tools.sh       builds hickit, minibwa and dipcall into ./bin
intergroups/           Intergroups pipeline + README
dip-novo/              Dip-Novo stages + README
dark-gt/               Dark-GT mapping/calling/aggregation/plots, presets/, phase3d/ + README
example_data/          small public/simulated example inputs and the scripts that generated them
tests/                 end-to-end tests of every tutorial (run_all.sh runs all three)
```

## Running on a cluster

The example data run on a single node in minutes. For real data, wrap the per-sample or per-cell
commands in your scheduler's jobs: Dark-GT ships a generic Slurm array template
(`dark-gt/slurm/sc_map_call_array.sbatch`), and the Dip-Novo per-cell stages read a `cells.tsv` (`cell_id`, path to `aln.sam.gz`), so a
large cell set can be split into chunks and submitted as separate jobs. hifiasm on a human genome needs ~32 CPUs
and ~200 GB of memory.

## License

MIT — see [`LICENSE`](LICENSE). Third-party tools installed by `environment.yml` and `install_tools.sh` (hickit, minibwa, dipcall, hifiasm, HapCUT2, dip-c, ...) keep their own licenses. Example references are slices of the public GRCh38 and T2T-CHM13v2.0 assemblies.
