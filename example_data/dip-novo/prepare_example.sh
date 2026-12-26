#!/usr/bin/env bash
# Step 0 of the Dip-Novo tutorial: materialise the simulated example data set.
#
#   bash example_data/dip-novo/prepare_example.sh [WORK=work/dip-novo] [THREADS=4]
#
# Produces (all under WORK/):
#   ref/ref.fa (+ .fai, bwa index)           tiny 16-Mb female "genome" (GRCh38 slices)
#   reads/hifi.fq.gz                         simulated HiFi reads (15x per haplotype)
#   reads/hic.R1.fq.gz, reads/hic.R2.fq.gz   simulated bulk Hi-C (600k pairs)
#   cells/cellNN/aln.sam.gz                  20 simulated single cells, mapped with bwa mem -5SP
#   cells.tsv                                cell_id <TAB> path/to/aln.sam.gz
# Takes ~3-5 min on 4 CPUs.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=${1:-work/dip-novo}
THREADS=${2:-4}
NCELLS=${NCELLS:-20}
mkdir -p "$WORK/ref"
echo "[prep] $(date +%T) reference"
zcat "$HERE/ref.fa.gz" > "$WORK/ref/ref.fa"
samtools faidx "$WORK/ref/ref.fa"
bwa index "$WORK/ref/ref.fa" 2> "$WORK/ref/bwa_index.log"

echo "[prep] $(date +%T) simulating reads (HiFi, bulk Hi-C, $NCELLS single cells)"
python "$HERE/simulate_reads.py" --ref "$HERE/ref.fa.gz" --vcf "$HERE/truth.phased.vcf.gz" \
    --out "$WORK" --cells "$NCELLS"

echo "[prep] $(date +%T) mapping single cells (bwa mem -5SP)"
: > "$WORK/cells.tsv"
for d in "$WORK"/cells/cell*; do
    c=$(basename "$d")
    bwa mem -5SP -t "$THREADS" "$WORK/ref/ref.fa" "$d/R1.fq.gz" "$d/R2.fq.gz" 2> "$d/bwa.log" \
        | gzip -1 > "$d/aln.sam.gz"
    rm -f "$d/R1.fq.gz" "$d/R2.fq.gz"
    printf '%s\t%s\n' "$c" "$d/aln.sam.gz" >> "$WORK/cells.tsv"
done
echo "[prep] $(date +%T) done: $(wc -l < "$WORK/cells.tsv") cells listed in $WORK/cells.tsv"
