#!/usr/bin/env bash
# Generic Slurm array wrapper: map + call many single cells, CHUNK cells per array task.
# Edit the #SBATCH lines for your cluster (partition, time, memory), then:
#   N=$(( ($(wc -l < cells_fastq.tsv) + CHUNK - 1) / CHUNK ))
#   sbatch --array=1-$N --export=ALL,CONFIG=my_config.sh,CELLS=cells_fastq.tsv,MODE=sc,CHUNK=20 \
#          dark-gt/slurm/sc_map_call_array.sbatch
#   # afterwards (e.g. with --dependency=afterok:<jobid>):
#   bash dark-gt/03_aggregate_sc.sh my_config.sh cells.tsv dark-gt_out/sc/pseudobulk
# CELLS: TSV  cell_id  R1.fq.gz  R2.fq.gz        MODE: sc (dip-C / Hi-C cells) or meth (snm3C cells)
# Submit from the directory your config paths are relative to. Cells already called are skipped.
#SBATCH -J darkgt_sc
#SBATCH -p PARTITION_NAME
#SBATCH -t 0-04:00:00
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -o darkgt_sc.%A_%a.log
set -euo pipefail
: "${CONFIG:?}"; : "${CELLS:?}"; MODE=${MODE:-sc}; CHUNK=${CHUNK:-20}
D=${DARKGT_DIR:-dark-gt}
export THREADS=${SLURM_CPUS_PER_TASK:-4}
# shellcheck disable=SC1090
source "$CONFIG"
T=${SLURM_ARRAY_TASK_ID:-1}
sed -n "$(( (T-1)*CHUNK + 1 )),$(( T*CHUNK ))p" "$CELLS" | while IFS=$'\t' read -r cell r1 r2; do
  [ -n "$cell" ] || continue
  [ -s "$OUTDIR/call/$cell/$cell.stats.tsv" ] && { echo "skip $cell"; continue; }
  bash "$D/01_index_map.sh" "$CONFIG" map "$MODE" "$cell" "$r1" "$r2"
  bash "$D/02_call.sh" "$CONFIG" "$cell" "$OUTDIR/sam/$cell.sam.gz" sc
done
