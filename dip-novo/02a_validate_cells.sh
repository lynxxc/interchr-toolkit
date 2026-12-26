#!/usr/bin/env bash
# Dip-Novo step 2a: phase every single cell with a candidate phasing and reduce
# its contacts to per-bin haplotype counts (input for 02b_aggregate_validation.py).
#
# Per cell (NO imputation -- only legs that directly overlap a het SNP are phased):
#   hickit.js sam2seg -v snps aln.sam | hickit.js chronly - | gzip > seg.gz
#   hickit -i seg.gz -o - | bgzip > pairs.gz
#   reduce_bins.awk -> inter/<cell>.tsv  (trans: chrom, block, other chrom, n_hap0, n_hap1)
#                    -> cis/<cell>.tsv    (cis, both legs phased: bin1, hap1, bin2, hap2, count)
#
# Usage: bash 02a_validate_cells.sh <config.sh> <snps.txt.gz> <label> [bin_bp]
#   cells come from $CELLS (TSV: cell_id <TAB> path/to/aln.sam.gz)
# Output: $OUT/validate_<label>/{pairs,inter,cis}/<cell>.*
set -euo pipefail
source "$(dirname "$0")/lib/common.sh"
load_config "${1:-}"
SNPS=${2:?usage: 02a_validate_cells.sh <config.sh> <snps.txt.gz> <label> [bin_bp]}
LABEL=${3:?label}
B=${4:-$BIN}
need_tool hickit hickit.js bgzip awk
: "${CELLS:?CELLS (cell list TSV) not set}"
[ -s "$SNPS" ] || die "missing SNP file $SNPS"
V=$OUT/validate_$LABEL; mkdir -p "$V/pairs" "$V/inter" "$V/cis" "$V/log"
export SNPS V B AWKF="$DIPNOVO_DIR/lib/reduce_bins.awk"

validate_cell() {
    local cell=$1 sam=$2
    [ -s "$sam" ] || { echo "[validate] missing $sam" >&2; return 1; }
    if [ ! -s "$V/pairs/$cell.pairs.gz" ]; then
        hickit.js sam2seg -v "$SNPS" <(zcat -f "$sam") 2> "$V/log/$cell.sam2seg.log" \
            | hickit.js chronly - | gzip > "$V/pairs/$cell.seg.gz"
        hickit -i "$V/pairs/$cell.seg.gz" -o - 2> "$V/log/$cell.pairs.log" | bgzip > "$V/pairs/$cell.pairs.gz"
        rm -f "$V/pairs/$cell.seg.gz"
    fi
    : > "$V/inter/$cell.tsv"; : > "$V/cis/$cell.tsv"
    zcat "$V/pairs/$cell.pairs.gz" | awk -v CELL="$cell" -v B="$B" \
        -v INTER="$V/inter/$cell.tsv" -v CIS="$V/cis/$cell.tsv" -f "$AWKF"
}
export -f validate_cell
log "validating $(wc -l < "$CELLS") cells with $SNPS (label=$LABEL, bin=$B bp, $THREADS parallel)"
run_parallel "$THREADS" validate_cell "$CELLS"
log "DONE -> $V  (next: python 02b_aggregate_validation.py --dir $V --bin $B ...)"
