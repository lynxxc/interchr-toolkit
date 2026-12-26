#!/usr/bin/env bash
# Dark-GT step 2: classify alignments by repeat class and call dark contacts (with PCR dedup).
#
#   bash dark-gt/02_call.sh CONFIG NAME ALN.sam.gz [bulk|sc] [OUTDIR]
#
#   bulk (default) -> duplicates removed with DUPDIST_BULK (1 bp, identical genomic-leg position)
#   sc             -> DUPDIST_SC (100 bp, single-cell convention); run once per cell, then aggregate
# Streams: SAM -> classify_aln.awk (class per alignment) -> darkgt_call.py (legs, outs calls, forks,
# dedup, tracks). Outputs land in OUTDIR (default $OUTDIR/call/NAME) as NAME.* (see README).
# The SAM must be the unsorted mapper output (records of one read name consecutive).
set -euo pipefail
[ $# -ge 3 ] || { sed -n '2,11p' "$0"; exit 1; }
CONFIG=$1; NAME=$2; SAM=$3; MODE=${4:-bulk}
# shellcheck disable=SC1090
source "$CONFIG"
DARKGT=$(cd "$(dirname "$0")" && pwd)
OD=${5:-$OUTDIR/call/$NAME}
case "$MODE" in bulk) DUP=$DUPDIST_BULK ;; sc) DUP=$DUPDIST_SC ;; *) echo "mode must be bulk or sc" >&2; exit 1 ;; esac
[ -s "$CLASS_BED" ] || { echo "class BED not found: $CLASS_BED" >&2; exit 1; }
mkdir -p "$OD"
EXTRA=()
[ -n "$CHROMS" ] && EXTRA+=(--chroms "$CHROMS")
[ -n "$BLACKLIST" ] && EXTRA+=(--blacklist "$BLACKLIST")
case "$SAM" in *.gz) CAT="gzip -dc" ;; *.bam) CAT="samtools view -h" ;; *) CAT="cat" ;; esac
$CAT "$SAM" \
  | "$AWK" -v BED="$CLASS_BED" -v MODE="$CLASSIFY_MODE" -f "$DARKGT/lib/classify_aln.awk" \
  | "$PYTHON" "$DARKGT/lib/darkgt_call.py" -i - -c "$CLASS_TABLE" -n "$NAME" -o "$OD" \
      --bin "$BIN" --mapq "$MAPQ" --levels "$LEVELS" --dupdist "$DUP" ${EXTRA[@]+"${EXTRA[@]}"}
echo "[dark-gt] calls for $NAME in $OD (dupdist=$DUP)"
