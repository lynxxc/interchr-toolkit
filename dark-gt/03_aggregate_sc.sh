#!/usr/bin/env bash
# Dark-GT step 3: aggregate per-cell calls (made with '02_call.sh ... sc') into pseudobulk tracks,
# CPM tracks and cells x features matrices.
#
#   bash dark-gt/03_aggregate_sc.sh CONFIG CELLS.tsv OUT_PREFIX
#
# CELLS.tsv: cell_id [TAB call-prefix]. Without a prefix column the calls are expected at
# $OUTDIR/call/<cell_id>/<cell_id>.* (the default location used by 02_call.sh).
set -euo pipefail
[ $# -ge 3 ] || { sed -n '2,9p' "$0"; exit 1; }
CONFIG=$1; CELLS=$2; OUTP=$3
# shellcheck disable=SC1090
source "$CONFIG"
DARKGT=$(cd "$(dirname "$0")" && pwd)
EXTRA=(); [ -n "$CHROMS" ] && EXTRA+=(--chroms "$CHROMS")
"$PYTHON" "$DARKGT/lib/darkgt_aggregate.py" --cells "$CELLS" --cells-dir "$OUTDIR/call" \
  -c "$CLASS_TABLE" --levels "$LEVELS" --matrix-bin "$MATRIX_BIN" -o "$OUTP" ${EXTRA[@]+"${EXTRA[@]}"}
