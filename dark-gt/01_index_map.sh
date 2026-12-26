#!/usr/bin/env bash
# Dark-GT step 1: build the minibwa index and map Hi-C read pairs, keeping multimappers.
#
#   bash dark-gt/01_index_map.sh CONFIG index [--meth]
#       Build the minibwa index of $REF at $INDEX. --meth adds the bisulfite (G->A) index needed for
#       snm3C-seq; a --meth index also works for normal (non-bisulfite) mapping.
#
#   bash dark-gt/01_index_map.sh CONFIG map MODE NAME R1.fq.gz R2.fq.gz [OUT.sam.gz]
#       MODE = bulk  regular Hi-C / dip-C library:      minibwa map --hic ... R1 R2
#              sc    one regular single cell (same mapping as bulk; dedup differs at the call step)
#              meth  one snm3C / bisulfite Hi-C cell:     minibwa map --meth --hic ... R2 R1
#                    (R2 FIRST: minibwa --meth expects slot1 = C->T and slot2 = G->A, while snm3C
#                     reads are R1 = G->A, R2 = C->T. Native order maps almost nothing correctly.)
#       Output: OUT.sam.gz (default $OUTDIR/sam/NAME.sam.gz) + NAME.maplog with the mapping rate.
#
# Why these options: --hic maps the two mates independently and splits chimeric (ligation-junction)
# reads into primary + supplementary pieces; -N/--outn $MB_N keeps up to MB_N near-best secondary
# alignments (the chromosome-of-origin rule needs them); -c $MB_C keeps seeds that occur many times
# inside satellite arrays. The SAM stays grouped by read name, which the caller requires.
set -euo pipefail
[ $# -ge 2 ] || { sed -n '2,20p' "$0"; exit 1; }
CONFIG=$1; CMD=$2; shift 2
# shellcheck disable=SC1090
source "$CONFIG"

case "$CMD" in
index)
  METH=""; [ "${1:-}" = "--meth" ] && METH="--meth"
  mkdir -p "$(dirname "$INDEX")"
  "$MINIBWA" index -t "$THREADS" $METH "$REF" "$INDEX"
  echo "[dark-gt] index ready: $INDEX ${METH:+(with bisulfite index)}"
  ;;
map)
  [ $# -ge 4 ] || { echo "usage: $0 CONFIG map MODE NAME R1 R2 [OUT.sam.gz]" >&2; exit 1; }
  MODE=$1; NAME=$2; R1=$3; R2=$4
  OUT=${5:-$OUTDIR/sam/$NAME.sam.gz}
  mkdir -p "$(dirname "$OUT")"
  OPTS="--hic -t $THREADS -c $MB_C -N $MB_N --outn $MB_N $MB_EXTRA"
  case "$MODE" in
    bulk|sc) "$MINIBWA" map $OPTS "$INDEX" "$R1" "$R2" 2> "${OUT%.sam.gz}.maplog" | gzip -c > "$OUT" ;;
    meth)    "$MINIBWA" map --meth $OPTS "$INDEX" "$R2" "$R1" 2> "${OUT%.sam.gz}.maplog" | gzip -c > "$OUT" ;;
    *) echo "MODE must be bulk, sc or meth" >&2; exit 1 ;;
  esac
  # mapping rate over primary records
  gzip -dc "$OUT" | "$AWK" -F'\t' -v N="$NAME" '!/^@/{ f=$2; if(int(f/256)%2==0 && int(f/2048)%2==0){t++; if(int(f/4)%2==0) m++} }
      END{ printf "[dark-gt] %s: %d primary reads, %.1f%% mapped\n", N, t, t?100*m/t:0 }' | tee -a "${OUT%.sam.gz}.maplog"
  ;;
*) echo "unknown command '$CMD' (index | map)" >&2; exit 1 ;;
esac
