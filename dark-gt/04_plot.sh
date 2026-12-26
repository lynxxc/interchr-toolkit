#!/usr/bin/env bash
# Dark-GT step 4: standard figures for one call prefix (a bulk sample, a cell, or a pseudobulk).
#
#   bash dark-gt/04_plot.sh CONFIG PREFIX [FIGDIR]
#
# PREFIX = the output prefix, e.g. dark-gt_out/call/bulk/bulk or dark-gt_out/sc/pseudobulk
# Makes: PREFIX-name.tracks.png      total dark-gen tracks of every anchor class (CPM)
#        ...<level>.<class>.resolved.png  chromosome-resolved heatmap (first level, resolvable classes)
#        ...<level>.darkdark.png    dark-dark chromosome x chromosome heatmap (raw + length-normalised)
set -euo pipefail
[ $# -ge 2 ] || { sed -n '2,10p' "$0"; exit 1; }
CONFIG=$1; PREFIX=$2
# shellcheck disable=SC1090
source "$CONFIG"
DARKGT=$(cd "$(dirname "$0")" && pwd)
FIG=${3:-$(dirname "$PREFIX")/figures}; mkdir -p "$FIG"
B=$(basename "$PREFIX")
LV=${LEVELS%%=*}; LV=${LV%%,*}
CH=(); [ -n "$CHROMS" ] && CH+=(--chroms "$CHROMS")
ANCHORS=$(grep -v '^#' "$CLASS_TABLE" | awk -F'\t' '$2=="anchor"{print $1}')
TR=()
for c in $ANCHORS; do [ -s "$PREFIX.$c.bedGraph" ] && TR+=(--track "$c=$PREFIX.$c.bedGraph"); done
if [ ${#TR[@]} -gt 0 ]; then
  "$PYTHON" "$DARKGT/lib/plot_tracks.py" --chrom-sizes "$CHROM_SIZES" ${CH[@]+"${CH[@]}"} --class-bed "$CLASS_BED" \
    --classes "$CLASS_TABLE" ${TR[@]+"${TR[@]}"} --display-bin "$DISPLAY_BIN" --cpm --title "$B: dark-gen contacts" \
    -o "$FIG/$B.tracks.png"
fi
for c in $ANCHORS; do
  f=$PREFIX.$LV.$c.resolved.tsv
  if [ -s "$f" ] && [ "$(grep -vc '^#' "$f")" -gt 0 ]; then
    "$PYTHON" "$DARKGT/lib/plot_resolved.py" --resolved "$f" --chrom-sizes "$CHROM_SIZES" ${CH[@]+"${CH[@]}"} \
      --display-bin "$DISPLAY_BIN" --title "$B: $c dark-gen, chromosome-resolved ($LV)" -o "$FIG/$B.$LV.$c.resolved.png"
  fi
done
f=$PREFIX.$LV.darkdark.tsv
if [ -s "$f" ] && [ "$(grep -vc '^#' "$f")" -gt 0 ]; then
  "$PYTHON" "$DARKGT/lib/plot_darkdark.py" --matrix "$f" --class-bed "$CLASS_BED" ${CH[@]+"${CH[@]}"} \
    --title "$B: dark-dark contacts ($LV)" -o "$FIG/$B.$LV.darkdark.png"
fi
echo "[dark-gt] figures in $FIG"
