#!/usr/bin/env bash
# Dark-GT phase3d: put the dark contacts of one cell onto its haplotype-resolved 3D structure.
#
#   bash dark-gt/phase3d/run_phase3d.sh CONFIG [STAGES]      STAGES default "0 1 2 3 4"
#
#   0  prep_snps        het-only, uppercase SNP table
#   1  extract_genlegs  genomic legs of dark-gen contacts (PCR duplicates removed by Dark-GT)
#   2  phase_genlegs    direct SNP phasing of each genomic leg from the reads
#   3  impute_tracks    per-source 1D imputation + cleaning + per-bead tracks / colour files
#   4  export_3d        contacts with xyz (TSV) + 3D PNG (+ interactive HTML)
set -euo pipefail
[ $# -ge 1 ] || { sed -n '2,12p' "$0"; exit 1; }
CONFIG=$1; STAGES=${2:-"0 1 2 3 4"}
# shellcheck disable=SC1090
source "$CONFIG"
L=$(cd "$(dirname "$0")" && pwd)/lib
mkdir -p "$OUT"
SNPS=$OUT/snps.het.upper.txt.gz
for s in $STAGES; do
  case $s in
  0) "$PYTHON" "$L/prep_snps.py" "$SNPS_RAW" "$SNPS" ;;
  1) X=(--level "$LEVEL"); [ -n "$CLASSES" ] && X+=(--classes "$CLASSES"); [ "$INTER_ONLY" = 1 ] && X+=(--inter-only)
     "$PYTHON" "$L/extract_genlegs.py" "$CONTACTS" "$OUT/genlegs.tsv" "${X[@]}" ;;
  2) "$PYTHON" "$L/phase_genlegs.py" "$PHASE_SAM" "$SNPS" "$OUT/genlegs.tsv" "$OUT/genleg_hap.tsv" \
       --min-mapq "$MIN_MAPQ" --min-bq "$MIN_BQ" ;;
  3) X=(); [ "$BRIDGE" = 1 ] && X+=(--bridge)
     "$PYTHON" "$L/impute_tracks.py" --genlegs "$OUT/genlegs.tsv" --phased "$OUT/genleg_hap.tsv" \
       --structure "$STRUCTURE" --outdir "$OUT" --res "$RES" --impute-gap "$IMPUTE_GAP" \
       --r1 "$CLEAN_R1" --c1 "$CLEAN_C1" --r2 "$CLEAN_R2" --c2 "$CLEAN_C2" ${X[@]+"${X[@]}"} ;;
  4) X=(); [ "$HTML" = 1 ] || X+=(--no-html)
     "$PYTHON" "$L/export_3d.py" --structure "$OUT/plain.3dg" --phased "$OUT/phased_contacts.tsv" \
       -o "$OUT/dark3d" --title "$(basename "$OUT"): phased dark contacts" ${X[@]+"${X[@]}"} ;;
  *) echo "unknown stage $s" >&2; exit 1 ;;
  esac
done
echo "[phase3d] done -> $OUT"
