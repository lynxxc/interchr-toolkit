#!/usr/bin/env bash
# Dip-Novo step 4: haplotype-resolved single-cell 3D genome structures (dip-C).
#
# Per cell:
#   1. sex      : auto-detect from chrY reads (male if chrY >= 200 reads and chrY/chrX >= 0.05)
#   2. segments : hickit.js sam2seg -v snps | chronly [-y if female] [| bedflt PAR if male] [| bedflt blacklist]
#   3. contacts : hickit -i seg -o -          -> contacts.pairs.gz (legs phased where they hit a het SNP)
#   4. impute   : hickit -i pairs -u -o -     -> impute.pairs.gz  (haplotype of unphased legs from neighbours)
#                 impute.con.gz = contacts whose best haplotype combination has posterior >= IMPUTE_THRES
#   5. 3D       : for rep in 1..NREP:  hickit -s<rep> -M -i impute.pairs.gz $HK3D_PRE -b<res> -O <res>.<rep>.3dg ...
#   6. convert  : rescale by the '#unit' header, rename homologs a->(pat) b->(mat), haploid X->X(mat), Y->Y(pat)
#   7. clean    : dip-c clean3 -c impute.con.gz -q CLEAN3_Q   -> <res>.<rep>.clean.3dg
#   8. align    : dip-c align over the NREP replicates          -> RMS RMSD (reproducibility; keep < MAX_RMSD)
# Note: "(pat)/(mat)" is dip-c's naming for haplotype 1/2; it reflects true parental
# origin only if your phasing was anchored to the parents.
#
# Usage: bash 04_structure.sh <config.sh> <snps.txt.gz> [cell_list.tsv (default $CELLS)]
# Output: $OUT/structures/<cell>/{sex.txt, contacts.*, impute.*, 3dg/<res>.<rep>.clean.3dg, 3dg/align.log, rms.txt}
set -euo pipefail
source "$(dirname "$0")/lib/common.sh"
load_config "${1:-}"
SNPS=${2:?usage: 04_structure.sh <config.sh> <snps.txt.gz> [cell_list]}
LIST=${3:-${CELLS:?CELLS not set}}
need_tool hickit hickit.js dip-c bgzip awk
[ -s "$SNPS" ] || die "missing $SNPS"
SD=$OUT/structures; mkdir -p "$SD"
FINAL=${RESOLUTIONS##* }
export SNPS SD SEX PAR_BED BLACKLIST_BED IMPUTE_THRES HK3D_PRE RESOLUTIONS D5_RESOLUTIONS CLEAN3_Q FINAL
export -f detect_sex log die

struct_2d() {   # <cell> <aln.sam.gz>
    local cell=$1 sam=$2 O=$SD/$1 sex
    mkdir -p "$O/3dg"
    sex=$SEX; [ "$sex" = auto ] && sex=$(detect_sex "$sam" 2> "$O/sex.log")
    echo "$sex" > "$O/sex.txt"
    local flt=(cat)
    if [ "$sex" = male ]; then
        [ -n "$PAR_BED" ] || die "$cell is male but PAR_BED is not set"
        chron=(hickit.js chronly -); flt=(hickit.js bedflt "$PAR_BED" -)
    else
        chron=(hickit.js chronly -y -)
    fi
    hickit.js sam2seg -v "$SNPS" <(zcat -f "$sam") 2> "$O/contacts.seg.log" \
        | "${chron[@]}" | "${flt[@]}" \
        | if [ -n "$BLACKLIST_BED" ]; then hickit.js bedflt "$BLACKLIST_BED" -; else cat; fi \
        | gzip > "$O/contacts.seg.gz"
    hickit -i "$O/contacts.seg.gz" -o - 2> "$O/contacts.pairs.log" | bgzip > "$O/contacts.pairs.gz"
    hickit -i "$O/contacts.pairs.gz" -u -o - 2> "$O/impute.log" | bgzip > "$O/impute.pairs.gz"
    # .con for clean3: keep contacts whose best of the 4 haplotype combos (cols 10-13) >= threshold
    zcat "$O/impute.pairs.gz" | grep -v '^#' | awk -v OFS='\t' -v T="$IMPUTE_THRES" \
        '{if($10>=T){h1=0;h2=0}else if($11>=T){h1=0;h2=1}else if($12>=T){h1=1;h2=0}else if($13>=T){h1=1;h2=1}else next;
          print $2","$3","h1,$4","$5","h2}' | gzip -c > "$O/impute.con.gz"
    echo "[2d] $cell sex=$sex contacts=$(zcat "$O/contacts.pairs.gz" | grep -vc '^#')" >&2
}

struct_3d() {   # <cell> <rep>
    local cell=$1 rep=$2 O=$SD/$1/3dg args=() r u
    for r in $RESOLUTIONS; do
        [[ " $D5_RESOLUTIONS " == *" $r "* ]] && args+=(-D5)
        args+=("-b$r" -O "$O/$r.$rep.3dg")
    done
    # shellcheck disable=SC2086
    hickit -s"$rep" -M -i "$SD/$cell/impute.pairs.gz" $HK3D_PRE "${args[@]}" 2> "$O/hickit3d.$rep.log"
    u=$(grep '^#unit' "$O/$FINAL.$rep.3dg" | cut -d' ' -f2)
    grep -v '^#' "$O/$FINAL.$rep.3dg" \
        | sed 's/a\t/(pat)\t/g; s/b\t/(mat)\t/g; s/X\t/X(mat)\t/g; s/Y\t/Y(pat)\t/g' \
        | awk -F'\t' -v OFS='\t' -v u="$u" '{print $1,$2,$3/u,$4/u,$5/u}' > "$O/$FINAL.$rep.dip-c.3dg"
    dip-c clean3 -c "$SD/$cell/impute.con.gz" -q "$CLEAN3_Q" "$O/$FINAL.$rep.dip-c.3dg" \
        > "$O/$FINAL.$rep.clean.3dg" 2> "$O/$FINAL.$rep.clean3.log"
    echo "[3d] $cell rep $rep: $(wc -l < "$O/$FINAL.$rep.clean.3dg") particles after clean3" >&2
}
export -f struct_2d struct_3d

log "2D contacts + imputation for $(wc -l < "$LIST") cells"
run_parallel "$THREADS" struct_2d "$LIST"

T=$SD/.tasks3d; : > "$T"
while IFS=$'\t' read -r cell _; do
    for rep in $(seq 1 "$NREP"); do echo "$cell $rep" >> "$T"; done
done < "$LIST"
log "3D modelling: $(wc -l < "$T") (cell, replicate) runs, final resolution $FINAL"
run_parallel "$THREADS" struct_3d "$T"
rm -f "$T"

while IFS=$'\t' read -r cell _; do
    O=$SD/$cell/3dg
    files=(); for rep in $(seq 1 "$NREP"); do files+=("$O/$FINAL.$rep.clean.3dg"); done
    dip-c align -o "$O/$FINAL.align." "${files[@]}" > "$O/$FINAL.align.color" 2> "$O/$FINAL.align.log" || true
    grep -iE "RMS RMSD" "$O/$FINAL.align.log" | sed "s|^|$cell |" > "$SD/$cell/rms.txt" || true
    log "$cell: $(cat "$SD/$cell/rms.txt")"
done < "$LIST"
log "DONE -> $SD   (next: python 05_qc.py --dir $SD)"
