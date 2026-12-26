#!/usr/bin/env bash
# Dip-Novo step 1, path A: de novo phasing by haplotype-resolved ASSEMBLY.
#
#   HiFi + Hi-C reads --hifiasm (Hi-C phasing)--> hap1.fa / hap2.fa
#                     --dipcall (align both haplotypes to the reference)--> SAMPLE.dip.vcf.gz
#                     --vcf_to_snps.py--> snps.txt.gz  (chrom pos hap1_allele hap2_allele)
#
# hifiasm's Hi-C mode assigns every contig to hap1 or hap2 so that long-range
# Hi-C contacts stay within a haplotype; this gives chromosome-scale phasing
# (rare switches remain -> step 2 validates them with single cells).
#
# Usage: bash 01_phase_hifiasm.sh <config.sh>
# Needs: hifiasm, run-dipcall (dipcall kit), make, samtools, python
# Output: $OUT/phaseA_hifiasm/{SAMPLE.hic.hap{1,2}.p_ctg.gfa, hap1.fa, hap2.fa,
#                               SAMPLE.dip.vcf.gz, SAMPLE.dip.bed, snps.txt.gz}
set -euo pipefail
source "$(dirname "$0")/lib/common.sh"
load_config "${1:-}"
need_tool hifiasm run-dipcall make samtools python
: "${REF:?REF not set}" "${HIFI_FQ:?HIFI_FQ not set}" "${HIC_R1:?HIC_R1 not set}" "${HIC_R2:?HIC_R2 not set}"
[ -s "$REF.fai" ] || samtools faidx "$REF"
REF_ABS=$(readlink -f "$REF")
abs_list() { local IFS=,; local out=() f; for f in $1; do out+=("$(readlink -f "$f")"); done; (IFS=,; echo "${out[*]}"); }
HIFI_ABS=$(abs_list "$HIFI_FQ"); H1=$(abs_list "$HIC_R1"); H2=$(abs_list "$HIC_R2")
PAR_ABS=""; [ -n "$PAR_BED" ] && PAR_ABS=$(readlink -f "$PAR_BED")

W=$OUT/phaseA_hifiasm; mkdir -p "$W"; cd "$W"

# --- 1. hifiasm HiFi + Hi-C assembly (one --h1/--h2 list for all Hi-C libraries) ---
if [ ! -s "$SAMPLE.hic.hap2.p_ctg.gfa" ]; then
    log "hifiasm -t $THREADS --h1 $H1 --h2 $H2 ${HIFIASM_OPTS:-}"
    # shellcheck disable=SC2086
    hifiasm -o "$SAMPLE" -t "$THREADS" ${HIFIASM_OPTS:-} --h1 "$H1" --h2 "$H2" ${HIFI_ABS//,/ } 2> hifiasm.log
fi
for h in 1 2; do
    awk '/^S/{print ">"$2"\n"$3}' "$SAMPLE.hic.hap$h.p_ctg.gfa" > "hap$h.fa"
    log "hap$h: $(grep -c '>' "hap$h.fa") contigs, $(awk '!/^>/{s+=length($0)}END{print s+0}' "hap$h.fa") bp"
done

# --- 2. dipcall: align both haplotype assemblies to the reference, call phased variants ---
# male -> -x PAR.bed (chrX/chrY haploid outside the pseudo-autosomal regions)
SEXP=$SEX; [ "$SEXP" = auto ] && die "SEX=auto is not allowed for phasing; set SEX=male or SEX=female"
XOPT=(); if [ "$SEXP" = male ]; then [ -n "$PAR_ABS" ] || die "male sample needs PAR_BED"; XOPT=(-x "$PAR_ABS"); fi
rm -f "$SAMPLE".dip.* "$SAMPLE".hap?.* "$SAMPLE".pair.* 2>/dev/null || true
log "run-dipcall ${XOPT[*]:-} $SAMPLE ref hap1.fa hap2.fa"
# call run-dipcall through its real path: it locates its helper binaries (k8, htsbox, ...) next to itself
DIPCALL=$(readlink -f "$(command -v run-dipcall)")
"$DIPCALL" -t "$THREADS" ${XOPT[@]+"${XOPT[@]}"} "$SAMPLE" "$REF_ABS" hap1.fa hap2.fa > "$SAMPLE.mak"
make -j2 -f "$SAMPLE.mak" > dipcall.log 2>&1
log "dipcall records: $(zcat "$SAMPLE.dip.vcf.gz" | grep -vc '^#')"

# --- 3. phased VCF -> hickit snps.txt.gz ---
MA=(); [ "$MULTIALLELIC" = 1 ] && MA=(--multiallelic)
python "$DIPNOVO_DIR/vcf_to_snps.py" "$SAMPLE.dip.vcf.gz" snps.txt.gz --allow-unphased ${MA[@]+"${MA[@]}"}
log "DONE path A -> $W/snps.txt.gz ($(zcat snps.txt.gz | wc -l) phased het SNPs)"
