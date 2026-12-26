#!/usr/bin/env bash
# Dip-Novo step 1, path B: de novo phasing by READ-BASED phasing with HapCUT2.
# A full, independent alternative to path A (assembly); also used to cross-check A.
#
#   HiFi reads  --minimap2 -ax map-hifi-->  hifi.bam  --bcftools mpileup/call--> het SNVs (unphased)
#   Hi-C reads  --bwa mem -5SP-->           hic.bam
#   per chromosome:
#     extractHAIRS --pacbio 1 (HiFi)  +  extractHAIRS --hic 1 (Hi-C)  -> fragment file
#     HAPCUT2 --hic 1 --nf 1 --outvcf 1                               -> phased VCF
#   concat --> SAMPLE.hapcut2.phased.vcf.gz --vcf_to_snps.py --blocks largest--> snps.txt.gz
#
# HiFi reads phase neighbouring SNPs locally; Hi-C read pairs (up to tens of Mb
# apart) stitch the local blocks into one chromosome-scale block.
#
# Het variants: by default called from the HiFi BAM with bcftools
# (`mpileup -X pacbio-ccs`, biallelic SNVs, GT=het, QUAL>=20). To use a better
# caller (DeepVariant, Clair3, longcallD, ...) set HET_VCF=<unphased.vcf.gz> in
# the config; it must be on the same reference.
#
# Usage: bash 01b_phase_hapcut2.sh <config.sh>
# Needs: minimap2, bwa, samtools, bcftools, tabix, extractHAIRS, HAPCUT2, python
# Output: $OUT/phaseB_hapcut2/{hifi.bam, hic.bam, het.vcf.gz, SAMPLE.hapcut2.phased.vcf.gz, snps.txt.gz}
set -euo pipefail
source "$(dirname "$0")/lib/common.sh"
load_config "${1:-}"
need_tool minimap2 bwa samtools bcftools tabix extractHAIRS HAPCUT2 python
: "${REF:?}" "${HIFI_FQ:?}" "${HIC_R1:?}" "${HIC_R2:?}"
: "${HIC_MAX_IS:=40000000}"
[ -s "$REF.fai" ] || samtools faidx "$REF"
[ -s "$REF.bwt" ] || { log "bwa index $REF"; bwa index "$REF" 2>/dev/null; }
W=$OUT/phaseB_hapcut2; mkdir -p "$W/chr"
S=$W/$SAMPLE

# --- 1. align HiFi reads ---
if [ ! -s "$W/hifi.bam.bai" ]; then
    log "minimap2 -ax map-hifi (HiFi)"
    # shellcheck disable=SC2086
    minimap2 -ax map-hifi -t "$THREADS" "$REF" ${HIFI_FQ//,/ } 2> "$W/minimap2.log" \
        | samtools sort -@ 2 -o "$W/hifi.bam" -
    samtools index "$W/hifi.bam"
fi
# --- 2. align Hi-C reads (each library separately, as in production) ---
if [ ! -s "$W/hic.bam.bai" ]; then
    IFS=, read -ra R1S <<< "$HIC_R1"; IFS=, read -ra R2S <<< "$HIC_R2"
    BAMS=()
    for i in "${!R1S[@]}"; do
        log "bwa mem -5SP (Hi-C library $((i+1))/${#R1S[@]})"
        bwa mem -5SP -t "$THREADS" "$REF" "${R1S[$i]}" "${R2S[$i]}" 2> "$W/bwa_hic.$i.log" \
            | samtools sort -@ 2 -o "$W/hic.$i.bam" -
        BAMS+=("$W/hic.$i.bam")
    done
    if [ ${#BAMS[@]} -eq 1 ]; then mv "${BAMS[0]}" "$W/hic.bam"; else samtools merge -f -@ "$THREADS" "$W/hic.bam" "${BAMS[@]}"; rm -f "${BAMS[@]}"; fi
    samtools index "$W/hic.bam"
fi
# --- 3. heterozygous SNVs (unphased) ---
if [ -n "${HET_VCF:-}" ]; then
    log "using external het VCF: $HET_VCF"
    bcftools view -m2 -M2 -v snps -g het -Oz -o "$W/het.vcf.gz" "$HET_VCF"
else
    log "bcftools mpileup -X pacbio-ccs | call -mv  (het biallelic SNVs, QUAL>=20)"
    bcftools mpileup -X pacbio-ccs -a AD,DP -f "$REF" --threads "$THREADS" "$W/hifi.bam" 2> "$W/mpileup.log" \
        | bcftools call -mv --threads "$THREADS" -Ou 2>> "$W/mpileup.log" \
        | bcftools view -m2 -M2 -v snps -g het -i 'QUAL>=20' -Oz -o "$W/het.vcf.gz"
fi
tabix -f -p vcf "$W/het.vcf.gz"
log "het SNVs: $(bcftools view -H "$W/het.vcf.gz" | wc -l)"

# --- 4. per-chromosome extractHAIRS (HiFi + Hi-C) + HAPCUT2 --hic 1 ---
phase_chr() {
    local CHR=$1 C=$W/chr/$1
    bcftools view -r "$CHR" -Ov "$W/het.vcf.gz" > "$C.vcf"
    [ "$(grep -vc '^#' "$C.vcf")" -gt 1 ] || return 0
    extractHAIRS --pacbio 1 --new_format 1 --ep 1 --region "$CHR" --ref "$REF" \
        --bam "$W/hifi.bam" --VCF "$C.vcf" --out "$C.hifi.frags" > "$C.eh_hifi.log" 2>&1
    extractHAIRS --hic 1 --new_format 1 --maxIS "$HIC_MAX_IS" --maxfragments 5000000 --region "$CHR" --ref "$REF" \
        --bam "$W/hic.bam" --VCF "$C.vcf" --out "$C.hic.frags" > "$C.eh_hic.log" 2>&1
    cat "$C.hifi.frags" "$C.hic.frags" > "$C.combined.frags"
    HAPCUT2 --nf 1 --hic 1 --fragments "$C.combined.frags" --VCF "$C.vcf" \
        --output "$C.hapcut2" --outvcf 1 > "$C.hapcut2.log" 2>&1
    bcftools sort -Oz -o "$C.phased.vcf.gz" "$C.hapcut2.phased.VCF" 2>/dev/null
    tabix -f -p vcf "$C.phased.vcf.gz"
    echo "[hapcut2] $CHR done" >&2
}
export -f phase_chr; export W REF HIC_MAX_IS
bcftools query -f '%CHROM\n' "$W/het.vcf.gz" | uniq > "$W/chroms.txt"
log "HapCUT2 on $(wc -l < "$W/chroms.txt") chromosomes"
xargs -a "$W/chroms.txt" -P "$THREADS" -I{} bash -c 'phase_chr {}'
mapfile -t PV < <(while read -r c; do [ -s "$W/chr/$c.phased.vcf.gz" ] && echo "$W/chr/$c.phased.vcf.gz"; done < "$W/chroms.txt")
[ ${#PV[@]} -gt 0 ] || die "HapCUT2 produced no phased VCFs (see $W/chr/*.log)"
bcftools concat -Oz -o "$S.hapcut2.phased.vcf.gz" "${PV[@]}"
tabix -f -p vcf "$S.hapcut2.phased.vcf.gz"

# --- 5. phased VCF -> snps.txt.gz (largest block per chromosome: inter-block phase is arbitrary) ---
python "$DIPNOVO_DIR/vcf_to_snps.py" "$S.hapcut2.phased.vcf.gz" "$W/snps.txt.gz" --blocks "${HAPCUT2_BLOCKS:-largest}"
log "DONE path B -> $W/snps.txt.gz ($(zcat "$W/snps.txt.gz" | wc -l) phased het SNPs)"
