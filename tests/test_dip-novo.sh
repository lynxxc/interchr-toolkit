#!/usr/bin/env bash
# End-to-end test of the Dip-Novo tutorial on the simulated example.
# Run from the repo root:   bash tests/test_dip-novo.sh [THREADS=4]
# Needs the interchr-toolkit conda env active and <repo>/bin on PATH.
# ~10-15 min on 4 CPUs. Exits non-zero on the first failed assertion.
set -euo pipefail
cd "$(dirname "$0")/.."
export PATH=$PWD/bin:$PATH
THREADS=${1:-4}
W=${DIPNOVO_TEST_WORK:-work/test_dip-novo}
EX=example_data/dip-novo
DN=dip-novo
FAILS=0; RESULTS=()
pass() { RESULTS+=("PASS  $*"); echo "[test] PASS  $*"; }
fail() { RESULTS+=("FAIL  $*"); echo "[test] FAIL  $*"; FAILS=$((FAILS+1)); }
check() { local msg=$1; shift; if "$@"; then pass "$msg"; else fail "$msg"; fi; }
summary() {
    local rc=$?
    [ "$rc" -ne 0 ] && [ "$FAILS" -eq 0 ] && { RESULTS+=("FAIL  pipeline aborted (exit $rc) - see log above"); FAILS=1; }
    echo; echo "================ test_dip-novo summary ================"
    printf '%s\n' "${RESULTS[@]}"
    if [ "$FAILS" -eq 0 ]; then echo "ALL PASS (${#RESULTS[@]} checks)"; else echo "FAILED: $FAILS of ${#RESULTS[@]} checks"; fi
}
trap summary EXIT
t0=$(date +%s)
el() { echo "$(( $(date +%s) - t0 ))s"; }

# DIPNOVO_TEST_REUSE=1 keeps an existing work dir (simulated data + finished steps are reused)
[ "${DIPNOVO_TEST_REUSE:-0}" = 1 ] || rm -rf "$W"
mkdir -p "$W"
# config = tutorial config with the work dir moved
sed -e "s|^WORK=.*|WORK=$W|" -e "s|^THREADS=.*|THREADS=$THREADS|" $DN/config.example.sh > "$W/config.sh"
CFG=$W/config.sh
SAMPLE=$(bash -c "source $CFG; echo \$SAMPLE")
OUT=$W/out
A=$OUT/phaseA_hifiasm; B=$OUT/phaseB_hapcut2

echo "[test] step 0: simulate example data ($(el))"
[ -s "$W/cells.tsv" ] && [ "${DIPNOVO_TEST_REUSE:-0}" = 1 ] || bash $EX/prepare_example.sh "$W" "$THREADS"
check "20 simulated cells mapped" [ "$(wc -l < "$W/cells.tsv")" -eq 20 ]

echo "[test] step 1A: hifiasm + dipcall ($(el))"
bash $DN/01_phase_hifiasm.sh "$CFG"
echo "[test] step 1B: HapCUT2 ($(el))"
bash $DN/01b_phase_hapcut2.sh "$CFG"
NA=$(zcat $A/snps.txt.gz | wc -l); NB=$(zcat $B/snps.txt.gz | wc -l)
NT=$(zcat $EX/truth.phased.vcf.gz | grep -v '^#' | grep -c -E '0\|1|1\|0')
echo "[test] phased het SNPs: A=$NA  B=$NB  truth=$NT"
check "path A phases >= 90% of true het SNPs ($NA/$NT)" [ "$NA" -ge $((NT * 9 / 10)) ]
check "path B phases >= 80% of true het SNPs ($NB/$NT)" [ "$NB" -ge $((NT * 8 / 10)) ]

# accuracy against the simulation truth (both paths) and A vs B cross-check
python $DN/vcf_to_snps.py $EX/truth.phased.vcf.gz "$W/truth.snps.txt.gz"
python $DN/compare_phasings.py "$W/truth.snps.txt.gz" $A/snps.txt.gz --labels truth A --bin 1000000 --out-prefix $OUT/compare/truth_vs_A
python $DN/compare_phasings.py $A/snps.txt.gz $B/snps.txt.gz --labels A B --bin 1000000 --out-prefix $OUT/compare/A_vs_B
min_conc() { awk 'NR>1{if(m==""||$3<m)m=$3}END{print m}' "$1"; }
nflip()    { awk 'NR>1{s+=$5}END{print s+0}' "$1"; }
check "A vs truth: every chromosome concordance > 0.99 ($(min_conc $OUT/compare/truth_vs_A.summary.tsv))" \
    awk 'NR>1&&$3<0.99{bad=1}END{exit bad}' $OUT/compare/truth_vs_A.summary.tsv
check "A vs B: every chromosome concordance > 0.99 ($(min_conc $OUT/compare/A_vs_B.summary.tsv))" \
    awk 'NR>1&&$3<0.99{bad=1}END{exit bad}' $OUT/compare/A_vs_B.summary.tsv
check "A vs B: no flipped 1-Mb bins" [ "$(nflip $OUT/compare/A_vs_B.summary.tsv)" -eq 0 ]

echo "[test] demo: plant one switch into phasing A ($(el))"
python $DN/03_flip_vcf.py --bed $EX/demo_switch.bed --vcf "$A/$SAMPLE.dip.vcf.gz" --out $OUT/A_planted.vcf.gz
python $DN/vcf_to_snps.py $OUT/A_planted.vcf.gz $OUT/A_planted.snps.txt.gz --allow-unphased

echo "[test] step 2: single-cell validation of the planted phasing ($(el))"
bash $DN/02a_validate_cells.sh "$CFG" $OUT/A_planted.snps.txt.gz planted
python $DN/02b_aggregate_validation.py --dir $OUT/validate_planted --bin 1000000 \
    --snps $OUT/A_planted.snps.txt.gz --compare hapcut2=$B/snps.txt.gz
R=$OUT/validate_planted/report
# the strongest intra-chromosomal dip must sit on chr1 within one bin of the planted switch;
# neighbouring boundaries may dip too (long-range contacts straddle them) - 02b merges such runs
check "strongest intra-dip candidate on chr1 within one bin of 4.35 Mb" \
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h["intra_dip"]==1 && (m==""||$h["intra_same_frac"]<m){m=$h["intra_same_frac"];c=$h["chrom"];b=$h["boundary_bp"]} END{exit !(c=="chr1" && (b-4350000)^2 <= 1000000^2)}' $R.candidate_switches.tsv
check "no intra-dip candidates on other chromosomes" \
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h["intra_dip"]==1 && $h["chrom"]!="chr1"{bad=1} END{exit bad}' $R.candidate_switches.tsv
check "exactly one suggested flip" [ "$(wc -l < $R.suggested_flips.bed)" -eq 1 ]
check "suggested flip on chr1 covers 5-6 Mb" awk '$1=="chr1" && $2<=5000000 && $3>=6000000{ok=1}END{exit !ok}' $R.suggested_flips.bed
check "diagnostic plot written" [ -s $R.switch_diagnostics.png ]

echo "[test] SNP-level refinement against path B ($(el))"
python $DN/compare_phasings.py $OUT/A_planted.snps.txt.gz $B/snps.txt.gz --labels A_planted B --bin 1000000 \
    --refine-bed $R.suggested_flips.bed --out-prefix $OUT/compare/planted_vs_B
check "refined switch point within 10 kb of the planted 4,350,000" \
    awk '$1=="chr1" && ($2-4350000)^2 <= 10000^2 && $3>=5990000{ok=1}END{exit !ok}' $OUT/compare/planted_vs_B.refined.bed

echo "[test] step 3: correct the phasing ($(el))"
python $DN/03_flip_vcf.py --bed $OUT/compare/planted_vs_B.refined.bed --vcf $OUT/A_planted.vcf.gz --out $OUT/A_corrected.vcf.gz
python $DN/vcf_to_snps.py $OUT/A_corrected.vcf.gz $OUT/A_corrected.snps.txt.gz --allow-unphased
check "corrected snps identical to the original path-A snps" cmp -s <(zcat $OUT/A_corrected.snps.txt.gz) <(zcat $A/snps.txt.gz)
bash $DN/02a_validate_cells.sh "$CFG" $OUT/A_corrected.snps.txt.gz corrected
python $DN/02b_aggregate_validation.py --dir $OUT/validate_corrected --bin 1000000 --no-plot
check "re-validation: no intra-dip switch candidates left" \
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h["intra_dip"]==1{bad=1}END{exit bad}' $OUT/validate_corrected/report.candidate_switches.tsv

echo "[test] step 4: 3D structures for 2 cells x 3 replicates ($(el))"
head -2 "$W/cells.tsv" > "$W/cells.struct.tsv"
bash $DN/04_structure.sh "$CFG" $OUT/A_corrected.snps.txt.gz "$W/cells.struct.tsv"
echo "[test] step 5: QC ($(el))"
python $DN/05_qc.py --dir $OUT/structures --max-rmsd 1.5
Q=$OUT/structures/qc.tsv
check "2 cells in QC table" [ "$(awk 'NR>1' $Q | wc -l)" -eq 2 ]
check "sex auto-detected as female" awk -F'\t' 'NR>1&&$2!="female"{bad=1}END{exit bad}' $Q
check "both cells RMS RMSD < 1.5 ($(awk -F'\t' 'NR>1{printf "%s ",$9}' $Q))" awk -F'\t' 'NR>1&&!($9<1.5){bad=1}END{exit bad}' $Q
check "leg phased fraction > 0.15 ($(awk -F'\t' 'NR>1{printf "%s ",$5}' $Q))" awk -F'\t' 'NR>1&&!($5>0.15){bad=1}END{exit bad}' $Q
check "imputed-confident fraction > 0.5 ($(awk -F'\t' 'NR>1{printf "%s ",$7}' $Q))" awk -F'\t' 'NR>1&&!($7>0.5){bad=1}END{exit bad}' $Q
echo "[test] step 6: render (optional step) ($(el))"
python $DN/06_render.py $OUT/structures/cell01/3dg/50k.1.clean.3dg --out-prefix $OUT/render/cell01 --cif
check "render PNG + mmCIF written" [ -s $OUT/render/cell01.png -a -s $OUT/render/cell01.cif ]
echo "[test] finished in $(el)"
[ "$FAILS" -eq 0 ]
