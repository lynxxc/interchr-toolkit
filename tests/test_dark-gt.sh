#!/usr/bin/env bash
# End-to-end test of the Dark-GT tutorial on the bundled example data.
# Run from the repository root (needs the interchr-toolkit conda env and minibwa on PATH, e.g.
#   conda activate interchr-toolkit; export PATH=$PWD/bin:$PATH; bash tests/test_dark-gt.sh
# ~2 min on 4 CPUs. Writes to dark-gt_test_out/ (removed first). Exit status = number of failed checks.
set -euo pipefail
cd "$(dirname "$0")/.."
export OUTDIR=${TEST_OUT:-dark-gt_test_out} THREADS=${THREADS:-4}
rm -rf "$OUTDIR"; mkdir -p "$OUTDIR"
CFG=dark-gt/config.example.sh
EX=example_data/dark-gt
EV="python3 $EX/scripts/evaluate.py"
export CLASS_BED=$OUTDIR/mini_t2t.classes.bed INDEX=$OUTDIR/index/mini_t2t.mbi
FAIL=0; RESULTS=()
check(){ local name=$1; shift; if "$@"; then RESULTS+=("PASS  $name"); else RESULTS+=("FAIL  $name"); FAIL=$((FAIL+1)); fi; }
command -v minibwa >/dev/null || { echo "minibwa not on PATH (export PATH=\$PWD/bin:\$PATH)"; exit 1; }

echo "== 0. class BED from the T2T centromere preset"
python3 dark-gt/presets/t2t_centromere/censat_to_classes.py $EX/ref/mini_t2t.censat.bed > "$CLASS_BED"
check "class BED has the 4 anchor classes" \
  test "$(cut -f4 "$CLASS_BED" | grep -cxE 'alphaHOR_active|HSat2|HSat3|rDNA' | tr -d ' ')" -ge 4

echo "== 1. index + map (bulk)"
bash dark-gt/01_index_map.sh $CFG index
bash dark-gt/01_index_map.sh $CFG map bulk bulk $EX/reads/bulk_R1.fq.gz $EX/reads/bulk_R2.fq.gz

echo "== 2. call (bulk, dupdist 1)"
bash dark-gt/02_call.sh $CFG bulk "$OUTDIR/sam/bulk.sam.gz" bulk
B=$OUTDIR/call/bulk/bulk
for f in contacts.tsv.gz alphaHOR_active.bedGraph o95.alphaHOR_active.resolved.tsv o80.HSat2.resolved.tsv rDNA.bedGraph o95.darkdark.tsv stats.tsv; do
  check "bulk output $f" test -s "$B.$f"; done
check "rDNA has no resolved table (aggregate only)" test ! -e "$B.o95.rDNA.resolved.tsv"
check "bulk dark-gen vs truth" $EV calls --label bulk --truth $EX/truth/bulk.truth.tsv.gz --contacts "$B.contacts.tsv.gz" \
  --classes dark-gt/presets/t2t_centromere/classes.tsv --json "$OUTDIR/eval_bulk.json" \
  --min darkgen_recall=0.90 --min darkgen_precision=0.97 --min chrcall_rate_alphaHOR_active=0.90 \
  --min chrcall_accuracy=0.98 --min aggregate_class_amb_fraction=0.99 --min dup_groups_correct_fraction=0.97 \
  --max false_dup_fraction=0.01 --min darkdark_recall=0.85
# the deduplicated total track must contain exactly the non-duplicate dark-gen contacts
check "bulk total track == non-duplicate contacts" python3 - "$B" <<'EOF'
import gzip, sys
p = sys.argv[1]
n = sum(1 for l in gzip.open(p + ".contacts.tsv.gz", "rt") if "\talphaHOR_active-gen\t" in l and l.rstrip().endswith("\t0"))
t = sum(int(l.split()[3]) for l in open(p + ".alphaHOR_active.bedGraph"))
print("alpha dark-gen unique contacts", n, "track sum", t); sys.exit(n != t or n == 0)
EOF

echo "== 3. single cells (map + call with dupdist 100) and aggregation"
for i in 1 2 3 4 5; do
  bash dark-gt/01_index_map.sh $CFG map sc cell$i $EX/reads/cells/cell${i}_R1.fq.gz $EX/reads/cells/cell${i}_R2.fq.gz
  bash dark-gt/02_call.sh $CFG cell$i "$OUTDIR/sam/cell$i.sam.gz" sc
  check "cell$i dark-gen vs truth" $EV calls --label cell$i --truth $EX/truth/cell$i.truth.tsv.gz \
    --contacts "$OUTDIR/call/cell$i/cell$i.contacts.tsv.gz" --classes dark-gt/presets/t2t_centromere/classes.tsv \
    --min darkgen_recall=0.90 --min darkgen_precision=0.97 --min chrcall_accuracy=0.98 \
    --min dup_groups_correct_fraction=0.90 --max false_dup_fraction=0.05
done
bash dark-gt/03_aggregate_sc.sh $CFG $EX/cells.tsv "$OUTDIR/sc/pseudobulk"
P=$OUTDIR/sc/pseudobulk
check "aggregate: 5 cells in metrics and matrix" python3 - "$P" <<'EOF'
import gzip, sys
p = sys.argv[1]
m = open(p + ".cell_metrics.tsv").read().strip().split("\n")
x = gzip.open(p + ".alphaHOR_active.cells_x_bins.tsv.gz", "rt").read().strip().split("\n")
cpm = sum(float(l.split()[3]) for l in open(p + ".alphaHOR_active.cpm.bedGraph"))
print("metrics rows", len(m) - 1, "matrix rows", len(x) - 1, "CPM sum", round(cpm))
sys.exit(not (len(m) == 6 and len(x) == 6 and abs(cpm - 1e6) < 1))
EOF
check "aggregate: pseudobulk = sum of per-cell deduplicated tracks" python3 - "$OUTDIR" <<'EOF'
import sys
o = sys.argv[1]
s = sum(int(l.split()[3]) for i in range(1, 6) for l in open(f"{o}/call/cell{i}/cell{i}.HSat3.bedGraph"))
b = sum(float(l.split()[3]) for l in open(f"{o}/sc/pseudobulk.HSat3.bedGraph"))
print("sum cells", s, "pseudobulk", b); sys.exit(s != b or s == 0)
EOF

echo "== 4. snm3C-style bisulfite cell (--meth, R2 first)"
INDEX=$OUTDIR/index/mini_t2t.meth.mbi bash dark-gt/01_index_map.sh $CFG index --meth
INDEX=$OUTDIR/index/mini_t2t.meth.mbi bash dark-gt/01_index_map.sh $CFG map meth cell_meth \
  $EX/reads/cells/cell_meth_R1.fq.gz $EX/reads/cells/cell_meth_R2.fq.gz
bash dark-gt/02_call.sh $CFG cell_meth "$OUTDIR/sam/cell_meth.sam.gz" sc
check "snm3C cell mapping rate >= 90%" python3 -c "
import re,sys; t=open('$OUTDIR/sam/cell_meth.maplog').read(); r=float(re.findall(r'([0-9.]+)% mapped',t)[-1]); print('map rate',r); sys.exit(r<90)"
check "snm3C cell dark-gen vs truth" $EV calls --label cell_meth --truth $EX/truth/cell_meth.truth.tsv.gz \
  --contacts "$OUTDIR/call/cell_meth/cell_meth.contacts.tsv.gz" --classes dark-gt/presets/t2t_centromere/classes.tsv \
  --min darkgen_recall=0.75 --min darkgen_precision=0.95 --min chrcall_accuracy=0.95

echo "== 5. bring-your-own repeat (beta satellite) on the same bulk SAM"
CLASS_BED=$EX/custom/my_repeats.bed CLASS_TABLE=$EX/custom/my_classes.tsv \
  bash dark-gt/02_call.sh $CFG bulk_custom "$OUTDIR/sam/bulk.sam.gz" bulk
check "custom repeat dark-gen vs truth" $EV calls --label custom --truth $EX/truth/bulk.truth.tsv.gz \
  --contacts "$OUTDIR/call/bulk_custom/bulk_custom.contacts.tsv.gz" --classes $EX/custom/my_classes.tsv \
  --rename bsat=betaSat --min darkgen_recall=0.90 --min darkgen_precision=0.97 --min chrcall_accuracy=0.98

echo "== 6. figures"
bash dark-gt/04_plot.sh $CFG "$B"
bash dark-gt/04_plot.sh $CFG "$P"
for f in bulk.tracks.png bulk.o95.alphaHOR_active.resolved.png bulk.o95.darkdark.png; do
  check "figure $f" test -s "$OUTDIR/call/bulk/figures/$f"; done
check "figure pseudobulk.tracks.png" test -s "$OUTDIR/sc/figures/pseudobulk.tracks.png"

echo "== 7. phase dark contacts onto the 3D structure of cell1"
P3=$OUTDIR/phase3d/cell1
# the mini chromosomes are ~2 Mb, so imputation/cleaning windows are scaled down from the human defaults
CONTACTS=$OUTDIR/call/cell1/cell1.contacts.tsv.gz PHASE_SAM=$OUTDIR/sam/cell1.sam.gz OUT=$P3 INTER_ONLY=1 IMPUTE_GAP=100000 CLEAN_R1=200000 CLEAN_R2=1000000 \
  bash dark-gt/phase3d/run_phase3d.sh dark-gt/phase3d/config.example.sh
for f in phased_contacts.tsv dark3d.contacts3d.tsv dark3d.png dark3d.html alphaHOR_active.colorfile plain.3dg; do
  check "phase3d output $f" test -s "$P3/$f"; done
check "phase3d accuracy vs truth" $EV phase --label phase3d --truth $EX/truth/cell1.truth.tsv.gz --phased "$P3/phased_contacts.tsv" \
  --min direct_accuracy=0.97 --min final_accuracy=0.90 --min final_phased_fraction=0.25
check "phase3d lowercase SNP alleles were uppercased" python3 -c "
import gzip,sys; bad=[l for l in gzip.open('$P3/snps.het.upper.txt.gz','rt') if any(c.islower() for c in l.split()[2:])]; sys.exit(len(bad)>0)"
P3B=$OUTDIR/phase3d/cell1_bridge
CONTACTS=$OUTDIR/call/cell1/cell1.contacts.tsv.gz PHASE_SAM=$OUTDIR/sam/cell1.sam.gz OUT=$P3B INTER_ONLY=1 BRIDGE=1 HTML=0 IMPUTE_GAP=100000 CLEAN_R1=200000 CLEAN_R2=1000000 \
  bash dark-gt/phase3d/run_phase3d.sh dark-gt/phase3d/config.example.sh
check "phase3d bridge mode accuracy" $EV phase --label bridge --truth $EX/truth/cell1.truth.tsv.gz --phased "$P3B/phased_contacts.tsv" \
  --min final_accuracy=0.90

echo; echo "================ Dark-GT test summary ================"
printf '%s\n' "${RESULTS[@]}"
echo "passed $(( ${#RESULTS[@]} - FAIL )) / ${#RESULTS[@]} checks"
[ $FAIL -eq 0 ] && echo "ALL PASS" || echo "SOME CHECKS FAILED"
exit $FAIL
