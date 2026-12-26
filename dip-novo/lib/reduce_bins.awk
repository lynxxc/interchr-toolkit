# Reduce a phased hickit .pairs stream into two per-cell tables (bin size B):
#   INTER (trans contacts; for block self-consistency):
#       a phased leg on chrom c in block j = pos//B whose partner leg is on another chrom k
#       -> cell  c  j  k  n_hap0  n_hap1
#   CIS (intra-chromosomal contacts with BOTH legs phased):
#       -> cell  c  bin1  hap1  bin2  hap2  count     (bin1 <= bin2)
# .pairs columns: readID chr1 pos1 chr2 pos2 strand1 strand2 phase1 phase2  (phase 0/1/.)
# Usage: zcat pairs.gz | awk -v CELL=id -v B=2000000 -v INTER=out1 -v CIS=out2 -f reduce_bins.awk
$1 ~ /^#/ {next}
{
  c1=$2; p1=$3; c2=$4; p2=$5; h1=$8; h2=$9
  if (c1 != c2) {
    if (h1=="0"||h1=="1") { k=c1 SUBSEP int(p1/B) SUBSEP c2; if (h1=="0") IH0[k]++; else IH1[k]++ }
    if (h2=="0"||h2=="1") { k=c2 SUBSEP int(p2/B) SUBSEP c1; if (h2=="0") IH0[k]++; else IH1[k]++ }
  } else if ((h1=="0"||h1=="1") && (h2=="0"||h2=="1")) {
    b1=int(p1/B); b2=int(p2/B)
    if (b1<=b2) ck=c1 SUBSEP b1 SUBSEP h1 SUBSEP b2 SUBSEP h2
    else        ck=c1 SUBSEP b2 SUBSEP h2 SUBSEP b1 SUBSEP h1
    C[ck]++
  }
}
END {
  for (k in IH0) seen[k]=1
  for (k in IH1) seen[k]=1
  for (k in seen) { split(k,p,SUBSEP); print CELL"\t"p[1]"\t"p[2]"\t"p[3]"\t"(IH0[k]+0)"\t"(IH1[k]+0) > INTER }
  for (k in C)    { split(k,p,SUBSEP); print CELL"\t"p[1]"\t"p[2]"\t"p[3]"\t"p[4]"\t"p[5]"\t"C[k] > CIS }
  close(INTER); close(CIS)
}
