# Dark-GT step 2a: label every alignment of a Hi-C SAM with the repeat class at its position.
#
# Usage:
#   zcat aln.sam.gz | awk -v BED=classes.bed [-v MODE=point|span] -f classify_aln.awk > aln.class.tsv
#
# BED  : repeat intervals, 0-based half-open, columns  chrom start end class_label  (extra cols ignored).
#        Intervals must not overlap; they do NOT need to be sorted (sorted internally per chromosome).
#        The 4th column is used verbatim as the class label (e.g. alphaHOR_active, HSat2, myRepeat).
# MODE : point (default) - class of the interval containing the alignment start (POS).  Fast; this is
#                          the production setting and is accurate for short reads inside large arrays.
#        span            - class covering the largest share of the aligned reference span (from CIGAR
#                          M/D/N/=/X); the uncovered part competes as "." (= unique genome).
#
# Algorithm: per chromosome the intervals are kept sorted by start; each lookup is a binary search
# (O(log n)), so the whole SAM is classified in one streaming pass.
#
# Input must be the SAM straight from the mapper (records of one read name are consecutive).
# Unmapped records are skipped. Output (tab-separated, one line per alignment):
#   qname  mate(R1/R2)  atype(prim/sec/supp)  rname  pos  mapq  AS  class  qstart  qend
# class is "." when the alignment is outside every BED interval. qstart/qend = aligned part of the
# read in strand-normalised read coordinates (used to group secondaries with their primary/supp arm).

function cigspan(cig,   n,i,ch,num,sp){
  if(cig=="*") return 0
  sp=0; num=""; n=length(cig)
  for(i=1;i<=n;i++){ ch=substr(cig,i,1)
    if(ch>="0"&&ch<="9") num=num ch
    else{ if(ch=="M"||ch=="D"||ch=="N"||ch=="="||ch=="X") sp+=num+0; num="" } }
  return sp
}
# class of the interval containing 1-based position p ("." if none)
function findpoint(c,p,   lo,hi,mid,ans){
  if(!(c in ncnt)) return "."
  lo=1; hi=ncnt[c]; ans=-1
  while(lo<=hi){ mid=int((lo+hi)/2); if(st[c,mid]<p){ans=mid; lo=mid+1} else hi=mid-1 }
  if(ans>0 && en[c,ans]>=p) return cls[c,ans]
  return "."
}
# class covering the largest share of [pos, pos+span)
function findspan(c,pos,span,   qs,qe,lo,hi,mid,si,i,ov,cl,covered,best,bc){
  if(span<=0 || !(c in ncnt)) return findpoint(c,pos)
  delete OVC
  qs=pos-1; qe=qs+span
  lo=1; hi=ncnt[c]; si=ncnt[c]+1
  while(lo<=hi){ mid=int((lo+hi)/2); if(en[c,mid]>qs){ si=mid; hi=mid-1 } else lo=mid+1 }
  covered=0
  for(i=si; i<=ncnt[c] && st[c,i]<qe; i++){
    ov=(en[c,i]<qe?en[c,i]:qe)-(st[c,i]>qs?st[c,i]:qs)
    if(ov<=0) continue
    OVC[cls[c,i]]+=ov; covered+=ov
  }
  if(span-covered>0) OVC["."]+=span-covered
  best=0; bc="."
  for(cl in OVC) if(OVC[cl]>best){ best=OVC[cl]; bc=cl }
  return bc
}
# aligned part of the read, strand-normalised (sets QS, QE)
function setspan(cig,fl,   s,lead,trail,qaln,first,tk,num,ch,L){
  s=cig; lead=0; trail=0; qaln=0; first=1
  while(match(s,/^[0-9]+[MIDNSHP=X]/)){ tk=substr(s,1,RLENGTH); s=substr(s,RLENGTH+1)
    num=tk; sub(/[MIDNSHP=X]$/,"",num); ch=substr(tk,length(tk),1); num+=0
    if(ch=="S"||ch=="H"){ if(first)lead+=num; else trail+=num }
    else { first=0; if(ch=="M"||ch=="I"||ch=="="||ch=="X")qaln+=num } }
  L=lead+qaln+trail
  if(int(fl/16)%2){ QS=L-(lead+qaln); QE=L-lead } else { QS=lead; QE=lead+qaln } }
# insertion sort helper is too slow for big BEDs -> simple per-chrom merge sort on index arrays
function msort(c,lo,hi,   mid,i,j,k){
  if(lo>=hi) return
  mid=int((lo+hi)/2); msort(c,lo,mid); msort(c,mid+1,hi)
  i=lo; j=mid+1; k=0
  while(i<=mid && j<=hi){ if(st[c,i]<=st[c,j]){ TS[++k]=st[c,i]; TE[k]=en[c,i]; TC[k]=cls[c,i]; i++ }
                          else { TS[++k]=st[c,j]; TE[k]=en[c,j]; TC[k]=cls[c,j]; j++ } }
  while(i<=mid){ TS[++k]=st[c,i]; TE[k]=en[c,i]; TC[k]=cls[c,i]; i++ }
  while(j<=hi){ TS[++k]=st[c,j]; TE[k]=en[c,j]; TC[k]=cls[c,j]; j++ }
  for(i=1;i<=k;i++){ st[c,lo+i-1]=TS[i]; en[c,lo+i-1]=TE[i]; cls[c,lo+i-1]=TC[i] }
}
BEGIN{
  FS="\t"; OFS="\t"
  if(BED==""){ print "classify_aln.awk: set -v BED=classes.bed" > "/dev/stderr"; exit 1 }
  if(MODE=="") MODE="point"
  cmd = (BED ~ /\.gz$/) ? "gzip -dc '" BED "'" : "cat '" BED "'"
  while((cmd | getline line)>0){
    if(line ~ /^#|^track|^browser/ || line=="") continue
    m=split(line,f,"\t"); if(m<4) continue
    c=f[1]; i=++ncnt[c]; st[c,i]=f[2]+0; en[c,i]=f[3]+0; cls[c,i]=f[4]
  }
  close(cmd)
  for(c in ncnt) msort(c,1,ncnt[c])
}
substr($0,1,1)=="@"{next}
{
  fl=$2
  if(int(fl/4)%2) next
  atype = int(fl/256)%2 ? "sec" : (int(fl/2048)%2 ? "supp" : "prim")
  mate  = int(fl/64)%2 ? "R1" : (int(fl/128)%2 ? "R2" : "R?")
  as="NA"; for(i=12;i<=NF;i++) if(substr($i,1,5)=="AS:i:"){ as=substr($i,6); break }
  setspan($6, fl)
  lab = (MODE=="span") ? findspan($3, $4+0, cigspan($6)) : findpoint($3, $4+0)
  print $1, mate, atype, $3, $4, $5, as, lab, QS, QE
}
