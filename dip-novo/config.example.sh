# Dip-Novo configuration (bash; sourced by every step).
# Paths are relative to the directory you run the scripts from (the repo root
# in the tutorial). Values shown are for the simulated example; the comment
# next to each gives the production default for a real human sample.

# ---------------- general ----------------
SAMPLE=example                 # prefix for assembly/VCF files
WORK=work/dip-novo             # where prepare_example.sh put the example data
OUT=$WORK/out                  # all results go here
THREADS=4

# ---------------- step 1: phasing inputs ----------------
REF=$WORK/ref/ref.fa           # reference FASTA (same one the single cells are mapped to!)
HIFI_FQ=$WORK/reads/hifi.fq.gz             # HiFi reads; comma-separated list allowed
HIC_R1=$WORK/reads/hic.R1.fq.gz            # bulk Hi-C R1; comma-separated, one per library
HIC_R2=$WORK/reads/hic.R2.fq.gz            # bulk Hi-C R2; same order as HIC_R1
SEX=female                     # male | female (step 1 needs it explicit; step 4 also accepts auto)
PAR_BED=                       # male only: PAR regions of the reference (e.g. dipcall kit hs38.PAR.bed)
HIFIASM_OPTS="-f0 -r1"         # extra hifiasm options. Example only: -f0 = no 16-GB k-mer Bloom filter, -r1 = one
                               # read-correction round (tiny, low-error simulated genome). Use "" for a real human genome.
HET_VCF=                       # path B: optional external unphased het VCF (default: bcftools on HiFi)
HAPCUT2_BLOCKS=largest         # path B: keep 'largest' phase block per chromosome or 'all'
MULTIALLELIC=0                 # 1 = also keep both-ALT (1|2) het sites in snps.txt.gz

# ---------------- step 2: single-cell validation ----------------
CELLS=$WORK/cells.tsv          # cell_id <TAB> path/to/aln.sam.gz (one line per cell)
BIN=1000000                    # bin size; production 2000000 (rescan suspicious regions at 500000)
MIN_OVL=30                     # INTER: min shared (cell, other chrom) rows per block pair   [30]
MIN_STRAD=40                   # INTRA: min straddling both-phased cis contacts per boundary [40]
DIP_FRAC=0.6                   # INTRA: same-homolog fraction below this = switch            [0.6]

# ---------------- step 4: 3D structures ----------------
BLACKLIST_BED=                 # optional region blacklist (e.g. ENCODE hg38 blacklist)
IMPUTE_THRES=0.75              # haplotype posterior for the clean3 .con file               [0.75]
NREP=3                         # replicates per cell                                        [5]
HK3D_PRE="-Sr1m -c1 -r10m -c2"   # hickit options before the ladder. Production adds -b4m; omitted here
                               # because 4-Mb beads would leave the 3-Mb example chromosomes with ONE bead (hickit NaN)
RESOLUTIONS="1m 200k 50k"      # resolution ladder, last = final                            ["1m 200k 50k 20k"]
D5_RESOLUTIONS="50k"           # resolutions preceded by -D5 (drop 3D-inconsistent contacts) ["50k 20k"]
CLEAN3_Q=0.09                  # dip-c clean3 -q                                            [0.09]
MAX_RMSD=1.5                   # QC: keep cells with RMS RMSD below this                    [1.5]
