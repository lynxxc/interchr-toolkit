# Dark-GT phase3d configuration (one cell per config). Copy, edit, then:
#   bash dark-gt/phase3d/run_phase3d.sh my_phase3d_config.sh
# Variables can be overridden from the environment. Paths relative to where you run the script.

# --- inputs ---
CONTACTS=${CONTACTS:-dark-gt_out/call/cell1/cell1.contacts.tsv.gz}   # Dark-GT per-contact table of this cell
PHASE_SAM=${PHASE_SAM:-dark-gt_out/sam/cell1.sam.gz}   # alignment used for SNP phasing (normally the Dark-GT SAM)
SNPS_RAW=${SNPS_RAW:-example_data/dark-gt/phase3d/snps.phased.txt.gz}  # phased het SNPs: chrom pos pat mat (or phased VCF)
STRUCTURE=${STRUCTURE:-example_data/dark-gt/phase3d/cell1.20k.3dg.gz}  # haplotype-resolved .3dg of this cell

# Bridge mode: set BRIDGE=1 when the structure was built on a DIFFERENT genome than the Dark-GT mapping
# (e.g. calls on T2T-CHM13, structure on GRCh38). Then PHASE_SAM must be the same reads mapped to the
# structure genome, SNPS_RAW must be in structure-genome coordinates, and genomic positions are taken
# from PHASE_SAM (reads are matched by name; no liftover needed).
BRIDGE=${BRIDGE:-0}

# --- parameters ---
LEVEL=${LEVEL:-o95}              # which chromosome-call level defines the dark source
CLASSES=${CLASSES:-}             # comma list of dark classes to phase; empty = all
INTER_ONLY=${INTER_ONLY:-0}      # 1 = keep only inter-chromosomal dark-gen contacts (source != genomic chr)
MIN_MAPQ=${MIN_MAPQ:-30}         # genomic-leg MAPQ for phasing
MIN_BQ=${MIN_BQ:-20}             # base quality at a SNP
RES=${RES:-20000}                # structure particle resolution (bp); must match STRUCTURE
IMPUTE_GAP=${IMPUTE_GAP:-500000} # max gap (bp) inside an imputation stretch
CLEAN_R1=${CLEAN_R1:-1000000}; CLEAN_C1=${CLEAN_C1:-1}    # cleaning pass 1: >= C1 same-homolog neighbours within R1
CLEAN_R2=${CLEAN_R2:-10000000}; CLEAN_C2=${CLEAN_C2:-2}   # cleaning pass 2: >= C2 within R2
HTML=${HTML:-1}                  # 1 = also write the interactive Plotly page

# --- output / tools ---
OUT=${OUT:-dark-gt_out/phase3d/cell1}
PYTHON=${PYTHON:-python3}
