# Dark-GT configuration. Copy, edit, and pass the file as the first argument of every driver:
#   cp dark-gt/config.example.sh my_config.sh ; bash dark-gt/01_index_map.sh my_config.sh index
# Every variable can also be overridden from the environment (VAR=value bash dark-gt/...).
# Paths are relative to the directory you run the drivers from (the repository root in the tutorial).

OUTDIR=${OUTDIR:-dark-gt_out}    # all outputs go below this directory

# ---------------- reference & repeat annotation ----------------
REF=${REF:-example_data/dark-gt/ref/mini_t2t.fa.gz}             # reference FASTA (.gz ok) used for mapping
INDEX=${INDEX:-$OUTDIR/index/mini_t2t.mbi}                     # minibwa index prefix (built by '01_index_map.sh index')
CHROM_SIZES=${CHROM_SIZES:-example_data/dark-gt/ref/mini_t2t.chrom.sizes}   # .fai / chrom.sizes (plots, chromosome order)
CLASS_BED=${CLASS_BED:-$OUTDIR/mini_t2t.classes.bed}           # repeat intervals: chrom start end class_label
CLASS_TABLE=${CLASS_TABLE:-dark-gt/presets/t2t_centromere/classes.tsv}   # label -> role (anchor/exclude/genome) + resolve
CHROMS=${CHROMS:-}               # allowed chromosomes: comma list or a .fai; empty = all (human: chr1..chr22,chrX,chrY)
BLACKLIST=${BLACKLIST:-}         # optional BED of artifact regions; genomic legs inside are dropped

# ---------------- mapping (minibwa) ----------------
THREADS=${THREADS:-4}
MB_N=${MB_N:-300}                # secondary alignments kept (-N/--outn); 300 for human satellites, 10 for mouse
MB_C=${MB_C:-1000}               # max seed occurrences (-c); high so seeds inside big arrays are not dropped
MB_EXTRA=${MB_EXTRA:-}           # extra minibwa map options (e.g. --outs=0.7 if you use a level below 0.8)

# ---------------- calling ----------------
CLASSIFY_MODE=${CLASSIFY_MODE:-point}   # point (alignment start; production) | span (largest share of the span)
BIN=${BIN:-50000}                # track bin size (bp)
MAPQ=${MAPQ:-30}                 # min MAPQ of the unique (genomic) leg
LEVELS=${LEVELS:-o95=0.95,o80=0.80}     # near-best ("outs") stringency levels for chromosome calls
DUPDIST_BULK=${DUPDIST_BULK:-1}  # PCR-duplicate distance on the genomic leg, bulk libraries
DUPDIST_SC=${DUPDIST_SC:-100}    # ... single cells (each cell deduplicated before aggregation)
MATRIX_BIN=${MATRIX_BIN:-200000}        # bin size of the single-cell cells x bins matrix (example; ~1000000 for a human genome)
DISPLAY_BIN=${DISPLAY_BIN:-100000}      # bin size used in plots (example; ~1000000 for a human genome)

# ---------------- tools ----------------
PYTHON=${PYTHON:-python3}
MINIBWA=${MINIBWA:-minibwa}
AWK=${AWK:-$(command -v mawk || command -v gawk || echo awk)}    # mawk is ~2x faster on big SAMs
