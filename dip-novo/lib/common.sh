# Shared helpers for the Dip-Novo bash drivers (source me).
# shellcheck shell=bash

DIPNOVO_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)

log()  { echo "[dip-novo $(date +%H:%M:%S)] $*" >&2; }
die()  { echo "[dip-novo] ERROR: $*" >&2; exit 1; }

# need_tool cmd...  -> fail early with a helpful message
need_tool() {
    local t
    for t in "$@"; do
        command -v "$t" >/dev/null 2>&1 || die "'$t' not found on PATH (activate the conda env and 'export PATH=<repo>/bin:\$PATH')"
    done
}

# load_config <config.sh>  -> source it and fill defaults
load_config() {
    local cfg=${1:?usage: <script> <config.sh> ...}
    [ -f "$cfg" ] || die "config file not found: $cfg"
    # shellcheck disable=SC1090
    source "$cfg"
    : "${THREADS:=4}"
    : "${SAMPLE:=sample}"
    : "${OUT:=dip-novo_out}"
    : "${SEX:=auto}"
    : "${PAR_BED:=}"
    : "${BLACKLIST_BED:=}"
    : "${BIN:=2000000}"
    : "${MIN_OVL:=30}"
    : "${MIN_STRAD:=40}"
    : "${DIP_FRAC:=0.6}"
    : "${IMPUTE_THRES:=0.75}"
    : "${NREP:=5}"
    : "${HK3D_PRE:=-Sr1m -c1 -r10m -c2 -b4m}"
    : "${RESOLUTIONS:=1m 200k 50k 20k}"
    : "${D5_RESOLUTIONS:=50k 20k}"
    : "${CLEAN3_Q:=0.09}"
    : "${MAX_RMSD:=1.5}"
    : "${MULTIALLELIC:=0}"
    mkdir -p "$OUT"
}

# detect_sex <aln.sam.gz> -> prints male|female
# male if chrY has >=200 reads AND chrY/chrX >= 0.05 (first 2M alignment lines)
detect_sex() {
    { zcat -f "$1" 2>/dev/null || true; } | awk '!/^@/{if($3=="chrX"||$3=="X")x++; else if($3=="chrY"||$3=="Y")y++; n++; if(n>=2000000)exit}
        END{r=(x? y/x : 0); s=(y>=200 && r>=0.05)?"male":"female"; printf "%s\n", s; printf "[sex] chrY=%d chrX=%d ratio=%.4f -> %s\n", y, x, r, s > "/dev/stderr"}'
}

# run_parallel <njobs> <function> <args-file>: run "function line" for each line with xargs -P
# (the function must be exported with `export -f`)
run_parallel() {
    local nj=$1 fn=$2 lst=$3
    xargs -a "$lst" -P "$nj" -I{} bash -c "set -euo pipefail; $fn {}"
}
