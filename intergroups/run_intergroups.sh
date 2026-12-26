#!/usr/bin/env bash
# Run every step of the intergroups pipeline from one YAML config.
#   usage: bash intergroups/run_intergroups.sh <config.yaml> [extra args for 'intergroups.py run']
#   e.g.   bash intergroups/run_intergroups.sh intergroups/config.example.yaml --from enrichment
set -euo pipefail
if [[ $# -lt 1 ]]; then
    echo "usage: $0 <config.yaml> [--steps a,b | --from step | --dry-run]" >&2
    exit 1
fi
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="$1"; shift
PYTHON="${PYTHON:-python}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-4}}"
export NUMBA_NUM_THREADS="${NUMBA_NUM_THREADS:-$OMP_NUM_THREADS}"
exec "$PYTHON" "$HERE/intergroups.py" run --config "$CONFIG" "$@"
