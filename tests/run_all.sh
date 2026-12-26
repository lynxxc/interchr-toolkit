#!/usr/bin/env bash
# Run every tutorial end-to-end on the bundled example data. Run from the repository root.
set -uo pipefail
cd "$(dirname "$0")/.."
export PATH=$PWD/bin:$PATH
declare -A RES
for t in intergroups dip-novo dark-gt; do
  echo "================ $t ================"
  if bash tests/test_$t.sh; then RES[$t]=PASS; else RES[$t]=FAIL; fi
done
echo; echo "================ SUMMARY ================"
rc=0
for t in intergroups dip-novo dark-gt; do echo "$t: ${RES[$t]}"; [ "${RES[$t]}" = PASS ] || rc=1; done
exit $rc
