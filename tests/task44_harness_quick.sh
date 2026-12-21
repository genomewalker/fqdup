#!/bin/bash
set -euo pipefail
: "${SLURM_JOB_ID:?Foreground srun required}"
test "${SLURM_CPUS_PER_TASK:-0}" -ge 8
cd "$(dirname "$0")/.."
out="$PWD/build-task44/harness-$SLURM_JOB_ID"
mkdir "$out"
cxx=${CXX:-g++}
for tool in attribution stacked_clip_check audit real_audit one_mate_test; do
 "$cxx" -O2 -std=c++17 -Isrc/merge_r8qkeep "tests/task44_$tool.cpp" -o "$out/$tool"
done
"$out/one_mate_test"
bash tests/task44_clip_check_test.sh "$out/stacked_clip_check" "$out"
printf 'HARNESS_QUICK_PASS T44 job=%s\n' "$SLURM_JOB_ID"
