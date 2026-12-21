#!/bin/bash
set -euo pipefail
: "${SLURM_JOB_ID:?Foreground srun required}"
test "${SLURM_CPUS_PER_TASK:-0}" -ge 8
cd "$(dirname "$0")/.."
mkdir -p build-task44
if ! test -d build-task44/base-source; then
 mkdir build-task44/base-source
 git archive 53fdf9c | tar -x -C build-task44/base-source
fi
for arm in base candidate; do
 src=.; test "$arm" != base || src=build-task44/base-source
 if ! test -d "build-task44/$arm-build"; then
  bash "$src/scripts/libtaph-consumer-test.sh" "$PWD/build-task44/$arm-build" "${TASK44_LIBTAPH:?Set TASK44_LIBTAPH to the required libtaph checkout}"
 else
  cmake --build "build-task44/$arm-build" -j 8 > "build-task44/$arm-build/rebuild.log" 2>&1
  (cd "build-task44/$arm-build" && ctest --output-on-failure > ctest.log 2>&1)
 fi
done
/opt/software/gcc/13.2.0/bin/g++ -O2 -std=c++17 -Isrc/merge_r8qkeep tests/task44_one_mate_test.cpp -o build-task44/one-mate-test
build-task44/one-mate-test
/opt/software/gcc/13.2.0/bin/g++ -O2 -std=c++17 -Isrc/merge_r8qkeep tests/task41_finalspan_test.cpp -o build-task44/finalspan-test
build-task44/finalspan-test
sha256sum build-task44/{base,candidate}-build/fqdup
printf 'QUICK_PASS T44 job=%s\n' "$SLURM_JOB_ID"
