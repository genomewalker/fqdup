#!/bin/bash
set -euo pipefail
: "${SLURM_JOB_ID:?Foreground srun required}"
test "${SLURM_CPUS_PER_TASK:-0}" -ge 16
cd "$(dirname "$0")/.."
unset FQDUP_TRUTH_ABLATION_ARM FQDUP_CONTENT_MEMO FQDUP_FAMILY_DISABLE FQDUP_FAMILY_EXCLUDE_ALLG FQDUP_FAMILY_RADIUS FQDUP_STREAMING_FUSION FQDUP_MEMO FQDUP_STRUCTURAL_SKIP FQDUP_FAMILY_DIAGNOSTICS
out="$PWD/build-task44/gate-${SLURM_JOB_ID}"
mkdir "$out"
printf '%s\n' "$SLURM_JOB_ID" > "$out/job.txt"
hostname > "$out/host.txt"
git rev-parse HEAD > "$out/commit.txt"
git diff > "$out/source.diff"
cxx=${CXX:-g++}
common=${TASK44_COMMON:?Set TASK44_COMMON to the development data directory}
pilot=${TASK44_PILOT:?Set TASK44_PILOT to the pilot directory}
parent="$PWD/build-task44/base-build/fqdup"
candidate="$PWD/build-task44/candidate-build/fqdup"
sha256sum "$parent" "$candidate" > "$out/binaries.sha256"
for tool in attribution stacked_clip_check audit; do
 "$cxx" -O2 -std=c++17 -Isrc/merge_r8qkeep "tests/task44_$tool.cpp" -o "$out/$tool"
done
bash tests/task44_clip_check_test.sh "$out/stacked_clip_check" "$out"
ref=${TASK44_REFERENCE:?Set TASK44_REFERENCE to the L1 reference directory}
for folder in "$ref"/chunk-*/realistic/L1__r8/*; do
 test -d "$folder" || continue
 cut=${folder##*/}; case "$cut" in 0|1|0.*) printf '%s\n' "$cut" >> "$out/cutoffs-unsorted.txt";; esac
done
sort -u "$out/cutoffs-unsorted.txt" > "$out/cutoffs.txt"
test "$(wc -l < "$out/cutoffs.txt")" = 34
status=0
for data in dev pilot; do
 mkdir "$out/$data"
 printf 'library\tcutoff\tFN\texact\tbase_err\twrong_len\tFP\tnew_wrong_len_vs_main\tnew_FP_vs_main\tlost_vs_parent\tverdict\n' > "$out/$data/every-cutoff.tsv"
 for lib in L1 L2 L3 L4; do
  inputs="$common/realistic-dev-staged/inputs/$lib"; truth="$common/realistic-dev-truth-stdio/$lib.jsonl"; truth_tsv="${TASK44_TRUTH:?Set TASK44_TRUTH to the truth TSV directory}/$lib.tsv"
  if test "$data" = pilot; then inputs="$pilot/inputs/$lib"; truth="$pilot/truth/$lib/truth.jsonl"; truth_tsv="$pilot/truth/$lib.tsv"; fi
  for arm in parent candidate; do
   exe="$parent"; test "$arm" != candidate || exe="$candidate"
   /usr/bin/time -f 'wall_s=%e peak_rss_kib=%M' -o "$out/$data/$lib-$arm-time.txt" "$exe" merge -1 "$inputs/in1.fq" -2 "$inputs/in2.fq" -o "$out/$data/$lib-$arm" --cutoffs "$out/cutoffs.txt" --prior-fit counts -p 16 --debug-stages > "$out/$data/$lib-$arm.log" 2>&1
  done
  if test "$data" = dev && test "$lib" = L3; then
   "$candidate" merge -1 "$inputs/in1.fq" -2 "$inputs/in2.fq" -o "$out/$data/$lib-candidate-fast" --cutoff 0.316 --prior-fit counts -p 16 > "$out/$data/$lib-candidate-fast.log" 2>&1
   for ch in merged.fq r1.fq r2.fq orphan.fq outcomes.jsonl; do
    cmp "$out/$data/$lib-candidate/0.316/$ch" "$out/$data/$lib-candidate-fast/$ch" || status=1
   done
  fi
  while read -r cut; do
   cmp "$out/$data/$lib-parent/$cut/merged.fq" "$out/$data/$lib-candidate/$cut/merged.fq" || status=1
   gawk -v lib="$lib" -v cut="$cut" -v step=44 -f tests/task44_cutoff_audit.awk "$truth_tsv" "$out/$data/$lib-parent/$cut/merged.fq" "$out/$data/$lib-parent/$cut/merged.fq" "$out/$data/$lib-candidate/$cut/merged.fq" >> "$out/$data/every-cutoff.tsv" || status=1
  done < "$out/cutoffs.txt"
  "$out/audit" "$truth" "$out/$data/$lib-parent" "$out/$data/$lib-candidate" "$out/cutoffs.txt" "$out/$data/$lib" "$lib" > "$out/$data/$lib-audit.log" 2>&1 || status=1
  "$out/stacked_clip_check" "$truth" "$out/$data/$lib-parent/0.316" "$out/$data/$lib-candidate/0.316" "$out/$data/$lib-span.tsv" --channel-changes > "$out/$data/$lib-span-summary.txt" || status=1
  mkdir "$out/$data/$lib-attribution"
  "$out/attribution" "$lib" "$truth" "$out/$data/$lib-candidate" "$out/$data/$lib-parent" "$out/$data/$lib-parent" "$out/$data/$lib-parent" "$out/$data/$lib-attribution" > "$out/$data/$lib-attribution.log" 2>&1
  printf '%s_COMPLETE %s\n' "$data" "$lib"
 done
 gawk -f tests/task44_coordinates.awk "$out/$data"/L?-attribution/allchannel.tsv > "$out/$data/coordinate-verdict.tsv" || status=1
 gawk 'BEGIN{FS=OFS="\t";print "library","arm","adapter_in_unmerged"}$7=="unmerged"{n[$1,"candidate"]+=$12;seen[$1]=1}$8=="unmerged"{n[$1,"parent"]+=$14;seen[$1]=1}END{for(l in seen){print l,"parent",n[l,"parent"]+0;print l,"candidate",n[l,"candidate"]+0}}' "$out/$data"/L?-attribution/pairs.tsv > "$out/$data/residual.tsv"
done
bash tests/task44_real.sh "$out" "$parent" "$candidate" || status=1
sha256sum -c "$out/binaries.sha256"
printf '%s\n' "$status" > "$out/status.txt"
printf 'TASK44_GATE_COMPLETE status=%s job=%s out=%s\n' "$status" "$SLURM_JOB_ID" "$out"
exit "$status"
