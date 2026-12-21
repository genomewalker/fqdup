#!/bin/bash
set -euo pipefail
: "${SLURM_JOB_ID:?Foreground srun required}"
out=$1; parent=$2; candidate=$3
refs=${TASK44_REAL:?Set TASK44_REAL to the real FASTQ directory}
/opt/software/gcc/13.2.0/bin/g++ -O2 -std=c++17 -Isrc/merge_r8qkeep tests/task44_real_audit.cpp -o "$out/real-audit"
printf 'data\tarm\tchannel\tidentical\tsequence_changed\tquality_changed\tlength_changed\tparent_only\tcandidate_only\n' > "$out/real-differences.tsv"
for data in ds ss; do
 adapter2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAG
 if test "$data" = ss; then adapter2=GGAAGAGCGTCGTGTAGGGAAAGAGTGTA; fi
 for arm in parent candidate; do
  exe="$parent"; test "$arm" != candidate || exe="$candidate"
  /usr/bin/time -f 'wall_s=%e peak_rss_kib=%M' -o "$out/$data-$arm-time.txt" "$exe" merge -1 "$refs/${data}_R1.fastq" -2 "$refs/${data}_R2.fastq" -o "$out/$data-$arm" --cutoff 0.316 --prior-fit counts -p 16 --library-type "$data" --adapter1 AGATCGGAAGAGCACACGTCTGAACTCCAG --adapter2 "$adapter2" --debug-stages > "$out/$data-$arm.log" 2>&1
 done
 cmp "$out/$data-parent/merged.fq" "$out/$data-candidate/merged.fq"
 cmp "$out/$data-parent/outcomes.jsonl" "$out/$data-candidate/outcomes.jsonl"
 for ch in merged r1 r2 orphan; do
  gawk -v data="$data" -v arm=candidate -v ch="$ch" -f tests/task44_mate_diff.awk "$out/$data-parent/$ch.fq" "$out/$data-candidate/$ch.fq" >> "$out/real-differences.tsv"
  gawk -v library="$data" -v reference=parent -v channel="$ch" -f tests/task44_pair_diff.awk "$out/$data-parent/$ch.fq" "$out/$data-candidate/$ch.fq" > "$out/$data-$ch-by-id.tsv"
 done
 printf 'outcomes byte-identical by read ID\n' > "$out/$data-outcomes-by-id.txt"
 "$out/real-audit" "$out/$data-parent" "$out/$data-candidate" "$adapter2" "$out/$data" "$data" > "$out/$data-fire-summary.txt"
 printf 'REAL_COMPLETE %s ' "$data"; cat "$out/$data-candidate-time.txt" "$out/$data-fire-summary.txt"
done
