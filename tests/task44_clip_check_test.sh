#!/bin/bash
set -euo pipefail
checker=$1
root=$(mktemp -d "$2/clip-regression-XXXXXXXX")
mkdir "$root/parent" "$root/candidate"
for ch in merged r1 r2 orphan; do
 : > "$root/parent/$ch.fq"
 : > "$root/candidate/$ch.fq"
done
printf '%s\n' '{"id":"p","frag_len":2,"reads":[{"origins":[{"kind":"molecule","coordinate":0},{"kind":"molecule","coordinate":1},{"kind":"adapter"},{"kind":"adapter"}]},{"origins":[{"kind":"molecule","coordinate":1},{"kind":"molecule","coordinate":0},{"kind":"adapter"},{"kind":"adapter"}]}]}' > "$root/truth.jsonl"
printf '@p FQT=v1;m=1;s=0;e=4\nACGT\n+\nIIII\n' > "$root/parent/r1.fq"
printf '@p FQT=v1;m=2;s=2;e=4\nGT\n+\nII\n' > "$root/parent/r2.fq"
printf '@p FQT=v1;m=1;s=0;e=2\nAC\n+\nII\n' > "$root/candidate/orphan.fq"
"$checker" "$root/truth.jsonl" "$root/parent" "$root/candidate" "$root/pass.tsv" > "$root/pass.txt"
grep -qx 'changed=2 adapter_removed=4 molecule_removed=0 interior_molecule_removed=0 verdict=PASS' "$root/pass.txt"
# A dropped mate with retained true molecule must fail and be fully counted.
printf '@p FQT=v1;m=2;s=1;e=4\nCGT\n+\nIII\n' > "$root/parent/r2.fq"
code=0
"$checker" "$root/truth.jsonl" "$root/parent" "$root/candidate" "$root/fail.tsv" > "$root/fail.txt" || code=$?
test "$code" = 1
grep -q 'molecule_removed=1 interior_molecule_removed=1 verdict=FAIL' "$root/fail.txt"
# A newly added mate and any changed merged output remain errors.
: > "$root/parent/r1.fq"
code=0
"$checker" "$root/truth.jsonl" "$root/parent" "$root/candidate" "$root/add.tsv" > "$root/add.txt" 2>&1 || code=$?
test "$code" = 2
grep -q 'unexpected addition' "$root/add.txt"
printf '@p\nAC\n+\nII\n' > "$root/parent/merged.fq"
printf '@p\nAT\n+\nII\n' > "$root/candidate/merged.fq"
code=0
"$checker" "$root/truth.jsonl" "$root/parent" "$root/candidate" "$root/merged.tsv" > "$root/merged.txt" 2>&1 || code=$?
test "$code" = 2
grep -q 'merged changed' "$root/merged.txt"
printf 'CLIP_REGRESSION_PASS\n'
