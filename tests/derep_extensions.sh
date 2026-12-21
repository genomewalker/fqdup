#!/usr/bin/env bash
set -euo pipefail
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
mkdir scratch
export TMPDIR="$PWD/scratch"
reject() {
    if "$tool" "$@" >stdout 2>stderr; then echo "Unexpected success for $*" >&2; exit 1; fi
    test ! -e rejected.fq
    test -z "$(ls -A scratch)"
}
read4() {
    printf '@%s\n%s\n+\n' "$1" "$2"
    printf '%*s\n' "${#2}" '' | tr ' ' I
}
# The short group is filtered in derep. The two remaining groups choose the
# same original with distinct IDs. Both weights must survive that collision.
s=ACGTTGCAAGTCCGTCTAAT
read4 a AAA >orig
read4 a CCCC >ext
for id in b c d e f; do
    read4 "$id" "$s" >>orig
    if [[ $id < d ]]; then read4 "$id" "CA$s"; else read4 "$id" "GG$s"; fi >>ext
done
gzip -c ext >ext.gz
for p in 1 4; do
    "$tool" derep --input orig --extended ext.gz --output "out$p" --threads "$p" \
        --damage off --no-error-correct --cluster-stats "stats$p.gz"
    gzip -dc "stats$p.gz" | awk 'END {exit !(NR == 2 && $3 == 5)}'
    read4 b "$s" | cmp - "out$p"
done
"$tool" extend -i orig -o built.fq --threads 1
"$tool" derep -i orig -e built.fq -o supplied.fq -p 1
"$tool" derep -i orig --extend -o auto.fq -p 1
cmp supplied.fq auto.fq
test -s auto.fq
test -z "$(ls -A scratch)"
sed 's/^@d$/@wrong/' ext >mismatch
head -n 16 ext >short
for other in mismatch short orig; do
    reject derep -i orig -e "$other" -o rejected.fq
done
reject derep -i orig --extended ext --extend -o rejected.fq
reject derep -i orig --extended ext -e ext -o rejected.fq
reject derep -i orig --extend --prior-fqcl absent -o rejected.fq
reject derep -i orig -e -o rejected.fq
for old in --collapse-damage --no-damage-qc --damage-qc-scan-reads --allow-id-mismatch; do
    reject derep -i orig -o rejected.fq "$old"
done
cp orig orig.expected
cp ext ext.expected
ln ext collision
reject derep -i orig --extend -o orig
reject derep -i orig -e ext -o collision
cmp orig orig.expected
cmp ext ext.expected
reject derep_pairs
"$tool" derep --help >help 2>&1
grep -Fq -- '--extended FILE' help
"$tool" --help >basic 2>&1
"$tool" --help-advanced >advanced 2>&1
if grep -Eq 'derep_pairs|ds-rank|ds-event|  gen ' basic; then exit 1; fi
grep -q 'ds-rank' advanced
echo 'PASS extension modes and count conservation'
