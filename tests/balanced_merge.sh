#!/usr/bin/env bash
# The default must identify itself, handle gzip and support one ordered debug decision
# per pair. A bad input must not publish even a partial result.
set -euo pipefail
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
ln -s "$tool" 'fqdup link'
'./fqdup link' merge --check
"$tool" merge --version | grep -q 'balanced-ends 13a0b3cd9bd70204'
left=AGTTCGTACCTAGGATCGTGACCTATTTGTCAGTACCAAGTGCTACTCCTAACGAGACCG
right=$(printf %s "$left" | rev | tr ACGT TGCA)
record(){
    local seq=$1
    printf '@pair\n%s\n+\n%s\n' "$seq" "${seq//?/I}"
}
record "${left}AGATCGGAAGAGCACACGTG" >'left mate'
record "${right}AGATCGGAAGAGCGTCGTGT" >'right mate'
gzip -nc 'right mate' >right.gz
'./fqdup link' merge --output 'one pair' --read2 right.gz --read1 'left mate'
grep -Fxq "$left" 'one pair/merged.fq'
for file in r1 r2 orphan; do test -f "one pair/$file.fq" && test ! -s "one pair/$file.fq" || exit 1; done
(cd 'one pair'; sha256sum ./*) >before
reject(){
    if "$tool" merge -1 'left mate' -2 "$1" -o "$2" >out 2>err; then
        echo "Unexpected success for $1 $2" >&2; exit 1
    fi
    test -s err && test ! -e partial || exit 1
}
reject right.gz 'one pair'
(cd 'one pair'; sha256sum -c ../before)
sed '1s/pair/other/' 'right mate' >unpaired
reject unpaired partial
head -c -5 right.gz >broken.gz
reject broken.gz partial
sed '4s/.$//' 'right mate' >badqual
reject badqual partial
reject 'left mate' partial
test -z "$(find . -maxdepth 1 -name '.fqdup.*' -print -quit)"
mkdir 'local tmp'
test ! -e 'one pair/outcomes.jsonl'
"$tool" merge --debug --scratch-dir 'local tmp' -1 'left mate' -2 right.gz -o audit
test "$(wc -l <audit/outcomes.jsonl)" = 1
grep -Fq '"outcome":"merged"' audit/outcomes.jsonl
for f in merged r1 r2 orphan; do cmp "one pair/$f.fq" "audit/$f.fq"; done
"$tool" merge --read2 right.gz --scratch-dir 'local tmp' --output-dir staged -1 'left mate'
diff -qr 'one pair' staged
if "$tool" merge --scratch-dir 'local tmp' -1 'left mate' -2 badqual -o partial; then exit 1; fi
if "$tool" merge -1 'left mate' -2 right.gz -o staged --scratch-dir 'local tmp'; then exit 1; fi
diff -qr 'one pair' staged
test ! -e partial
test -z "$(ls -A 'local tmp')"
test -z "$(find . -maxdepth 1 -name '.fqdup-publish.*' -print -quit)"
mkdir fixture
engine="$(dirname "$tool")/fqdup-balanced-13a0b3cd9bd70204"
cp "$engine/balanced_scratch.sh" fixture/
cat >fixture/fqdup <<'END'
#!/bin/bash
set -eu
mkdir "${!#}"
touch "${!#}/merged.fq"
END
chmod +x fixture/fqdup
if bash fixture/balanced_scratch.sh merge --scratch-dir 'local tmp' -o partial 2>err; then exit 1; fi
grep -q 'Copy failed for r1.fq' err
test ! -e partial
test -z "$(ls -A 'local tmp')"
test -z "$(find . -maxdepth 1 -name '.fqdup-publish.*' -print -quit)"

# The journal-ready signal lets the guard run before mate output finishes.
# Exercise failure on both sides of the signal without changing the package.
for when in before after; do
    sed 's@^home=.*@home=$FIXTURE_HOME@' "$engine/fqdup" >fixture/launch
    if [[ $when == before ]]; then
        sed -i '/^exec 8< <(/c exec 8< <(exit 54)' fixture/launch
    else
        sed -i '/^exec 8< <(/ {s/<(exec /<(/; s/)$/ \&\& exit 55)/;}' fixture/launch
    fi
    rc=0
    FIXTURE_HOME="$engine" timeout 60 bash fixture/launch merge --debug -1 'left mate' -2 right.gz -o partial >out 2>err || rc=$?
    test "$rc" -gt 0 && test "$rc" -lt 124 || exit 1
    if [[ $when == before ]]; then
        grep -q 'Incomplete insertion journal' err
    else
        grep -q '^merged_index source=' err
    fi
    test ! -e partial
    test -z "$(find . -maxdepth 1 -name '.fqdup*' -print -quit)"
done

# Wrap the three 256 KiB inflate buffers several times and split a FASTQ
# line across gzip members. Plain and compressed input must publish the
# same five files. A bad trailer beyond the adapter sample must fail.
for side in left right; do
    awk 'NR==2{s=$0} NR==4{for(i=1;i<=12305;i++)printf "@read%d\n%s\n+\n%s\n",i,s,$0}' "$side mate" >"$side.fq"
    {
        head -c 900017 "$side.fq" | gzip -nc
        gzip -nc </dev/null
        tail -c +900018 "$side.fq" | gzip -nc
    } >"$side.multi.gz"
done
"$tool" merge --debug -1 left.fq -2 right.fq -o plain
"$tool" merge --debug -1 left.multi.gz -2 right.multi.gz -o compressed
test "$(wc -l <plain/outcomes.jsonl)" -eq 12305
for name in merged.fq orphan.fq r1.fq r2.fq outcomes.jsonl; do
    cmp "plain/$name" "compressed/$name"
done
head -c -5 right.multi.gz >late-truncated.gz
rc=0
timeout 30 "$tool" merge --debug -1 left.multi.gz -2 late-truncated.gz -o bad-trailer >out 2>err || rc=$?
test "$rc" -gt 0 && test "$rc" -lt 124 && test -s err && test ! -e bad-trailer || exit 1
test -z "$(find . -maxdepth 1 -name '.fqdup.*' -print -quit)"
