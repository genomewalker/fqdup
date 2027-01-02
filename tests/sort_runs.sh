#!/usr/bin/env bash
# Every run contains equal keys. Order must survive changes of chunk size,
# completion order, key representation and file compression.
set -euo pipefail
export LC_ALL=C
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
awk 'BEGIN {
    for (i=0;i<18000;i++) {
        id=i%3==0?"r10":(i%3==1?"r2":"r002")
        print "@"id" copy="i"\nACGT\n+\nIIII"
    }
}' >in.fq
gzip -c in.fq >in.fq.gz
awk 'NR%4==1 {g=($1=="@r10"?2:1)} {print > ("nat"g)}' in.fq
cat nat1 nat2 >expected
"$tool" sort --input in.fq.gz --output many.fq.gz --threads 4 --natural --temp-dir . --max-memory 1M
gzip -dc many.fq.gz | cmp expected -
grep -Eq 'Sorted runs: ([2-9]|[1-9][0-9]+)$' fqdup-sort.log
"$tool" sort -i in.fq -o serial.fq --max-memory 1024K -p 1 -t . -N
cmp expected serial.fq
"$tool" sort -i in.fq -o serial.fq.gz --max-memory 1M -p 1 -N
gzip -dc serial.fq.gz | cmp expected -
awk 'NR%4==1 {g=($1=="@r002"?1:($1=="@r10"?2:3))} {print > ("lex"g)}' in.fq
cat lex1 lex2 lex3 >expected
touch destination
ln -s destination result.fq
"$tool" sort -i in.fq -o result.fq --max-memory 16M -p 1
test -L result.fq
cmp expected destination
"$tool" sort -i in.fq -o single.fq --max-memory 16M -p 2
cmp expected single.fq
if [[ -c /dev/full ]]; then
    ln -s /dev/full full
    if "$tool" sort -i in.fq -o full --max-memory 16M -p 2 >out 2>err; then exit 1; fi
    test -L full
    grep -q 'Error: write failed writing full' err
    if compgen -G '.fqdup-sort-*' >/dev/null; then exit 1; fi

    # A buffered write can also fail only on close.
    head -4 in.fq >tiny.fq
    if "$tool" sort -i tiny.fq -o full --max-memory 1M -p 1 >out 2>err; then exit 1; fi
    grep -q 'Error: close failed writing full' err
    test -L full
    if compgen -G '.fqdup-sort-*' >/dev/null; then exit 1; fi
fi

# A failure after the first queued chunks must wake and join all workers.
cp in.fq broken.fq
printf '@missing\nACGT\n+\n' >>broken.fq
if "$tool" sort -i broken.fq -o partial.fq --max-memory 1M -p 4 >out 2>err; then exit 1; fi
test ! -e partial.fq
if compgen -G '.fqdup-sort-*' >/dev/null; then exit 1; fi
for bad in 0 999K 1Mo 18446744073709551616K 18446744073709551615T; do
    if "$tool" sort -i in.fq -o partial.fq --max-memory "$bad" >out 2>err; then exit 1; fi
    grep -q 'Invalid --max-memory' err
done
if "$tool" sort -i in.fq -o partial.fq --max-memory 1M -p 2x >out 2>err; then exit 1; fi
grep -q 'Invalid --threads' err
test ! -e partial.fq
