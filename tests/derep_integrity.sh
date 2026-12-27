#!/usr/bin/env bash
set -euo pipefail
tool=${1:?expected absolute path to fqdup}
[[ $tool == /* && -x $tool ]] || { echo "Expected executable absolute path" >&2; exit 1; }
tmp=$(mktemp -d)
tmp=$(cd "$tmp" && pwd -P)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
mkdir scratch out missing
export TMPDIR="$PWD/scratch"
ln -s missing via

fail() {
    echo "FAIL $* (derep ${args[*]})" >&2
    cat stderr >&2
    exit 1
}
run() {
    args=("$@")
    "$tool" derep "$@" >stdout 2>stderr || fail "unexpected failure"
}
reject() {
    args=("$@")
    local rc=0
    "$tool" derep "$@" >stdout 2>stderr || rc=$?
    (( rc > 0 && rc < 126 )) || fail "expected clean rejection, got $rc"
    cmp -s original input || fail "input changed"
    local path
    for path in "${outputs[@]}"; do
        cmp -s sentinel "$path" || fail "$path changed"
    done
    [[ -z $(ls -A missing) ]] || fail "created an output on failure"
}
read4() {
    printf '@%s\n%s\n+\n' "$1" "$2"
    printf '%*s\n' "${#2}" '' | tr ' ' I
}
stats_rows() {
    gzip -dc "$1" | awk '
        NR == 1 {
            if (NF != 3 || $1 != "hash" || $2 != "seq_len" || $3 != "count") exit 1
            next
        }
        {print}'
}

a=ACGTTGCAAGTCCGTCTAAT
b=GGATTCCGTACTAGCGGTCAC
read4 first "$a" >original
cp original input
ln input hard
ln -s input soft
printf 'pre-existing output\n' >sentinel
flags=(-o --out-damaged --out-undamaged -c --cluster-format)
outputs=(out/main.fq out/d.fq out/u.fq out/counts.gz out/history.fqcl)
for path in "${outputs[@]}"; do cp sentinel "$path"; done
ln out/main.fq other
ln -s out/main.fq link
base=(-i input -p 1 --damage off)
channels=()
for i in "${!flags[@]}"; do channels+=("${flags[i]}" "${outputs[i]}"); done

# Establish a valid all-channel invocation and a matching prior for alias tests.
run "${base[@]}" -o saved.fq --out-damaged d.fq --out-undamaged u.fq \
    -c saved.gz --cluster-format saved.fqcl
cmp original saved.fq
test -s saved.fqcl
cp saved.fqcl prior
run -i saved.fq -p 1 --damage off --prior-fqcl prior -o roundtrip.fq
cmp original roundtrip.fq
reject -i saved.fq -p 1 --damage off --prior-fqcl prior -o prior
cmp saved.fqcl prior
reject "${base[@]}" -o input
reject "${base[@]}" -o hard
reject "${base[@]}" -o soft
reject "${base[@]}" -o out/main.fq -c other
reject "${base[@]}" -o out/main.fq --out-damaged link

# Every output against the input, then each pair of output channels.
for i in "${!flags[@]}"; do
    pair=("${channels[@]}")
    pair[2*i+1]=hard
    reject "${base[@]}" "${pair[@]}"
    for ((j=i+1; j<${#flags[@]}; ++j)); do
        pair=("${channels[@]}")
        pair[2*j+1]=${outputs[i]}
        reject "${base[@]}" "${pair[@]}"
    done
done
reject "${base[@]}" -o missing/new -c missing/../missing/./new
reject "${base[@]}" -o missing/new --out-undamaged via/new
run "${base[@]}" -o /dev/null --out-damaged /dev/null --out-undamaged /dev/null -c null.gz
stats_rows null.gz | awk 'END {exit !(NR == 1 && $3 == 1)}'
if [[ -c /dev/full ]]; then
    # A failed main writer or stats writer must leave every regular sibling intact.
    reject "${base[@]}" -o /dev/full "${channels[@]:2}"
    reject "${base[@]}" -o out/main.fq --out-undamaged out/u.fq \
        --out-damaged out/d.fq -c /dev/full --cluster-format out/history.fqcl
fi

# Interleave filtered rows with retained ones, including a duplicate beyond
# the upper-length drop. Replay must use physical positions, in input order.
{
    read4 short AAA
    read4 first "$a"
    read4 long "${a}GG"
    read4 second "$b"
    read4 duplicate "$a"
    read4 tail CCC
} >mixed
{ read4 first "$a"; read4 second "$b"; } >expected
for n in 65535 65536; do
    printf -v seq '%*s' "$n" ''
    read4 "len$n" "${seq// /A}" >"len$n"
done
cat len65536 mixed len65535 >bounded
printf '@bad\nACGT\n+\nIII\n' >shortqual
printf '@bad\nACGT\n+\nIIIII\n' >longqual
printf '@bad\nACGT\n+\n' >truncated
printf 'bad\n%s\n+\nIIIIIIIIIIIIIIIIIIII\n' "$a" >header
printf '@bad\n%s\n-\nIIIIIIIIIIIIIIIIIIII\n' "$a" >separator
for p in 1 4; do
    for correction in --error-correct --no-error-correct; do
        opts=(-p "$p" --damage off "$correction")
        for bad in shortqual longqual truncated header separator; do
            cat original "$bad" >"bad-$bad"
            reject "${opts[@]}" -i "bad-$bad" -o out/main.fq --min-length 20
        done
        run "${opts[@]}" -i len65535 -o limit.fq
        cmp len65535 limit.fq
        reject "${opts[@]}" -i len65536 -o out/main.fq
        run "${opts[@]}" -i bounded --min-length 20 --max-length 21 \
            -o filtered.fq.gz -c filtered.gz
        gzip -dc filtered.fq.gz | cmp - expected
        stats_rows filtered.gz | awk '
            NR == 1 && $2 == 20 && $3 == 2 {first=1}
            NR == 2 && $2 == 21 && $3 == 1 {second=1}
            END {exit !(NR == 2 && first && second)}'
        run "${opts[@]}" -i len65536 --max-length 21 -o empty.fq
        [[ ! -s empty.fq && -f empty.fq ]] || fail "expected empty output"
    done
done

reject "${base[@]}" -o out/main.fq --min-length 20abc
reject "${base[@]}" -o out/main.fq --max-length 99999999999999999999
reject -i input -o out/main.fq -p 2x --damage off
reject "${base[@]}" -o out/main.fq --damage-scan 1x
reject "${base[@]}" -o out/main.fq --pcr-efficiency 0.9x
reject "${base[@]}" -o out/main.fq --pcr-efficiency nan
reject "${base[@]}" -o out/main.fq --pcr-error-rate inf
reject "${base[@]}" -o out/main.fq --split-threshold -inf --out-damaged out/d.fq
reject "${base[@]}" -o out/main.fq --max-mem NaN
reject "${base[@]}" -o out/main.fq --no-error-correct --cluster-format out/history.fqcl
for mode in off report; do
    reject -i input -p 1 -o out/main.fq --damage "$mode" --damage-dmax 0.2
    reject -i input -p 1 -o out/main.fq --damage-dmax3 0.2 --damage "$mode"
    reject -i input -p 1 -o out/main.fq --damage "$mode" --damage-dmax5 0.2
done
reject -i input -p 1 -o out/main.fq --damage collapse --damage-dmax 0.2,0.3x
reject -i input -p 1 -o out/main.fq --damage collapse --damage-dmax3 nan

# A lone 3' override must actually mask the terminal G/A difference.
{ read4 g "${a}G"; read4 a "${a}A"; } >terminal
right=(-i terminal -p 1 --no-revcomp --no-error-correct --library-type ds)
run "${right[@]}" --damage off -o separate.fq
cmp terminal separate.fq
run "${right[@]}" --damage collapse --damage-dmax3 0.2 -o collapsed.fq -c collapsed.gz
awk 'END {exit !(NR == 4)}' collapsed.fq
stats_rows collapsed.gz | awk 'END {exit !(NR == 1 && $3 == 2)}'
reject -p 4 -i truncated -o out/main.fq
# QC samples the physical prefix before length filtering and reverse complement.
# The long read contributes to QC, the short one consumes one sample slot,
# and the invalid terminal hexamer still consumes an adapter slot.
piece=AGTCTAGGATGAACGTTCAGGATGGATCTTAT
{
    read4 short ATGCT
    read4 long "$piece$piece"
    read4 ambiguous "${piece}NNNNNN"
    read4 kept "$piece"
    read4 after_cap "${piece}TT"
} >prefix
for p in 1 4; do
    run -i prefix -p "$p" --max-length 40 --library-type ss \
        --damage-deam-sample 4 --damage-scan 2 --cluster-format "prefix$p.fqcl" \
        -o "prefix$p.fq" --out-damaged "d$p.fq" --out-undamaged "u$p.fq"
    grep -Fq '3 reads in prefix [sampled 4 reads]' stderr || fail "QC prefix changed"
    grep -aFq '"adapter_reads_scanned":2,' "prefix$p.fqcl" || fail "adapter budget changed"
done
for stem in prefix d u; do cmp "${stem}1.fq" "${stem}4.fq"; done
cmp prefix1.fqcl prefix4.fqcl
# Exhaust one slot, then return EOF after only length-rejected reads.
# The pending index batch must still commit, and the final read enters QC.
awk -v seq="$piece" 'BEGIN {
    q=seq; gsub(/./, "I", q)
    for (i=0;i<65536;i++) print "@" i "\n" seq "\n+\n" q
}' >pending
read4 filtered "$piece$piece" >>pending
run -i pending -p 4 --max-length 40 -o drain.fq -c drain.gz
grep -Fq '65537 reads in pending' stderr || fail "lost final QC contribution"
stats_rows drain.gz | awk 'END {exit !(NR == 1 && $3 == 65536)}'
echo "PASS derep integrity"
