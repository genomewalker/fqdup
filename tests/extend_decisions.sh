#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"

for n in 256 4294967297; do
    if "$tool" extend -i absent -o rejected.fq --min-count "$n" >log 2>&1; then exit 1; fi
    grep -q 'Error: --min-count' log
done

# Reject thresholds that would otherwise become NaN or parse as a numeric prefix.
for bad in '--mask-threshold nan' '--mask-threshold 0.1x' '--min-qual 94' \
           '--min-qual -1' '--min-count 2.5' '-k 17x' '--damage-sample 123456789012345678901'; do
    read -r flag value <<<"$bad"
    if "$tool" extend -i absent -o rejected.fq "$flag" "$value" >log 2>&1; then exit 1; fi
    grep -Eq '^Error: (invalid extend argument|extend argument out of range)' log
    [[ ! -e rejected.fq ]]
done

record() {
    local q
    printf -v q '%*s' "${#2}" ''
    printf '@%s\n%s\n+\n%s\n' "$1" "$2" "${3:-${q// /I}}"
}
rc() { printf '%s\n' "$1" | rev | tr ACGT TGCA; }
# A unique donor edge predicts A after AACGT. The observed G blocks it.
for side in right left; do
    donor=AACGTAC
    query=AACGTG
    if [[ $side == left ]]; then donor=$(rc "$donor"); query=$(rc "$query"); fi
    { record a "$donor"; record b "$donor"; record query "$query"; } >junction.fq
    "$tool" extend --no-damage -i junction.fq -o "junction-$side.fq" -k 5 --max-extend 1 --min-count 2
    awk -v expected="$query" 'NR%4==1 && /^@query/ {getline; ok+=($0==expected)} END {exit ok!=1}' "junction-$side.fq"
done


for k in 3 28 30 33; do
    if "$tool" extend -i absent -o rejected.fq -k "$k" >log 2>&1; then
        echo "accepted invalid k=$k" >&2
        exit 1
    fi
    grep -q 'Error: -k must be' log
    test ! -e rejected.fq
done

# These anchors end in A, so both forward words are canonical. At k=29
# and 31 their local keys agree but their high bits and successors differ.
# One forward and one RC donor must jointly meet the default support of two.
template=GATCTGACGTGCTACTTAGCCGATCGACGTCCA
for k in 5 17 27 29 31; do
    suffix=${template:1-k}
    : >input.fq
    : >expected.fq
    for pair in AC GT; do
        anchor=${pair:0:1}$suffix
        donor=$anchor${pair:1}
        printf -v q '%*s' "$k" ''
        q=${q// /I}
        {
            record forward "$anchor"
            record reverse "$(rc "$anchor")"
            record support "$donor"
            record support_rc "$(rc "$donor")"
        } >>input.fq
        {
            record forward "$donor" "$q#"
            record reverse "$(rc "$donor")" "#$q"
            record support "$donor"
            record support_rc "$(rc "$donor")"
        } >>expected.fq
    done
    "$tool" extend --no-damage -i input.fq -o "k$k.fq" -k "$k" --max-extend 1
    cmp expected.fq "k$k.fq"
done
# Both manual masks together leave even the k+1 donors shorter than k.
"$tool" extend -i input.fq -o clipped.fq -k 31 --mask-5 1 --mask-3 1
cmp input.fq clipped.fq

# Present both possible forks in the same graph. Padding keeps the donors'
# edges internal. Terminal N forces a one-step retrace from the only anchor.
# The reverse probes see exactly the same edges during a 5' walk.
ct=ACGTACCTCGATAGGAC
ga=GTCTAGCATACCGGTGA
pad=NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
{
    for ((i=0; i<10; i++)); do
        if ((i < 8)); then a=C; b=G; else a=T; b=A; fi
        record "ct$i" "$pad$ct${a}A$pad"
        record "ga$i" "$pad$ga${b}A$pad"
    done
    record right_ct "${ct}N"
    record right_ga "${ga}N"
    record left_ct "N$(rc "$ct")"
    record left_ga "N$(rc "$ga")"
    for base in C T G A; do record "ends$base" "$base$pad$base"; done
} >probes.fq

check_probes() {
    local id=$1 input=$2 right_ct=$3 right_ga=$4 left_ga=$5 ends=$6
    shift 6
    "$tool" extend -i "$input" -o "$id.fq" --no-damage-qc --max-extend 1 "$@"
    # Inspect the added bases and Q2 labels independently of mask depth.
    # The last four records have no anchors, so also check grouping alone.
    tail -n 32 "$id.fq" | awk '
        NR%4 == 2 { seq=$0 }
        NR%4 == 0 && NR<=16 {
            if (length(seq)!=length($0)) exit 1
            if (length(seq)==18) print "-"
            else if (length(seq)==19) {
                p = (NR<=8 ? 19 : 1)
                print substr(seq,p,1) substr($0,p,1)
            } else exit 1
        }
        NR%4 == 0 && NR>16 { printf "%s%s", substr(seq,1,1), substr(seq,length(seq),1) }
    ' >actual
    printf '%s\n%s\n-\n%s\n%s' "$right_ct" "$right_ga" "$left_ga" "$ends" >expected
    cmp expected actual
}

# The seeded calibration prefix has low quality to keep it out of the graph.
# Only this prefix enters the fit. The probes are identical across conditions.
for lib in ds ss; do
    if [[ $lib == ds ]]; then ga_max=0.6; ct_max=0; else ga_max=0; ct_max=0.6; fi
    "$tool" gen -o sample.fq -n 4096 --seed 42 --q-score 10 --f-damaged 1 \
        --lib-type "$lib" --dmg5-max 0.6 --dmg3-ga-max "$ga_max" --dmg3-ct-max "$ct_max"
    cat sample.fq probes.fq >"$lib.input"
done
check_probes ds ds.input - 'A#' 'T#' $'\x01C\x01TG\x02A\x02' \
    --library-type ds --damage-sample 4096
check_probes ss ss.input 'A#' - 'T#' $'\x01\x01\x01\x01GGAA' \
    --library-type ss --damage-sample 4096
# A fitted profile alone cannot justify resolving forks without a mask.
check_probes unmarked ds.input - - - CCTTGGAA \
    --library-type ds --damage-sample 4096 --mask-threshold 0.99
check_probes manual probes.fq - - - CCTTGGAA --mask-5 2 --mask-3 3
echo 'PASS extend packing, grouping and damage-aware retracing'
