#!/usr/bin/env bash
set -euo pipefail

bin=${1:?usage: trim_decisions.sh FQDUP}
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT

five=CTCTTC
three=GAAGAG
other=GGTACC
bad=GGTNCC

# Supply the first, middle and last words. Vary only the spacer after the
# midpoint to exercise floor(L/2)-3 for lengths 30 and 31.
reads() {
    awk -v n="$1" -v seq="${2}AACCGG${3}${5:-TTGGCC}${4}" 'BEGIN {
        q = seq
        gsub(/./, "I", q)
        for (i = 1; i <= n; ++i) print "@r" i "\n" seq "\n+\n" q
    }'
}

# Append a 28-base probe outside the detection population. Check actual cuts
# at both ends, including quality offsets, and retention across the scan cap.
check_trim() {
    local name=$1 cuts=$2 left=$five right=$three q5='!!!!!!' q3='######'
    shift 2
    local body=ACGTACGTGCTAGCTA qual=IIIIIIIIIIIIIIII
    cat > "$tmp/in.fq"
    printf '@probe\n%s\n+\n%s\n' "$left$body$right" "$q5$qual$q3" >> "$tmp/in.fq"
    if [[ $cuts == *5* ]]; then left=; q5=; fi
    if [[ $cuts == *3* ]]; then right=; q3=; fi
    printf '@probe\n%s\n+\n%s\n' "$left$body$right" "$q5$qual$q3" > "$tmp/expected"
    if ! "$bin" trim -p 1 -i "$tmp/in.fq" -o "$tmp/out.fq" "$@" 2>"$tmp/log" ||
       [[ $(wc -l < "$tmp/in.fq") -ne $(wc -l < "$tmp/out.fq") ]] ||
       ! diff -u "$tmp/expected" <(tail -n 4 "$tmp/out.fq"); then
        echo "trim case failed: $name" >&2
        cat "$tmp/log" >&2
        return 1
    fi
}

# 161/20 just clears the strict eightfold rule for each word. The next
# record would reduce the 5' ratio to 161/21 if it entered the sample.
signal() {
    reads 20 "$five" "$five" "$three" TTGGCCA
    reads 20 "$five" "$three" "$three" TTGGCCA
    reads 121 "$five" "$other" "$three" TTGGCCA
}
{ signal; reads 1 "$other" "$five" "$other"; } | check_trim prefix 53 --scan-reads 161

# Both contrasts have 161/20, but on disjoint reads. Pooling controls or
# requiring all three words to be valid loses both signals.
{
    reads 20 "$five" "$five" "$bad"
    reads 141 "$five" "$three" "$bad"
    reads 20 "$bad" "$three" "$three"
    reads 141 "$bad" "$five" "$three"
    # Even stronger, but A-ending. It must survive at the probe's new end.
    reads 20 "$bad" TAGCTA TAGCTA
    reads 160 "$bad" "$other" TAGCTA
} | check_trim paired 53 --scan-reads 0

# Short reads cannot create a 3' signal against the long-read midpoint.
{
    reads 20 "$five" "$five" "$other"
    reads 20 "$five" "$three" "$other"
    reads 160 "$five" "$other" "$other"
    reads 1000 "$five" "$other" "$three" TTGGC
} | check_trim short 5

# At 160/20 the 5' word must fail. Unpaired terminals would push it over
# the boundary and unlock a real 3' enrichment.
{
    reads 20 "$five" "$five" "$three"
    reads 20 "$five" "$three" "$three"
    reads 120 "$five" "$other" "$three"
    reads 40 "$other" "$other" "$three"
    reads 100 "$five" "$bad" "$three"
} | check_trim invalid_middle none

# Extra controls without a valid 3' end must not inflate its 160/20 ratio.
{
    reads 20 "$five" "$five" "$three"
    reads 20 "$five" "$three" "$three"
    reads 120 "$five" "$other" "$three"
    reads 40 "$five" "$other" "$other"
    reads 100 "$five" "$other" "$bad"
} | check_trim invalid_end 5

# Equal ratios with different denominators. A pseudocount makes the more
# abundant T word win. Exact fractions give the smaller encoded key priority.
for extra in 0 1; do
    cuts=5
    if (( extra )); then cuts=none; fi
    {
        reads 20 "$five" "$five" "$other"
        reads 160 "$five" "$other" "$other"
        reads 40 TGGTCC TGGTCC "$other"
        reads "$((320 + extra))" TGGTCC "$other" "$other"
    } | check_trim "t-veto-$extra" "$cuts"
done

signal | check_trim manual3 3 --stub3 "$three"
signal | check_trim literal none --stub5 ctcttc
for flag in --stub5 --stub3; do
    for word in '' ACGTA ACGTACG; do
        if "$bin" trim -p 1 -i "$tmp/in.fq" -o "$tmp/invalid.fq" "$flag" "$word" 2>"$tmp/log"; then
            echo "accepted invalid $flag '$word'" >&2
            exit 1
        fi
        grep -Fq -- "$flag" "$tmp/log"
        [[ ! -e "$tmp/invalid.fq" ]]
    done
done

# Automatic detection only has evidence for the outermost 3' word.
# The same 26-base probe should survive with its original inner word.
{
    signal
    printf '@tandem\nACGTACGTGCTAGC%s%s\n+\nIIIIIIIIIIIIII!!!!!!######\n' "$three" "$three"
} > "$tmp/in.fq"
"$bin" trim -p 2 -i "$tmp/in.fq" -o "$tmp/tandem.fq" --scan-reads 161 2>"$tmp/log"
printf '@tandem\nACGTACGTGCTAGC%s\n+\nIIIIIIIIIIIIII!!!!!!\n' "$three" > "$tmp/expected"
diff -u "$tmp/expected" <(tail -n 4 "$tmp/tandem.fq")

# Explicit literal clipping keeps its tandem behavior and counts reads.
tail -n 4 "$tmp/in.fq" > "$tmp/manual.fq"
"$bin" trim -p 1 -i "$tmp/manual.fq" -o "$tmp/manual-out.fq" \
    --min-length 14 --stub3 "$three" 2>"$tmp/log"
printf '@tandem\nACGTACGTGCTAGC\n+\nIIIIIIIIIIIIII\n' > "$tmp/expected"
diff -u "$tmp/expected" "$tmp/manual-out.fq"
grep -Eq "^3' clipped: +1 \\(100(\\.0+)?%\\)" "$tmp/log"
