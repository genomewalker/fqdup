#!/usr/bin/env bash
# Standard correction must give pure gaps the same score with or without a B1 fit.
set -euo pipefail
tool=$(realpath "${1:?usage: derep_decisions.sh /path/to/fqdup}")
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

# Distinct length ranges separate the two gap pairs and the substitution control.
# Each gap preserves the end k-mers. All child qualities are Q10.
awk '
function put(file, s, n,   q,i) {
    for (i=1; i<=length(s); ++i) q=q "+"
    for (i=1; i<=n; ++i) printf "@r%d\n%s\n+\n%s\n", ++id, s, q > file
}
BEGIN {
    s="CAGCAAGCTGACCCGTTCTGCAGCATGGCCATTTGCGACATACTCCGCGTGCAAGGTACT"
    put("gaps.fq", s, 11)
    put("gaps.fq", substr(s,1,22) "T" substr(s,23), 1)
    put("gaps.fq", substr(s,1,50), 6)
    put("gaps.fq", substr(s,1,22) substr(s,24,27), 1)

    p=substr(s,1,40)
    if (substr(p,25,1)!="A" || substr(p,29,1)!="C") exit 1
    tv=substr(p,1,24) "T" substr(p,26)
    put("control.fq", p, 4)
    put("control.fq", tv, 1)

    # Terminal and interior C→T, and a mixed C→T plus A→T pair.
    put("protected.fq", p, 9)
    put("protected.fq", "T" substr(p,2), 1)
    put("protected.fq", substr(p,1,28) "T" substr(p,30), 1)
    put("protected.fq", "T" substr(tv,2), 1)
}'
cat gaps.fq control.fq > with_control.fq

check() {
    local name=$1 input=$2 expected=$3 sizes
    shift 3
    if ! "$tool" derep --family-model standard --damage off --no-revcomp -p 2 \
            -i "$input.fq" -o "$name.out.fq" -c "$name.gz" "$@" >"$name.log" 2>&1; then
        cat "$name.log" >&2
        exit 1
    fi
    sizes=$(gzip -dc "$name.gz" | awk 'NR>1 {print $3}' | sort -n | paste -sd, -)
    if [[ $sizes != "$expected" ]]; then
        cat "$name.log" >&2
        echo "$name expected [$expected], got [$sizes]" >&2
        exit 1
    fi
}

for mode in adj-len rescue-indels; do
    check "$mode-alone" gaps 7,12 "--errcor-$mode"
    check "$mode-with-control" with_control 5,7,12 "--errcor-$mode"
    # At intercept 3, an insertion ties and stays separate. A deletion
    # still passes at 2.5, which would fail if the offset were ln(10).
    check "$mode-boundary" gaps 1,7,11 "--errcor-$mode" \
        --rescue-alpha-ins 3 --rescue-alpha-del 2.5
done

check transitions protected 1,1,1,9
"$tool" derep --help-advanced >help.log 2>&1
if grep -Eq -- '--(no-)?b1-|--split-model' help.log; then exit 1; fi
if grep -q 'interior κ=' transitions.log; then
    echo "B1 filtered out transitions but reported a measured transition ratio" >&2
    exit 1
fi
