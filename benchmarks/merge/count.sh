#!/usr/bin/env bash
set -euo pipefail

# Output a record count and a base count for each four-line FASTQ stream.
count() {
    test -f "$1"
    gzip -cdf -- "$1" | LC_ALL=C awk '
        NR % 4 == 1 && substr($0,1,1) != "@" { exit 1 }
        NR % 4 == 2 { n = length; bases += n }
        NR % 4 == 3 && substr($0,1,1) != "+" { exit 1 }
        NR % 4 == 0 && length != n { exit 1 }
        END { if (NR % 4) exit 1; printf "%.0f %.0f\n", NR/4, bases }'
}

if [[ $1 == input ]]; then
    first=$(count "$2")
    second=$(count "$3")
    [[ ${first%% *} == "${second%% *}" && ${first%% *} != 0 ]]
    echo "${first%% *}"
    exit
fi
cd "$2"
case "$1" in
    AR) files=(ar3.merged.fastq ar3.r1.fastq ar3.r2.fastq ar3.singleton.fastq) ;;
    F) files=(merged.fq r1.fq r2.fq orphan.fq)
       [[ $(wc -l <outcomes.jsonl) -eq $3 ]] ;;
    LH) files=(leehom.fq.gz leehom_r1.fq.gz leehom_r2.fq.gz) ;;
    *) exit 2 ;;
esac
bases=0
n=()
for file in "${files[@]}"; do
    counts=$(count "$file")
    n+=("${counts%% *}")
    bases=$((bases + ${counts##* }))
done
[[ ${n[1]} == "${n[2]}" ]]
single=${n[3]:-0}
excluded=$(($3 - n[0] - n[1] - single))
((excluded >= 0))
if [[ $1 == LH ]]; then
    m=$(count leehom.fail.fq.gz)
    one=$(count leehom_r1.fail.fq.gz)
    two=$(count leehom_r2.fail.fq.gz)
    [[ ${one%% *} == "${two%% *}" ]]
    ((excluded == ${one%% *} + ${m%% *}))
fi
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$4" "$5" "$3" "${n[0]}" "${n[1]}" "$single" "$excluded" "$bases"
