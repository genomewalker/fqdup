#!/usr/bin/env bash
set -euo pipefail
tool=${1:?expected path to fqdup}
if [[ $tool != /* ]]; then tool=$PWD/$tool; fi
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
unset FQDUP_SPLIT_SCORES

# Eligible for split, too short for the bulk fit. No 5' C/T sites.
for tail in AAAAA GGGGG; do
    printf '@%s\nAAAAAAAAAAAAAAA%s\n+\nIIIIIIIIIIIIIIIIIIII\n' "$tail" "$tail" > "$tail.fq"
done
cat AAAAA.fq GGGGG.fq > reads.fq
"$tool" profile -p 1 -i reads.fq --damage-json-out auto.json --model-bin-out auto.bin > profile.log
grep -q '"mode_3prime": 2' auto.json
"$tool" profile -p 1 -i reads.fq --library-type ss --damage-json-out ss.json > ss.log
grep -q '"mode_3prime": 1' ss.json
grep -q '"ss_mode": 1' ss.json

# A destination override must preserve the abstention count.
"$tool" split -p 1 -i reads.fq --model-bin auto.bin --out-undamaged routed.fq \
    --unresolved-as-undamaged 2> routed.log
cmp reads.fq routed.fq
grep -q 'Unknown library preparation' routed.log
grep -q 'Unresolved: 2 (100.0% of length-eligible reads)' routed.log
grep -q 'Remainder: 0 ' routed.log

# Controlled TRACE prior with zero lower bound. Only DS has a defined
# 3' G/A score here. A positive prior alone cannot select a channel.
sed -E '
    s/"n_reads": [^,]+,/"n_reads": 2,/
    s/"d_max_3prime": [^,]+,/"d_max_3prime": 0.5,/
    s/"bg_3_channel": [^,]+,/"bg_3_channel": 0.5,/
    s/"pi_point": [^,]+,/"pi_point": 0.5,/
    s/"pi_lo": [^,]+,/"pi_lo": 0,/
    s/"pi_hi": [^,]+,/"pi_hi": 1,/
    s/"pi_state": [0-9]+/"pi_state": 1/
' auto.json > neutral.json
sed 's/"mode_3prime": 2/"mode_3prime": 0/' neutral.json > ds.json
FQDUP_SPLIT_SCORES=scores "$tool" split -p 1 -i reads.fq --damage-json neutral.json \
    --out-damaged selected.fq --out-unresolved unresolved.fq 2> neutral.log
cmp reads.fq unresolved.fq
[[ ! -s selected.fq ]]
awk -F '\t' '$2 != "NA" || $3 != "NA" {exit 1} END {if (NR != 2) exit 1}' scores
"$tool" split -p 1 -i reads.fq --damage-json ds.json \
    --out-damaged ds.selected --out-undamaged ds.remainder 2> ds.log
cmp AAAAA.fq ds.selected
cmp GGGGG.fq ds.remainder
grep -Fq 'Select LLR >= 0 ' ds.log
grep -Fq 'pi_state=TRACE' ds.log
grep -Fq 'model bounds=[0,1]' ds.log
if grep -Eq 'Identified fraction|pi-calibrated' ds.log; then exit 1; fi
