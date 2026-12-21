#!/usr/bin/env bash
# Score the selected libraries in parallel. Each library reads all tools together.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd)
[[ $1 == --inputs && $3 == --predictions ]] || exit 2
panel=$(realpath "$2")
pred=$(realpath "$4")
shift 4
if (( $# == 0 )); then
    [[ -f $pred/PREDICTED ]]
    set -- L1 L2 L3 L4
fi
mkdir -p "$pred/scores"
children=()
for lib in "$@"; do
    [[ $lib =~ ^L[1-4]$ ]]
    (
        cd "$panel"
        grep "  $lib/" "$here/reference/truth.sha256" | sha256sum --quiet -c -
        ruby "$here/score-all.rb" --inputs "$panel" --predictions "$pred" --library "$lib" >"$pred/scores/$lib.tmp"
        mv "$pred/scores/$lib.tmp" "$pred/scores/$lib.tsv"
    ) >"$pred/scores/$lib.log" 2>&1 &
    children+=("$!")
done
failed=0
for pid in "${children[@]}";do wait "$pid" || failed=1;done
((failed == 0)) || { tail -n 8 "$pred"/scores/*.log; exit 1; }
for lib in L1 L2 L3 L4;do
    [[ -s $pred/scores/$lib.tsv ]] || exit 0
done
awk 'NR==1 || FNR>1' "$pred"/scores/L{1..4}.tsv >"$pred/scores.tsv"
