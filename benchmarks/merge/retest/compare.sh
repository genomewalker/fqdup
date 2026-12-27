#!/usr/bin/env bash
# Compare the previous package and the candidate's scored outputs on F.
set -euo pipefail
umask 077
work=$(mktemp -d "${3:?local scratch}/paired.XXXXXXXX")
trap 'rm -r -- "$work"' EXIT
old=$(command -v "${PARENT:?previous fqdup executable}")
"$old" merge --check |& grep -q '13a0b3cd9bd70204'
for lib in L1 L2 L3 L4; do
    "$old" merge -1 "$1/$lib/inputs/in1.fq" -2 "$1/$lib/inputs/in2.fq" -o "$work/$lib"
    for channel in merged r1 r2 orphan; do
        cmp "$work/$lib/$channel.fq" "$2/raw/$lib/fqdup/$channel.fq"
    done
    (cd "$work" && sha256sum "$lib"/*.fq)
done
