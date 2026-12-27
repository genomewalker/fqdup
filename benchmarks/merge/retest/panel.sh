#!/usr/bin/env bash
# Use a private copy of the exact historical F workflow with a new package pin.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")"/.. && pwd)
inputs=$(realpath "$1")
out=$(realpath -m "$2")
scratch=$(realpath "$3")
driver=$(mktemp -d "$scratch/panel.XXXXXXXX")
trap 'rm -r -- "$driver"' EXIT
cp "$here"/{time.rb,score.rb,score-all.rb,score-all.sh,full.rb} "$driver"
ln -s "$here/reference" "$driver/reference"
for f in profiles.tsv all-tools.sh; do
    sed s/d4a7c0195e08f13e/8becc7d63974b7e5/g "$here/$f" >"$driver/$f"
done
bash "$driver/all-tools.sh" --inputs "$inputs" --output "$out" --scratch "$scratch"
diff -u <(tail -n +2 "$here/reference/binaries.tsv") <(tail -n +2 "$out/binaries.tsv")
bash "$driver/score-all.sh" --inputs "$inputs" --predictions "$out"
ruby "$driver/full.rb" --run "$out" >"$out/full.md"
