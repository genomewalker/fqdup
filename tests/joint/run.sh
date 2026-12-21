#!/usr/bin/env bash
# Full CLI, pre-joint profile CLI and joint v2. Each must be an independent build.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 FQDUP PRE_JOINT_FQDUP JOINT_V2_FQDUP" >&2
    exit 2
fi
suite=$(cd "$(dirname "$0")" && pwd)
app=$(realpath "$1")
base=$(realpath "$2")
v2=$(realpath "$3")
for exe in "$app" "$base" "$v2"; do test -x "$exe"; done
if cmp -s "$app" "$base" || cmp -s "$app" "$v2" || cmp -s "$base" "$v2"; then
    echo 'Regression oracles must be distinct binaries' >&2
    exit 1
fi
root=$(mktemp -d)
trap 'rm -rf -- "$root"' EXIT
cd "$root"
mkdir -p bin witness/bin
ln -s "$app" bin/fqdup
ln -s "$base" candidate
ln -s "$v2" witness/bin/v2
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for action in profile split; do
    "$app" "$action" --help >"$action.help"
    grep -q -- '--joint-split' "$action.help"
    grep -q -- '--witness-fastq' "$action.help"
    "$app" "$action" --help-advanced >"$action.advanced"
    test -s "$action.advanced"
    "$app" "$action" -o unused --help >"$action.help2"
    cmp "$action.help" "$action.help2"
    test ! -e unused
done
for type in ds ss; do
    python3 "$suite/controls.py" "$type" damage 33201
done
python3 "$suite/regress.py"
python3 "$suite/test_witness.py"
