#!/bin/bash
# Keep the locked engine unchanged. Only the result directory crosses
# filesystems. The last rename must stay inside the destination parent.
set -euo pipefail
export PATH=/usr/bin:/bin
umask 077
die() { printf 'fqdup merge — %s\n' "$*" >&2; exit 2; }
engine="$(dirname -- "$(realpath -- "$0")")/fqdup"
[[ $1 == merge ]] || die 'Expected merge'
shift
args=()
debug=0
evidence=0
scratch=''
out=''
while (( $# )); do
    case $1 in
        --preserve-alleles|--copy-consensus) args+=("$1"); shift ;;
        --derep-evidence)
            evidence=1
            args+=("$1")
            shift ;;
        --debug)
            ((debug == 0)) || die 'Duplicate --debug'
            debug=1
            args+=("$1")
            shift ;;
        -h|--help) exec "$engine" merge --help ;;
        --scratch-dir|-o|--output|--output-dir|-1|-2|--read1|--read2|--adapter2)
            (( $# >= 2 )) && [[ -n $2 && $2 != -* ]] || die "Missing value for $1"
            case $1 in
                --scratch-dir) [[ -z $scratch ]] || die 'Duplicate --scratch-dir'; scratch=$2 ;;
                -o|--output|--output-dir) [[ -z $out ]] || die 'Duplicate output'; out=$2 ;;
                *) args+=("$1" "$2") ;;
            esac
            shift 2 ;;
        *) die "Unexpected argument '$1'. See fqdup merge --help" ;;
    esac
done
[[ -d $scratch && -w $scratch && -x $scratch ]] || die 'Choose an existing writable scratch directory'
[[ -n $out ]] || die 'Choose a new directory with -o DIR'
[[ $out != *$'\n'* && $scratch != *$'\n'* ]] || die 'Paths cannot contain a newline'
while [[ $out == */ && $out != / ]]; do out=${out%/}; done
[[ ! -L $out && ! -e $out ]] || die "Output already exists at $out"
parent=$(dirname -- "$out")
[[ -d $parent && -w $parent && -x $parent ]] || die 'Choose an existing writable output parent'
work=$(mktemp -d -- "$scratch/.fqdup-work.XXXXXXXX")
publish=''
cleanup() {
    rm -rf -- "$work"
    if [[ -n $publish ]]; then rm -rf -- "$publish"; fi
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
if ! "$engine" merge "${args[@]}" -o "$work/result" 2>"$work/log"; then
    cat "$work/log" >&2
    die 'Processing failed. Check the inputs and free space in scratch.'
fi
# Do not announce a temporary result as a published one.
sed '/^fqdup — processed [0-9][0-9]* pairs\. Results in /d' "$work/log" >&2
publish=$(mktemp -d -- "$parent/.fqdup-publish.XXXXXXXX")
files=(merged.fq r1.fq r2.fq orphan.fq alleles.tsv)
if ((evidence)); then files+=(evidence.bin); fi
if ((debug)); then files+=(outcomes.jsonl); fi
for f in "${files[@]}"; do
    cp -- "$work/result/$f" "$publish/$f" || die "Copy failed for $f. No results published."
done
mv -Tn -- "$publish" "$out"
[[ ! -d $publish ]] || die "Output appeared during processing at $out"
publish=''
printf 'fqdup — results in %s\n' "$out" >&2
