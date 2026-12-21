#!/usr/bin/env bash
# Run from a Linux allocation. Each result gets its own fresh directory.
set -euo pipefail
umask 077

here=$(cd "$(dirname "$0")" && pwd)
mode="" inputs="" output="" scratch=${TMPDIR:-/tmp}
while (( $# )); do
    case "$1" in
        --mode) mode=$2 ;;
        --inputs) inputs=$2 ;;
        --output) output=$2 ;;
        --scratch) scratch=$2 ;;
        *) echo "Unexpected option $1" >&2; exit 2 ;;
    esac
    shift 2
done
if [[ ! $mode =~ ^(time|truth)$ || ! -d $inputs || ! -d $scratch || -z $output ]]; then
    echo "Usage: bash run.sh --mode time|truth --inputs DIR --output NEW_DIR [--scratch DIR]" >&2
    exit 2
fi
inputs=$(realpath "$inputs")
scratch=$(realpath "$scratch")
mkdir -- "$output"
output=$(realpath "$output")
mkdir "$output/logs"
work=$(mktemp -d "$scratch/fqbench.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
unset LEEHOM_NOAVX2 LEEHOM_REFERENCE
AR=$(command -v "${AR3:-adapterremoval3}")
F=$(command -v "${FQDUP:-fqdup}")
LH=$(command -v "${LEEHOM:-leeHom}")
lee=("$LH")
if [[ -n ${LEE_LIB:-} ]]; then lee=(env "LD_LIBRARY_PATH=$LEE_LIB" "$LH"); fi
"$F" merge --check >"$output/check.log" 2>&1
"$F" merge --version >"$output/fqdup.version" 2>&1
"$AR" --version >"$output/ar3.version" 2>&1
"${lee[@]}" --version >"$output/leeHom.version" 2>&1 || grep -q 'leeHom version:' "$output/leeHom.version"
grep -q 'balanced-ends' "$output/fqdup.version"
grep -Fq 'v3.0.2' "$output/ar3.version"
grep -Fxq 'leeHom version: 1.3.1' "$output/leeHom.version"
sha256sum "$AR" "$F" "$LH" | awk 'NR==1{print $1"  adapterremoval3"} NR==2{print $1"  fqdup"} NR==3{print $1"  leeHom"}' >"$output/tools.sha256"
{ date -u; hostname; uname -sm; nproc; taskset -cp $$; uptime; ruby --version; } >"$output/host"
if [[ $(nproc) != 16 ]]; then echo "Warning: reference allocation was 16 logical CPUs" >&2; fi

a1=AGATCGGAAGAGCACACGTCTGAACTCCAG
standard=AGATCGGAAGAGCGTCGTGTAGGGAAAGAG
short=GGAAGAGCGTCGTGTAGGGAAAGAGTGTA
run_tool() {
    local tool=$1 dest=$work/$1 log=$output/logs/$lib.$rep.$1
    local -a cmd
    case "$tool" in
        F)
            label=fqdup
            cmd=("$F" merge -1 "$r1" -2 "$r2" -o "$dest")
            if [[ $mode == time ]]; then cmd+=(--adapter2 "$a2"); fi ;;
        AR)
            label='AR3 Mott 0.01'
            mkdir "$dest"
            cmd=("$AR" --in-file1 "$r1" --in-file2 "$r2" --adapter1 "$a1" --adapter2 "$a2"
                --threads 16 --out-format fastq --log-progress never --out-prefix "$dest/ar3"
                --min-length 1 --max-ns 1000000 --merge --merge-threshold 11 --min-overlap 11
                --mismatch-rate .08 --pre-trim-polyx off --post-trim-polyx off
                --quality-trimming mott --trim-mott-rate 0.01) ;;
        LH)
            label='leeHom 1.3.1'
            mkdir "$dest"
            cmd=("${lee[@]}" --ancientdna -f "$a1" -s "$a2" -fq1 "$r1" -fq2 "$r2"
                -fqo "$dest/leehom" -t 16 --seed 20261217 --gzlevel 0) ;;
    esac
    printf '%q ' "${cmd[@]}" >"$log.argv"
    if [[ $mode == time ]]; then
        ruby "$here/time.rb" "$work" "$lib" "$label" "$rep" "$log" "${cmd[@]}" >> "$output/runs.tsv"
    else
        "${cmd[@]}" >"$log.out" 2>"$log.err"
    fi
}

pin() {
    (cd "$inputs" && sha256sum -- "$@") >> "$output/inputs.sha256"
}
if [[ $mode == truth ]]; then
    a2=$standard
    rep=1
    head -1 "$here/reference/quality.tsv" >"$output/quality.tsv"
    for lib in L1 L2 L3 L4; do
        pin "$lib/inputs/in1.fq" "$lib/inputs/in2.fq" "$lib/truth/truth.jsonl"
        r1=$inputs/$lib/inputs/in1.fq
        r2=$inputs/$lib/inputs/in2.fq
        for arm in F AR LH; do run_tool "$arm"; done
        ruby "$here/score.rb" "F-$lib" "$inputs/$lib/truth/truth.jsonl" "$work" >>"$output/quality.tsv"
        rm -r -- "$work"/{F,AR,LH}
        echo "$lib scored"
    done
else
    head -1 "$here/reference/runs.tsv" >"$output/runs.tsv"
    head -1 "$here/reference/yield.tsv" >"$output/yield.tsv"
    for lib in ds ss; do
        pin "$lib/in1.fq.gz" "$lib/in2.fq.gz"
        a2=$standard
        if [[ $lib == ss ]]; then a2=$short; fi
        r1=$inputs/$lib/in1.fq.gz
        r2=$inputs/$lib/in2.fq.gz
        n=$(bash "$here/count.sh" input "$r1" "$r2")
        rep=0
        for order in 'AR F LH' 'LH AR F' 'F LH AR'; do
            rep=$((rep+1))
            for arm in $order; do
                run_tool "$arm"
                if [[ $rep == 1 ]]; then
                    bash "$here/count.sh" "$arm" "$work/$arm" "$n" "$lib" "$label" >>"$output/yield.tsv"
                fi
                rm -r -- "${work:?}/${arm:?}"
            done
        done
        echo "$lib measured"
    done
fi
date -u >>"$output/host"
touch "$output/COMPLETE"
