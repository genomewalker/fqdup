#!/usr/bin/env bash
# F panel. Run inside a 16-CPU allocation. Input and working files go on local storage.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd)
inputs="" output="" scratch=${TMPDIR:-/tmp}
while (( $# )); do
    case "$1" in
        --inputs) inputs=$2 ;;
        --output) output=$2 ;;
        --scratch) scratch=$2 ;;
        *) echo "Unexpected option $1" >&2; exit 2 ;;
    esac
    shift 2
done
[[ -d $inputs && -d $scratch && -n $output ]] || {
    echo 'Usage: bash all-tools.sh --inputs F --output NEW_DIR [--scratch DIR]' >&2; exit 2; }
inputs=$(realpath "$inputs")
mkdir -- "$output"
output=$(realpath "$output")
mkdir "$output/logs"
(cd "$inputs"; sha256sum --quiet -c "$here/reference/truth.sha256")
work=$(mktemp -d -- "$scratch/mergebench.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work/tmp"
mkdir "$TMPDIR" "$work/input"
unset LEEHOM_NOAVX2 LEEHOM_REFERENCE
a1=AGATCGGAAGAGCACACGTCTGAACTCCAG
a2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAG
mapfile -t profiles < <(tail -n +2 "$here/profiles.tsv" | cut -f1)
make_cmd() {
    local p=$1 d=$2 i=$work/input/in1.fq j=$work/input/in2.fq
    libs=${MERGER_LIB:-}
    extra_path=${MERGER_BIN:-}
    case "$p" in
        fqdup)
            cmd=("${FQDUP:-fqdup}" merge -1 "$i" -2 "$j" -o "$d")
            libs="" extra_path="" ;;
        AR3-*)
            cmd=("${AR3:-adapterremoval3}" --in-file1 "$i" --in-file2 "$j" --adapter1 "$a1"
                --adapter2 "$a2" --threads 16 --out-format fastq --log-progress never --out-prefix "$d/ar3")
            libs="" extra_path=""
            case "$p" in
                AR3-default) cmd+=(--merge) ;;
                AR3-t29) cmd+=(--merge --merge-threshold 11 --pre-trim-polyx off --post-trim-polyx off
                    --quality-trimming mott --trim-mott-rate 0.01 --merge-strategy additive) ;;
                *)
                    cmd+=(--min-length 1 --max-ns 1000000 --merge --merge-threshold 11
                        --min-overlap 11 --mismatch-rate .08 --pre-trim-polyx off --post-trim-polyx off)
                    if [[ $p == AR3-speed ]]; then cmd+=(--quality-trimming none)
                    else cmd+=(--quality-trimming mott --trim-mott-rate "${p#AR3-Mott-}"); fi ;;
            esac ;;
        AR2-*)
            cmd=(AdapterRemoval --file1 "$i" --file2 "$j" --basename "$d/ar2" --adapter1 "$a1"
                --adapter2 "$a2" --collapse --minalignmentlength 11 --mm .08 --minlength 1
                --maxns 1000000 --qualitybase 33 --qualitymax 93 --threads 1 --seed 1729)
            if [[ $p == AR2-Q20 ]]; then cmd+=(--trimqualities --minquality 20); fi ;;
        leeHom-*)
            cmd=("${LEEHOM_OLD:-leeHom}" --ancientdna -f "$a1" -s "$a2" -fq1 "$i" -fq2 "$j" -fqo "$d/leehom" -t 16)
            if [[ $p == leeHom-1.3.1 ]]; then
                cmd[0]=${LEEHOM:-leeHom}
                cmd+=(--seed 20261217 --gzlevel 0)
                libs=${LEE_LIB:-} extra_path=""
            fi ;;
        fastp*)
            libs="" extra_path=""
            cmd=(fastp --in1 "$i" --in2 "$j" --out1 "$d/r1.fq" --out2 "$d/r2.fq"
                --merged_out "$d/merged.fq" --merge --unpaired1 "$d/u1.fq" --unpaired2 "$d/u2.fq"
                --adapter_sequence "$a1" --adapter_sequence_r2 "$a2" --overlap_len_require 11
                --overlap_diff_limit 150 --overlap_diff_percent_limit 8 --disable_quality_filtering
                --disable_length_filtering --disable_trim_poly_g --dimer_max_len 0 --thread 16
                --json "$d/fastp.json" --html "$d/fastp.html")
            if [[ $p == fastp-correction ]]; then cmd+=(--correction); fi ;;
        BBMerge-*)
            cmd=(bbmerge.sh -Xmx8g "in1=$i" "in2=$j" "out=$d/merged.fq" "outu1=$d/r1.fq"
                "outu2=$d/r2.fq" strict=t minoverlap=11 minoverlap0=11 ratiominoverlapreduction=0
                maxratio=.08 mininsert=1 mininsert0=1 minlength=1 qtrim=f qtrim2=f forcetrimmod=0
                trimonfailure=f "adapter1=$a1" "adapter2=$a2" ordered=t threads=16 qin=33)
            if [[ $p == BBMerge-strict-ecct ]]; then cmd+=(ecct=t k=31 extend=0 extend2=0); fi ;;
        NGmerge)
            cmd=(NGmerge -1 "$i" -2 "$j" -o "$d/merged.fq" -f "$d/unmerged" -m 11 -p .08
                -d -e 11 -q 33 -u 40 -y -n 16) ;;
        PEAR-*)
            cmd=(pear -f "$i" -r "$j" -o "$d/pear" -v 11 -n 1 -m 999999 -t 1 -q 0 -u 1 -b 33 -j 16 -y 1G)
            if [[ $p == PEAR-strict ]]; then cmd+=(-p 0.0001); else cmd+=(-p 0.01); fi ;;
        FLASH2)
            cmd=(flash2 "$i" "$j" -d "$d" -o flash -m 11 -M 150 -x .08 -D -p 33 -t 16) ;;
        SeqPrep)
            cmd=(SeqPrep -f "$i" -r "$j" -1 "$d/r1.fq.gz" -2 "$d/r2.fq.gz" -3 "$d/discard1.fq.gz"
                -4 "$d/discard2.fq.gz" -s "$d/merged.fq.gz" -A "$a1" -B "$a2" -o 11 -m .08 -n .92
                -M .08 -N .92 -L 1) ;;
        vsearch)
            libs="" extra_path=""
            cmd=(vsearch --fastq_mergepairs "$i" --reverse "$j" --fastqout "$d/merged.fq"
                --fastqout_notmerged_fwd "$d/r1.fq" --fastqout_notmerged_rev "$d/r2.fq"
                --fastq_minovlen 11 --fastq_maxdiffpct 8 --fastq_maxdiffs 150 --fastq_minlen 1
                --fastq_minmergelen 1 --fastq_maxns 1000000 --fastq_maxee 1000000
                --fastq_qmax 93 --fastq_qmaxout 93 --fastq_allowmergestagger --threads 16) ;;
        *) exit 2 ;;
    esac
    bin=$(PATH="${extra_path:+$extra_path:}$PATH" command -v "${cmd[0]}") || { echo "Missing tool for $p"; exit 1; }
    cmd[0]=$bin
    if [[ -n $libs || -n $extra_path ]]; then
        cmd=(env "PATH=${extra_path:+$extra_path:}$PATH" "LD_LIBRARY_PATH=${libs:-${LD_LIBRARY_PATH:-}}" "${cmd[@]}")
    fi
}
cd "$work"
{ date -u; hostname; nproc; taskset -cp $$; uptime; ruby --version; } >"$output/host"
for p in "${profiles[@]}"; do
    make_cmd "$p" "$work/test"
    printf '%s\t%s\n' "$p" "$(sha256sum "$bin" | cut -d' ' -f1)" >>"$output/binaries.tsv"
done
"${FQDUP:-fqdup}" merge --check >"$output/package" 2>&1
"${FQDUP:-fqdup}" merge --version >>"$output/package" 2>&1
grep -q 'd4a7c0195e08f13e' "$output/package"
export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=$TMPDIR -XX:-UsePerfData"
head -1 "$here/reference/runs.tsv" >"$output/times.tsv"
fail=0
for lib in L1 L2 L3 L4; do
    cp "$inputs/$lib/inputs"/in{1,2}.fq "$work/input/"
    for rep in 1 2 3; do
        for ((k=0;k<${#profiles[@]};k++)); do
            p=${profiles[$(((k+7*(rep-1)+3*(${lib#L}-1)) % ${#profiles[@]}))]}
            log=$output/logs/$lib.$rep.$p
            mkdir "$work/run"
            d=$work/run/out
            if [[ $p != fqdup ]]; then mkdir "$d"; fi
            make_cmd "$p" "$d"
            printf '%q ' "${cmd[@]}" >"$log.argv"
            if ruby "$here/time.rb" "$work/run" "$lib" "$p" "$rep" "$log" "${cmd[@]}" >>"$output/times.tsv";then
                if [[ $rep == 1 ]]; then
                    mkdir -p "$output/raw/$lib"
                    cp -r "$d" "$output/raw/$lib/$p"
                fi
            else
                echo "$lib $rep $p failed" >>"$output/failures"
                fail=1
            fi
            rm -r -- "$work/run"
        done
        echo "$lib round $rep done"
    done
done
((fail == 0)) || exit 1
touch "$output/PREDICTED"
