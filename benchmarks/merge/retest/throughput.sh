#!/usr/bin/env bash
# Run with 16 cores and local scratch. Inputs are the first 10M DS and SS pairs.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")"/.. && pwd)
inputs=$(realpath "$1")
out=$(realpath -m "$2")
work=$(mktemp -d "${3:?scratch directory}/fqdup-throughput.XXXXXXXX")
trap 'rm -r -- "$work"' EXIT
mkdir "$out"
mkdir "$out/logs" "$work/tmp"
export TMPDIR="$work/tmp"
fq=$(command -v "${FQDUP:-fqdup}")
ar=$(command -v "${AR3:-adapterremoval3}")
a1=AGATCGGAAGAGCACACGTCTGAACTCCAG
old=$(command -v "${PARENT:?previous fqdup executable}")
{ hostname; taskset -cp $$; uptime; date -u; "$fq" merge --check; "$old" merge --check; "$ar" --version; } >"$out/host" 2>&1
sha256sum "$fq" "$ar" "$old" >"$out/tools.sha256"
head -1 "$here/reference/runs.tsv" >"$out/times.tsv"
for lib in ds ss; do
    a2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAG
    if [[ $lib == ss ]]; then a2=GGAAGAGCGTCGTGTAGGGAAAGAGTGTA; fi
    grep "  ${lib}_R" "$here/retest/real.sha256" | (cd "$inputs"; sha256sum --quiet -c -)
    for m in 1 2; do
        cp "$inputs/${lib}_R$m.fastq" "$work/$lib.$m"
        [[ $(wc -l <"$work/$lib.$m") == 40000000 ]]
        pigz -n -1 -p6 -c "$work/$lib.$m" >"$work/$lib.$m.gz"
    done
    (cd "$work"; sha256sum "$lib".*) >>"$out/inputs.sha256"
    for format in plain gzip; do
        ext=""
        if [[ $format == gzip ]]; then ext=.gz; fi
        one=$work/$lib.1$ext
        two=$work/$lib.2$ext
        cases=(fqdup AR3 parent evidence)
        for rep in 0 1 2 3; do
            for k in 0 1 2 3; do
                arm=${cases[$(((rep + k) % 4))]}
                printf '%s\t%s\t%s\n' "$lib.$format" "$arm" "$rep" >>"$out/order.tsv"
                mkdir "$work/run"
                log=$out/logs/$lib.$format.$arm.$rep
                if [[ $arm == AR3 ]]; then
                    cmd=("$ar" --in-file1 "$one" --in-file2 "$two" --adapter1 "$a1" --adapter2 "$a2"
                         --threads 16 --out-format fastq --log-progress never --out-prefix "$work/run/ar3"
                         --min-length 1 --max-ns 1000000 --merge --merge-threshold 11 --min-overlap 11
                         --mismatch-rate .08 --pre-trim-polyx off --post-trim-polyx off --quality-trimming mott --trim-mott-rate .01)
                else
                    bin=$fq
                    if [[ $arm == parent ]]; then bin=$old; fi
                    cmd=("$bin" merge -1 "$one" -2 "$two" --adapter2 "$a2" -o "$work/run/out")
                    if [[ $arm == evidence ]]; then cmd+=(--derep-evidence); fi
                fi
                printf '%q ' "${cmd[@]}" >"$log.argv"
                ruby "$here/time.rb" "$work/run" "$lib.$format" "$arm" "$rep" "$log" "${cmd[@]}" >>"$out/times.tsv"
                if [[ $arm != AR3 && $rep == 0 ]]; then
                    (cd "$work/run/out"; sha256sum *.fq) >"$log.sha256"
                    if [[ $arm != fqdup ]]; then
                        cmp "$out/logs/$lib.$format.fqdup.0.sha256" "$log.sha256"
                    fi
                    if [[ $arm == evidence ]]; then
                        wc -c <"$work/run/out/evidence.bin" >"$log.bytes"
                    fi
                fi
                rm -r -- "$work/run"
            done
        done
    done
    cmp "$out/logs/$lib.plain.fqdup.0.sha256" "$out/logs/$lib.gzip.fqdup.0.sha256"
    unlink "$work/$lib.1"; unlink "$work/$lib.2"
    unlink "$work/$lib.1.gz"; unlink "$work/$lib.2.gz"
done
uptime >>"$out/host"
