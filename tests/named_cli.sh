#!/usr/bin/env bash
# Exercise the public parser before any command can open an input or output.
set -euo pipefail
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
reject() {
    local expected=$1
    shift
    if "$tool" "$@" >out 2>err; then
        echo "Unexpected success for $*" >&2
        exit 1
    fi
    grep -Fq -- "$expected" err || { cat err >&2; exit 1; }
    test ! -s out && test ! -e results
}
reject "unknown subcommand 'consensus'" consensus -o results
reject "Unexpected argument" sort --fast -o results
reject "Unexpected argument: --b1-kappa-min" derep --b1-kappa-min 0 -o results
reject "Unexpected argument: --b1-cs-min-total" derep --b1-cs-min-total 2 -o results
reject "Unexpected argument: --no-b1-damage-adjust" derep --no-b1-damage-adjust -o results
reject "Unexpected argument: --split-model" derep --split-model empirical -o results
"$tool" --help-advanced >help 2>&1
if grep -Eq '^ +consensus ' help; then exit 1; fi
"$tool" sort --help-advanced >help
grep -q -- '--natural' help
if grep -q -- '--fast' help; then exit 1; fi
"$tool" split --help-advanced >help
if grep -q -- '--split-model' help; then exit 1; fi
reject "unknown option '--split-model'" split --split-model empirical
reject '-1 R1' merge left right -o results
reject '-1 R1' merge -1 left right -o results
reject '-1 R1' merge -- left right
if "$tool" merge --version 2>/dev/null | grep -q 'balanced-ends'; then
    reject 'Missing value' merge -1 -2 right -o results
    reject 'output directory was given twice' merge -1 left -2 right -o results --output other
    reject 'Unknown option' merge --cutoff 0.3
    reject 'Unknown option' merge --r8qkeep
    reject 'Unknown option' merge --legacy-merge
    advanced_hint='Mott threshold'
else
    reject 'missing value' merge -1 -2 right -o results
    reject 'output specified twice' merge -1 left -2 right -o results --output other
    advanced_hint='--cutoff'
fi
reject '-i FILE' view sample.fqcl
reject 'Repeated option' view -i first --input second
reject '-i FILE' ds-rank sample.fastq -p 2
reject '-i FILE' ds-event sample.fastq --auto
reject '-i FILE' ds-event -i sample.fastq .2 .3 2 .5
reject 'Cannot combine' ds-event --auto -i sample.fastq --gc .5
reject 'Specify --auto' ds-event -i sample.fastq --gc .5
reject 'Repeated option' ds-event -i first --input second --auto
reject 'Missing value' ds-rank -i -p 1
for cmd in sort derep; do
    reject 'Unexpected argument' "$cmd" stray
done
"$tool" merge --help >basic
"$tool" merge --help-advanced >advanced
grep -Fq -- '-1, --read1' basic
grep -Fq -- "$advanced_hint" advanced
printf '@read\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' > reads.fq
"$tool" ds-event --gc .5 --input reads.fq --dmax .3 --fraction .2 --decay-length 2 >manual
grep -Eq '^1[[:space:]]+[0-9]' manual
"$tool" ds-event --auto -i reads.fq >auto
grep -Eq '^1[[:space:]]+NA$' auto
echo "Named CLI checks passed"
