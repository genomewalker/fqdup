#!/usr/bin/env bash
# Identical clusters from replayed mates and compact evidence. Check that
# the side file cannot be silently applied to different FASTQ records.
set -euo pipefail
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -r -- "$tmp"' EXIT
cd "$tmp"
seq=AGTTCGTACCTAGGATCGTGACCTATTTGTCAGTACCAAGTGCTACTCCTAACGAGACCG
record(){
    local id=$1 bases=$2
    printf '@%s\n%s\n+\n%s\n' "$id" "$bases" "${bases//?/I}"
}
for name in a b c d; do
    case $name in
        a) fragment=${seq:0:38} ;;
        d) fragment=${seq}TATCCGTGATTCAGAGATCA ;;
        *) fragment=$seq ;;
    esac
    rc=$(printf %s "$fragment"|rev|tr ACGT TGCA)
    left=${fragment}AGATCGGAAGAGCACACGTG
    right=${rc}AGATCGGAAGAGCGTCGTGT
    record "$name/1" "${left:0:60}" >>R1
    record "$name/2" "${right:0:60}" >>R2
done
gzip -nc R1 >R1.gz
gzip -nc R2 >R2.gz
"$tool" merge -1 R1 -2 R2 -o off
test ! -e off/evidence.bin
"$tool" merge -1 R1 -2 R2 -o on --derep-evidence
"$tool" merge -1 R1.gz -2 R2.gz -o spool --scratch-dir . --debug --derep-evidence
test -s spool/outcomes.jsonl
for f in merged.fq r1.fq r2.fq orphan.fq;do
    cmp off/$f on/$f
    cmp off/$f spool/$f
done
cmp on/evidence.bin spool/evidence.bin
test "$(wc -l <on/merged.fq)" = 16
test "$(wc -c <on/evidence.bin)" = "$(awk 'NR%4==2{n+=length} END{print 16+n}' on/merged.fq)"
for p in 1 4; do
    common=(-i on/merged.fq -p "$p" --damage off)
    if [[ $p == 4 ]]; then common+=(--min-length 45); fi
    "$tool" derep "${common[@]}" --mate1 R1 --mate2 R2 -o raw$p.fq --cluster-format raw$p.fqcl
    "$tool" derep "${common[@]}" --evidence on/evidence.bin -o bin$p.fq --cluster-format bin$p.fqcl
    cmp raw$p.fq bin$p.fq
    cmp raw$p.fqcl bin$p.fqcl
done
test "$(wc -l <bin4.fq)" -lt "$(wc -l <bin1.fq)"
reject(){
    if "$tool" derep --damage off -p 2 -o reject.fq "$@" >log 2>&1; then
        echo "Unexpected acceptance of $*" >&2
        exit 1
    fi
    test ! -e reject.fq
}
sed '4s/./!/' on/merged.fq >changed
{ tail -n +5 on/merged.fq; head -4 on/merged.fq; } >reordered
for input in changed reordered;do
    reject -i "$input" --evidence on/evidence.bin
    grep -q 'does not match' log
done
head -c -1 on/evidence.bin >short
cp on/evidence.bin long
printf x >>long
cp on/evidence.bin damaged
printf '\377' | dd of=damaged bs=1 seek=10 conv=notrunc status=none
for file in short long damaged R1;do reject -i on/merged.fq --evidence "$file";done
reject -i on/merged.fq --evidence on/evidence.bin --mate1 R1 --mate2 R2
reject -i on/merged.fq --evidence on/evidence.bin --family-model standard

# Exercise the packaged helper at a tiny stripe boundary. Model b as a
# late insertion before c, so the index points into the pre-insertion file.
read -r _ _ package _ < <("$tool" merge --version)
engine="$(dirname "$tool")/fqdup-balanced-$package"
writer=(/lib64/ld-linux-x86-64.so.2 --inhibit-rpath '' --library-path "$engine/runtime" "$engine/libexec/evidence")
extent(){ head -n "$1" "$2" | wc -c; }
before=$(extent 4 on/merged.fq)
size=$(( $(extent 8 on/merged.fq) - before ))
base=$(( $(extent 9 on/merged.fq) - size ))
perl -e 'print pack("Q3",@ARGV)' "$before" 0 "$size" > inserts
index_at(){
    perl -e 'print pack("Q5",0,8,0,0,0),pack("Q5",2,64,@ARGV),pack("Q5",3,96,0,0,0)' \
        "$(extent "$1" left)" "$(extent "$1" right)" "$base" > marks
}
cp R1 left
cp R2 right
index_at 8
"${writer[@]}" left right on/merged.fq marks inserts > split.bin
cmp on/evidence.bin split.bin
# The skipped gap ends with another copy of the next anchor. A worker
# reading only its own merged rows would silently accept this assignment.
for pair in 'R1 left' 'R2 right'; do
    read -r source dest <<<"$pair"
    { head -n 12 "$source"; tail -n 8 "$source"; } > "$dest"
done
index_at 12
if "${writer[@]}" left right on/merged.fq marks inserts >repeated.bin 2>log; then
    echo 'Repeated boundary header accepted' >&2
    exit 1
fi
grep -q 'Ambiguous repeated' log
