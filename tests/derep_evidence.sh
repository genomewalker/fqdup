#!/usr/bin/env bash
# The report must use all copies and leave the representatives and genealogy alone.
set -euo pipefail
export LC_ALL=C
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
export TMPDIR="$tmp"
awk '
function put(name,s,q) {
    printf "@%04d\n%s\n+\n%s\n",++id[name],s,q > (name ".fq")
}
function rc(s, i,x) {
    for(i=length(s);i;--i)x=x substr("TGCA",index("ACGT",substr(s,i,1)),1)
    return x
}
function rev(s, i,x) {
    for(i=length(s);i;--i)x=x substr(s,i,1)
    return x
}
BEGIN {
    l="CTGGTATGTCATTGATTCAGACCGTGTGTACTGGGAACGGGCTAGTTTACGATCTAATCG"
    for(i=1;i<=length(l);i++)q=q "I"
    x=substr(l,1,14) "A" substr(l,16)
    y=substr(l,1,14) "C" substr(l,16)
    z=substr(l,1,14) "G" substr(l,16)
    low=substr(q,1,14) "!" substr(q,16)
    # Dropped rows must not offset output indices. The N row is retained
    # but does not contribute to any coordinate.
    for(t=0;t<=1;t++){
        file=t ? "strand" : "forward"
        put(file,"ACGT","IIII")
        put(file,substr(l,1,14) "N" substr(l,16),q)
        put(file,x,q)
        put(file,x,q)
        put(file,t?rc(y):y,t?rev(low):low)
        put(file,y,q)
        put(file,t?rc(z):z,q)
        put(file,z,q)
        put(file,x x,q q)
    }
    # The anchor is palindromic. Either orientation gives a valid edge.
    h=substr(x,1,30)
    pal=h rc(h)
    mut=substr(pal,1,14) "C" substr(pal,16)
    for(i=1;i<=2;i++){put("pal",pal,q);put("pal",mut,q)}
    put("mono",x,q)
    put("mono",x,q)
}'
opts=(--damage off --family-model capture --min-length 30 --max-length 80)
run(){
    "$tool" derep -i "$1.fq" -o "$2.out" --cluster-format "$2.fqcl" \
        -p "$3" "${opts[@]}" "${@:4}" >"$2.log" 2>&1 || { cat "$2.log"; exit 1; }
}
run strand baseline 1
for t in 1 4; do
    run strand "r$t" "$t" --capture-evidence "r$t.tsv"
    cmp baseline.out "r$t.out"
    cmp baseline.fqcl "r$t.fqcl"
done
cmp r1.tsv r4.tsv
run forward f 2 --capture-evidence f.tsv
awk -F'\t' '
NR==1 {if(NF!=18 || $1!="anchor_row")exit 1; next}
{if(NF!=18 || $1!=2 || $2!=60 || $3!=15 || $4!=3 || $5!=6 ||
   $7!=2 || $11!=2 || !$16 || ($6=="A" && $8!=2) ||
   ($10=="C" && ($12!=3 || $13!="-")) ||
   ($10=="G" && ($12!=4 || $13!="-")))exit 1
 pairs=pairs $6 $10}
END {if(NR!=4 || pairs!="ACAGCG")exit 1}' r1.tsv
cut -f1-8,10-12,14-18 r1.tsv >a
cut -f1-8,10-12,14-18 f.tsv >b
cmp a b
run mono mono 1 --capture-evidence mono.tsv
run pal pal 1 --capture-evidence pal.tsv
cmp mono.tsv pal.tsv
test "$(wc -l <mono.tsv)" -eq 1
grep -q 'excluded 2 exact groups' pal.log
run pal forwardpal 1 --no-revcomp --capture-evidence pal-forward.tsv
test "$(wc -l <pal-forward.tsv)" -eq 2
reject(){
    if "$tool" derep -i strand.fq -o pending.out --damage off "$@" >problem.log 2>&1; then
        echo "accepted invalid arguments: $*" >&2
        exit 1
    fi
    cmp old.out pending.out
    cmp orig.fq strand.fq
}
cp strand.fq orig.fq
echo previous >old.out
cp old.out pending.out
ln strand.fq hardlink
reject --capture-evidence calls.tsv
reject --family-model auto --capture-evidence calls.tsv
reject --family-model capture --capture-evidence hardlink
reject --family-model capture --capture-evidence pending.out
reject --family-model capture --capture-evidence calls.tsv --cluster-format calls.tsv
reject --family-model capture --capture-evidence calls.tsv --capture-evidence more.tsv
reject --family-model capture --capture-evidence calls.tsv.gz
reject --family-model capture --capture-evidence -
if [[ -c /dev/full ]]; then
    reject --family-model capture --capture-evidence /dev/full
fi
echo 'Capture evidence checks passed'
