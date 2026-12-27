#!/usr/bin/env bash
# Cross-length protection, unique rescue and competing anchors.
set -euo pipefail
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
export LC_ALL=C TMPDIR=$PWD
awk '
function put(s,n, i,q) {
    for(i=1;i<=length(s);i++)q=q"I"
    while(n-->0)printf "@%05d\n%s\n+\n%s\n", ++id,s,q
}
function rc(s, i,x) {
    for(i=length(s);i;--i)x=x substr("TGCA",index("ACGT",substr(s,i,1)),1)
    return x
}
BEGIN {
    a="CTGGTATGTCATTGATTCAGACCGTGTGTACTGGGAACGG"
    b=substr(a,1,18)"C"substr(a,20)
    if(a==b)exit 1
    put(b,2);put(a,3);put(rc(a),1)
    put(a"A",2);put(b"A",2)
    put(rc(a"CT"),2);put(rc(b"CT"),2)
}' >all.fq
run() {
    "$tool" derep -i "$1" -o "out-$2.fq" -p "$3" --damage off --family-model oriented \
        --cluster-format "$2.fqcl" >"$2.log" 2>&1 || { cat "$2.log"; exit 1; }
    awk 'NR%4==1' "out-$2.fq" >"$2.names"
}
head -24 all.fq >focal.fq
run focal.fq focal 1
# Two repeated local alleles alone do not establish another fragment length.
printf '@00003\n@00006\n' | cmp - focal.names
head -40 all.fq >one.fq
run one.fq one 1
# Repeated local variants and one independent repeated length per variant.
printf '@00001\n@00003\n@00006\n@00007\n@00009\n' | cmp - one.names
run all.fq both 1
run all.fq parallel 4
cmp out-both.fq out-parallel.fq
printf '@00001\n@00003\n@00006\n@00007\n@00009\n@00011\n@00013\n' | cmp - both.names
# A connected component can span more than 255 substitutions. The FQCL
# must encode every representative-to-child edit without truncation.
awk 'BEGIN{
    for(i=0;i<257;++i){s=s"A";q=q"I"}
    for(i=0;i<=257;++i){printf "@%05d\n%s\n+\n%s\n",i,s,q;sub(/A/,"C",s)}
}' >chain.fq
run chain.fq chain 2
printf '@00000\n' | cmp - chain.names
# A singleton three substitutions away, one in each of the first three
# pieces, is recoverable. A competing anchor at distance two vetoes it.
awk '
function put(s,n, i,q) {
    for(i=1;i<=length(s);i++)q=q"I"
    while(n-->0)printf "@%05d\n%s\n+\n%s\n", ++id,s,q
}
BEGIN {
    a="AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
    x="CAAAAAAAAACAAAAAAAAACAAAAAAAAAAAAAAAAAAA"
    b="CAAAAAAAAACAAAAAAAAACAAAAAAAAACAAAAAAAAC"
    put(a,3);put(x,1);put(b,2)
}' >near.fq
head -16 near.fq >unique.fq
run unique.fq unique 1
printf '@00001\n' | cmp - unique.names
run near.fq conflict 4
printf '@00001\n@00004\n@00005\n' | cmp - conflict.names
# A singleton at distance four stays separate.
awk 'NR==14{sub(/^C/,"CC");$0=substr($0,1,40)}1' unique.fq >far.fq
run far.fq far 1
printf '@00001\n@00004\n' | cmp - far.names
# A singleton cannot attach to a protected component.
awk 'NR==2{s=$0; sub(/^CT/,"AA",s)} NR==4{q=$0} 1
     END{print "@00011"; print s; print "+"; print q}' one.fq >protected.fq
run protected.fq protected 2
{ cat one.names; echo '@00011'; } | cmp - protected.names
# The rescued read must never become an anchor for another singleton.
awk 'NR==14{x=$0;sub(/^CAAA/,"CCCC",x)} NR==16{q=$0} 1
     END{print "@00005"; print x; print "+"; print q}' unique.fq >nochain.fq
run nochain.fq nochain 4
printf '@00001\n@00005\n' | cmp - nochain.names
