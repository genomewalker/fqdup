#!/usr/bin/env bash
# Exact grouping, automatic family decisions, and genealogy consistency.
set -euo pipefail
tool=$(realpath "${1:?usage: derep_families.sh /path/to/fqdup}")
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
export LC_ALL=C TMPDIR=$PWD

# Independent base changes in the packed A=0 C=1 G=2 T=3 encoding.
awk '
function put(name,s,q,n, i) {
    for(i=0;i<n;++i) printf "@%03d\n%s\n+\n%s\n",++id[name],s,q > (name ".fq")
}
function flip(s,i,map) {
    return substr(s,1,i-1) substr(map,index("ACGT",substr(s,i,1)),1) substr(s,i+1)
}
function low(i) { return substr(q,1,i-1) "+" substr(q,i+1) }
function rev(s, i,x) { for(i=length(s);i;--i)x=x substr(s,i,1); return x }
function rc(s, i,x) {
    for(i=length(s);i;--i)x=x substr("TGCA",index("ACGT",substr(s,i,1)),1);return x
}
BEGIN {
    s="CTGGTATGTCATTGATTCAGACCGTGTGTACTGGGAACGGGCTAGTTTACGATCTAATCG"
    for(i=0;i<length(s);++i)q=q "I"
    x=flip(s,15,"TGCA")
    y=flip(s,36,"CATG")
    z=flip(s,50,"GTAC")
    # At Q20 the mismatch alone contributes 99 2/3. With all other
    # positions Q40 the singleton can pass at L=100, but not L=99.
    longS=s substr(s,1,100-length(s))
    longQ=q substr(q,1,100-length(q))
    for (n=99;n<=100;++n) {
        v=substr(longS,1,n); w=substr(longQ,1,n)
        put("limit" n,v,w,2)
        put("limit" n,flip(v,19,"TGCA"),substr(w,1,18) "5" substr(w,20),1)
    }
    put("two",s,q,1);put("two",x,low(15),1)
    put("swapped",x,low(15),1);put("swapped",s,q,1)
    put("certain",s,q,3);put("certain",x,q,1)
    put("transition",s,q,3);put("transition",z,low(50),1)
    put("isolated",s,q,3);put("isolated",y,low(36),1)
    put("observed",s,q,3);put("observed",x,low(15),1);put("observed",y,low(36),1)
    put("same",s,q,3);put("same",x,low(15),1);put("same",flip(s,15,"CATG"),low(15),1)
    put("allele",s,q,12);put("allele",x,low(15),2)
    put("reversed",s,q,3);put("reversed",rc(x),rev(low(15)),1)
    put("ambiguous",x,q,3);put("ambiguous",flip(s,36,"TGCA"),q,3)
    put("ambiguous",s,substr(q,1,14) "+" substr(q,16,20) "+" substr(q,37),1)
    # A two-edit explanation at Q10 is weaker than a single Q20 change.
    # The latter fails its own variant test but must still compete.
    w=flip(x,36,"TGCA")
    qw=substr(q,1,14) "+" substr(q,16,20) "+" substr(q,37,13) "5" substr(q,51)
    put("double",w,q,3);put("double",s,qw,1)
    put("rival",w,q,3);put("rival",flip(s,50,"TGCA"),q,3);put("rival",s,qw,1)
    # A flat low-quality read has no unusually noisy position.
    lowq=q; gsub(/I/,"+",lowq)
    put("flat",s,q,1);put("flat",x,lowq,1)
    # Even an implausible second neighbour disqualifies a supposed isolated pair.
    put("triangle",s,q,1);put("triangle",x,low(15),1);put("triangle",z,q,1)
    # Here log multiplicity passes H1 but not H2 for all three templates.
    # A two-site rival still wins on the actual likelihood and must veto.
    shortS="AAAAACCCCCAAAAAAAAAAAAAAAAAAAA"
    uq=substr(q,1,30)
    a=flip(shortS,6,"TGCA")
    b=flip(flip(shortS,7,"TGCA"),8,"TGCA")
    poor=substr(uq,1,5) "+##" substr(uq,9)
    put("skew",a,uq,3);put("skew",shortS,poor,1)
    put("skewrival",a,uq,3);put("skewrival",b,uq,3);put("skewrival",shortS,poor,1)
    put("short",substr(s,1,29),substr(q,1,29),1)
    put("short",substr(x,1,29),substr(low(15),1,29),1)
}'
check() {
    local case_name=$1 expected=$2
    shift 2
    "$tool" derep --input "$case_name.fq" --output out.fq --damage off --family-model "${model:-auto}" \
        --cluster-format out.fqcl -p "${workers:-2}" "$@" >log 2>&1 || { cat log; exit 1; }
    if [[ $(wc -l <out.fq) -ne $((4*expected)) ]]; then echo "$case_name failed"; cat log; exit 1; fi
}
workers=1 check limit99 2
workers=1 check limit100 1
check limit99 2
check limit100 1
check two 2
check swapped 2
check certain 2
check transition 2
check isolated 2
check observed 1
check same 2
check allele 2
check reversed 1
check reversed 2 --no-revcomp
check ambiguous 3
check short 2
check skew 1
check skewrival 3
check double 1
check rival 3
check flat 2
check triangle 3
reject() {
    if "$tool" derep -i two.fq -o bad.fq --family-model "${model:-auto}" "$@" >log 2>&1; then
        echo "accepted conflicting options $*" >&2
        exit 1
    fi
    test ! -e bad.fq
}
reject --damage collapse
reject --family-model standard
reject --no-error-correct
reject --errcor-rescue-indels
reject --extend
reject --errcor-bucket-cap 1
"$tool" derep -i observed.fq -o default.fq --damage off >log 2>&1
"$tool" derep -i observed.fq -o explicit.fq --family-model standard --damage off >log 2>&1
cmp default.fq explicit.fq
# One Q10 change needs at least nine Q40 copies for the copy model.
# Two singletons with the same alternate protect one another even if
# the other read has a private mutation closer to another template.
awk '
function put(name,s,q,n, i) {
    for(i=0;i<n;++i) printf "@%03d\n%s\n+\n%s\n",++id[name],s,q > (name ".fq")
}
function flip(s,i,map) {
    return substr(s,1,i-1) substr(map,index("ACGT",substr(s,i,1)),1) substr(s,i+1)
}
function rev(s, i,x) { for(i=length(s);i;--i)x=x substr(s,i,1); return x }
function rc(s, i,x) {
    for(i=length(s);i;--i)x=x substr("TGCA",index("ACGT",substr(s,i,1)),1);return x
}
BEGIN {
    s="CTGGTATGTCATTGATTCAGACCGTGTGTACTGGGAACGGGCTAGTTTACGATCTAATCG"
    for(i=0;i<length(s);++i)q=q "I"
    x=flip(s,15,"TGCA")
    low=substr(q,1,14) "+" substr(q,16)
    y=flip(s,36,"GTAC")
    z=flip(y,15,"TGCA")
    put("small",s,q,8);put("small",x,low,1)
    put("large",s,q,9);put("large",rc(x),rev(low),1)
    put("poor",s,q,8);put("poor",s,"!" substr(q,2),1);put("poor",x,low,1)
    put("echo",s,q,16);put("echo",x,low,1);put("echo",rc(z),q,1)
    put("other",s,q,16);put("other",x,low,1);put("other",flip(y,15,"CATG"),q,1)
    put("closer",s,q,16);put("closer",y,q,12);put("closer",x,low,1);put("closer",z,q,1)
    put("permute",z,q,1);put("permute",x,low,1);put("permute",y,q,12);put("permute",s,q,16)
}'
check small 1
check closer 3
model=capture
for workers in 1 4; do
    check small 2
    check large 1
    check large 2 --no-revcomp
    check poor 2
    check echo 3
    check other 2
    check closer 4
    check permute 4
done
reject --damage collapse
reject --prior-fqcl absent
reject --no-error-correct
reject --family-model auto
echo 'Automatic and capture family checks passed'
