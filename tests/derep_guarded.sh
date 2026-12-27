#!/usr/bin/env bash
# The merged rows alone are identical across the strong and weak mate cases.
set -euo pipefail
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
export LC_ALL=C TMPDIR=$PWD
awk '
function put(name,s,w, i,r,q) {
    for(i=length(s);i;--i) {
        r=r substr("TGCA",index("ACGT",substr(s,i,1)),1)
        q=q"I"
    }
    print "@"name"/1\n"s"\n+\n"q >"r1"
    print "@"name"/2\n"r"\n+\n"w >"r2"
    if(name!="a") print "@"name"\n"s"\n+\n"q >"merged"
}
BEGIN {
    for(i=1;i<=40;i++){a=a"A";h=h"I";l=l"!"}
    put("a",a,h)
    put("b",a,h);put("c",a,h);put("d",a,h)
    put("e","C"substr(a,2),l)
    put("f","C"substr(a,2),h)
    put("g",substr(a,1,39)"T",h)
    put("h",substr(a,1,19)"G"substr(a,21),l)
}'
run() {
    "$tool" derep -i merged -o "$1.fq" --damage off --family-model guarded \
        --mate1 r1 --mate2 "$2" --cluster-format "$1.fqcl" -p "$3" >"$1.log" 2>&1 || { cat "$1.log"; exit 1; }
    test -s "$1.fqcl"
}
awk 'NR==20||NR==32{gsub(/I/,"!")}1' r1 >tmp && mv tmp r1
run serial r2 1
run parallel r2 4
cmp serial.fq parallel.fq
awk 'NR%4==1{ok=($1=="@b"||$1=="@e"||$1=="@g")} ok' merged >expected
cmp expected serial.fq
reject() {
    if "$tool" derep -i merged -o invalid.fq -p 2 --damage off --family-model guarded "$@" >invalid.log 2>&1;then exit 1;fi
    test ! -e invalid.fq
}
reject --mate1 r1
head -28 r2 >short
reject --mate1 r1 --mate2 short
sed 's/@f\/2/@m\/2/' r2 >mismatch
reject --mate1 r1 --mate2 mismatch
cat r2 r2 >extra
reject --mate1 r1 --mate2 extra
ln merged alias
reject --mate1 alias --mate2 r2
grep -q 'three distinct files' invalid.log
# Q40 in both mates is useful only at the actual difference. With
# disagreement at that site the singleton must still join the root.
awk 'NR==26{sub(/^A/,"T")}1' r2 >discordant
run disagrees discordant 3
awk 'NR%4==1' disagrees.fq | cmp - <(printf '@b\n@e\n')
# A third call, absent from both reads, violates the coordinate contract.
sed '22s/T$/G/' merged >wrong
! cmp -s wrong merged
mv merged reference
mv wrong merged
reject --mate1 r1 --mate2 discordant
grep -q 'absent from both mates' invalid.log
mv reference merged
# A three-change singleton normally recovered through the rescue pass.
awk 'BEGIN {
    for(i=1;i<=40;i++){a=a"A";t=t"T";q=q"I"}
    for(i=1;i<=4;i++) {
        x=a;y=t
        if(i==4)for(j=1;j<=21;j+=10) {
            x=substr(x,1,j-1)"C"substr(x,j+1)
            y=substr(y,1,40-j)"G"substr(y,42-j)
        }
        print "@"i"\n"x"\n+\n"q >"merged"
        print "@"i"/1\n"x"\n+\n"q >"r1"
        print "@"i"/2\n"y"\n+\n"q >"r2"
    }
}'
run rescue r2 4
awk 'NR%4==1' rescue.fq | cmp - <(printf '@1\n@4\n')
# The first and last 10 positions have only one mate. A lone substitution
# still collapses. A repeated high-quality change or two linked high-quality
# substitutions survive. Weak evidence and mixed coverage do not qualify.
for kind in repeat left right single weak mixed;do
    awk -v kind="$kind" 'BEGIN {
        for(i=1;i<=40;i++){a=a"A";t=t"T";q=q"I";w=w"!"}
        for(i=1;i<=8;i++){
            child=(i>6 && (kind=="repeat"||kind=="weak"||kind=="mixed"||i==8))
            x=a
            if(child){
                x="C"substr(a,2)
                if(kind=="left")x="CC"substr(a,3)
                if(kind=="right")x=substr(a,1,38)"GG"
            }
            y=""
            for(j=40;j>=1;j--)y=y substr("TGCA",index("ACGT",substr(x,j,1)),1)
            len=(kind=="mixed"&&i==7?40:30)
            print "@"i"\n"x"\n+\n"q >"merged"
            print "@"i"/1\n"substr(x,1,30)"\n+\n"substr(kind=="weak"?w:q,1,30) >"r1"
            print "@"i"/2\n"substr(y,1,len)"\n+\n"substr(len==40?w:q,1,len) >"r2"
        }
    }'
    run "$kind" r2 4
    case "$kind" in
        repeat) printf '@1\n@7\n' ;;
        left|right) printf '@1\n@8\n' ;;
        *) printf '@1\n' ;;
    esac >wanted
    awk 'NR%4==1' "$kind.fq" | cmp - wanted
done
# Two equally scored singleton inserts differ outside the overlap. Only unambiguous
# evidence from a shifted, different-length fragment may change the root.
for kind in forward reverse shared same_end same_length low conflict; do
    awk -v kind="$kind" '
    function rc(s, i,r) {
        for(i=length(s);i;i--) r=r substr("TGCA",index("ACGT",substr(s,i,1)),1)
        return r
    }
    function emit(i,s,n,q) {
        print "@"i"\n"s"\n+\n"substr(h,1,length(s)) >"merged"
        print "@"i"/1\n"substr(s,1,n)"\n+\n"substr(q,1,n) >"r1"
        print "@"i"/2\n"substr(rc(s),1,n)"\n+\n"substr(q,1,n) >"r2"
    }
    BEGIN {
        for(i=1;i<=50;i++){h=h"I";w=w"!"}
        x="AACATGCAGATCGGCTCAATGCCGGTAAGCTACTCCAAGT"
        y="C"substr(x,2)
        emit(1,x,30,h); emit(2,y,30,h)
        z="TC"substr(y,1,33)
        if(kind=="reverse") z=rc(z)
        if(kind=="same_end") z=substr(y,1,35)
        if(kind=="same_length") z="TC"substr(y,1,38)
        emit(3,z,length(z),kind=="low"?w:h)
        if(kind=="shared"||kind=="conflict")
            emit(4,"GCT"(kind=="shared"?"A":"G")substr(x,2,34),38,h)
    }'
    run "ties-$kind" r2 1
    run "threads-$kind" r2 4
    cmp "ties-$kind.fq" "threads-$kind.fq"
    case "$kind" in
        forward|reverse) printf '@2\n@3\n' ;;
        shared|conflict) printf '@1\n@3\n@4\n' ;;
        *) printf '@1\n@3\n' ;;
    esac >wanted
    awk 'NR%4==1' "ties-$kind.fq" | cmp - wanted
done
# The lower quality read arrives first. Its other 39 bases are Q40.
# Only the differing raw call decides, irrespective of merged qualities.
# A one-bit advantage can disappear on rounding. A corroborated incumbent
# must also survive even if the other raw read is stronger.
for kind in stronger adjacent incumbent; do
    awk -v kind="$kind" '
    function rc(s, i,r) {
        for(i=length(s);i;i--) r=r substr("TGCA",index("ACGT",substr(s,i,1)),1)
        return r
    }
    function emit(i,s,n,q) {
        print "@"i"\n"s"\n+\n"substr(h,1,length(s)) >"merged"
        print "@"i"/1\n"substr(s,1,n)"\n+\n"substr(q,1,n) >"r1"
        print "@"i"/2\n"substr(rc(s),1,n)"\n+\n"substr(h,1,n) >"r2"
    }
    BEGIN {
        for(i=1;i<=50;i++)h=h"I"
        x="AACATGCAGATCGGCTCAATGCCGGTAAGCTACTCCAAGT"
        emit(1,x,30,(kind=="adjacent"?"F":"*") h)
        emit(2,"C"substr(x,2),30,h)
        if(kind=="incumbent") emit(3,"TG"substr(x,1,33),35,h)
    }'
    run "quality-$kind" r2 2
    case "$kind" in
        stronger) printf '@2\n' ;;
        adjacent) printf '@1\n' ;;
        incumbent) printf '@1\n@3\n' ;;
    esac >wanted
    awk 'NR%4==1' "quality-$kind.fq" | cmp - wanted
    "$tool" derep -i merged -o inferred.fq --damage off --mate2 r2 --mate1 r1 \
        --cluster-format inferred.fqcl -p 2 >inferred.log 2>&1 || { cat inferred.log;exit 1; }
    cmp "quality-$kind.fq" inferred.fq
    cmp "quality-$kind.fqcl" inferred.fqcl
    rm inferred.fq inferred.fqcl
done
# Partial evidence and incompatible explicit choices must never silently
# fall back to another family model.
reject_mates() {
    if "$tool" derep -i merged -o invalid.fq --mate1 r1 "$@" >invalid.log 2>&1;then exit 1;fi
    test ! -e invalid.fq
}
reject_mates
grep -q 'distinct --mate1 and --mate2' invalid.log
reject_mates --mate2 r2 --no-error-correct
for mode in standard auto capture oriented; do
    reject_mates --mate2 r2 --family-model "$mode"
    grep -q 'only compatible with --family-model guarded' invalid.log
done
