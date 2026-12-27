#!/usr/bin/env bash
# Focused Phase 3 controls. Each fixture has one expected cluster-size multiset.
set -euo pipefail
tool=$(realpath "${1:?usage: derep_correction.sh /path/to/fqdup}")
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

# Positions are 1-based here. Only the changed bases are low quality, so
# using the parent's coordinates on a reversed child should veto the merge.
awk '
function put(name, seq, qual, n,   i) {
    for (i=1; i<=n; ++i)
        printf "@read%d\n%s\n+\n%s\n", ++id[name], seq, qual > (name ".fq")
}
function change(s,p,b) { return substr(s,1,p-1) b substr(s,p+1) }
function rev(s,   i,r) {
    for (i=length(s); i; --i) r=r substr(s,i,1)
    return r
}
function rc(s,   i,r) {
    for (i=length(s); i; --i) r=r substr("TGCA",index("ACGT",substr(s,i,1)),1)
    return r
}
function pair(name,x,q) { put(name,s,hi,31); put(name,x,q,1) }
function gap(name,x,   anchor) {
    pair(name,x,substr(lo,1,length(x)))
    # An unrelated eligible H1 edge fits the empirical model. With no
    # candidates the unfitted prior is zero and pure gaps cannot win.
    anchor=rc(s)
    put(name,anchor,hi,31)
    put(name,change(anchor,36,"A"),substr(lo,1,60),1)
}
BEGIN {
    s="CAGCAAGCTGACCCGTTCTGCAGCATGGCCATTTGCGACATACTCCGCGTGCAAGGTACT"
    for (i=1; i<=60; ++i) { hi=hi "I"; med=med "D" }
    for (i=1; i<=61; ++i) lo=lo "+"
    print s > "expected"
    split("AC AG AT CG CT GT",classes," ")
    for (i=1; i<=6; ++i) {
        k=classes[i]
        p=(i<=3 ? 25 : (i<=5 ? 29 : 35))
        if (substr(s,p,1)!=substr(k,1,1)) exit 1
        x=change(s,p,substr(k,2,1))
        q=change(hi,p,"+")
        pair(k,x,q)
        y=change(x,31,"T")
        q2=change(q,31,"+")
        pair(k "2",y,q2)
        pair(k "rc",rc(y),rev(q2))
    }
    x=change(s,25,"T")
    q=change(hi,25,"+")
    pair("rc1",rc(x),rev(q))
    pair("high",x,hi)
    pair("high2",change(x,35,"C"),q)
    pair("protected2",change(change(s,25,"G"),35,"A"),substr(lo,1,60))
    put("repeat",s,hi,10); put("repeat",x,med,5)
    put("ab",s,hi,1); put("ab",x,q,1)
    put("ba",x,q,1); put("ba",s,hi,1)
    put("two",s,hi,2); put("two",x,q,2)
    pair("swap",change(x,1,"T"),substr(lo,1,60))
    ins=substr(s,1,22) "T" substr(s,23)
    gap("ins",ins)
    gap("del",substr(s,1,22) substr(s,24))
    gap("mixed",change(ins,36,"A"))
}'
check() {
    local name=$1 expected=$2
    shift 2
    local prefix="$name-$((++case_id))"
    if ! "$tool" derep -i "$name.fq" -o "$prefix.fq" -c "$prefix.gz" -p 2 "$@" \
            >"$prefix.log" 2>&1; then
        cat "$prefix.log" >&2
        echo "derep failed for $prefix $*" >&2
        exit 1
    fi
    local sizes
    sizes=$(gzip -dc "$prefix.gz" | awk 'NR>1 {print $3}' | sort -n | paste -sd, -)
    if [[ $sizes != "$expected" ]] ||
       ! awk -v n="$(awk -F, '{print NF}' <<<"$expected")" 'END {exit NR!=4*n}' "$prefix.fq"; then
        cat "$prefix.log" >&2
        echo "$prefix $* expected [$expected], got [$sizes]" >&2
        exit 1
    fi
    if [[ $expected == 32 ]]; then
        awk 'NR==2' "$prefix.fq" | diff -u expected -
    fi
}

case_id=0
# Equal non-singleton groups have no possible parent. A configured cap
# preserves the full pre-cap bucket, including its original drop accounting.
check two 2,2 --damage off
grep -Eq "Parents indexed +: 0$" two-1.log
check two 2,2 --damage off --errcor-bucket-cap 1
grep -Eq "Parents indexed +: 2$" two-2.log
check two 2,2 --damage off --errcor-bucket-cap 1 --errcor-bucket-cap-lowcomplexity
grep -Eq "Parents indexed +: 2$" two-3.log
forward=(--damage off --no-revcomp)
for k in AC AG AT CG CT GT; do
    sizes=1,31
    if [[ $k == AT || $k == CG ]]; then sizes=32; fi
    check "$k" "$sizes" "${forward[@]}"
    check "${k}2" "$sizes" "${forward[@]}"
    check "${k}rc" "$sizes" --damage off
done
check AT 1,31 "${forward[@]}" --protect-transversions
check CG2 1,31 "${forward[@]}" --protect-transversions
check protected2 1,31 "${forward[@]}"
check rc1 32 --damage off
for name in rc1 ATrc high high2; do check "$name" 1,31 "${forward[@]}"; done
for name in ab ba; do check "$name" 1,1 "${forward[@]}" --errcor-rescue-indels; done
check swap 32 --no-revcomp --library-type ds --damage collapse --damage-dmax 0.2 --damage-lambda 1
check repeat 5,10 "${forward[@]}" --errcor-rescue-indels
check repeat 5,10 --damage off --errcor-rescue-indels
check AT 1,31 "${forward[@]}" --errcor-rescue-indels --protect-transversions
check mixed 1,31,32 "${forward[@]}" --errcor-rescue-indels
for name in ins del; do
    check "$name" 1,31,32 "${forward[@]}"
    check "$name" 32,32 "${forward[@]}" --errcor-rescue-indels
    check "$name" 32,32 "${forward[@]}" --errcor-adj-len
    check "$name" 1,31,32 "${forward[@]}" --errcor-adj-len --rescue-alpha-ins 10 --rescue-alpha-del 10
done
"$tool" derep -i AT.fq -o empty.fq --damage off --min-length 61 --cluster-format empty.fqcl -p 1
[[ ! -s empty.fq && -s empty.fqcl ]]

# B3 requires equal 12-base endpoint keys even at damage-prone positions.
# A three-base mask puts the unmasked edits at 12..14 in root coordinates.
awk 'BEGIN {
    s="AAACCCGCTGACCCCTTCTGCAGCATGGCCATTTGCGACATACTCCGCGTGCAAGGTACT"
    for (i=1;i<=length(s);i++) q=q"I"
    for (i=1;i<=32;i++) {
        printf "@b%02d\n%s\n+\n%s\n",i,(i==32?substr(s,1,12) "TTT" substr(s,16):s),q >"b3.fq"
        printf "@b%02d\n%s\n+\n%s\n",i,(i==32?"AAATTT" substr(s,7):s),q >"other.fq"
    }
}'
for prefix in b3 other; do
    "$tool" derep -i "$prefix.fq" -o "$prefix-out.fq" -p 2 --damage collapse --damage-dmax 0.065 \
        --damage-lambda 0.10 --no-revcomp --library-type ds --cluster-format "$prefix.fqcl"
done
test "$(wc -l <other-out.fq)" = 8
test "$(wc -l <b3-out.fq)" = 4
"$tool" view -i b3.fqcl --cluster 0 --json >b3.json
for pos in 12 13 14; do
    grep -Fq "\"pos\":$pos,\"ref\":\"C\",\"alt\":\"T\",\"n_reads\":1" b3.json
done

# Two supported parents compete for a low-Q singleton. Change only the
# assignment of parent sequences to earlier vs later read IDs. Ties leave
# the child alone, and a passing H1 takes precedence over H2 at equal support.
awk '
function put(name,s,q,n,    i){
 for(i=1;i<=n;i++) printf "@x%02d\n%s\n+\n%s\n",++id[name],s,q > (name ".fq")
}
function flip(s,p){return substr(s,1,p-1) substr("TGCA",index("ACGT",substr(s,p,1)),1) substr(s,p+1)}
BEGIN{
 s="CAGCAAGCTGACCCGTTCTGCAGCATGGCCATTTGCGACATACTCCGCGTGCAAGGTACT"
 for(i=1;i<=length(s);i++){ hi=hi "I";lo=lo ((i==21 || i==40 || i==31)?"+":"I") }
 a=flip(s,21);b=flip(s,40);c=flip(s,31);d=flip(a,40)
 print a > "nearest"
 # H1 at Q24 versus H2 at two Q5 sites. The latter is more likely.
 weak=flip(b,31)
 print weak > "quality"
 q=substr(hi,1,20) "9" substr(hi,22,9) "&" substr(hi,32,8) "&" substr(hi,41)
 put("weighted",a,hi,4);put("weighted",weak,hi,4);put("weighted",s,q,1)
 put("break",weak,hi,4);put("break",d,hi,4);put("break",a,hi,4);put("break",s,lo,1)
 for(i=0;i<2;i++){
   name="tie" i
   put(name,i?a:b,hi,4);put(name,i?b:a,hi,4);put(name,s,lo,1)
   name="near" i
   put(name,i?a:d,hi,4);put(name,i?d:a,hi,4);put(name,s,lo,1)
 }
 put("lower",a,hi,4);put("lower",b,hi,4);put("lower",c,hi,3);put("lower",s,lo,1)
 put("veto",b,hi,6);put("veto",a,hi,4);put("veto",s,substr(hi,1,20) "+" substr(hi,22),1)
}'
for i in 0 1; do
    check "tie$i" 1,4,4 --damage off
    check "near$i" 4,5 --damage off
    awk 'NR==FNR{if(FNR==2) a=$0; if(FNR==6) b=$0; next}
         FNR==2 {print ($3==5?a:b)}' "near$i-$case_id.fq" <(gzip -dc "near$i-$case_id.gz") | diff -u nearest -
done
check weighted 4,5 --damage off
gzip -dc "weighted-$case_id.gz" | awk 'NR==3 {print $3}' | grep -qx 5
awk 'NR==6' "weighted-$case_id.fq" | diff -u quality -
check break 4,4,5 --damage off
gzip -dc "break-$case_id.gz" | awk 'NR==4 {print $3}' | grep -qx 5
check lower 1,3,4,4 --damage off
# The stronger parent would win outright if the Q40 mismatch passed.
check veto 5,6 --damage off
gzip -dc "veto-$case_id.gz" | awk 'NR==3 {print $3}' | grep -qx 5
awk 'NR==6' "veto-$case_id.fq" | diff -u nearest -
# The less likely parent must actually pass on its own. Reverse the child
# and asymmetric qualities, then swap the parent order as a second check.
awk '
function put(name,s,q,n,    i){
 for(i=1;i<=n;i++) printf "@x%02d\n%s\n+\n%s\n",++id[name],s,q > (name ".fq")
}
function rev(s,   t,i){ for(i=length(s);i;i--) t=t substr(s,i,1); return t }
function rc(s,   t,i){ for(i=length(s);i;i--) t=t substr("TGCA",index("ACGT",substr(s,i,1)),1); return t }
NR==2{a=$0} NR==4{hi=$0} NR==18{b=$0} NR==34{s=$0} NR==36{q=$0}
END{
 for(i=0;i<2;i++){
  name="only" i;put(name,i?b:a,hi,4);put(name,s,q,1)
  name="oriented" i;put(name,i?b:a,hi,4);put(name,i?a:b,hi,4);put(name,rc(s),rev(q),1)
 }
}' weighted.fq
for i in 0 1; do
    check "only$i" 5 --damage off
    check "oriented$i" 4,5 --damage off
    awk 'NR==FNR{if(FNR==2) a=$0; if(FNR==6) b=$0; next}
         FNR==2 {print ($3==5?a:b)}' "oriented$i-$case_id.fq" <(gzip -dc "oriented$i-$case_id.gz") | diff -u quality -
done

# 12 * cap used to wrap to zero and silently discard every candidate.
check AT 32 "${forward[@]}" --errcor-bucket-cap 1073741824

# All parents share one A/T class. Triple-repeated bits put any two
# parents at least three edits apart. The children's changes are outside
# those bits, so there is exactly one H1 and one H2 edge per parent.
# Exercise both sides of the 16-ID refinement boundary and tail padding.
awk '
BEGIN {
    for (n=16;n<=17;n++) {
        for (i=0;i<n;i++) {
            s=q=""
            for (j=0;j<n+5;j++) {
                bit=int((j-2)/3)
                s=s (j>=2 && j<17 && int(i/2^bit)%2 ? "T":"A")
                q=q "+"
            }
            for (k=0;k<4;k++) printf "@d%d\n%s\n+\n%s\n",++id,s,q
            printf "@d%d\nT%s\n+\n%s\n",++id,substr(s,2),q
            printf "@d%d\nT%sT\n+\n%s\n",++id,substr(s,2,length(s)-2),q
        }
    }
}' > classes.fq
"$tool" derep -i classes.fq -o class-reps.fq -p 2 "${forward[@]}" >classes.log 2>&1
grep -q 'found 66 directed edges' classes.log
grep -q 'largest=17 refined_parents=17' classes.log
