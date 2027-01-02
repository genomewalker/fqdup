#!/usr/bin/env bash
# Identical input can be a private allele or a single copied error. With
# two agreeing donors the choice of which cost to avoid changes one site.
set -euo pipefail
tool=$(realpath "$1")
replay=$(realpath "$(dirname "$0")/../scripts/restore-alleles.pl")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
record() {
    local id=$1 bases=$2
    printf '@%s sample=control\n%s\n+\n%s\n' "$id" "$bases" "${bases//?/I}"
}
donor=AGTTCGTACCTAGGATCGTGACCTATTTGTCAGTACCAAGTGCTACTCCTAACGAGACCG
variant=${donor:0:22}A${donor:23}
for id in private parent1 parent2; do
    fragment=$donor
    if [[ $id == private ]]; then fragment=$variant; fi
    rc=$(printf %s "$fragment" | rev | tr ACGT TGCA)
    record "$id" "${fragment}AGATCGGAAGAGCACACGTG" >>r1
    record "$id" "${rc}AGATCGGAAGAGCGTCGTGT" >>r2
done
"$tool" merge -1 r1 -2 r2 -o standard --copy-consensus --scratch-dir .
"$tool" merge -1 r1 -2 r2 -o observed --preserve-alleles --derep-evidence --scratch-dir .
[[ -s observed/evidence.bin ]]
for f in r1 r2 orphan; do cmp standard/$f.fq observed/$f.fq; done
[[ $(sed -n '2p' standard/merged.fq) == "$donor" ]]
[[ $(sed -n '2p' observed/merged.fq) == "$variant" ]]
sed 's/applied$/retained/' standard/alleles.tsv | cmp - observed/alleles.tsv
awk -F '\t' 'NR==2 {ok=($2=="private" && $4==23 && $5=="A" && $7=="C" && $8==20 && $9==40 && $10==40 && $11==2 && $12=="applied")} END {exit !(NR==2 && ok)}' standard/alleles.tsv
if "$tool" merge -1 r1 -2 r2 -o bad --preserve-alleles --preserve-alleles; then exit 1; fi
test ! -e bad
perl "$replay" --input-dir standard --output restored.fq
cmp restored.fq observed/merged.fq
if perl "$replay" --input-dir standard --output restored.fq; then exit 1; fi
# A repeated identifier is not a location. Use one ledger row for each
# occurrence, at its own byte address.
mkdir repeated
cat standard/merged.fq standard/merged.fq >repeated/merged.fq
cat observed/merged.fq observed/merged.fq >expected.fq
cp standard/alleles.tsv repeated/
awk -F '\t' -v bytes="$(wc -c <standard/merged.fq)" 'BEGIN{OFS=FS} NR==2{$1+=bytes;print}' \
    standard/alleles.tsv >>repeated/alleles.tsv
perl "$replay" --input-dir repeated --output recovered.fq
cmp recovered.fq expected.fq
"$tool" merge -1 r1 -2 r2 -o plain
cmp plain/merged.fq observed/merged.fq
cmp plain/alleles.tsv observed/alleles.tsv
perl "$replay" --input-dir plain --output consensus.fq --copy-consensus
cmp consensus.fq standard/merged.fq
if "$tool" merge -1 r1 -2 r2 -o clash --preserve-alleles --copy-consensus; then exit 1; fi
test ! -e clash
# Three Q25 bounds sum to <1%. Three Q24 bounds exceed the budget.
for policy in linked weak partial mismatch conflict duplicate malformed forced; do
    for mate in 1 2; do
        sed '/^@/s/$/ FQL:Z:sample_1:25/' r$mate >tag$mate
    done
    extra=()
    case $policy in
        weak) sed -i '/^@/s/25$/24/' tag1 tag2 ;;
        partial) sed -i '/^@parent1/s/ FQL:.*//' tag1 tag2 ;;
        mismatch) sed -i '/^@parent2/s/25$/26/' tag2 ;;
        conflict) sed -i '/^@parent1/s/sample_1/sample_2/' tag1 tag2 ;;
        duplicate) sed -i '/^@private/s/$/ FQL:Z:sample_1:25/' tag2 ;;
        malformed) sed -i '/^@private/s/25$/61/' tag1 tag2 ;;
        forced) extra+=(--preserve-alleles) ;;
    esac
    "$tool" merge -1 tag1 -2 tag2 -o "$policy" "${extra[@]}"
    if [[ $policy == linked ]]; then
        grep -q 'applied$' "$policy"/alleles.tsv
        [[ $(sed -n '2p' "$policy"/merged.fq) == "$donor" ]]
    else
        grep -q 'retained$' "$policy"/alleles.tsv
        [[ $(sed -n '2p' "$policy"/merged.fq) == "$variant" ]]
    fi
done
# A mixed ledger can be replayed in both directions. Repeated IDs are legal.
cat observed/merged.fq standard/merged.fq >repeated/merged.fq
sed -i '2s/applied$/retained/' repeated/alleles.tsv
perl "$replay" --input-dir repeated --output retain.fq
cmp retain.fq expected.fq
perl "$replay" --input-dir repeated --output take.fq --copy-consensus
cat standard/merged.fq standard/merged.fq | cmp - take.fq
sed -i 's/private/foreign/g' standard/alleles.tsv
if perl "$replay" --input-dir standard --output mismatch.fq; then exit 1; fi
test ! -e mismatch.fq
# A third identical donor used to rewrite a concordant base to C at Q60
# during placement. Even --preserve-alleles could not recover it.
for mate in 1 2; do
    { cat r$mate; sed -n '9,12p' r$mate | sed '1s/parent2/parent3/'; } > copies$mate
    sed '/^@/s/$/ FQL:Z:sample_1:40/' copies$mate > linked$mate
done
"$tool" merge -1 copies1 -2 copies2 -o cloned
"$tool" merge -1 copies1 -2 copies2 -o strict --preserve-alleles
"$tool" merge -1 linked1 -2 linked2 -o trusted
cmp strict/merged.fq cloned/merged.fq
[[ $(sed -n '2p' cloned/merged.fq) == "$variant" ]]
awk 'NR==2 {ok=($2=="private" && $11==3 && $12=="retained")} END{exit !(NR==2 && ok)}' cloned/alleles.tsv
[[ $(sed -n '2p' trusted/merged.fq) == "$donor" ]]
awk 'NR==4 {ok=substr($0,23,1)=="5"} END{exit !ok}' trusted/merged.fq

# A private A and two C donors contribute three rows and five ordered
# equal-key pairs including self-pairs. With 34 triplets as background
# the global test becomes (r+105)^2 > 100*(r+311) for r singleton rows.
# The first passing r is 97. At depth two, 33 triplets give only 99
# eligible rows. Exactly 100 rows (25 quartets) must also fail.
awk 'BEGIN{
    srand(314159)
    for (i=1;i<=400;++i) {
        s=t=q=""
        for (j=1;j<=60;++j) {
            k=1+int(rand()*4)
            s=s substr("ACGT",k,1)
            t=substr("TGCA",k,1) t
            q=q "I"
        }
        print "@bg" i "\n" s "AGATCGGAAGAGCACACGTG\n+\n" q "IIIIIIIIIIIIIIIIIIII" > "bg1"
        print "@bg" i "\n" t "AGATCGGAAGAGCGTCGTGT\n+\n" q "IIIIIIIIIIIIIIIIIIII" > "bg2"
    }
}'
for test in dense other_length dilute depth99 depth100 repeated one both reverse partial transition tie nested; do
    for mate in 1 2; do
        awk -v mode="$test" -v m="$mate" '
            NR==2 && mode=="transition" {
                j=(m==1 ? 23 : 38)
                $0=substr($0,1,j-1) (m==1 ? "T" : "A") substr($0,j+1)
            }
            NR==9 && m==1 && mode=="partial" {$0=$0 " FQL:Z:x:40"}
            NR==12 && mode!="repeated" && m==1 {
                $0=(mode=="one" ? "H" substr($0,2) : "HH" substr($0,3))
            }
            {print}
        ' r$mate > focal
        n=97
        groups=34
        copies=3
        case "$test" in
            dense|other_length) n=96;;
            dilute) n=99; groups=0;;
            depth99) n=99; groups=33;;
            depth100) n=130; groups=25; copies=4;;
            tie|nested)
                n=350
                if [[ $test == nested ]]; then groups=26; copies=4; fi
                # A second transversion in a different fragment. A tie
                # must remain intact. Three donors need capacity in both
                # the depth-three tail and the depth-two tail.
                awk -v mode="$test" '
                    NR%4==1 {sub(/^@/,"@second-")}
                    NR%4==2 {
                        for(j=1;j<=60;++j) {
                            z=index("ACGT",substr($0,j,1))
                            $0=substr($0,1,j-1) substr("TGCA",z,1) substr($0,j+1)
                        }
                    }
                    {print}
                ' focal >second
                cat second >>focal
                if [[ $test == nested ]]; then
                    tail -4 second | sed '1s/parent2/parent3/' >>focal
                fi;;
        esac
        awk -v n="$n" -v g="$groups" -v c="$copies" '
            NR%4==1 {i++; if(i>n+g)exit; h=$0}
            NR%4==2 {s=$0}
            NR%4==0 {for(j=1;j<=(i<=n ? 1 : c);j++)print h "-" j "\n" s "\n+\n" $0}
        ' bg$mate > background
        if [[ $test == reverse ]]; then
            { cat background; tail -4 focal; sed -n '5,8p' focal; head -4 focal; } > input$mate
        else
            cat focal background > input$mate
            if [[ $test == other_length ]]; then
                # Six distinct 59-base inserts must not tip the 60-base vote.
                awk -v m="$mate" '
                    NR>24 {exit}
                    NR%4==1 {sub(/^@bg/,"@short")}
                    NR%4==2 {
                        if(m==1) $0=substr($0,2) "A"
                        else $0=substr($0,1,59) substr($0,61) "A"
                    }
                    {print}
                ' bg$mate >>input$mate
            fi
        fi
    done
    "$tool" merge -1 input1 -2 input2 -o "test-$test"
    if [[ $test == tie || $test == nested ]]; then
        awk -v nested="$test" '
            NR==2 {a=($2=="private" && $11==2 && $12==(nested=="nested" ? "applied" : "retained"))}
            NR==3 {b=($2=="second-private" && $11==(nested=="nested" ? 3 : 2) && $12=="retained")}
            END{exit !(NR==3 && a && b)}
        ' "test-$test/alleles.tsv"
        continue
    fi
    expect=retained
    if [[ $test == both || $test == reverse ]]; then expect=applied; fi
    awk -v expected="$expect" '
        NR==2 {ok=($2=="private" && $11==2 && $12==expected)}
        END {exit !(NR==2 && ok)}
    ' "test-$test/alleles.tsv"
    if [[ $expect == applied ]]; then
        awk -v s="$donor" '/^@private /{getline;ok=($0==s);getline;getline;ok=(ok && substr($0,23,1)=="5")} END{exit !ok}' "test-$test/merged.fq"
    fi
done
