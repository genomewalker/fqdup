#!/usr/bin/env bash
# The unmerged report must never change a representative or its family.
set -euo pipefail
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
awk '
function put(file, h, s, q) {
  q=s; gsub(/./, "I", q)
  printf "@%s\n%s\n+\n%s\n",h,s,q > file
}
function rc(s, i,b) {
  b=""
  for(i=length(s);i;i--) b=b substr("TGCA",index("ACGT",substr(s,i,1)),1)
  return b
}
BEGIN {
  s="AGTCTAGGCTTCGACTCTGGGGATTCAACGTTTAGCGCGTGACTCCGTTTGAGAAAGGCAAGTTATAAGAATGCCTCGAAAGCG"
  for(i=0;i<=5;i++) {
    if(i==0||i==5) {
      t=i==0 ? substr(s,1,10) : s s
      put("mixed_one","p" i "/1",t)
      put("mixed_two","p" i "/2",rc(t))
      put("mixed_merged","p" i,t)
      continue
    }
    id="p" i
    a=substr(s,1,55)
    if(i==3) a=substr(a,1,25) "G" substr(a,27)
    put("mixed_one",id "/1",a)
    put("mixed_two",id "/2",rc(substr(s,length(s)-54)))
    if(i==1||i==4)put("mixed_merged",id " FQT=v1",s)
    put("one",id "/1",a)
    put("two",id "/2",rc(substr(s,length(s)-54)))
    if(i==1||i==4)put("merged",id " FQT=v1",s)
  }
  # Exercise raw ordinals on both sides of packed-bit boundaries and at EOF.
  for(i=1;i<=130;i++) {
    id=sprintf("r%03d",i)
    a=substr(s,1,55)
    if(i==63) gsub(/./,"N",a)
    if(i==65) a=substr(a,1,16)
    if(i==129) gsub(/./,"A",a)
    put("many1",id "/1",a)
    put("many2",id "/2",rc(substr(s,length(s)-54)))
    if(i<63||(i>65&&i<129)) put("manyM",id,s)
  }
}'
gzip -c two >two.gz
base=(derep -i merged --family-model oriented --damage off)
"$tool" "${base[@]}" -o ref --cluster-format ref.fqcl -p 1
for n in 1 2;do
  "$tool" "${base[@]}" -o out --cluster-format result.fqcl --mate1 one --mate2 two.gz --pair-links links -p "$n"
  cmp ref out
  cmp ref.fqcl result.fqcl
  printf '2\tp2\tkeep\t0\tcompatible\tpass\n3\tp3\tkeep\t0\tprivate_base_signal\tpass\n' |cmp - <(tail -n +2 links)
done
reject() {
  if "$tool" derep -i merged -o out --mate1 one --damage off "$@" 2>log;then
    echo "Unexpected acceptance of $*" >&2
    exit 1
  fi
  cmp ref out
  cmp before links
  cmp original one
}
cp links before
cp one original
sed 's/p2/p1/' two >bad
reject --family-model oriented --mate2 bad --pair-links links
reject --family-model guarded --mate2 two --pair-links links
reject --family-model oriented --pair-links links
reject --family-model oriented --mate2 two --pair-links one
reject --family-model oriented --mate2 two --pair-links out
reject --family-model oriented --mate2 two --pair-links links --min-length 100

# Filtered merged reads still consume their raw IDs but have no FQCL entry.
for n in 1 2;do
  mixed=(derep -p "$n" -i mixed_merged --family-model oriented --damage off --max-length 90)
  "$tool" "${mixed[@]}" -o plain --cluster-format plain.fqcl
  "$tool" "${mixed[@]}" -o linked --cluster-format linked.fqcl \
    --mate1 mixed_one --mate2 mixed_two --pair-links mixed.tsv
  cmp plain linked
  cmp plain.fqcl linked.fqcl
  printf '3\tp2\tkeep\t0\tcompatible\tpass\n4\tp3\tkeep\t0\tprivate_base_signal\tpass\n' |cmp - <(tail -n +2 mixed.tsv)
done

"$tool" derep -i manyM -p 2 -o many --family-model oriented --damage off \
  --mate1 many1 --mate2 many2 --pair-links many.tsv
printf '63\tr063\tkeep\t.\t.\tunseeded\n64\tr064\tkeep\t0\tcompatible\tpass\n65\tr065\tkeep\t.\t.\tunseeded\n129\tr129\tkeep\t.\t.\tunseeded\n130\tr130\tkeep\t0\tcompatible\tpass\n' |cmp - <(tail -n +2 many.tsv)

# All raw pairs have a merge. The only output is the report header.
awk 'NR<=4||NR>12' one >all1
awk 'NR<=4||NR>12' two >all2
"$tool" "${base[@]}" -p 1 -o all --mate1 all1 --mate2 all2 --pair-links all.tsv
head -n 1 links |cmp - all.tsv
