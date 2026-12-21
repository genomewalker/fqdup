#!/bin/bash
set -euo pipefail
: "${SLURM_JOB_ID:?Foreground srun required}"
test "${SLURM_CPUS_PER_TASK:-0}" -ge 16
cd "$(dirname "$0")/.."
out=${1:?completed gate output}
diag="$out/final-diagnostics-$SLURM_JOB_ID"
mkdir "$diag"
git rev-parse HEAD > "$diag/commit.txt"
printf 'dataset\tlibrary\tpairs\tchanged_mates\tfire_rate\n' > "$diag/fire-rates.tsv"
printf 'dataset\tlibrary\tcutoff_checks\tchanged_mates_all_cutoffs\tn_lt_frag\tlong_insert\tdiscordant_rule\tdiscordant_truth\tverdict\n' > "$diag/placement.tsv"
status=0
for data in dev pilot; do
 gawk -v data="$data" -v root="$diag" 'BEGIN{FS=OFS="\t"} FNR==1{next}
 FILENAME~/-audit.tsv$/ {lib[$1]=1;checks[$1]++;shortclip[$1]+=$8;longclip[$1]+=$9;discordant[$1]+=$10;if($2=="0.316"){pairs[$1]=$3;fires[$1]=$5}if($NF!="PASS")bad=1;next}
 {changed[$1]++;if($5!=$6)truth[$1]++;if($2=="0.316")n[$1,$5]++}
 END{for(l in lib){ok=checks[l]==34&&!shortclip[l]&&!longclip[l]&&!discordant[l]&&!truth[l];if(!ok)bad=1;
 print data,l,checks[l],changed[l]+0,shortclip[l]+0,longclip[l]+0,discordant[l]+0,truth[l]+0,ok?"PASS":"FAIL" >> root "/placement.tsv";
 print data,l,pairs[l],fires[l]+0,pairs[l]?fires[l]/pairs[l]:0 >> root "/fire-rates.tsv"}
 print "library","n","fires" > root "/" data "-n.tsv";for(k in n){split(k,a,SUBSEP);print a[1],a[2],n[k] > root "/" data "-n.tsv"}exit bad}' "$out/$data"/L?-audit.tsv "$out/$data"/L?-changes.tsv || status=1
 gawk 'BEGIN{FS=OFS="\t";a[1]="AGATCGGAAGAGCACACGTCTGAACTCCAG";a[2]="AGATCGGAAGAGCGTCGTGTAGGGAAAGAG";print "id","silent_mate","n","frag_len","mismatches","raw_adapter_tail","raw_quality_tail"}
 ARGIND==1{if(FNR>1&&$2=="0.316"){mate[$3]=$4;n[$3]=$5;frag[$3]=$6}next}
 {id=$1;sub(/^@/,"",id);sub(/[ \t].*/,"",id);sub(/\/[12]$/,"",id);if(!(id in mate))next;
 m=mate[id];s=m==1?$2:$5;q=m==1?$3:$6;t=substr(s,n[id]+1,length(a[m]));mm=0;for(i=1;i<=length(t);i++)mm+=substr(t,i,1)!=substr(a[m],i,1);
 print id,m,n[id],frag[id],mm,t,substr(q,n[id]+1,length(t));seen[id]=1}
 END{if(length(seen)!=length(mate))exit 1}' "$out/$data/L3-changes.tsv" "$out/$data/L3-candidate/debug/native.tsv" > "$diag/$data-L3-fired-tails.tsv" || status=1
 cat "$out/$data/L3-noise.tsv" > "$diag/$data-L3-all-anchor-noise.tsv"
done
printf '%s\n' "$status" > "$diag/status.txt"
cat "$diag/placement.tsv" "$diag/fire-rates.tsv"
printf 'FOCUSED_DIAGNOSTICS status=%s out=%s\n' "$status" "$diag"
exit "$status"
