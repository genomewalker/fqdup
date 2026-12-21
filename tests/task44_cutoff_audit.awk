# Usage: truth.tsv parent/merged.fq fixed/merged.fq candidate/merged.fq.
BEGIN { FS=OFS="\t" }
ARGIND==1 {truth[$1]=$2;next}
FNR%4==1 {id=$1;sub(/^@/,"",id);sub(/[ \t].*/,"",id);sub(/\/[12]$/,"",id);next}
FNR%4==2 {
 if(!(id in truth)||seen[ARGIND,id]++){bad=1;next}
 t=truth[id]; state=t=="-"?"FP":length($0)!=length(t)?"wrong_len":$0==t?"exact":"base_err"
 states[ARGIND,id]=state
}
END {
 for(id in truth){
  t=truth[id];p=states[2,id];f=states[3,id];c=states[4,id]
  if(c==""&&t!="-")n["FN"]++
  else if(c!="")n[c]++
  if(c=="FP"&&f!="FP")newfp++
  if(c=="wrong_len"&&f!="wrong_len")newwl++
  if(c=="FP"&&id!="rdev_L2__p68046")unexpected_fp++
  if((p=="exact"||p=="base_err")&&c!="exact"&&c!="base_err"){
   lost++;if(id!="rdev_L3__p15516")unexpected_loss++
  }
 }
 if(newfp||newwl)bad=1
 if(step==1&&cut=="0.316"&&(unexpected_fp||unexpected_loss))bad=1
 print lib,cut,n["FN"]+0,n["exact"]+0,n["base_err"]+0,n["wrong_len"]+0,n["FP"]+0,newwl+0,newfp+0,lost+0,bad?"FAIL":"PASS"
 exit bad
}
