BEGIN {FS=OFS="\t"}
{for(i=3;i<=12;i++)v[$1,$2,i]=$i;lib[$1]=1}
END {
 print "library","reference","covered_correct_delta","covered_wrong_delta","synthetic_delta","verdict"
 for(l in lib)for(r=1;r<=2;r++) {
  ref=r==1?"parent":"fixed-main"; ok=v[l,"fqdup",4]>=v[l,ref,4]&&v[l,"fqdup",5]-v[l,ref,5]<=1e-5*v[l,ref,4]&&v[l,"fqdup",11]<=v[l,ref,11]&&v[l,"fqdup",12]==0&&v[l,ref,12]==0&&v[l,"fqdup",3]>0&&v[l,"fqdup",3]==v[l,ref,3];
  print l,ref,v[l,"fqdup",4]-v[l,ref,4],v[l,"fqdup",5]-v[l,ref,5],v[l,"fqdup",11]-v[l,ref,11],ok?"PASS":"FAIL";if(!ok)bad=1
 }exit bad
}
