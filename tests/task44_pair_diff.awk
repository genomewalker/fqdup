# Retain every changed ID; include channel moves as present/absent records.
BEGIN { OFS="\t" }
function ident(h) { split(h,a," ");sub(/^@/,"",a[1]);sub(/\/[12]$/,"",a[1]);return a[1] }
ARGIND==1 {
 if(FNR%4==1)id=ident($0)
 if(FNR%4==2)s[id]=$0
 if(FNR%4==0)q[id]=$0
 next
}
{
 if(FNR%4==1)id=ident($0)
 if(FNR%4==2)seq=$0
 if(FNR%4==0) {
  if(!(id in s)) print library,reference,channel,id,"candidate_only",length(seq)
  else if(s[id]!=seq||q[id]!=$0) print library,reference,channel,id,"changed","sequence=" (s[id]!=seq),"quality=" (q[id]!=$0),"old_len=" length(s[id]),"new_len=" length(seq)
  delete s[id];delete q[id]
 }
}
END { for(id in s)print library,reference,channel,id,"parent_only",length(s[id]) }
