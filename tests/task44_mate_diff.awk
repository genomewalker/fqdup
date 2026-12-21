BEGIN{FS=" ";OFS="\t"}
function ident(h){sub(/^@/,"",h);sub(/\/[12]$/,"",h);return h}
FILENAME==ARGV[1]{if(FNR%4==1)id=ident($1);if(FNR%4==2)s[id]=$0;if(FNR%4==0)q[id]=$0;next}
{if(FNR%4==1)id=ident($1);if(FNR%4==2)seq=$0;if(FNR%4==0){seen[id]=1;if(!(id in s))onlyB++;else{ds+=s[id]!=seq;dq+=q[id]!=$0;dl+=length(s[id])!=length(seq);same+=s[id]==seq&&q[id]==$0}}}
END{for(id in s)if(!(id in seen))onlyA++;print data,arm,ch,same+0,ds+0,dq+0,dl+0,onlyA+0,onlyB+0}
