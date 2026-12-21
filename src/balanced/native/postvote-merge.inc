bool exact_postvote_merge(const Record& x,const Record& y,array<string,5>& data,const size_t (&previous)[3],size_t first){
 size_t start[2],len[2];View s[2],q[2];
 for(int m=0;m<2;++m){
  const auto& out=data[2+m];start[m]=out.find('\n',previous[m+1])+1;len[m]=out.find('\n',start[m])-start[m];
  s[m]=View(out).substr(start[m],len[m]);q[m]=View(out).substr(start[m]+len[m]+3,len[m]);
 }
 const size_t l=len[0],r=len[1],limit=min(l,r);if(limit<24||max(l,r)>512)return false;
 constexpr View dna="ACGT",rc="TGCA";
 char seed[11];
 for(size_t j=0;j<11;++j){auto b=dna.find(s[1][r-1-j]);if(b==View::npos)return false;seed[j]=rc[b];}
 View key(seed,11);size_t win=0;
 for(size_t pos=locate_bytes(s[0],key,l-limit);pos!=View::npos;pos=locate_bytes(s[0],key,pos+1)){
  size_t width=l-pos;bool ok=true;
  for(size_t j=11;j<width;++j){auto b=dna.find(s[1][r-j-1]);if(b==View::npos||s[0][pos+j]!=rc[b]){ok=false;break;}}
  if(!ok)continue;if(win)return false;win=width;
 }
 if(win<24)return false;
 auto raw_match=[&](size_t i,size_t j){auto b=dna.find(y.seq[j]);return b!=View::npos&&x.seq[i]==rc[b];};
 unsigned high=0,thirds[3]{},letters=0;
 for(size_t k=0;k<win;++k){size_t i=l-win+k,j=r-1-k;
  if(min(x.qual[i],y.qual[j])>=58&&raw_match(i,j)){++high;++thirds[3*k/win];letters|=1u<<dna.find(x.seq[i]);}}
 if(high<24||thirds[0]<5||thirds[2]<5||__builtin_popcount(letters)<3)return false;
 for(size_t w=11;w<=limit;++w)if(w!=win){unsigned hits=0,errors=0;
  for(size_t k=0;k<w;++k){size_t i=l-w+k,j=r-1-k;if(min(x.qual[i],y.qual[j])<53)continue;
   if(raw_match(i,j))++hits;else if(++errors>1)break;}
  if(errors<=1&&hits>=11&&hits>=24*errors)return false;
 }
 auto& ev=*local_evidence;size_t n=l+r-win;auto& out=data[0];auto length=to_string(n);
 out+=x.header;out+=" FQT=v1;ch=merged;m=0;olen=";out+=length;out+=";s=0;e=";out+=length;out+='\n';auto begin=out.size();
 out+=s[0];for(size_t p=r-win;p-->0;){auto b=dna.find(s[1][p]);out+=b==View::npos?'N':rc[b];}
 out+="\n+\n";out+=q[0].substr(0,l-win);for(size_t i=0;i<win;++i)out+=max(q[0][l-win+i],q[1][r-1-i]);
 for(size_t p=r-win;p-->0;)out+=q[1][p];out+='\n';
 for(size_t z=first;z<ev.deferred.size();++z){ev.deferred[z].merged_overlap=win;ev.deferred[z].offset=begin;ev.deferred[z].merged_length=n;}
 data[2].resize(previous[1]);data[3].resize(previous[2]);return true;
}
