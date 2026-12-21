#include "fingerprint.hpp"
struct SiblingQueryLog{
 mutex guard; FILE* file=nullptr;FILE* corrections=nullptr;FILE* index=nullptr;
 void write(const string& s){if(s.empty())return;lock_guard g(guard);if(fwrite(s.data(),1,s.size(),file)!=s.size())fail("query write");}
 void capture(string& out,const Record& x,const Record& y,size_t n,size_t ordinal,View sequence,size_t start){
  if(n<=x.seq.size())return;
  for(size_t p=max(x.seq.size(),n>y.seq.size()?n-y.seq.size():size_t(0));p<n;++p){
   size_t j=n-1-p;unsigned q=uint8_t(y.qual[j])-33;if(q<10||q>=20)continue;
   size_t off=j<16?16:0;
   out+=to_string(start+p);out+=char(9);out+=sequence[p];out+=char(9);out+=to_string(ordinal);out+='\t';out.append(x.id.data(),x.id.size());out+='\t';out+=to_string(p);out+='\t';out+=to_string(j);
   out+='\t';out+=to_string(q);out+='\t';out+=y.seq[j];out+='\t';out+=x.seq.substr(0,20);
   out+='\t';if(y.seq.size()>off)out+=y.seq.substr(off,16);out+='\n';
  }
 }
} siblog;
