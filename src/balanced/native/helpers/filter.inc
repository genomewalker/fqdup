 // Signature is only a negative test. Exact lookup still verifies the
 // whole final sequence, including the varied focal allele.
 auto signature=[](string_view s)->uint16_t{
  uint64_t a=0,b=0;
  if(s.size()>=8){memcpy(&a,s.data(),8);memcpy(&b,s.data()+s.size()-8,8);}
  else if(!s.empty()){memcpy(&a,s.data(),s.size());}
  uint64_t h=(a*0x9e3779b97f4a7c15ull)^(b*0xbf58476d1ce4e5b9ull)^s.size();
  return uint16_t(h^(h>>23)^(h>>47));
 };
 array<uint64_t,1024> mask{};
 for(auto&entry:keys){auto tag=signature(entry.first);mask[tag>>6]|=uint64_t(1)<<(tag&63);}
