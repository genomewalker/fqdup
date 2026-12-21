struct RegisterMask {
 array<uint64_t,9> valid{},lo{},hi{};
 RegisterMask(View seq,View qual,int length,bool reverse){
  const auto A=_mm256_set1_epi8('A'),C=_mm256_set1_epi8('C'),G=_mm256_set1_epi8('G'),T=_mm256_set1_epi8('T');
  int start=0;
  for(;start+32<=length;start+=32){
   int offset=reverse?length-start-32:start;
   auto s=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(seq.data()+offset));
   auto q=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(qual.data()+offset));
   if(reverse){s=reverse_bytes(s);q=reverse_bytes(q);}
   auto a=_mm256_cmpeq_epi8(s,A),c=_mm256_cmpeq_epi8(s,C),g=_mm256_cmpeq_epi8(s,G),t=_mm256_cmpeq_epi8(s,T);
   auto v=_mm256_and_si256(_mm256_cmpgt_epi8(q,_mm256_set1_epi8(57)),
       _mm256_or_si256(_mm256_or_si256(a,c),_mm256_or_si256(g,t)));
   auto save=[&](auto& dst,__m256i bits){
    auto word=uint32_t(_mm256_movemask_epi8(bits));dst[start/64]|=uint64_t(word)<<(start%64);
   };
   save(valid,v);save(lo,reverse?_mm256_or_si256(a,g):_mm256_or_si256(c,t));
   save(hi,reverse?_mm256_or_si256(a,c):_mm256_or_si256(g,t));
  }
  for(int j=start;j<length;++j){
   int i=reverse?length-j-1:j;auto b=View("ACGT").find(seq[i]);if(b==View::npos||qual[i]<58)continue;
   if(reverse)b=3-b;auto mask=uint64_t(1)<<(j%64);valid[j/64]|=mask;
   if(b&1)lo[j/64]|=mask;if(b&2)hi[j/64]|=mask;
  }
 }
 static uint64_t window(const array<uint64_t,9>& x,int position){
  int w=position/64,shift=position%64;return shift?(x[w]>>shift)|(x[w+1]<<(64-shift)):x[w];
 }
 bool possible(const RegisterMask& mate,int from,int span) const{
  int contradictions=0,support=0;
  for(int p=0;p<span;p+=64){
   auto v=window(valid,from+p)&mate.valid[p/64];
   auto bad=((window(lo,from+p)^mate.lo[p/64])|(window(hi,from+p)^mate.hi[p/64]))&v;
   contradictions+=__builtin_popcountll(bad);if(contradictions>2)return false;
   support+=__builtin_popcountll(v&~bad);
  }
  return support>=24&&contradictions*32<=support;
 }
};
