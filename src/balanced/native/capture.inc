struct TieRow {uint32_t seq,length,word;};
struct TieSite {uint32_t row,pos;uint8_t bases,phred;};
struct TieOverride {uint32_t row,pos;char observed;};
struct TieChunk {
 vector<TieRow> rows;
 vector<TieSite> sites;
 vector<uint32_t> mask;
 vector<TieOverride> overrides;
 void capture(const Record& x,const Record& y,const string& merged,size_t header,bool agreed){
  size_t seq=merged.find('\n',header)+1,end=merged.find('\n',seq);
  if(!seq||end==string::npos||end>UINT32_MAX)fail("tie record span");
  const auto n=uint32_t(end-seq),row=uint32_t(rows.size()),word=uint32_t(mask.size());
  rows.push_back({uint32_t(seq),n,word});mask.resize(word+(uint64_t(n)+31)/32,0);
  unsigned lo=n>y.seq.size()?n-y.seq.size():0,hi=min(size_t(n),x.seq.size());if(lo>=hi)return;
  auto scalar=[&](unsigned i){unsigned j=n-1-i;char l=x.seq[i],raw=y.seq[j];
   auto a=View("ACGT").find(l),b=View("TGCA").find(raw);if(a>=4||b>=4)return;
   if(a==b){if(min(x.qual[i],y.qual[j])<53)return;
    mask[word+i/32]|=uint32_t(1)<<(i%32);if(l!=merged[seq+i])overrides.push_back({row,i,l});}
   else if(x.qual[i]==y.qual[j])sites.push_back({row,i,uint8_t(a|(b<<2)),uint8_t(x.qual[i]-33)});};
  unsigned i=lo;for(;i<hi&&i%32;++i)scalar(i);
  const auto table=_mm256_broadcastsi128_si256(_mm_setr_epi8(0,'T',0,'G','A',0,0,'C',0,0,0,0,0,0,0,0));
  const auto canonical=_mm256_broadcastsi128_si256(_mm_setr_epi8(0,'A',0,'C','T',0,0,'G',0,0,0,0,0,0,0,0));
  for(;i+32<=hi;i+=32){
   const auto l=_mm256_loadu_si256((const __m256i*)(x.seq.data()+i));
   const auto lv=_mm256_loadu_si256((const __m256i*)(x.qual.data()+i));
   const auto rv=reverse_bytes(_mm256_loadu_si256((const __m256i*)(y.qual.data()+n-i-32)));
   auto eligible=_mm256_cmpgt_epi8(_mm256_min_epu8(lv,rv),_mm256_set1_epi8(52));
   if(!agreed){
    const auto r=reverse_bytes(_mm256_loadu_si256((const __m256i*)(y.seq.data()+n-i-32)));
    auto idx=_mm256_and_si256(r,_mm256_set1_epi8(15));auto rc=_mm256_shuffle_epi8(table,idx);
    auto valid=_mm256_and_si256(_mm256_cmpeq_epi8(r,_mm256_shuffle_epi8(canonical,idx)),_mm256_cmpgt_epi8(rc,_mm256_setzero_si256()));
    const auto same=_mm256_cmpeq_epi8(l,rc);eligible=_mm256_and_si256(eligible,_mm256_and_si256(valid,same));
    unsigned ties=_mm256_movemask_epi8(_mm256_andnot_si256(same,_mm256_and_si256(valid,_mm256_cmpeq_epi8(lv,rv))));
    while(ties){scalar(i+__builtin_ctz(ties));ties&=ties-1;}
   }
   unsigned yes=_mm256_movemask_epi8(eligible);mask[word+i/32]=yes;
   auto c=_mm256_loadu_si256((const __m256i*)(merged.data()+seq+i));
   unsigned dif=yes&~unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(l,c)));
   while(dif){auto k=i+__builtin_ctz(dif);overrides.push_back({row,k,x.seq[k]});dif&=dif-1;}
  }
  for(;i<hi;++i)scalar(i);
 }
};
