#include "motif.hpp"
inline __m256i reverse_bytes(__m256i input){
 const auto indices=_mm256_setr_epi8(15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0,
                                    15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0);
 return _mm256_permute2x128_si256(_mm256_shuffle_epi8(input,indices),
                                   _mm256_shuffle_epi8(input,indices),1);
}
size_t certify_span(const Record& x,const Record& y,View a2,uint32_t& sum){
 sum=0;
 constexpr View a1="AGATCGGAAGAG";
 auto n=unique_marker12(x.seq,a1);
 if(n==View::npos||n<11||unique_marker12(y.seq,a2)!=n)return View::npos;
 static const auto comp=[](){std::array<char,256> t{};t['A']='T';t['C']='G';t['G']='C';t['T']='A';return t;}();
 size_t i=0;auto sums=_mm256_setzero_si256();
 const auto ascii=_mm256_broadcastsi128_si256(_mm_setr_epi8(0,'A',0,'C','T',0,0,'G',0,0,0,0,0,0,0,0));
 const auto pairs=_mm256_broadcastsi128_si256(_mm_setr_epi8(0,'T',0,'G','A',0,0,'C',0,0,0,0,0,0,0,0));
 for(;i+32<=n;i+=32){
  auto u=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(x.seq.data()+i));
  auto v=reverse_bytes(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(y.seq.data()+n-i-32)));
  auto idx=_mm256_and_si256(v,_mm256_set1_epi8(15));
  auto canonical=_mm256_shuffle_epi8(ascii,idx),other=_mm256_shuffle_epi8(pairs,idx);
  auto valid=_mm256_and_si256(_mm256_cmpgt_epi8(other,_mm256_setzero_si256()),_mm256_cmpeq_epi8(canonical,v));
  if(_mm256_movemask_epi8(_mm256_and_si256(valid,_mm256_cmpeq_epi8(u,other)))!=-1)return View::npos;
  sums=_mm256_add_epi64(sums,_mm256_sad_epu8(u,_mm256_setzero_si256()));
 }
 alignas(32) uint64_t lanes[4];_mm256_store_si256(reinterpret_cast<__m256i*>(lanes),sums);
 sum=uint32_t(lanes[0]+lanes[1]+lanes[2]+lanes[3]);
 for(;i<n;++i){char c=comp[(unsigned char)y.seq[n-1-i]];if(!c||x.seq[i]!=c)return View::npos;sum+=static_cast<unsigned char>(x.seq[i]);}
 return n;
}
template<class Evidence> bool render(const Record& x,const Record& y,size_t n,std::string& fq,std::string& js,Evidence& ev){
 if(n==View::npos)return false;
 if(header_special(x.header,false)||header_special(y.header,false))return false;
 auto length=std::to_string(n);
 fq.append(x.header);fq+=" FQT=v1;ch=merged;m=0;olen=";fq+=length;fq+=";s=0;e=";fq+=length;fq+='\n';const auto seq=fq.size();fq.append(x.seq.data(),n);fq+="\n+\n";
 const auto seq_start=ev.sequence.size(),q_start=ev.quality.size();
 if(seq+n>UINT32_MAX)fail("tie span");ev.last_sequence=uint32_t(seq);
 const auto reduce=_mm256_setr_epi8(0,4,8,12,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
                                     0,4,8,12,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1);
 size_t offset=fq.size(),i=0;fq.resize(offset+n);
 for(;i+32<=n;i+=32){
  auto u=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(x.qual.data()+i));
  auto v=reverse_bytes(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(y.qual.data()+n-i-32)));
  if(_mm256_movemask_epi8(_mm256_cmpgt_epi8(_mm256_set1_epi8(33),_mm256_min_epi8(u,v))))break;
  const auto low=_mm256_min_epi8(u,v);
  auto ok=_mm256_cmpgt_epi8(low,_mm256_set1_epi8(62));auto raw=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(x.seq.data()+i));
   auto dna=_mm256_and_si256(_mm256_xor_si256(_mm256_srli_epi16(raw,1),_mm256_srli_epi16(raw,2)),_mm256_set1_epi8(3));
   auto pairs=_mm256_maddubs_epi16(dna,_mm256_set1_epi16(0x0401));
   auto quads=_mm256_madd_epi16(pairs,_mm256_set1_epi32(0x00100001));
   auto bytes=_mm256_shuffle_epi8(quads,reduce);
   uint64_t bits=uint32_t(_mm_cvtsi128_si32(_mm256_castsi256_si128(bytes)))|
                 (uint64_t(uint32_t(_mm_cvtsi128_si32(_mm256_extracti128_si256(bytes,1))))<<32);
   ev.sequence.push_back(bits);ev.quality.push_back(uint32_t(_mm256_movemask_epi8(ok)));
  auto value=_mm256_sub_epi8(_mm256_add_epi8(u,v),_mm256_set1_epi8(33));
  value=_mm256_min_epu8(value,_mm256_set1_epi8(93));
  _mm256_storeu_si256(reinterpret_cast<__m256i*>(fq.data()+offset+i),value);
 }
 uint64_t bits=0;uint32_t qmask=0;
 for(;i<n;++i){const auto j=n-1-i;const auto low=std::min(x.qual[i],y.qual[j]);const auto k=i%32;
 unsigned b=static_cast<unsigned char>(x.seq[i]);bits|=uint64_t(((b>>1)^(b>>2))&3)<<(2*k);qmask|=uint32_t(low>=63)<<k;
 if(n>=25&&(k==31||i+1==n)){ev.sequence.push_back(bits);ev.quality.push_back(qmask);bits=0;qmask=0;}fq[offset+i]=char(33+std::min(60,(int)x.qual[i]+(int)y.qual[n-1-i]-66));}
 if(n>=25)ev.finish_direct(x,n,seq_start,q_start);
 fq+='\n';if(!write_decisions)return true;js+="{\"r1_header\":\"";js.append(x.header);js+="\",\"r2_header\":\"";js.append(y.header);js+="\",\"outcome\":\"merged\"}\n";return true;
}
