#pragma once
// Check starts in increasing order. The three equality tests are necessary
// for a match. Only a full byte comparison accepts a candidate.
template<bool unique=false>
inline size_t locate_bytes(View text, View word, size_t from=0) noexcept {
 const size_t n=word.size();
 if(n<4 || n>text.size() || text.size()-n<31){
  size_t hit=text.find(word,from);
  if constexpr(unique){
   if(hit!=View::npos && text.find(word,hit+1)!=View::npos)return View::npos;
  }
  return hit;
 }
 const size_t last=text.size()-n;
 if(from>last)return View::npos;
 const auto a=_mm256_set1_epi8(word.front());
 const auto b=_mm256_set1_epi8(word[n/2]);
 const auto c=_mm256_set1_epi8(word.back());
 size_t found=View::npos;
 for(;;){
  // The final vector ends at the last legal start. The shifts remove only
  // earlier starts, including any overlap with the preceding vector.
  const size_t start=std::min(from,last-31);
  const char* p=text.data()+start;
  auto eq=[&](size_t k,__m256i v){
   return _mm256_cmpeq_epi8(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(p+k)),v);
  };
  auto mask=_mm256_and_si256(eq(0,a),_mm256_and_si256(eq(n/2,b),eq(n-1,c)));
  uint32_t hits=uint32_t(_mm256_movemask_epi8(mask)) & (UINT32_MAX << (from-start));
  while(hits){
   const unsigned lane=__builtin_ctz(hits);
   hits&=hits-1;
   if(std::memcmp(p+lane,word.data(),n)!=0)continue;
   if constexpr(!unique)return start+lane;
   if(found!=View::npos)return View::npos;
   found=start+lane;
  }
  if(start==last-31)break;
  from=start+32;
 }
 return found;
}

inline size_t unique_marker12(View read,View marker) noexcept {
 return locate_bytes<true>(read,marker);
}
bool header_special(View text,bool any_control){
 size_t i=0;
 for(;i+32<=text.size();i+=32){
  auto s=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(text.data()+i));
  auto eq=[&](char c){return _mm256_cmpeq_epi8(s,_mm256_set1_epi8(c));};
  auto control=any_control?_mm256_cmpeq_epi8(_mm256_min_epu8(s,_mm256_set1_epi8(31)),s):_mm256_or_si256(eq(9),eq(13));
  if(_mm256_movemask_epi8(_mm256_or_si256(control,_mm256_or_si256(eq(34),eq(92)))))return true;
 }
 for(;i<text.size();++i){unsigned char c=text[i];if(c==34||c==92||(any_control?c<32:c==9||c==13))return true;}
 return false;
}
