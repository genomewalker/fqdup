#pragma once
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <immintrin.h>
#include <string_view>

namespace baseword {
// Only A,C,G,T (uppercase) are exact matches for this table. Invalid indices
// map to A, or zero when bit 7 is set. Neither can equal the invalid input.
inline __m128i canonical(__m128i x) {
  const auto lut = _mm_setr_epi8('A','A','A','C','T','A','A','G',
                                 'A','A','A','A','A','A','A','A');
  const auto want = _mm_shuffle_epi8(lut, _mm_and_si128(x, _mm_set1_epi8(15)));
  return _mm_cmpeq_epi8(want,x);
}
// Big-endian sequence order, two bits per symbol as in the scalar anchor.
inline uint32_t word(__m128i x) {
  const auto code = _mm_and_si128(_mm_xor_si128(_mm_srli_epi16(x,1),_mm_srli_epi16(x,2)),_mm_set1_epi8(3));
  const auto pairs = _mm_maddubs_epi16(code,_mm_set1_epi16(0x0104));
  const auto quads = _mm_madd_epi16(pairs,_mm_set1_epi32(0x00010010));
  const auto bytes = _mm_shuffle_epi8(quads,_mm_setr_epi8(12,8,4,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1));
  return static_cast<uint32_t>(_mm_cvtsi128_si32(bytes));
}
inline bool anchor(std::string_view x, uint64_t& key) {
  if(x.size()<20) return false;
  const auto a=_mm_loadu_si128(reinterpret_cast<const __m128i*>(x.data()));
  const auto b=_mm_loadu_si128(reinterpret_cast<const __m128i*>(x.data()+4));
  if(_mm_movemask_epi8(_mm_and_si128(canonical(a),canonical(b)))!=65535) return false;
  key=(uint64_t(word(a))<<8)|(word(b)&255u);
  return true;
}
// No N anywhere in either concatenation => penalty exactly twice Hamming distance.
// Return only if the shift can still equal or exceed the incumbent score. Ties
// and offset choice are the caller's existing ordered comparisons.
inline bool ungapped(const char* x,const char* y,size_t n,size_t penalty,size_t& mismatch) {
  size_t used=0;
  auto mask=[](const char *a,const char *b) {
    auto u=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(a));
    auto v=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(b));
    return ~uint32_t(_mm256_movemask_epi8(_mm256_cmpeq_epi8(u,v)));
  };
  auto limit=penalty>>1;
  while(n>=32){
    used+=__builtin_popcount(mask(x,y));
    if(used>limit)return false;
    x+=32; y+=32; n-=32;
  }
  // The caller supplies n(initial)>=32. Overlap the last block, dropping
  // already counted bytes. No read into the alignment buffer's padding.
  if(n){
    auto drop=32-n;
    used+=__builtin_popcount(mask(x-drop,y-drop)>>drop);
    if(used>limit)return false;
  }
  mismatch=used;return true;
}
inline bool no_n(const char* a,size_t n,const char* b,size_t m){
  return !std::memchr(a,'N',n) && !std::memchr(b,'N',m);
}
}
