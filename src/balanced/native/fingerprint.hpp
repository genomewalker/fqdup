#include <nmmintrin.h>
#include <cstring>
// The resolver verifies both full anchors after this screening step.
inline uint32_t first_tag(std::string_view s){
 if(s.size()<20)return 0;
 uint64_t a,b;uint32_t c;
 std::memcpy(&a,s.data(),8);std::memcpy(&b,s.data()+8,8);std::memcpy(&c,s.data()+16,4);
 return _mm_crc32_u32(_mm_crc32_u64(_mm_crc32_u64(0,a),b),c);
}
struct IndexBlock{uint64_t left,right;};
constexpr unsigned stride=32;
