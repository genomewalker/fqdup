#pragma once
#include <cstdint>
#include <cstdio>
struct AnchorRow{
 uint64_t k1,k2,raw1,raw2,primary;
 uint32_t length,reserved;
};
inline unsigned anchor_bucket(uint64_t a,uint64_t b){
 uint64_t h=(a*0x9e3779b97f4a7c15ull)^b;
 h^=h>>30;h*=0xbf58476d1ce4e5b9ull;h^=h>>27;return h&127;
}
