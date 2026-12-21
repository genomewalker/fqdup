#pragma once
#include <cstdint>
#include <string_view>
#include <cstring>

namespace foresight {
using Text = std::string_view;
// Local files produced and consumed on the same host, before publication.
struct Revision { uint64_t row, field, kind; };
static_assert(sizeof(Revision)==24);
inline Text before(unsigned kind){return kind==3 ? "orphan" : "unmerged";}
inline Text after(unsigned kind){return kind==4 ? "merged" : (kind==1 ? "orphan" : "dropped");}
inline constexpr Text prefix="{\"r1_header\":\"", field="\"outcome\":\"";
inline Text id(Text row) {
    auto h=row.substr(prefix.size());
    auto end=h.find('"');
    h=h.substr(1,end-1);
    auto ws=h.find_first_of(" \t");
    if(ws!=Text::npos)h=h.substr(0,ws);
    if(h.size()>2 && h[h.size()-2]=='/' && (h.back()=='1'||h.back()=='2'))h.remove_suffix(2);
    return h;
}
// Only a singleton fingerprint is evidence. Collisions make us run the old
// algorithm. A revision must also name the exact byte string in the final map.
inline uint64_t tag(Text s){
    constexpr uint64_t m=0x9e3779b97f4a7c15ull;
    uint64_t h=s.size()+m;
    const auto* p=s.data(); size_t n=s.size();
    while(n>=8){uint64_t w; std::memcpy(&w,p,8);h=(h^w)*m;p+=8;n-=8;}
    uint64_t w=0;
    for(size_t i=0;i<n;++i)w|=uint64_t(uint8_t(p[i]))<<(8*i);
    h=(h^w)*m; h^=h>>29;h*=m;return h^(h>>31);
}
}
