#pragma once
// Reversible, private, per-record seek representation. No quantization.
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <algorithm>
#include <fstream>
#include <vector>
#include <cstdlib>
#include <stdexcept>
#include <string_view>
#include <immintrin.h>

namespace backing {
using std::size_t;
using View = std::string_view;
constexpr size_t max_physical = 3 + 255 + 255;
constexpr size_t max_decoded = 5 + 255 + 2 * 255;
constexpr char alphabet[] = "ACGTN";
inline bool coded(View row) { return !row.empty() && row.front() == 0; }
inline size_t bytes(View row) {
    if (row.size() < 3) return 3;
    if(static_cast<unsigned char>(row[1])<2){
        const unsigned length=static_cast<unsigned char>(row[2]);
        if(length<6)throw std::runtime_error("invalid temporary size");
        return length;
    }
    return 3u + static_cast<unsigned char>(row[1]) + static_cast<unsigned char>(row[2]);
}
inline bool complete(View row) { return row.size() >= bytes(row); }
inline unsigned rank(char c) {
    switch (c) {
      case 'A': return 0; case 'C': return 1; case 'G': return 2;
      case 'T': return 3; case 'N': return 4; default: return 5;
    }
}
// Encode one 32-symbol group. The digit map has a separate equality
// check so an arbitrary input byte cannot be silently remapped.
inline bool pack32(const char* x, const char* y, char* dest) {
    const auto bases = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(x));
    const auto quals = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(y));
    const auto map = _mm256_setr_epi8(
        5,0,5,1,3,5,5,2,5,5,5,5,5,5,4,5,
        5,0,5,1,3,5,5,2,5,5,5,5,5,5,4,5);
    const auto inv = _mm256_setr_epi8(
        'A','C','G','T','N',0,0,0,0,0,0,0,0,0,0,0,
        'A','C','G','T','N',0,0,0,0,0,0,0,0,0,0,0);
    const auto digit = _mm256_shuffle_epi8(map,bases);
    const auto lower = _mm256_cmpeq_epi8(bases,_mm256_shuffle_epi8(inv,digit));
    const auto valid = _mm256_and_si256(lower,_mm256_cmpgt_epi8(_mm256_set1_epi8(5),digit));
    const auto q = _mm256_sub_epi8(quals,_mm256_set1_epi8(33));
    const auto legal = _mm256_cmpeq_epi8(q,_mm256_min_epu8(q,_mm256_set1_epi8(50)));
    if (_mm256_movemask_epi8(_mm256_and_si256(legal,valid)) != -1) return false;
    const auto q2 = _mm256_add_epi8(q,q);
    auto z = _mm256_add_epi8(_mm256_add_epi8(q2,q2),_mm256_add_epi8(q,digit));
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(dest),z);
    return true;
}
// The output buffer has at least raw.size() bytes. Lines have already
// been delimited by the native loader. Validation still uses original text.
inline size_t encode(char* to, View raw, size_t h, size_t n) {
    const auto literal = [&]() {
        std::memcpy(to,raw.data(),raw.size());
        return raw.size();
    };
    if (!n || n > 255 || h < 2 || h > 255 || raw.size()!=h+2*n+5 ||
        raw[0]!='@' || raw[h]!='\n' || raw[h+1+n]!='\n' ||
        raw[h+2+n]!='+' || raw[h+3+n]!='\n' || raw.back()!='\n')
        return literal();
    const char* x = raw.data()+h+1;
    const char* y = x+n+3;
    char* payload = to+3+h;
    size_t i=0;
    for (;i+32<=n;i+=32) if (!pack32(x+i,y+i,payload+i)) return literal();
    if (i<n && n>=32) {
        if (!pack32(x+n-32,y+n-32,payload+n-32)) return literal();
    } else for (;i<n;++i) {
        const auto d=rank(x[i]);
        const unsigned q=static_cast<unsigned char>(y[i])-33u;
        if (d>=5 || q>50) return literal();
        payload[i]=static_cast<char>(q*5+d);
    }
    to[0]=0;to[1]=static_cast<char>(h);to[2]=static_cast<char>(n);
    std::memcpy(to+3,raw.data(),h);
    return h+n+3;
}
// Private wire tags 0/1 select the mate's dictionary. The launcher
// supplies the same immutable prefix files to every helper. The palette
// affects size only. Every miss falls back to the original codec.
struct Dictionary {
    std::string front,back;
    unsigned char quality[4]{};
    bool usable=false;
    explicit Dictionary(unsigned mate){
        auto dir=std::getenv("FQ_PRIVATE_PREFIX");
        if(!dir||!*dir)return;
        std::ifstream in(std::string(dir)+"/prefix"+std::to_string(mate));
        if(!in)return;
        std::string h,s,plus,q;
        size_t freq[51]{};
        size_t rows=0;
        // Count complete annotations, including the leading separator.
        std::vector<std::string> tails;
        tails.reserve(2048);
        while(rows<2048&&std::getline(in,h)&&std::getline(in,s)&&std::getline(in,plus)&&std::getline(in,q)){
            if(h.empty()||h[0]!='@'||h.size()>255||s.size()!=q.size())return;
            const auto delim=h.find_first_of(" \t");
            if(delim!=std::string::npos)tails.emplace_back(h.substr(delim));
            if(!rows){front=h;back=h;}
            else {
                size_t i=0;
                while(i<front.size()&&i<h.size()&&front[i]==h[i])++i;
                front.resize(i);
                i=0;
                while(i<back.size()&&i<h.size()&&back[back.size()-1-i]==h[h.size()-1-i])++i;
                back.erase(0,back.size()-i);
            }
            for(unsigned char c:q)if(c>=33&&c<=83)++freq[c-33];
            ++rows;
        }
        if(!rows||in.bad())return;
        if(front.size()+back.size()>255)back.clear();
        // Prefer a complete annotation if it saves more sampled bytes.
        // Ties prefer the common suffix, then lexicographic order.
        // The encoder verifies the actual bytes on every match.
        std::sort(tails.begin(),tails.end());
        size_t best_bytes=rows*back.size();
        for(size_t i=0,j;i<tails.size();i=j){
            for(j=i+1;j<tails.size()&&tails[j]==tails[i];++j){}
            const size_t bytes=(j-i)*tails[i].size();
            if(bytes>best_bytes){best_bytes=bytes;back=tails[i];}
        }
        for(unsigned j=0;j<4;++j){
            int best=-1;
            for(int i=0;i<51;++i){
                bool used=false;for(unsigned t=0;t<j;++t)used|=quality[t]==i+33;
                if(!used&&(best<0||freq[i]>freq[best]))best=i;
            }
            quality[j]=static_cast<unsigned char>(best+33);
        }
        usable=true;
    }
};
inline const Dictionary& dictionary(unsigned tag){
    if(tag==0){static const Dictionary one(1);return one;}
    static const Dictionary two(2);return two;
}
inline __m256i dna_table(){
    return _mm256_broadcastsi128_si256(_mm_setr_epi8('A','C','T','G','A','C','T','G','A','C','T','G','A','C','T','G'));
}
inline bool encode32(const char*x,const char*q,char*dst,const Dictionary& d){
    const auto b=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(x));
    const auto y=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q));
    const auto bits=_mm256_and_si256(_mm256_srli_epi16(b,1),_mm256_set1_epi8(3));
    const auto ok=_mm256_cmpeq_epi8(b,_mm256_shuffle_epi8(dna_table(),bits));
    const auto a0=_mm256_cmpeq_epi8(y,_mm256_set1_epi8(d.quality[0]));
    const auto a1=_mm256_cmpeq_epi8(y,_mm256_set1_epi8(d.quality[1]));
    const auto a2=_mm256_cmpeq_epi8(y,_mm256_set1_epi8(d.quality[2]));
    const auto a3=_mm256_cmpeq_epi8(y,_mm256_set1_epi8(d.quality[3]));
    const auto hi0=_mm256_or_si256(a1,a3),hi1=_mm256_or_si256(a2,a3);
    if(_mm256_movemask_epi8(_mm256_and_si256(ok,_mm256_or_si256(a0,_mm256_or_si256(hi0,hi1))))!=-1)return false;
    const auto v=_mm256_or_si256(bits,_mm256_or_si256(_mm256_and_si256(hi0,_mm256_set1_epi8(4)),_mm256_and_si256(hi1,_mm256_set1_epi8(8))));
    const auto pairs=_mm256_maddubs_epi16(v,_mm256_set1_epi16(0x1001));
    _mm_storeu_si128(reinterpret_cast<__m128i*>(dst),_mm_packus_epi16(_mm256_castsi256_si128(pairs),_mm256_extracti128_si256(pairs,1)));
    return true;
}
inline size_t save(char* dst,View raw,size_t h,size_t n,unsigned side){
    const auto fallback=[&](){return encode(dst,raw,h,n);};
    if(n<32||n>255||h<2||h>255||raw.size()!=h+2*n+5||raw[0]!='@'||raw[h]!='\n'||
       raw[h+n+1]!='\n'||raw[h+n+2]!='+'||raw[h+n+3]!='\n'||raw.back()!='\n'||side<1||side>2)return fallback();
    const auto& d=dictionary(side-1);
    if(!d.usable)return fallback();
    auto l=std::min(h,d.front.size());
    if(raw.compare(0,l,d.front.data(),l)){
        size_t k=0;
        while(k+8<=l){
            uint64_t a,b;std::memcpy(&a,raw.data()+k,8);std::memcpy(&b,d.front.data()+k,8);
            if(a!=b){l=k+__builtin_ctzll(a^b)/8;break;}
            k+=8;
        }
        while(k<l&&raw[k]==d.front[k])++k;
        l=k;
    }
    auto r=std::min(h-l,d.back.size());
    if(raw.compare(h-r,r,d.back.data()+d.back.size()-r,r))r=0;
    const size_t middle=h-l-r,sz=6+middle+(n+1)/2;
    if(sz>255)return fallback();
    const auto*x=raw.data()+h+1;const auto*q=x+n+3;
    auto* out=dst+6+middle;
    size_t i=0,even=n&~size_t(1);
    for(;i+32<=even;i+=32)if(!encode32(x+i,q+i,out+i/2,d))return fallback();
    if(i<even&&!encode32(x+even-32,q+even-32,out+even/2-16,d))return fallback();
    if(n!=even){
        unsigned b=(static_cast<unsigned char>(x[even])>>1)&3;
        if("ACTG"[b]!=x[even])return fallback();
        unsigned j=0;while(j<4&&q[even]!=d.quality[j])++j;
        if(j==4)return fallback();
        out[even/2]=char(b+4*j);
    }
    dst[0]=0;dst[1]=char(side-1);dst[2]=char(sz);dst[3]=char(n);
    dst[4]=char(l);dst[5]=char(r);std::memcpy(dst+6,raw.data()+l,middle);
    return sz;
}
inline size_t restore(View row,char* to,size_t cap){
    const unsigned tag=static_cast<unsigned char>(row[1]),sz=static_cast<unsigned char>(row[2]);
    if(sz<6||row.size()<sz)throw std::runtime_error("short compact read");
    const unsigned n=static_cast<unsigned char>(row[3]);
    if(n<32||sz<6+(n+1)/2)throw std::runtime_error("bad compact length");
    const size_t middle=sz-6-(n+1)/2;
    const auto& d=dictionary(tag);
    const size_t l=static_cast<unsigned char>(row[4]),r=static_cast<unsigned char>(row[5]);
    const size_t h=l+middle+r,size=h+2*n+5;
    if(!d.usable||l>d.front.size()||r>d.back.size()||h<2||h>255||size>cap)throw std::runtime_error("invalid compact header");
    std::memcpy(to,d.front.data(),l);
    std::memcpy(to+l,row.data()+6,middle);
    std::memcpy(to+h-r,d.back.data()+d.back.size()-r,r);
    if(to[0]!='@')throw std::runtime_error("missing compact name");
    to[h]='\n';
    auto* x=to+h+1;auto* q=x+n+3;std::memcpy(x+n,"\n+\n",3);q[n]='\n';
    const auto* src=row.data()+6+middle;
    int codes;std::memcpy(&codes,d.quality,4);
    const auto qt=_mm256_shuffle_epi8(_mm256_set1_epi32(codes),_mm256_broadcastsi128_si256(
          _mm_setr_epi8(0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3)));
    auto load=[&](size_t i){
        const auto v=_mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i*>(src+i/2)));
        const auto lohi=_mm256_and_si256(_mm256_or_si256(v,_mm256_slli_epi16(v,4)),_mm256_set1_epi8(15));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(x+i),_mm256_shuffle_epi8(dna_table(),lohi));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(q+i),_mm256_shuffle_epi8(qt,lohi));
    };
    unsigned i=0,even=n&~1u;
    for(;i+32<=even;i+=32)load(i);
    if(i<even)load(even-32);
    if(even<n){
        unsigned z=static_cast<unsigned char>(src[even/2]);
        if(z>=16)throw std::runtime_error("bad odd nibble");
        x[even]="ACTG"[z&3];q[even]=char(d.quality[z>>2]);
    }
    return size;
}

inline void unpack32(const char* p,char* x,char* y) {
    const auto z = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));
    if (_mm256_movemask_epi8(_mm256_cmpeq_epi8(z,_mm256_set1_epi8(-1))))
        throw std::runtime_error("invalid temporary alphabet");
    // floor(205*z/1024) = floor(z/5) on [0,254]. The excess
    // over z/5 is z/5120 < 0.05, smaller than the 1/5 gap.
    const auto f=[](__m256i w) {
        return _mm256_srli_epi16(_mm256_mullo_epi16(w,_mm256_set1_epi16(205)),10);
    };
    const auto q = _mm256_or_si256(f(_mm256_and_si256(z,_mm256_set1_epi16(255))),
                       _mm256_slli_epi16(f(_mm256_srli_epi16(z,8)),8));
    const auto twice=_mm256_add_epi8(q,q);
    const auto d=_mm256_sub_epi8(_mm256_sub_epi8(z,q),_mm256_add_epi8(twice,twice));
    const auto b=_mm256_setr_epi8(
        'A','C','G','T','N',0,0,0,0,0,0,0,0,0,0,0,
        'A','C','G','T','N',0,0,0,0,0,0,0,0,0,0,0);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(x),_mm256_shuffle_epi8(b,d));
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(y),_mm256_add_epi8(q,_mm256_set1_epi8(33)));
}
inline size_t decode(View row,char* to,size_t cap) {
    if (!coded(row) || !complete(row)) throw std::runtime_error("short temporary row");
    if(static_cast<unsigned char>(row[1])<2)return restore(row,to,cap);
    const unsigned h=static_cast<unsigned char>(row[1]), n=static_cast<unsigned char>(row[2]);
    const size_t size=h+2*n+5;
    if (h<2 || !n || size>cap || row[3]!='@') throw std::runtime_error("invalid temporary lengths");
    std::memcpy(to,row.data()+3,h);
    to[h]='\n';
    auto* x=to+h+1;
    auto* y=x+n+3;
    std::memcpy(x+n,"\n+\n",3);
    y[n]='\n';
    const auto *p=row.data()+3+h;
    size_t i=0;
    for(;i+32<=n;i+=32) unpack32(p+i,x+i,y+i);
    if(i<n && n>=32) unpack32(p+n-32,x+n-32,y+n-32);
    else for (;i<n;++i) {
        const unsigned a=static_cast<unsigned char>(p[i]);
        if (a==255) throw std::runtime_error("invalid temporary letter");
        x[i]=alphabet[a%5];y[i]=char(33+a/5);
    }
    return size;
}
struct Record {
    char memory[max_decoded];
    View materialize(View row) {
        return coded(row)?View(memory,decode(row,memory,sizeof(memory))):row;
    }
};
}
