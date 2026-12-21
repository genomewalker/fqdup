// An additional short join is a proposal only. The trimmer has the last word.
// Both byte offsets advance in input order. No read names are used as keys.
#pragma once
#include <array>
#include <cmath>
#include <cstdint>
#include <string_view>
#include <algorithm>
#include <limits>
namespace short_join {
using Text=std::string_view;
constexpr unsigned floor_native=11, arm=24, seed_length=24;
constexpr uint64_t invalid=UINT64_MAX, mask48=(1ULL<<48)-1;
constexpr unsigned max_length=512;
struct Proposal {
    uint64_t left, before, key; // beginning of R1, insertion point, centered word
    uint16_t n1,n2;
    uint8_t width;
    uint8_t reserved[3]{}; uint64_t slot=0;
};
static_assert(sizeof(Proposal)==40);
inline unsigned base(char c) noexcept {
    static constexpr auto table=[](){
        std::array<unsigned char,256> t{};
        for(auto& x:t)x=4;
        t['A']=0;t['C']=1;t['G']=2;t['T']=3;
        return t;
    }();
    return table[static_cast<unsigned char>(c)];
}
inline char invert(char c){return "TGCAN"[base(c)];}
inline uint64_t encode(Text a){
    uint64_t v=0;unsigned bad=0;
    for(char c:a){auto b=base(c);bad|=b;v=(v<<2)|b;}
    return bad>=4?invalid:v;
}
inline uint64_t rc(uint64_t a,unsigned n){
    if(n==24){
        uint64_t x=~a;
        x=((x&0x3333333333333333ULL)<<2)|((x>>2)&0x3333333333333333ULL);
        x=((x&0x0f0f0f0f0f0f0f0fULL)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0fULL);
        return __builtin_bswap64(x)>>16;
    }
    uint64_t v=0;while(n--){v=(v<<2)|((~a)&3);a>>=2;}return v;
}
inline bool periodic(Text w){
    for(size_t p=1;p<=w.size()/2;++p)if(w.substr(p)==w.substr(0,w.size()-p))return true;
    return false;
}
inline bool unique_end(Text s,size_t k){
    const auto w=s.substr(s.size()-k);
    return s.find(w)==s.size()-k && !periodic(w);
}
// B(j) is the likelihood ratio against independent uniform letters. Uncalled
// bases have factor one. The prior splits mass equally between no overlap
// and some overlap, then equally between all physically possible offsets.
struct Odds {
    double both[94][94][2];
    Odds(){
        double err[94];
        for(unsigned i=0;i<94;++i)err[i]=std::min(.75,std::pow(10.,-static_cast<double>(i)/10.));
        for(unsigned i=0;i<94;++i)for(unsigned j=0;j<94;++j){
            double x=err[i],y=err[j],p=(1-x)*(1-y)+x*y/3;
            both[i][j][0]=std::log(4*(1-p)/3);
            both[i][j][1]=std::log(4*p);
        }
    }
};
inline bool credible(Text a,Text qa,Text b,Text qb,unsigned width){
    static const Odds odds;
    const size_t n=std::min(a.size(),b.size());
    const bool direct=width==10;
    double target=0,other=double(n);
    for(size_t k=1;k<=n;++k){
        bool exact=true;
        double logbf=0;
        for(size_t j=0;j<k;++j){
            size_t i=a.size()-k+j,m=b.size()-1-j;
            char c=a[i],d=invert(b[m]);
            if(c=='N'||d=='N'){exact=false;continue;}
            if(c!=d)exact=false;
            logbf+=odds.both[qa[i]-33][qb[m]-33][c==d];
        }
        if(k>width && exact)return false;
        if(k==width){
            if(!exact)return false;
            target=std::exp(logbf);
        }else if(direct)other+=std::exp(logbf);
        else if(k>=floor_native && logbf>=std::log(999.*n))return false;
    }
    return !direct || target>=999.*other;
}
inline bool trusted(Text q){
    return std::all_of(q.begin(),q.end(),[](char c){return c>=53;});
}
inline unsigned left_extent(unsigned k){return k+(seed_length-k)/2;}
inline uint64_t seed(Text a,Text b,unsigned k){
    unsigned l=left_extent(k),r=seed_length-l;
    auto u=encode(a.substr(a.size()-l)),v=encode(b.substr(b.size()-k-r,r));
    if(u==invalid||v==invalid)return invalid;
    return (u<<(2*r))|rc(v,r);
}
// Qualities and bases are the two original raw mates. Briefer matches can
// only become decisions with a separate covering observation after correction.
inline bool direct_candidate(Text x,Text qx,Text y,Text qy,Proposal& out){
    constexpr size_t top=floor_native-1;
    if(std::min(x.size(),y.size())<arm+top||std::max(x.size(),y.size())>max_length)return false;
    char head[top];unsigned clear=0;
    while(clear<top && y[y.size()-1-clear]!='N'){
        head[clear]=invert(y[y.size()-1-clear]);++clear;
    }
    constexpr unsigned k=top;
    if(clear!=top||x.substr(x.size()-top)!=Text(head,top))return false;
    if(!unique_end(x,k)||!unique_end(y,k)||!credible(x,qx,y,qy,k))return false;
    auto center=seed(x,y,k);
    if(center==invalid || center==rc(center,seed_length))return false;
    out={0,0,center,uint16_t(x.size()),uint16_t(y.size()),uint8_t(k)};
    return true;
}
// The crossing read supplies a specific placement. Require an independent
// likelihood factor of 99 from the mates for that very width, not a sum
// over placements. 4^3 < 99 makes shorter widths impossible.
inline bool confirms(Text x,Text qx,Text y,Text qy,size_t w){
    if(w<4||w>=10||w>std::min(x.size(),y.size()))return false;
    static const Odds odds;
    double score=0.;
    for(size_t j=0;j<w;++j){
        size_t i=x.size()-w+j,k=y.size()-1-j;
        if(x[i]=='N'||x[i]!=invert(y[k]))return false;
        score+=odds.both[qx[i]-33][qy[k]-33][1];
    }
    return score>=std::log(99.);
}
inline bool span_candidate(Text x,Text y,Proposal& out){
    if(std::min(x.size(),y.size())<40||std::max(x.size(),y.size())>max_length)return false;
    // The mate overlap is only a query. No such row joins without a
    // different record spanning both flanks at one unique placement.
    char ends[10];
    for(unsigned j=0;j<10;j++)ends[j]=invert(y[y.size()-1-j]);
    for(unsigned w=3;w<10;w++){
        if(x.substr(x.size()-w)!=Text(ends,w))continue;
        auto k=encode(x.substr(x.size()-24));
        if(k==invalid||k==rc(k,24))return false;
        out={0,0,k,uint16_t(x.size()),uint16_t(y.size()),254};
        return true;
    }
    return false;
}
inline bool candidate(
Text x,Text qx,Text y,Text qy,Proposal& out){
    if(direct_candidate(x,qx,y,qy,out))return true;
    if(std::min(x.size(),y.size())<arm+floor_native||std::max(x.size(),y.size())>max_length)return false;
    size_t w=4;while(w<10&&!confirms(x,qx,y,qy,w))++w;
    if(w==10)return false;
    for(Text q:{qx,qy})for(char c:q.substr(q.size()-16))if(c<43)return false;
    const auto k=encode(x.substr(x.size()-24));
    if(k==invalid||k==rc(k,24)||encode(y.substr(y.size()-16))==invalid)return false;
    out={0,0,k,uint16_t(x.size()),uint16_t(y.size()),255};
    return true;
}
} // namespace short_join
