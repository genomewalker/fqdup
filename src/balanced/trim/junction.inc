// Read-only indices during collection. Bucket contents become immutable after
// the gather_index() worker barrier. Equality is always checked on bases.
namespace junction {
using short_join::Proposal;
struct Addition {uint64_t left;S bytes;};
struct Context {
    uint64_t center=0;
    std::atomic<bool> conflict{false};
};
using JournalRows=std::vector<Proposal>;
#include "distinct.inc"
#include "crossing.inc"
struct Index {
    Crossing cross;
    JournalRows proposals;
    struct Locator {
        size_t ordinal=0,right=0;
        uint32_t bytes[2]{};
    };
    std::vector<Locator> locations;
    std::vector<unsigned char> accepted;

    uint64_t merged=0;
    std::unordered_map<uint32_t,Context> contexts;
    static constexpr uint32_t last10=(1u<<20)-1;
    Index(const fs::path& src,bool active){
        if(!active)return;
        File input(src/"fq.junction");
        require(input.size && !(input.size%sizeof(Proposal)),"truncated short-join index");
        Proposal end;
        input.get(reinterpret_cast<char*>(&end),sizeof end,input.size-sizeof end);
        require(!end.width&&!end.n1&&!end.n2&&end.key==input.size/sizeof(Proposal)-1&&
                end.left==fs::file_size(src/"r1.fq") && end.before==fs::file_size(src/"merged.fq"),
                "short-join index size");
        merged=end.before;
        proposals.resize(end.key);locations.resize(end.key);accepted.resize(end.key);
        if(end.key)input.get(reinterpret_cast<char*>(proposals.data()),input.size-sizeof end,0);
        const Proposal* prev=nullptr;
        for(auto& row:proposals){
            require((row.width==10||row.width==255||row.width==254)&&row.left<end.left&&row.before<=merged&&row.slot<=merged-row.before&&
                    row.n1>=34&&row.n2>=34&&std::max(row.n1,row.n2)<=short_join::max_length&&
                    row.key<=short_join::mask48&&(!prev||(prev->left<row.left&&prev->before<=row.before)),
                    "bad short-join index");
            prev=&row;
            if(row.width>=254){
                char anchor[24];auto z=row.key;
                for(size_t p=24;p-->0;){anchor[p]="ACGT"[z&3];z>>=2;}
                if(distinct_words(V(anchor,24)))cross.keys.push_back(std::min(row.key,short_join::rc(row.key,24)));}
            if(row.width==10){
                const unsigned key=(row.key>>14)&last10;
                auto [it,ok]=contexts.try_emplace(key);
                if(ok)it->second.center=row.key;
                else if(row.key!=it->second.center)it->second.conflict=true;
            }
        }
        cross.finish();
    }
    auto at(size_t offset)const{
        return std::lower_bound(proposals.begin(),proposals.end(),offset,[](auto& row,uint64_t pos){return row.left<pos;});
    }
    auto end()const{return proposals.end();}
    bool joined(const Proposal* p)const{return p&&accepted[size_t(p-proposals.data())];}
    // Each frame has disjoint R1 offsets. Store only the locations of
    // plausible late joins during the existing gather pass.
    void locate(size_t ordinal,size_t left,size_t right,const Raw& a,const Raw& b){
        auto it=at(left);
        size_t j=0;
        for(;it!=proposals.cend()&&it->left<left+a.bytes.size();++it){
            while(j<a.ends.size()&&left+(j?a.ends[j-1]:0)<it->left)j+=4;
            const size_t x=j?a.ends[j-1]:0,y=j?b.ends[j-1]:0;
            require(j+3<a.ends.size()&&j+3<b.ends.size()&&left+x==it->left,"invalid join position");
            const size_t m=a.ends[j+3]-x,n=b.ends[j+3]-y;
            require(m<=UINT32_MAX&&n<=UINT32_MAX,"join span overflow");
            locations[it-proposals.cbegin()]={ordinal+j/4,right+y,{uint32_t(m),uint32_t(n)}};
        }
    }
    // A ten-base suffix shared with a different adjacent seven-base context
    // is ambiguous. Identical repeated copies never add evidence by themselves.
    void check_context(V seq,unsigned side){
        if(contexts.empty()||seq.size()<17)return;
        auto code=short_join::encode(seq.substr(seq.size()-17));
        if(code==short_join::invalid)return;
        auto f=contexts.find(uint32_t(side?short_join::rc(code&last10,10):(code&last10)));
        if(f==contexts.end())return;
        auto& ctx=f->second;
        if(side?short_join::rc(code,17)!=(ctx.center&((1ull<<34)-1)):(ctx.center>>14)!=code)
            ctx.conflict.store(true,std::memory_order_relaxed);
    }
    void observe(const Raw& raw,size_t i,size_t offset,unsigned side){
        auto seq=raw.line(i+1);
        check_context(seq,side);
        cross.observe(raw,i,offset,side);
    }
    bool accept(const Proposal& q,const Record& u,const Record& v,Span x,Span y,
                const File& a,const File& b,std::vector<Addition>& added)const{
        size_t width=q.width;
        bool witnessed=false; if(width>=254){
            if(u.start||v.start||x.first||y.first||x.second!=q.n1||y.second!=q.n2||
               u.s.size()!=q.n1||v.s.size()!=q.n2)return false;
            if(q.width==254 || !cross.resolve(q,u,v,a,b,width)){
                if(!cross.flanks(q,u,v,a,b,width))return false;
                witnessed=true;
            }

        }
        const size_t len=size_t(q.n1)+q.n2-width;
        if(!witnessed&&q.width==255&&!short_join::confirms(u.s,u.q,v.s,v.q,width))return false;
        if(u.start||v.start||x.first||y.first||x.second+y.second<len||
           u.s.size()!=q.n1||v.s.size()!=q.n2)return false;
        if(numeric(u.h,field(u.h,";olen=",u.tag))!=q.n1||numeric(v.h,field(v.h,";olen=",v.tag))!=q.n2)return false;
        (void)a;(void)b;
        if(q.width==10&&contexts.at((q.key>>14)&last10).conflict.load(std::memory_order_relaxed))return false;
        // The entire candidate comes from exactly the parent's surviving
        // intervals. No clipped letter, imputation or extra quality credit.
        S seq(u.s.substr(0,x.second)),quality(u.q.substr(0,x.second));
        seq.reserve(len);quality.reserve(len);
        for(size_t p=len-y.second;p<len;++p){
            auto j=len-1-p;
            char c=short_join::invert(v.s[j]);
            if(p<x.second){
                if(c!=seq[p]||c=='N')return false;
                quality[p]=std::max(quality[p],v.q[j]);
            }else{seq+=c;quality+=v.q[j];}
        }
        require(seq.size()==len&&quality.size()==len,"non-contiguous join");
        if(q.width>=254){
            if(!distinct_words(seq))return false;
        }else{
        auto keypos=q.n1-short_join::left_extent(q.width);
        if(short_join::encode(V(seq).substr(keypos,short_join::seed_length))!=q.key)return false;
        }

        S out(u.h.substr(0,u.tag));
        out+=" FQT=v1;ch=merged;m=0;olen=";number(out,len);out+=";s=0;e=";number(out,len);
        out+='\n';out+=seq;out+="\n+\n";out+=quality;out+='\n';
        added.push_back({q.left,std::move(out)});
        return true;
    }
};

#include "fill.inc"
