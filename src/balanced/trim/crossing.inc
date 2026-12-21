// Candidate carries a 24-base original R1 suffix, never a presumed length.
// Query keys are immutable after construction. A shard holds only true hits.
struct Hit { uint64_t address; uint32_t bytes; uint16_t pos; uint8_t side; bool reverse; };
struct Matches {
    std::mutex lock;
    struct Chain { std::vector<Hit> edges; bool overflow=false; };
    std::unordered_map<uint64_t,Chain> map;
};
struct Crossing {
    std::vector<uint64_t> keys;
    short_join::OffsetIndex lookup;
    std::array<Matches,64> buckets;
    void finish(){
        std::sort(keys.begin(),keys.end());
        keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
        lookup.reset(keys.size());
        for(uint64_t k:keys)lookup.insert(k);
    }
    void observe(const Raw& raw,size_t i,size_t offset,unsigned side){
        V s=raw.line(i+1),q=raw.line(i+3);
        if(s.size()!=q.size()||s.size()<40||s.size()>512||keys.empty())return;
        auto at=i?raw.ends[i-1]:0;
        lookup.visit(s,q,[&](uint64_t k,size_t p,bool rev){
            if(p<16&&s.size()-p<40)return;
            if(!std::binary_search(keys.begin(),keys.end(),k))return;
            if(!short_join::trusted(q.substr(p,24)))return;
            auto size=raw.ends[i+3]-at;
            auto& box=buckets[k%64];
            std::lock_guard<std::mutex> g(box.lock);
            auto& z=box.map[k];
            if(z.edges.size()>=8||size>UINT32_MAX){z.overflow=true;return;}
            z.edges.push_back({offset+at,uint32_t(size),uint16_t(p),uint8_t(side),rev});
        });
    }
    // Search only the bounded hits already captured by the gather pass.
    // Both arms are compared in full. An overflow, a disagreement between
    // placements or a plausible ordinary overlap makes the rule abstain.
    bool flanks(const Proposal& q,const Record& u,const Record& v,
                const File& a,const File& b,size_t& width)const{
        using namespace short_join;
        uint64_t k=std::min(q.key,rc(q.key,24));
        const auto& box=buckets[k%64].map;
        auto it=box.find(k);
        if(it==box.end()||it->second.overflow||encode(u.s.substr(u.s.size()-24))!=q.key)return false;
        size_t selected=0;
        for(auto h:it->second.edges){
            Raw raw;raw.bytes.resize(h.bytes);
            (h.side?b:a).get(raw.bytes.data(),h.bytes,h.address);
            for(size_t p=0;p<raw.bytes.size();++p)if(raw.bytes[p]=='\n')raw.ends.push_back(p+1);
            require(raw.ends.size()==4,"flank donor framing");
            if(identifier(raw.line(0))==identifier(u.h))continue;
            const auto s=raw.line(1),qual=raw.line(3);
            const bool flip=h.reverse!=(q.key!=k);
            require(s.size()==qual.size()&&size_t(h.pos)+24<=s.size(),"flank donor extent");
            const size_t j=flip?s.size()-h.pos:h.pos+24;
            if(j>u.s.size()||j+20>s.size())continue;
            auto agrees=[&](size_t p,char c){
                auto i=flip?s.size()-1-p:p;
                return c!='N' && qual[i]>=43 && c==(flip?invert(s[i]):s[i]);
            };
            for(size_t w=1;w<=10;w++){
                if(j<w+20||s.size()-j+w>v.s.size())continue;
                bool ok=true;
                for(size_t i=0;i<20+w&&ok;i++)
                    ok=agrees(j-w+i,invert(v.s[v.s.size()-1-i]))&&
                       agrees(j-1-i,u.s[u.s.size()-1-i]);
                if(!ok)continue;
                if(selected&&selected!=w)return false;
                selected=w;
            }
        }
        if(selected<3||selected>=10||!credible(u.s,u.q,v.s,v.q,selected))return false;
        width=selected;return true;
    }
    bool resolve(
const Proposal& q,const Record& u,const Record& v,
                 const File& a,const File& b,size_t& width)const{
        using namespace short_join;
        uint64_t k=std::min(q.key,rc(q.key,24));
        const auto& box=buckets[k%64].map;
        auto it=box.find(k);if(it==box.end()||it->second.overflow)return false;
        if(encode(u.s.substr(u.s.size()-24))!=q.key)return false;
        size_t chosen=V::npos;
        for(auto h:it->second.edges){
            bool flip=h.reverse!=(q.key!=k);
            Raw raw;raw.bytes.resize(h.bytes);
            (h.side?b:a).get(raw.bytes.data(),h.bytes,h.address);
            for(size_t p=0;p<raw.bytes.size();++p)if(raw.bytes[p]=='\n')raw.ends.push_back(p+1);
            require(raw.ends.size()==4,"crossing donor framing");
            if(identifier(raw.line(0))==identifier(u.h))continue;
            V seq=raw.line(1),qual=raw.line(3);
            size_t end=flip?seq.size()-h.pos:h.pos+24;
            if(end>u.s.size()||end+16>seq.size())continue;
            auto baseAt=[&](size_t p){return flip?invert(seq[seq.size()-1-p]):seq[p];};
            auto clear=[&](size_t p){return qual[flip?seq.size()-1-p:p]>=53&&baseAt(p)!='N';};
            size_t room=0;
            while(end+room<seq.size()&&clear(end+room))++room;
            if(room<16)continue;
            for(size_t d=1;d<=end&&clear(end-d);++d)
                if(u.q[u.s.size()-d]>=53&&baseAt(end-d)!=u.s[u.s.size()-d])return false;
            size_t match=V::npos;
            for(size_t w=0;w<10;++w){
                if(room+w>v.s.size())continue;
                bool ok=true;
                for(size_t j=0;j<w+room;++j){
                    char c=j<w?u.s[u.s.size()-w+j]:baseAt(end+j-w);
                    if(c!=invert(v.s[v.s.size()-1-j])||c=='N'){ok=false;break;}
                }
                if(ok){if(match!=V::npos)return false;match=w;}
            }
            if(match==V::npos||(chosen!=V::npos&&chosen!=match))return false;
            chosen=match;
        }
        if(chosen==V::npos)return false;
        // An ordinary plausible placement takes priority.
        static const Odds odds;
        size_t n=std::min(u.s.size(),v.s.size());
        for(size_t w=10;w<=n;++w){
            double score=0;
            for(size_t j=0;j<w;++j){
                size_t i=u.s.size()-w+j,l=v.s.size()-1-j;
                if(u.s[i]!='N'&&v.s[l]!='N')score+=odds.both[u.q[i]-33][v.q[l]-33][u.s[i]==invert(v.s[l])];
            }
            if(score>=std::log(999.*n))return false;
        }
        width=chosen;return true;
    }
};
