#include <cstring>
// Operate only on pairs that survive ordinary trimming and short joins.
// The native journal's two 20-base words are a necessary prefilter only.
// We compare both original 24-base sequences before sharing any evidence.
namespace recovery {
#include "calibration.inc"
static_assert(std::size(calibration)==9*2*2*4*2*4*6);
constexpr size_t limit=151;
struct Column {
    unsigned char mask=0,count=0,peak=0;
    void vote(char b,unsigned q){
        if(q<10)return;
        mask|=1u<<supported::base(b);
        count=std::min(2,count+1);
        peak=std::max<unsigned>(peak,q);
    }
};
using Columns=std::array<Column,limit>;
struct Tail {S seq,qual;};
using Mates=std::array<Tail,4>;
struct ChangeSet {size_t offset; Mates parts;};
#include "payload.inc"
struct Slice {uint16_t l,r;};
struct Hit {
    uint64_t word,off,a,b;
    Slice keep[2]{};
    uint64_t name=0;
    uint16_t local=supported::unset;
};
struct Row {
    uint64_t key[2]{};
    Unmodified raw[2];
    const Hit* hit;
};
bool prefix(V s,uint64_t& key){
    if(s.size()<24||s.size()>limit)return false;
    key=0;
    for(char c:s.substr(0,24)){
        unsigned b=supported::base(c);
        if(b>=4)return false;
        key=4*key+b;
    }
    return true;
}
void extend(const Columns& pile,const Unmodified& raw,unsigned m,Slice span,bool left,Tail& added){
    // No target can vote at a site outside its own original interval.
    // All calibration factors are >= 1. Each passing adjusted prefix therefore
    // passes the first budget too, including after a temporarily failing prefix.
    double cost=0;
    size_t best=0;
    for(int k=left?int(span.l)-1:int(span.r);k>=25&&k<int(raw.s.size());k+=left?-1:1){
        const auto c=pile[k];
        if(!c.mask || (c.mask&(c.mask-1)) || c.mask>=16 || c.peak>93)break;
        unsigned b=__builtin_ctz(c.mask),v=supported::base(raw.s[k]);
        if(v<4&&(b^v)==2)break; // A/G and C/T in both directions
        unsigned q=static_cast<unsigned char>(raw.q[k])-33u;
        if(q>93)break;
        size_t i=(c.peak/10-1)*2+c.count-1;
        i=(i*2+(b!=v))*4+std::min(3u,q/10);
        i=((i*2+m)*4+b)*6+(k/25-1);
        const auto& cell=calibration[i];
        added.seq+="ACGT"[b];added.qual+=cell.q;
        cost+=cell.risk;
        if(cost<=0.000300*added.seq.size())best=added.seq.size();
    }
    added.seq.resize(best);added.qual.resize(best);
    if(left){
        std::reverse(added.seq.begin(),added.seq.end());
        std::reverse(added.qual.begin(),added.qual.end());
    }
}
template<class Out>
void solve(std::vector<Row>& rows,Out& found){
    std::sort(rows.begin(),rows.end(),[](auto& a,auto& b){
        if(a.key[0]!=b.key[0])return a.key[0]<b.key[0];
        if(a.key[1]!=b.key[1])return a.key[1]<b.key[1];
        return a.hit->name<b.hit->name;
    });
    for(size_t j=0,e;j<rows.size();j=e){
        bool ambiguous=false;
        for(e=j+1;e<rows.size()&&rows[e].key[0]==rows[j].key[0]&&rows[e].key[1]==rows[j].key[1];++e)
            ambiguous|=rows[e-1].hit->name==rows[e].hit->name;
        if(ambiguous||e==j+1)continue;
        Columns votes[2]{};
        for(size_t i=j;i<e;++i)for(unsigned m=0;m<2;++m){
            auto& x=rows[i].raw[m];auto span=rows[i].hit->keep[m];
            for(size_t k=std::max<size_t>(25,span.l);k<span.r;++k)
                votes[m][k].vote(x.s[k],static_cast<unsigned char>(x.q[k])-33u);
        }
        for(size_t i=j;i<e;++i){
            ChangeSet z{rows[i].hit->off,{}};
            bool any=false;
            for(unsigned m=0;m<2;++m)for(unsigned side=0;side<2;++side){
                Tail& t=z.parts[m*2+side];
                extend(votes[m],rows[i].raw[m],m,rows[i].hit->keep[m],side==0,t);
                any|=!t.seq.empty();
            }
            if(any)found.push_back(std::move(z));
        }
    }
}
std::vector<Hit> repeats(const fs::path& src,const Sieve& sieve){
    std::ifstream in(src/"unmerged.refs",std::ios::binary);
    require(bool(in),"missing mate journal");
    std::vector<Hit> hits;
    JournalRow batch[512];
    do{
        in.read(reinterpret_cast<char*>(batch),sizeof batch);
        const size_t bytes=in.gcount();
        require(bytes%sizeof(JournalRow)==0,"short mate journal");
        for(size_t j=0;j<bytes/sizeof(JournalRow);++j){
            const auto& r=batch[j];
            const auto k=word(r);
            if(sieve.possible(k))hits.push_back({k,r[4],r[2],r[3]});
        }
    }while(in);
    require(!in.bad()&&in.eof(),"error reading mate journal");
    return hits;
}
// The existing gather pass has the staged header and exact byte offset in
// memory. Disjoint frame ranges own the writes. Never retain a string view.
struct Capture {
    std::vector<Hit>& hits;
    void operator()(size_t start,const Raw& raw)const{
        auto it=std::lower_bound(hits.begin(),hits.end(),start,[](auto& h,size_t pos){return h.off<pos;});
        size_t j=0;
        for(;it!=hits.end()&&it->off<start+raw.bytes.size();++it){
            while(j<raw.ends.size()&&start+(j?raw.ends[j-1]:0)<it->off)j+=4;
            require(j<raw.ends.size()&&start+(j?raw.ends[j-1]:0)==it->off,"mate journal position");
            it->name=std::hash<V>{}(identifier(raw.line(j)));
            it->local=j/4;
        }
    }
};
struct Decision {Span l,r;};
Decision finish(const supported::Interval& cut,bool dirty,Span l,Span r){
    Span spans[2]={l,r};
    bool paired=l.first<l.second&&r.first<r.second;
    for(unsigned m=0;m<2;++m){
        auto& s=spans[m];
        if(s.first<s.second)s.second=std::max<size_t>(s.second,cut.after_merge[m]);
        if(paired&&!dirty)s.second=std::max<size_t>(s.second,cut.extension[m]);
    }
    return {spans[0],spans[1]};
}
Decision unmerged(const Record& u,const Record& v,const supported::Interval& cut,
                  const Mott& choose,bool dirty){
    auto d=finish(cut,dirty,supported::emit_span(u,cut,0,choose),supported::emit_span(v,cut,1,choose));
    require(d.l.second<=u.s.size()&&d.r.second<=v.s.size(),"extended span out of bounds");
    return d;
}
// For a ticket, each mate advances through a frozen FASTQ. Coalesce
// reads up to the final requested byte, bounded independently of span.
// Fall back for a record larger than the read-ahead window.
struct CandidateWindow {
    static constexpr size_t capacity=64*1024;
    std::array<char,capacity> buffer;
    size_t base=0,limit=0;
    void read(const File& file,size_t start,size_t length,size_t stop,Raw& raw){
        require(start<=stop && length<=stop-start && stop<=file.size,"invalid ticket range");
        if(length>capacity){
            file.get(raw.bytes.data(),length,start);
            return;
        }
        if(start<base || start+length>limit){
            base=start;
            limit=start+std::min(capacity,stop-start);
            file.get(buffer.data(),limit-start,start);
        }
        std::memcpy(raw.bytes.data(),buffer.data()+ (start-base),length);
    }
};
void load_candidate(const File& file,size_t start,size_t length,Raw& raw,CandidateWindow& window,size_t stop){

    require(length&&start<=file.size&&length<=file.size-start,"invalid join extent");
    raw.bytes.resize(length);
    window.read(file,start,length,stop,raw);
    raw.ends.clear();
    for(size_t p=0;p<length;){
        size_t i=raw.bytes.find('\n',p);
        require(i!=S::npos&&raw.ends.size()<4,"invalid join record");
        raw.ends.push_back(p=i+1);
    }
    require(raw.ends.size()==4,"incomplete join record");
}

// Context, support intervals and the dirty set are immutable after decide().
// Freeze the sparse joins in input order before extending or writing mates.
void finalize_joins(const supported::Plan& plan,const File& a,const File& b,
                    const Mott& choose,junction::Index& index,const std::vector<Ref>& dirty,
                    junction::Journal& journal){
    // Context, cuts and dirty offsets are frozen. Workers decide independent
    // ranges, then commit the sparse insertion stream in proposal order.
    // Keep at most three tickets per worker outstanding. A slot stays
    // owned until the journal consumes it, even when later tickets finish.
    constexpr size_t width=256, workers=8, capacity=3*workers;
    const auto count=index.proposals.size();
    const auto tickets=count/width+(count%width!=0);
    struct Page {std::vector<junction::Addition> rows;bool ready=false;};
    std::array<Page,capacity> pages;
    Pool team;
    team.run(unsigned(std::min<size_t>(workers,1+count/width)),[&]{
        Raw x,y;
        CandidateWindow left,right;
        while(!team.stop){
            size_t ticket;
            {
                std::unique_lock<std::mutex> l(team.order);
                team.cv.wait(l,[&]{return team.stop || team.issued==tickets || team.issued-team.done<capacity;});
                if(team.stop||team.issued==tickets)return;
                ticket=team.issued++;
            }
            const auto first=ticket*width,last=std::min(first+width,count);
            auto d=std::lower_bound(dirty.begin(),dirty.end(),index.proposals[first].left,
                [](const auto& ref,uint64_t p){return ref.offset<p;});
            auto& page=pages[ticket%capacity];
            auto& added=page.rows;
            added.clear();
            const auto& end=index.locations[last-1];
            const size_t stop1=index.proposals[last-1].left+end.bytes[0],stop2=end.right+end.bytes[1];

            for(size_t k=first;k<last;++k){
                const auto& p=index.proposals[k];
                const auto& loc=index.locations[k];
                require(loc.bytes[0]&&loc.bytes[1],"missing join record");
                while(d!=dirty.end()&&d->offset<p.left)++d;
                if(d!=dirty.end()&&d->offset==p.left&&p.width>=254)continue;
                load_candidate(a,p.left,loc.bytes[0],x,left,stop1);
                load_candidate(b,loc.right,loc.bytes[1],y,right,stop2);
                Record u(x,0,1),v(y,0,2);
                require(identifier(u.h)==identifier(v.h),"late mate ID mismatch");
                const auto& cut=plan.at(loc.ordinal);
                const auto l=supported::emit_span(u,cut,0,choose),r=supported::emit_span(v,cut,1,choose);
                if(l.first<l.second&&r.first<r.second&&index.accept(p,u,v,l,r,a,b,added))
                    index.accepted[k]=1;
            }
            std::unique_lock<std::mutex> lock(team.order);
            page.ready=true;
            if(ticket!=team.done)continue;
            while(!team.stop && team.done<team.issued){
                auto& head=pages[team.done%capacity];
                if(!head.ready)break;
                // The worker publishing the missing ticket owns the prefix.
                // Keep done unchanged while unlocked to prevent slot reuse.
                lock.unlock();
                journal.put(head.rows);
                lock.lock();
                head.ready=false;
                const bool blocked=team.issued-team.done==capacity;
                ++team.done;
                if(blocked)team.cv.notify_all();
            }

        }
    });
    require(team.done==tickets,"incomplete join journal");
    std::vector<junction::Index::Locator>().swap(index.locations);
    journal.finish();
}
Patches prepare(std::vector<Hit> hits,const supported::Plan& plan,const File& a,const File& b,
        const File& raw1,const File& raw2,const Mott& choose,const junction::Index& index,const std::vector<Ref>& dirty){

    if(hits.empty())return {};
    std::atomic<size_t> next{0};
    Pool gather;
    gather.run(6,[&]{
        Raw x,y;
        while(!gather.stop){
            size_t t=next.fetch_add(1);if(t>=plan.pages.size())break;
            auto& page=*plan.pages[t];
            auto first=page.offset[0],end=first+page.bytes[0];
            auto it=std::lower_bound(hits.begin(),hits.end(),first,[](auto& h,size_t pos){return h.off<pos;});
            if(it==hits.end()||it->off>=end)continue;
            bool loaded=false;
            auto p=index.at(first);
            auto d=std::lower_bound(dirty.begin(),dirty.end(),first,[](auto& h,size_t pos){return h.offset<pos;});
            for(;it!=hits.end()&&it->off<end;++it){
                const size_t i=it->local;
                require(i<page.records,"missing recovery slot");
                while(p!=index.end()&&p->left<it->off)++p;
                while(d!=dirty.end()&&d->offset<it->off)++d;
                const bool changed=d!=dirty.end()&&d->offset==it->off;
                const auto proposal=p!=index.end()&&p->left==it->off?&*p:nullptr;
                if(index.joined(proposal))continue;
                auto& cut=page.span[i];
                Decision z;
                size_t a0=0,b0=0;
                // collect() populates both intervals only for zero-origin
                // records. For unresolved spans, read the staged records.
                if(!proposal&&cut.left[0]!=supported::unset&&cut.left[1]!=supported::unset){
                    z=finish(cut,changed,{cut.left[0],cut.right[0]},{cut.left[1],cut.right[1]});
                }else{
                    if(!loaded){
                        supported::read_frame(page,0,a,x);supported::read_frame(page,1,b,y);
                        loaded=true;
                    }
                    Record u(x,i*4,1),v(y,i*4,2);
                    a0=u.start;b0=v.start;
                    z=unmerged(u,v,cut,choose,changed);
                }
                if(z.l.first>=z.l.second||z.r.first>=z.r.second||
                   a0+z.l.second>limit||b0+z.r.second>limit)continue;
                it->keep[0]={uint16_t(a0+z.l.first),uint16_t(a0+z.l.second)};
                it->keep[1]={uint16_t(b0+z.r.first),uint16_t(b0+z.r.second)};
            }
        }
    });
    hits.erase(std::remove_if(hits.begin(),hits.end(),[](auto& h){return !h.keep[0].r;}),hits.end());
    std::sort(hits.begin(),hits.end(),[](auto& x,auto& y){return x.word<y.word;});
    // Discard collisions with no second surviving member before raw I/O.
    size_t used=0;
    for(size_t j=0,e;j<hits.size();j=e){
        for(e=j+1;e<hits.size()&&hits[e].word==hits[j].word;++e){}
        if(e>j+1)for(size_t k=j;k<e;++k)hits[used++]=hits[k];
    }
    hits.resize(used);
    Pool evaluate;

    Patches found;
    evaluate.run(6,[&]{
        std::vector<Row> rows;
        Patches local;
        while(!evaluate.stop){
            size_t lo,hi;
            {
                std::lock_guard<std::mutex> l(evaluate.claims);
                lo=evaluate.issued;
                if(lo==hits.size())break;
                hi=std::min(lo+512,hits.size());
                while(hi<hits.size()&&hits[hi-1].word==hits[hi].word)++hi;
                evaluate.issued=evaluate.done=hi;
            }
            rows.clear();
            for(size_t i=lo;i<hi;++i){
                auto& h=hits[i];
                Row r{{},{untouched(raw1,h.a),untouched(raw2,h.b)},&h};
                if(!prefix(r.raw[0].s,r.key[0])||!prefix(r.raw[1].s,r.key[1]))continue;
                require(h.keep[0].r<=r.raw[0].s.size()&&h.keep[1].r<=r.raw[1].s.size(),"invalid donor interval");
                rows.push_back(std::move(r));
            }
            solve(rows,local);
        }
        std::lock_guard<std::mutex> l(evaluate.claims);
        found.collect(std::move(local));
    });
    found.sort();
    std::cerr<<"end_recovery candidates="<<hits.size()<<" extended="<<found.size()<<" bases="<<found.bases<<'\n';
    return found;
}
// Reuse the already assembled core including all late raw-agreement edits.
void append_ends(S& out,size_t prev,const Record& rec,Span core,const PartView& l,const PartView& r){
    if(l.seq.empty()&&r.seq.empty())return;
    size_t n=core.second-core.first,qs=out.size()-n-1,ss=qs-n-rec.plus.size()-2;
    S bases=out.substr(ss,n),qual=out.substr(qs,n);
    size_t start=rec.start+core.first,end=rec.start+core.second;
    require(l.seq.size()<=start&&end+r.seq.size()<=numeric(rec.h,field(rec.h,";olen=",rec.tag)),"extension bounds");
    out.resize(prev);out.append(rec.h.substr(0,rec.sf.first));number(out,start-l.seq.size());
    out.append(rec.h.substr(rec.sf.second,rec.ef.first-rec.sf.second));number(out,end+r.seq.size());
    out.append(rec.h.substr(rec.ef.second));out+='\n';
    out+=l.seq;out+=bases;out+=r.seq;out+='\n';out.append(rec.plus);out+='\n';
    out+=l.qual;out+=qual;out+=r.qual;out+='\n';
}
}
