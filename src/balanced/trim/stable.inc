// Endpoints on staged H4 mates, no changed calls or read dispositions.
namespace supported {
constexpr size_t key_length=12;
constexpr size_t max_length=32767; // fixed-point branch of Mott
constexpr int64_t allowance=int64_t(.01*(int64_t(1)<<48));
// An interval is computed once while inspecting the paired keys. The three
// endpoint passes refine that same interval, with a barrier between passes.
// Oversized and otherwise unindexable reads use the original Mott path.
constexpr uint16_t unset=UINT16_MAX;
constexpr size_t block_size=1024;
struct Interval {
    uint16_t extension[2]{};
    uint16_t left[2]{unset,unset},right[2]{},after_merge[2]{};
};
struct Frame {
    size_t records,offset[2],bytes[2];
    Interval span[block_size];
};
struct Plan {
    std::vector<std::unique_ptr<Frame>> pages;
    Interval& at(size_t n) const {
        return pages.at(n/block_size)->span[n%block_size];
    }
};
Span emit_span(const Record& read,const Interval& cut,unsigned m,const Mott& choose){
    if(cut.left[m]==unset)return choose(read);
    const size_t l=cut.left[m],r=cut.right[m];
    require((!l&&!r)||(l<r&&r<=read.s.size()),"span outside H4");
    return {l,r};
}
void read_frame(const Frame& f,unsigned m,const File& src,Raw& block){
    const size_t n=f.bytes[m],start=f.offset[m];
    require(start<=src.size&&n<=src.size-start,"changed staged input");
    block.bytes.resize(n);
    src.get(block.bytes.data(),n,start);
    block.ends.clear();block.ends.reserve(4*f.records);
    const char* data=block.bytes.data();
    size_t pos=0;
    for(size_t i=0;i<4*f.records;++i){
        auto end=static_cast<const char*>(std::memchr(data+pos,'\n',n-pos));
        require(end!=nullptr,"incomplete H4 frame");
        pos=size_t(end-data)+1;
        block.ends.push_back(pos);
    }
    require(pos==n,"H4 frame changed length");
}
struct Item {
    uint64_t key,slot;
    uint64_t start[2];
    uint16_t len[2],plus[2];
};
static_assert(sizeof(Item)==40);
unsigned base(char v){
    switch(v){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return 4;}
}
struct Price {
    int64_t dissent[94][94]{};
    bool confirm[94][94]{};
    explicit Price(const Mott& m){
        constexpr int64_t scale=int64_t(1)<<48;
        for(int q=0;q<94;++q)for(int w=0;w<94;++w){
            long double a=(long double)m.fixed[q]/scale,b=(long double)m.fixed[w]/scale;
            if(q<20 && w>=20 && b*(1-.01L)<=a*.01L)
                dissent[q][w]=int64_t((a/(a+b))*scale);
            if(w>=20 && a+b<1)
                confirm[q][w]=int64_t((std::min(a,b)/(1-std::abs(a-b)))*scale)<=allowance;
        }
    }
};
// Each count saturates at two. prior = old Mott. live = preliminary survivors
// of that interval, calculated before permitting any extension.
struct Column {
    uint8_t present=0,repeated=0,high=0,twice=0,prior=0,multiple=0,live=0,good=0;
    uint8_t peak[4]{},second[4]{},settled=0,third=0;
    void add(unsigned a,unsigned q,bool kept){
        unsigned bit=1u<<a;
        repeated|=present&bit;present|=bit;
        if(kept){multiple|=prior&bit;prior|=bit;}
        if(a<4){
            second[a]=std::max<unsigned>(second[a],std::min<unsigned>(q,peak[a]));
            peak[a]=std::max<unsigned>(peak[a],q);
            if(q>=20)third|=twice&bit;
            if(q>=20){twice|=high&bit;high|=bit;}
        }
    }
    int64_t cost(unsigned a,unsigned q,const Price& p,const Mott& m) const{
        if(a==4)return m.fixed[0];
        unsigned bit=1u<<a;
        if(q<20 && !(repeated&bit)){
            unsigned other=present&~bit;
            if(other && other<16 && !(other&(other-1))){
                int64_t x=p.dissent[q][peak[__builtin_ctz(other)]];
                if(x)return x;
            }
        }
        return m.fixed[q];
    }
    bool covered(unsigned a,unsigned q)const{
        unsigned bit=1u<<a;
        if(a==4 || !good)return false;
        if(q>=20)return good&bit;
        return !(multiple&bit)||(live&bit);
    }
    bool gain(unsigned a,unsigned q,const Price& p)const{
        if(a==4)return false;
        unsigned bit=1u<<a;
        // A weak focal call cannot be the qualifying high-quality donor.
        if(high!=bit || !(repeated&bit))return false;
        if(q<20 && !p.confirm[q][peak[a]])return false;
        return settled ? bool(settled&bit) : bool(twice&bit);
    }
};
struct Read {
    V s,q;
    unsigned qual(size_t i)const{return static_cast<unsigned char>(q[i])-33u;}
};
struct Scratch {
    std::vector<Column> columns;
    S data,temp;
    struct End {uint16_t l,r,proposal;};
    std::vector<End> decision;
    // In a very large group read each member again instead of retaining a
    // potentially library-sized string arena. The four phases are identical.
    void run(const Item* start,const Item* stop,unsigned m,const File& src,
             const Mott& choose,const Price& prices,const Plan& result){
        size_t length=0,nbytes=0,n=stop-start;
        auto bytes=[&](const Item& x){return 2u*x.len[m]+2u+x.plus[m];};
        for(auto t=start;t!=stop;++t){
            length=std::max<size_t>(length,t->len[m]);nbytes+=bytes(*t);
        }
        columns.assign(length,Column{});decision.resize(n);
        bool save=nbytes<=2u*1024*1024;
        if(save)data.resize(nbytes);
        for(unsigned pass=0;pass<4;++pass){
            size_t cursor=0;
            for(size_t z=0;z<n;++z){
                const auto& it=start[z];
                size_t len=it.len[m],amount=bytes(it);
                if(!save)temp.resize(amount);
                char* address=save?data.data()+cursor:temp.data();
                if(!save||!pass)src.get(address,amount,it.start[m]);
                cursor+=amount;
                Read x{V(address,len),V(address+amount-len,len)};
                auto& e=decision[z];
                if(!pass){
                    const auto& original=result.at(it.slot);
                    e={original.left[m],original.right[m],original.right[m]};
                    for(size_t i=key_length;i<len;++i)
                        columns[i].add(base(x.s[i]),x.qual(i),i>=e.l&&i<e.r);
                    continue;
                }
                if(e.r<key_length)continue;
                if(pass==1){
                    size_t min_end=std::min<size_t>(e.r,std::max<size_t>(key_length,e.l+1));
                    int64_t sum=0,best=0;
                    e.proposal=min_end;
                    for(size_t i=min_end;i<e.r;++i){
                        sum+=allowance-columns[i].cost(base(x.s[i]),x.qual(i),prices,choose);
                        if(sum>=best){best=sum;e.proposal=i+1;}
                    }
                    for(size_t i=std::max<size_t>(key_length,e.l);i<e.proposal;++i){
                        auto& col=columns[i];auto b=base(x.s[i]);
                        col.live|=1u<<b;
                        if(b<4&&x.qual(i)>=20)col.good|=1u<<b;
                    }
                    continue;
                }
                if(pass==2){
                    for(size_t j=e.r;j>e.proposal;--j){
                        if(!columns[j-1].covered(base(x.s[j-1]),x.qual(j-1))){
                            e.proposal=j;break;
                        }
                    }
                    // Restore obligations simultaneously. Any original call
                    // that is now protected can back another read's growth.
                    for(size_t j=std::max<size_t>(key_length,e.l);j<e.proposal;++j)
                        columns[j].settled|=1u<<base(x.s[j]);
                    continue;
                }
                size_t r=e.proposal;
                if(r==e.r){
                    while(r<len&&columns[r].gain(base(x.s[r]),x.qual(r),prices))++r;
                }
                require(r>e.l&&r>=key_length&&r<=len,"impossible supported interval");
                if(r!=e.r)result.at(it.slot).right[m]=uint16_t(r);
            }
        }
    }
};
constexpr size_t cells=256;
unsigned bin(uint64_t a){return (a*0x9e3779b97f4a7c15ULL)>>56;}
// Terminal recovery on two held-out paired windows.
// One index pass over staged pairs. Stages own disjoint keys and write to
// unique slots. A barrier separates the baseline, late and early decisions.
constexpr uint64_t missing=UINT64_MAX;
struct Coordinates {
    uint64_t start[2],key[4];
    uint16_t len[2],plus[2];
};
static_assert(sizeof(Coordinates)==56);
struct Directory {
    using Page=std::array<Coordinates,block_size>;
    std::vector<std::unique_ptr<Page>> pages;
    size_t pairs=0,total=0;
    const Coordinates& operator[](size_t i)const{return (*pages[i/block_size])[i%block_size];}
};
void collect(Coordinates& row,Interval& cut,const Mott& choose,const Raw& a,const Raw& b,size_t z,size_t off1,size_t off2){
    V s[2]={a.line(z+1),b.line(z+1)};
    std::fill_n(row.key,4,missing);
    if(s[0].size()<key_length || s[1].size()<key_length ||
       s[0].size()>max_length || s[1].size()>max_length ||
       a.line(z+2).size()>UINT16_MAX||b.line(z+2).size()>UINT16_MAX)return;
    Record x(a,z,1),y(b,z,2);if(x.start||y.start)return;
    for(unsigned m=0;m<2;++m){
        auto interval=choose(m?y:x);
        cut.left[m]=uint16_t(interval.first);cut.right[m]=uint16_t(interval.second);
    }
    row.start[0]=off1+a.ends[z]; row.start[1]=off2+b.ends[z];
    row.len[0]=x.s.size();row.len[1]=y.s.size();
    row.plus[0]=x.plus.size();row.plus[1]=y.plus.size();
    const auto n=std::min<size_t>(4,std::min(s[0].size(),s[1].size())/key_length);
    for(size_t w=0;w<n;++w){
        uint64_t key=0;unsigned mask=0;
        for(V str:s)for(size_t i=0;i<key_length;++i){
            unsigned u=base(str[w*key_length+i]);mask|=u;key=(key<<2)|u;
        }
        if(mask<4)row.key[w]=key;
    }
}
struct PendingPair {
    size_t ordinal,start[2],bytes[2];
};
struct VoteWindow {
    std::vector<uint64_t> marks[2];
    std::vector<PendingPair> rows;
    bool active=false;
    // At most two marks per vote and one per dirty entry. Switch to
    // normal collection after the resolver when this workspace is full.
    bool open(const fs::path& dir){
        File refs(dir/"vote.refs"),dirty(dir/"vote.dirty");
        using Key=std::array<uint64_t,2>;
        require(!(refs.size%sizeof(Key))&&!(dirty.size%sizeof(Key)),"partial vote index");
        constexpr size_t limit=65536;
        if(refs.size/sizeof(Key)>limit||dirty.size/sizeof(Key)>limit-refs.size/sizeof(Key))return false;
        for(auto file:{&refs,&dirty}){
            std::vector<Key> keys(file->size/sizeof(Key));
            if(file->size)file->get(reinterpret_cast<char*>(keys.data()),file->size,0);
            for(auto key:keys){
                if(file==&refs){marks[0].push_back(key[0]);marks[1].push_back(key[1]);}
                else{
                    require(key[0]==2||key[0]==3,"invalid vote channel");
                    marks[key[0]-2].push_back(key[1]);
                }
            }
        }
        for(auto& col:marks)std::sort(col.begin(),col.end());
        active=true;
        return true;
    }
    bool contains(size_t p)const{
        auto i=std::lower_bound(rows.begin(),rows.end(),p,[](const PendingPair& r,size_t off){
            return r.start[0]<off;
        });
        return i!=rows.end()&&i->start[0]==p;
    }
    static void fetch(const File& file,size_t start,size_t n,Raw& raw){
        require(start<=file.size&&n<=file.size-start,"invalid deferred offset");
        raw.bytes.resize(n);
        file.get(raw.bytes.data(),n,start);
        size_t at=0;
        raw.ends.clear();
        for(unsigned j=0;j<4;++j){
            auto next=raw.bytes.find('\n',at);
            require(next!=S::npos,"short deferred mate");
            raw.ends.push_back(at=next+1);
        }
        require(at==n,"changed mate boundaries");
    }
};
template<class Capture,class Wait>
Directory gather_index(Source& a,Source& b,const fs::path& dir,Plan& plan,const Mott& choose, junction::Index& shortindex,Capture& capture,Wait wait,bool overlap){
    VoteWindow votes;
    if(overlap&&!votes.open(dir))wait(votes);
    Directory tab;size_t oa=0,ob=0;Pool pool;
    pool.run(6,[&]{
        Raw x,y;
        while(!pool.stop){
            size_t n,slot,start1,start2;
            {std::lock_guard<std::mutex> lk(pool.claims);
             n=a.next(x);require(n==b.next(y),"unequal paired inputs");
             if(!n)return;
             require(tab.pairs%block_size==0,"partial paired block");
             tab.pairs+=n;
             start1=oa;start2=ob;oa+=x.bytes.size();ob+=y.bytes.size();slot=pool.issued++;}
            std::unique_ptr<Directory::Page> page(new Directory::Page);
            std::unique_ptr<Frame> frame(new Frame);
            frame->records=n;
            frame->offset[0]=start1;frame->offset[1]=start2;
            frame->bytes[0]=x.bytes.size();frame->bytes[1]=y.bytes.size();
            std::vector<PendingPair> pending;
            const auto& cols=std::as_const(votes).marks;
            auto left=std::lower_bound(cols[0].begin(),cols[0].end(),start1);
            auto right=std::lower_bound(cols[1].begin(),cols[1].end(),start2);
            for(size_t i=0;i<n;++i)
            {
                const size_t xend=x.ends[4*i+3],yend=y.ends[4*i+3];
                if((left!=cols[0].end() && *left<start1+xend) ||
                   (right!=cols[1].end() && *right<start2+yend)){
                    const auto l=i?x.ends[4*i-1]:0,r=i?y.ends[4*i-1]:0;
                    pending.push_back({slot*block_size+i,{start1+l,start2+r},{xend-l,yend-r}});
                    while(left!=cols[0].end()&&*left<start1+xend)++left;
                    while(right!=cols[1].end()&&*right<start2+yend)++right;
                    continue;
                }
                collect((*page)[i],frame->span[i],choose,x,y,4*i,start1,start2);
                shortindex.observe(x,4*i,start1,0);
                shortindex.observe(y,4*i,start2,1);
            }
            shortindex.locate(slot*block_size,start1,start2,x,y);
            capture(start1,x);
            pool.commit(slot,[&]{
                votes.rows.insert(votes.rows.end(),pending.begin(),pending.end());
                tab.pages.push_back(std::move(page));
                plan.pages.push_back(std::move(frame));
            });
        }
    });
    require(oa==a.in.size&&ob==b.in.size,"mate file length changed");
    if(votes.active){
        // locate() and capture() used only newline offsets and immutable IDs.
        // No endpoint or witness lookup may run with a deferred slot.
        wait(votes);
        std::atomic<size_t> cursor{0};
        Pool fill;
        if(!votes.rows.empty())fill.run(std::min<size_t>(6,1+votes.rows.size()/64),[&]{
            Raw x,y;
            while(!fill.stop){
                const size_t first=cursor.fetch_add(32);
                if(first>=votes.rows.size())return;
                for(size_t i=first;i<std::min(first+32,votes.rows.size());++i){
                    const auto& row=votes.rows[i];
                    const size_t k=row.ordinal;
                    VoteWindow::fetch(a.in,row.start[0],row.bytes[0],x);
                    VoteWindow::fetch(b.in,row.start[1],row.bytes[1],y);
                    collect((*tab.pages[k/block_size])[k%block_size],plan.at(k),choose,x,y,0,row.start[0],row.start[1]);
                    shortindex.observe(x,0,row.start[0],0);
                    shortindex.observe(y,0,row.start[1],1);
                }
            }
        });
    }
    tab.total=tab.pairs;
    // The test counts all unmerged observations. Null or unpaired records
    // are never used as witnesses, but contribute to the multiplicity bound.
    Source orphan(dir/"orphan.fq");Raw r;
    while(size_t n=orphan.next(r)){require(n<=SIZE_MAX-tab.total,"count overflow");tab.total+=n;}
    return tab;
}

struct Lookup {uint64_t key;size_t slot;};
using Shards=std::array<std::vector<Lookup>,cells>;
Shards partition(const Directory& d,unsigned w,const Plan& plan){
    constexpr size_t bits=1<<20;
    std::vector<uint64_t> needed;
    if(w==2)needed.resize(bits/64);
    auto bit=[](uint64_t k){return (k*0x9e3779b97f4a7c15ULL)>>44;};
    bool any=false;

    std::array<size_t,cells> sizes{};Shards shard;
    for(size_t i=0;i<d.pairs;++i){
                auto k=d[i].key[w];if(k==missing)continue;
        ++sizes[bin(k)];
        if(w==2){
            const auto& u=plan.at(i);
            for(unsigned m:{0u,1u}){
                if(u.right[m] && ((u.left[m]&&u.left[m]<=24)||u.right[m]<24)){
                    auto h=bit(k);needed[h>>6]|=1ull<<(h&63);any=true;break;
                }
            }
        }

    }
    if(w==2&&!any)return shard;
    for(size_t i=0;i<cells;++i)shard[i].reserve(sizes[i]);
    for(size_t i=0;i<d.pairs;++i){
                auto k=d[i].key[w];if(k==missing)continue;
        if(w==2){
            auto h=bit(k);
            if(!(needed[h>>6]&(1ull<<(h&63))))continue;
        }
        shard[bin(k)].push_back({k,i});

    }
    return shard;
}
uint64_t arrangements(uint64_t u){
    constexpr unsigned f[13]={1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800,479001600};
    uint64_t possibilities=1;
    for(unsigned m=0;m<2;++m){
        unsigned n[4]{};
        for(unsigned j=0;j<12;++j,u>>=2)++n[u&3];
        uint64_t a=f[12];for(unsigned count:n)a/=f[count];
        possibilities*=a;
    }
    return possibilities;
}
unsigned distance24(uint64_t a,uint64_t b){
    auto z=a^b;
    return unsigned(__builtin_popcountll((z|(z>>1))&0x555555555555ULL));
}
bool acceptable(const Directory& d,unsigned check,const Lookup* begin,const Lookup* end){
    if(d.total>UINT32_MAX)return false;
    uint64_t check_min=missing;unsigned first=0,second=0;
    if(end-begin==2){
        auto u=d[begin[0].slot].key[check],v=d[begin[1].slot].key[check];
        if(u==missing||v==missing)return false;
        check_min=std::min(arrangements(u),arrangements(v));
        first=distance24(u,v); // For two strings every modal tie assigns this mismatch exactly once.
    }else{
        unsigned hist[24][4]{};
        for(auto p=begin;p<end;++p){
            auto u=d[p->slot].key[check];if(u==missing)return false;
            check_min=std::min(check_min,arrangements(u));
            for(unsigned i=0;i<24;i++,u>>=2)++hist[i][u&3];
        }
        uint64_t mode=0;
        for(int i=23;i>=0;--i)mode=mode*4+uint64_t(std::max_element(hist[i],hist[i]+4)-hist[i]);
        for(auto p=begin;p<end;++p){
            unsigned r=distance24(d[p->slot].key[check],mode);
            if(r>=first){second=first;first=r;}else if(r>second)second=r;
        }
    }
    uint64_t term=1,ball=1;
    for(unsigned i=1;i<=std::min(24u,first+second);i++){term=term*(25-i)*3/i;ball+=term;}
    return ball<check_min && (__uint128_t)100*d.total*(d.total-1)*ball
                            <=(__uint128_t)arrangements(begin->key)*check_min;
}
struct JointPrice:Price{
    int64_t agree[94][94]{}; double joint[94][94]{};
    explicit JointPrice(const Mott& m):Price(m){
        constexpr int64_t scale=int64_t(1)<<48;
        for(int q=0;q<94;++q)for(int w=0;w<94;++w){
            long double a=(long double)m.fixed[q]/scale,b=(long double)m.fixed[w]/scale;
            double e=std::clamp(std::pow(10.,-q/10.),.001,.75);
            double f=std::clamp(std::pow(10.,-w/10.),.001,.75);

            joint[q][w]=e*f/(3.*(1.-e)*(1.-f)+e*f);
            agree[q][w]=int64_t(std::min(a,b)/(1-std::abs(a-b))*scale);
        }
    }
};
bool challenged(const Column& c,unsigned b){
    return b<4 && !(c.repeated&(1u<<b)) && !(c.present&16)
        && __builtin_popcount(unsigned(c.present))==2 && c.high && !(c.high&(1u<<b));
}
bool covered_after(const Column& c,unsigned b,unsigned q){
    if(b>=4)return false;
    unsigned bit=1u<<b;
    if(q>=20)return c.good&bit;
    return (c.live&bit) || (!(c.multiple&bit)&&challenged(c,b)&&(c.good&c.high));
}
bool supporting(const Column& c,unsigned b,unsigned q,const Price& price){
    if(b>=4)return false;
    unsigned bit=1u<<b;
    return c.high==bit && (c.repeated&bit) && c.live==bit && (c.good&bit)
        && (q>=20 || price.confirm[q][c.peak[b]]);
}

#include "suffix.inc"
struct Direct {
   struct Decision {uint16_t l,r,withdraw;};
   std::vector<Decision> decisions;
   std::vector<Column> columns,proposed;
   S bytes;
   int propose(const Read& x,const Decision& e,const JointPrice& price,const Mott& choose,int floor=24){
       int64_t sum=0,best=0;int selected=e.r;bool found=false;
       for(int j=int(e.r)-1;j>=std::max(int(e.l)+1,floor);--j){
           unsigned b=base(x.s[j]),q=x.qual(j);const auto& c=columns[j];
           auto cost=choose.fixed[b<4?q:0];
           if(challenged(c,b)){
               auto value=price.dissent[q][c.peak[__builtin_ctz(unsigned(c.high))]];
               if(value){found=true;cost=value;}
           }else if(c.gain(b,q,price)){
               cost=std::min(cost,price.agree[q][c.peak[b]]);
           }
           sum+=cost-allowance;
           if(found&&sum>best){best=sum;selected=j;}
       }
       return selected;
   }
   void record(const Read& x,int lo,int hi){
       for(int j=lo;j<hi;++j){
           unsigned b=base(x.s[j]);auto& c=columns[j];c.live|=1u<<b;
           if(b<4&&x.qual(j)>=20)c.good|=1u<<b;
       }
   }
   void evaluate(const Directory& d,const Lookup* begin,const Lookup* end,unsigned m,
                 const File& src,const Mott& choose,const JointPrice& price,Plan& p,bool late){
       const int floor=late?24:0;
       const size_t count=end-begin;
       size_t payload=0;int ceiling=0;
       auto size=[&](const Coordinates& a){return size_t(2)*a.len[m]+2+a.plus[m];};
       for(auto a=begin;a<end;++a){
          auto& r=d[a->slot];ceiling=std::max(ceiling,int(r.len[m]));payload+=size(r);
       }
       ceiling=late?ceiling:std::min(24,ceiling);
       if(ceiling<=floor)return;
       columns.assign(ceiling,Column{});decisions.resize(count);
       bool any=false;
       bool save=payload<=2*1024*1024;if(save)bytes.resize(payload);
       // Collect observations, determine obligations, restore them simultaneously,
       // then permit extensions. Newly accepted observations cannot vote.
       for(int pass=0;pass<4;++pass){
          if(!late&&(pass==1||pass==2))continue;
          if(pass==2){
              if(!any)continue;
              proposed=columns;
              for(auto& c:columns)c.live=c.good=0;
          }
          size_t cursor=0;
          for(size_t j=0;j<count;++j){
             auto slot=begin[j].slot;auto& row=d[slot];auto& u=decisions[j];
             size_t amount=size(row),len=row.len[m];if(!save)bytes.resize(amount);
             char* data=bytes.data()+(save?cursor:0);cursor+=amount;
             if(!save||!pass)src.get(data,amount,row.start[m]);
             Read x{V(data,len),V(data+amount-len,len)};
             int n=std::min(int(len),ceiling);
             if(!pass){
                const auto& cut=p.at(slot);
                u.l=cut.left[m];u.r=cut.right[m];u.withdraw=u.r;
                for(int i=floor;i<n;++i)columns[i].add(base(x.s[i]),x.qual(i),i>=u.l&&i<u.r);
                if(!late)record(x,u.l,std::min(int(u.r),n));
                continue;
             }
             if(!u.r)continue;
             int low=std::max(floor,int(u.l));
             if(pass==1){
                u.withdraw=uint16_t(propose(x,u,price,choose));any|=u.withdraw!=u.r;record(x,low,u.withdraw);
             }else if(pass==2){
                for(int i=int(u.r)-1;i>=u.withdraw;--i)if(!covered_after(proposed[i],base(x.s[i]),x.qual(i))){
                    // The obstruction may retain the only dissent. Select the best
                    // remaining legal suffix, including keeping all of it.
                    u.withdraw=uint16_t(propose(x,u,price,choose,i+1));break;
                }
                record(x,low,u.withdraw);
             }else{
                int l=u.l,r=u.withdraw;
                while(l>floor&&l<=n&&supporting(columns[l-1],base(x.s[l-1]),x.qual(l-1),price))--l;
                if(r==u.r&&r>=floor){
                    int64_t left_budget=allowance;
                    bool witnessed=false,bridged=false;
                    for(int i=r;i<n;++i){
                        const auto& c=columns[i];
                        unsigned b=base(x.s[i]),q=x.qual(i);
                        if(supporting(c,b,q,price)){
                            witnessed=true;
                            if(bridged){
                                // Never expose extension-only spans to another vote or the join test.
                                p.at(slot).after_merge[m]=uint16_t(i+1);
                                continue;
                            }
                            r=i+1;
                            continue;
                        }
                        if(!witnessed||b>=4||((c.live|c.high)&~(1u<<b)))break;
                        if(choose.fixed[q]>left_budget)break;
                        bridged=true;
                        left_budget-=choose.fixed[q];
                    }
                }
                if(late && u.withdraw==u.r && r>=floor && r<n){
                    auto &cut=p.at(slot);
                    const int start=std::max<int>(r,cut.after_merge[m]);
                    double sum=0.;bool all_high=true,all_two=true;
                    for(int i=start;i<n;i++){
                        unsigned b=base(x.s[i]),q=x.qual(i);
                        if(b>=4)break;
                        const auto& c=columns[i];unsigned bit=1u<<b;
                        if((c.high|c.live)&~bit)break;
                        all_two=all_two && ((q>=20?c.third:c.twice)&bit);
                        all_high=all_high && q>=20;
                        if(!all_two && !all_high)break;
                        unsigned w=c.peak[b]>q ? c.peak[b] : c.second[b];
                        if(w<20)break;
                        sum+=price.joint[q][w];
                        if(sum>.001)break;
                        cut.extension[m]=uint16_t(i+1);
                    }
                    const int from=std::max<int>(start,cut.extension[m]);
                    if(from<n){
                        const auto end=terminal_suffix(x,m,from,columns);
                        if(end>from)cut.extension[m]=end;
                    }
                }
                if(l!=u.l)p.at(slot).left[m]=uint16_t(l);
                if(r!=u.r)p.at(slot).right[m]=uint16_t(r);
             }
          }
       }
   }
};

template<class Capture,class Wait>
Plan decide(const fs::path& src,const Mott& choose,junction::Index& shortindex,Capture& capture,Wait wait,bool overlap){
    Source one(src/"r1.fq"),two(src/"r2.fq");
    Plan p;
    auto d=gather_index(one,two,src,p,choose,shortindex,capture,wait,overlap);
    JointPrice price(choose);
    for(unsigned w=0;w<3;++w){
        auto buckets=partition(d,w,p);
        std::atomic<size_t> next{0};Pool solve;
        solve.run(6,[&]{
            Scratch baseline;
            Direct work;
            std::vector<Item> group;
            while(!solve.stop){
                auto i=next.fetch_add(1,std::memory_order_relaxed);if(i>=cells)return;
                auto& g=buckets[i];
                std::sort(g.begin(),g.end(),[](auto& a,auto& b){return a.key<b.key;});
                for(size_t j=0,k;j<g.size();j=k){
                    for(k=j+1;k<g.size()&&g[j].key==g[k].key;++k){}
                    if(k==j+1)continue;
                    if(w==0){
                        group.clear();group.reserve(k-j);
                        for(size_t z=j;z<k;++z){
                           auto slot=g[z].slot;auto& row=d[slot];
                           group.push_back({g[z].key,slot,{row.start[0],row.start[1]},
                                            {row.len[0],row.len[1]},{row.plus[0],row.plus[1]}});
                        }
                        for(unsigned m:{0u,1u})baseline.run(group.data(),group.data()+group.size(),m,
                             m?two.in:one.in,choose,price,p);
                    }else{
                        // The prefix pass may only grow into positions 0..23.
                        // A mate whose interval covers that window cannot change.
                        // If anyone needs the pass, retain every group member.
                        unsigned mask=w==1?3u:0u;
                        for(size_t z=j;z<k&&mask!=3u;++z){
                            const auto& span=p.at(g[z].slot);
                            for(unsigned m:{0u,1u})
                                if(span.right[m] && ((span.left[m] && span.left[m]<=24) || span.right[m]<24))
                                    mask|=1u<<m;
                        }
                        if(!mask||!acceptable(d,w==1?0:3,g.data()+j,g.data()+k))continue;
                        for(unsigned m:{0u,1u})if(mask&(1u<<m))work.evaluate(d,g.data()+j,g.data()+k,m,
                             m?two.in:one.in,choose,price,p,w==1);
                    }
                }
            }
        });
    }
    return p;
}
} // namespace supported
