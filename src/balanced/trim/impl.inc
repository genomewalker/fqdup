namespace adaptive {
using namespace std;
#include "features.inc"
struct Entry{
    Row row;
    array<pair<V,V>,2> format;
    // A nonempty separator denotes an original FASTQ record. Its header
    // suffix and separator are disjoint views in the immutable input.
    V separator[2];
};
#include "witnesses.inc"
#include "envelope.inc"
// One backing store per trim page. Views remain valid across the ordered
// commit and all library-wide reductions, including overflow allocations.
struct Page {
    vector<unique_ptr<char[]>> buffers;
    size_t available=0;
    char* cursor=nullptr;
    void reserve(size_t n){
        if(!n)return;
        buffers.emplace_back(new char[n]);
        cursor=buffers.back().get();available=n;
    }
    char* take(size_t n){
        if(available<n)reserve(max(n,size_t(4096)));
        char* p=cursor;cursor+=n;available-=n;return p;
    }
};
void capture(Page& page,Entry &dst,int j,const Record &rec,const S &out,size_t begin) {
    auto h=out.find('\n',begin);
    require(h!=string::npos,"missing emitted header");
    V header(out.data()+begin,h-begin);
    auto tag=header.rfind(" FQT=v1;");
    auto pos=field(header,";e=",tag);
    size_t left=numeric(header,field(header,";s=",tag)),end=numeric(header,pos);
    auto n=end-left;
    require(left<end&&out.size()-h==n*2+rec.plus.size()+4,"invalid paired serialization");
    V seq(out.data()+h+1,n),qual(out.data()+out.size()-1-n,n);
    auto &m=dst.row.read[j];
    require(end<=INT32_MAX&&rec.s.size()<=INT32_MAX,"span too large");
    const bool native=left>=rec.start && end<=rec.start+rec.s.size();
    size_t size=native?rec.s.size():n;
    m.a=native?rec.start:left;m.l=left-m.a;m.r=end-m.a;
    const auto suffix=header.substr(pos.second);
    size_t tail=suffix.size()+1+rec.plus.size();
    char* p=page.take(2*size+pos.first+tail);
    if(native){
        memcpy(p,rec.s.data(),size);memcpy(p+size,rec.q.data(),size);
    }
    memcpy(p+m.l,seq.data(),n);memcpy(p+size+m.l,qual.data(),n);
    m.s=V(p,size);m.q=V(p+size,size);p+=2*size;
    memcpy(p,header.data(),pos.first);
    char* q=p+pos.first;
    memcpy(q,suffix.data(),suffix.size());
    q[suffix.size()]='\n';
    memcpy(q+suffix.size()+1,rec.plus.data(),rec.plus.size());
    dst.format[j]={V(p,pos.first),V(q,tail)};
}
#include "spill.inc"
// Partition by marginal cost. Never split equal prices. Handle the boundary
// on the lower side when adding the whole tie would exceed the budget.
template<class Storage> void select_budget(Storage& v,double limit,vector<int>& cuts){
    auto first=v.begin(),last=v.end();
    auto accept=[&](auto a,auto b){
        for(;a!=b;++a){const Block x=*a;cuts[x.row]=max(cuts[x.row],x.end);}
    };
    while(first!=last){
        auto pivot=first+(last-first)/2;
        nth_element(first,pivot,last,[](const Block&a,const Block&b){return a.rate()<b.rate();});
        double price=Block(*pivot).rate();
        auto lo=partition(first,pivot,[&](const Block&x){return x.rate()<price;});
        auto hi=partition(pivot,last,[&](const Block&x){return x.rate()==price;});
        double below=0,all=0;
        for(auto it=first;it!=lo;++it)below+=Block(*it).sum;
        if(below>limit){last=lo;continue;}
        accept(first,lo);
        for(auto it=lo;it!=hi;++it)all+=Block(*it).sum;
        if(below+all>limit)return;
        accept(lo,hi);limit-=below+all;first=hi;
    }
}
void render(vector<Entry>& batch,Outputs& out,const vector<int>& ends);
void emit(vector<Entry>& batch,Outputs& out){
    if(batch.empty())return;
    require(batch.size()<size_t(INT_MAX/2),"too many pairs");
    const size_t n=batch.size();
    vector<int> ends(n*2);
    struct Section{vector<Block> blocks;double charge=0;};
    vector<Section> sections((n+255)/256);
    {
        Model m;m.load();
        const auto groups=index_anchors(batch);
        parallel(n,[&](size_t first,size_t last){
            Workspace ws;
            for(size_t i=first;i<last;++i){
                witnesses(groups,int(i),ws.links);
                auto& section=sections[i/256];
                if(i%256==0)section.blocks.reserve(14*min(n-i,size_t(256)));
                for(int j:{0,1}){
                    const auto& mate=batch[i].row.read[j];
                    ends[2*i+j]=mate.l+1;
                    votes(batch,ws.links,mate,j,ws.obs);
                    frontier(section.blocks,int(2*i+j),mate,m,ws,section.charge);
                }
            }
        });
    }
    double budget=0;
    size_t count=0;
    for(auto& sec:sections){budget+=sec.charge;count+=sec.blocks.size();}
    vector<Block> v;v.reserve(count);
    for(auto& sec:sections){
        v.insert(v.end(),sec.blocks.begin(),sec.blocks.end());
        vector<Block>().swap(sec.blocks);
    }
    select_budget(v,budget*.95,ends);
    vector<Block>().swap(v);
    parallel(n,[&](size_t a,size_t b){
        for(size_t i=a;i<b;++i)if(veto(batch[i].row,ends[2*i],ends[2*i+1])){
            ends[2*i]=batch[i].row.read[0].r; ends[2*i+1]=batch[i].row.read[1].r;
        }
    });
    // Starts and surviving pair membership are fixed. An adjustment must
    // retain more bases across the library after every conflict veto.
    int64_t gain=0;
    for(size_t i=0;i<n;++i)for(int j:{0,1})
        gain+=int64_t(ends[2*i+j])-batch[i].row.read[j].r;
    if(gain<=0)for(size_t i=0;i<n;++i)for(int j:{0,1})
        ends[2*i+j]=batch[i].row.read[j].r;
    render(batch,out,ends);

}
    // Bound the staging buffers to one range per worker. Only the offsets
    // are serialized. Record order is identical even on uneven pages.
struct Retained {
    int64_t gain=0;
    size_t modified=0,vetoed=0;
};
template<bool fuse=false,class Rows> Retained write_rows(size_t n,Outputs& out,const vector<int>& ends,Rows rows,bool original){
    Pool writer;
    Retained total;

    constexpr size_t step=1024;
    writer.run(8,[&]{
        S buf[2];
        Journal::Chunk bytes;
        while(!writer.stop){
            size_t ticket;
            {
                lock_guard<mutex> lock(writer.claims);
                if(writer.issued*step>=n)return;
                ticket=writer.issued++;
            }
            buf[0].clear();buf[1].clear();
            size_t first=ticket*step,last=min(n,first+step);
            auto view=rows(first,last,bytes);
            Retained part;

            for(size_t i=first;i<last;++i){
                const auto& entry=view(i);
                bool restore=original;
                if constexpr(fuse){
                    restore=veto(entry.row,ends[2*i],ends[2*i+1]);
                    part.vetoed+=restore;
                }

                for(int j:{0,1}){
                    const auto &m=entry.row.read[j];auto &f=entry.format[j];auto &b=buf[j];
                    int e=restore?m.r:ends[2*i+j];
                    if constexpr(fuse){
                        part.gain+=int64_t(e)-m.r;
                        part.modified+=e!=m.r;
                    }

                    require(e>m.l && e<=int(m.s.size()),"invalid adaptive endpoint");
                    V plus=entry.separator[j];
                    if(!plus.empty() && m.l){
                        auto sf=field(f.first,";s=",f.first.rfind(" FQT=v1;"));
                        b+=f.first.substr(0,sf.first);
                        number(b,size_t(m.a)+m.l);
                        b+=f.first.substr(sf.second);
                    }else b+=f.first;
                    number(b,size_t(m.a)+e);
                    if(plus.empty()){
                        auto tag=f.second.find('\n');
                        require(tag!=V::npos,"missing saved separator");
                        b+=f.second.substr(0,tag+1);plus=f.second.substr(tag+1);
                    }else{
                        b+=f.second;b+='\n';
                    }
                    b+=m.s.substr(m.l,e-m.l);b+='\n';
                    b+=plus;b+='\n';b+=m.q.substr(m.l,e-m.l);b+='\n';
                }
            }
            size_t x,y;
            writer.commit(ticket,[&]{
                x=out.a;y=out.b;out.a+=buf[0].size();out.b+=buf[1].size();
                if constexpr(fuse){
                    total.gain+=part.gain;
                    total.modified+=part.modified;
                    total.vetoed+=part.vetoed;
                }

            });
            out.x.put(buf[0],x);out.y.put(buf[1],y);
        }
    });
    return total;
}

void render(vector<Entry>& batch,Outputs& out,const vector<int>& ends){
    write_rows(batch.size(),out,ends,[&](size_t,size_t,Journal::Chunk&){
        return [&](size_t i)->const Entry&{return batch[i];};
    },false);
}

// Predict a useful interval of marginal prices from a bounded prefix. The
// prediction only chooses storage. Accept it only with a proof about the
// *whole library*. A miss replays the original on-disk selector verbatim.
class PriceBand {
    static constexpr size_t capacity=524288; // 12 MiB on x86-64
    vector<Block> band;
    size_t count=0;
    double low=0,high=0,below=0;
    bool started=false,failed=false,above=false;
    static bool ordered(const Block& a,const Block& b){return a.rate()<b.rate();}
    static void take(const Block& x,vector<int>& cuts){
        cuts[x.row]=max(cuts[x.row],x.end);
    }
    void add(const Block& b,vector<int>& cuts){
        const double r=b.rate();
        if(r<low){below+=b.sum;take(b,cuts);}
        else if(r>high)above=true;
        else if(band.size()<capacity)band.push_back(b);
        else failed=true;
    }
    void start(double target,vector<int>& cuts){
        started=true;
        sort(band.begin(),band.end(),ordered);
        double total=0,pivot=0;
        for(const auto& b:band){
            pivot=b.rate();total+=b.sum;
            if(total>target)break;
        }
        low=pivot*.8;high=pivot*1.25;
        // Compact in place, keeping ties intact. No insertion or reallocation.
        size_t used=0;
        for(const auto& b:band){
            if(b.rate()<low){below+=b.sum;take(b,cuts);}
            else if(b.rate()>high)above=true;
            else band[used++]=b;
        }
        band.resize(used);
    }
public:
    PriceBand(){band.reserve(capacity);}
    void feed(const vector<Block>& page,double target,vector<int>& cuts){
        if(failed)return;
        for(const auto& b:page){
            if(b.len<=0 || !(b.sum>=1e-100 && b.sum<=1e100) ||
               ++count>(uint64_t(1)<<38)){
                failed=true;return;
            }
            if(started)add(b,cuts);
            else if(band.size()<capacity)band.push_back(b);
            else {failed=true;return;}
        }
        if(!started&&count>=32768)start(target,cuts);
    }
    bool certify(double target,vector<int>& cuts){
        if(failed || !(target>=1e-100 && target<=1e100) ||
           !numeric_limits<double>::is_iec559 || fegetround()!=FE_TONEAREST)return false;
        if(!started)start(target,cuts);
        // Every original comparison tests a prefix of whole price ties.
        // Expanding its residual gives target minus accepted and trial
        // costs. Each coefficient contains at most 2*n+2 rounding factors
        // (positive sums, then subtractions). The prefix below has at most
        // n more. The cap and normal-range checks keep their relative error
        // far below this margin. See the accompanying error analysis.
        const double pad=64*numeric_limits<double>::epsilon()*(count+1)*target;
        if(!(below<target-pad))return false;
        sort(band.begin(),band.end(),ordered);
        for(size_t a=0,b;a<band.size();a=b){
            const auto price=band[a].rate();
            b=a;
            do {below+=band[b++].sum;} while(b<band.size()&&band[b].rate()==price);
            if(below>target+pad)return true;
            if(!(below<target-pad))return false;
            for(size_t k=a;k<b;++k)take(band[k],cuts);
        }
        // If larger prices were discarded we did not see the first rejection.
        return !above;
    }
};

static double tick(){
    return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();
}
// Both output streams remain private through the library-wide gain check.
// Only these two initially empty mate files may need to be rebuilt.
Retained finish_adaptive(Journal& journal,Outputs& out,const vector<int>& ends){
    const size_t n=journal.source.size();
    require(out.a==0&&out.b==0&&ends.size()==n*2,"nonempty adaptive destination");
    auto rows=[&](size_t a,size_t b,Journal::Chunk& bytes){
        journal.load(a,b,bytes);
        return [a,&journal,&bytes](size_t i){return journal.read(bytes,a,i,true);};
    };
    auto stats=write_rows<true>(n,out,ends,rows,false);
    if(stats.gain<=0 && stats.modified){
        require(!ftruncate(out.x.fd,0)&&!ftruncate(out.y.fd,0),"reset private mates");
        out.a=out.b=0;
        write_rows(n,out,ends,rows,true);
    }
    return stats;
}
void emit_large(Journal& journal,Outputs& out){
    const auto t0=tick();
    double tg=0;
    bool certified=false;

    size_t n=journal.source.size();
    if(!n)return;
    require(n<size_t(INT_MAX/2),"too many pairs");
    vector<int> ends;
    {
        Model model;model.load();
        auto groups=journal.group();tg=tick();
        ends.resize(n*2);
        // Recreate every initial cut, vote and block in the same ticket
        // order if the narrow representation cannot certify the answer.
        auto compute=[&](auto collect){
            double budget=0;
            Pool pool;
            // Each worker can get one extra ticket ahead on average. A worker
            // owns its slot until publication. Only the worker publishing the
            // current head can retire tickets, in order, even during fallback.
            constexpr size_t workers=8, capacity=12;
            struct Page {
                vector<Block> blocks;
                double charge=0;
                bool ready=false;
            };
            array<Page,capacity> pages;
            const size_t tickets=(n+255)/256;
            pool.run(workers,[&]{
                Workspace ws;
                Journal::Chunk bytes;
                vector<Entry> other;
                vector<Journal::Chunk> backing;
                while(!pool.stop){
                    size_t ticket;
                    {
                        unique_lock<mutex> lock(pool.order);
                        pool.cv.wait(lock,[&]{
                            return pool.stop || pool.issued==tickets || pool.issued-pool.done<capacity;
                        });
                        if(pool.stop||pool.issued==tickets)return;
                        ticket=pool.issued++;
                    }
                    auto& page=pages[ticket%capacity];
                    auto& blocks=page.blocks;
                    const size_t first=ticket*256,last=min(first+256,n);
                    journal.load(first,last,bytes);
                    double charge=0;
                    blocks.clear();
                    for(size_t i=first;i<last;i++){
                        auto row=journal.read(bytes,first,i);
                        witnesses(groups,int(i),ws.links);
                        other.resize(ws.links.size());
                        if(backing.size()<other.size())backing.resize(other.size());
                        for(size_t k=0;k<ws.links.size();++k){
                            size_t id=ws.links[k].row;
                            if(id>=first&&id<last)other[k]=journal.read(bytes,first,id);
                            else{
                                journal.load(id,id+1,backing[k]);
                                other[k]=journal.read(backing[k],id,id);
                            }
                            ws.links[k].row=int(k);
                        }
                        for(int j:{0,1}){
                            const auto& mate=row.row.read[j];
                            ends[2*i+j]=mate.l+1;
                            votes(other,ws.links,mate,j,ws.obs);
                            frontier(blocks,int(2*i+j),mate,model,ws,charge);
                        }
                    }
                    page.charge=charge;
                    unique_lock<mutex> lock(pool.order);
                    page.ready=true;
                    if(ticket!=pool.done)continue;
                    while(!pool.stop && pool.done<pool.issued){
                        auto& head=pages[pool.done%capacity];
                        if(!head.ready)break;
                        // Hold done fixed while reducing. Nobody can reuse this
                        // slot or acquire the reducer role until it advances.
                        lock.unlock();
                        budget+=head.charge;
                        collect(head.blocks,budget*.95);
                        lock.lock();
                        head.ready=false;
                        const bool full=pool.issued-pool.done==capacity;
                        ++pool.done;
                        if(full)pool.cv.notify_all();
                    }
                }
            });
            return budget*.95;
        };
        bool proven;
        {
            PriceBand band;
            double target=compute([&](const auto& page,double limit){band.feed(page,limit,ends);});
            proven=band.certify(target,ends);certified=proven;
        }
        if(!proven){
            Prices prices;
            double target=compute([&](const auto& page,double){prices.append(page);});
            select_budget(prices,target,ends);
        }
    }
    const auto tw=tick();
    auto stats=finish_adaptive(journal,out,ends);
    cerr<<"trim_render n="<<n<<" gain="<<stats.gain<<" modified="<<stats.modified
        <<" vetoed="<<stats.vetoed<<" certified="<<certified
        <<" groups="<<tg-t0<<" prices="<<tw-tg<<" render="<<tick()-tw<<"\n";
}
}
