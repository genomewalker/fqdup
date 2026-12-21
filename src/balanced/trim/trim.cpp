#include <cstdlib>
#include <cstring>
static const bool write_decisions=[]{
  const auto* flag=std::getenv("FQ_PRIVATE_SKIP_REPORT");
  return !flag || std::strcmp(flag,"1")!=0;
}();
#include <future>
#include <new>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <cfenv>
#include <climits>
#include <map>
#include <sstream>
#include <immintrin.h>
#include <array>
#include <cmath>
#include <memory>
#include <fstream>
#include "protect.hpp"
#include "backing.hpp"
namespace original {
using View=std::string_view;
struct Record {View seq,qual;};
#include "veto.inc"
}
// H4 mate-only Mott 0.01. Keep Mott as the fallback and disposition oracle. Publish only changed
// streams into a new staging directory. The caller owns the original files.
#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <charconv>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <deque>
#include <fcntl.h>
#include <filesystem>
#include <iostream>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <unordered_map>
#include <utility>
#include <vector>

#include "foresight.hpp"
namespace {
namespace fs = std::filesystem;
using V = std::string_view;
using S = std::string;
using Span = std::pair<size_t,size_t>;
void require(bool ok,const char *reason) {
    if (!ok) throw std::runtime_error(reason);
}

struct File {
    int fd;
    size_t size=0;
    explicit File(const fs::path& path,bool create=false,bool patch=false) :
        fd(open(path.c_str(),create ? O_CREAT|O_EXCL|O_WRONLY : (patch?O_WRONLY:O_RDONLY),0666)) {
        if(fd<0) throw std::runtime_error(path.string()+": "+strerror(errno));
        struct stat st{};
        require(fstat(fd,&st)==0 && S_ISREG(st.st_mode),"expected regular staged file");
        size=st.st_size;
    }
    File(const File&)=delete;
    ~File(){if(fd>=0)close(fd);}
    void finish(){int n=fd;fd=-1;require(close(n)==0,"close output");}
    void get(char *dst,size_t n,size_t pos) const {
        while(n){
            auto count=pread(fd,dst,n,pos);
            if(count<0&&errno==EINTR)continue;
            require(count>0,"short read");
            n-=count;pos+=count;dst+=count;
        }
    }
    void put(V data,size_t pos)const {
        while(!data.empty()){
            auto n=pwrite(fd,data.data(),data.size(),pos);
            if(n<0&&errno==EINTR)continue;
            require(n>0,"write output");data.remove_prefix(n);pos+=n;
        }
    }
};

struct Raw {
    S bytes;
    std::vector<size_t> ends;
    V line(size_t i)const{
        size_t a=i?ends[i-1]:0;
        return V(bytes).substr(a,ends[i]-a-1);
    }
};
// Exactly one claimant reads the next 1024 pairs. Store offsets, not strings.
struct Source {
    File in;
    std::vector<char> buffer=std::vector<char>(512*1024);
    size_t start=0,end=0,offset=0;
    explicit Source(const fs::path& f):in(f){}
    size_t next(Raw& block){
        constexpr size_t lines=4*1024;
        block.bytes.clear();block.ends.clear();block.ends.reserve(lines);
        while(block.ends.size()<lines){
            if(start==end){
                if(offset==in.size)break;
                start=0;end=std::min(buffer.size(),in.size-offset);
                in.get(buffer.data(),end,offset);offset+=end;
            }
            const char *from=buffer.data()+start,*to=buffer.data()+end,*p=from;
            while(p!=to&&block.ends.size()<lines){
                auto q=static_cast<const char*>(std::memchr(p,'\n',to-p));
                if(!q){p=to;break;}
                p=q+1;
                block.ends.push_back(block.bytes.size()+size_t(p-from));
            }
            block.bytes.append(from,p-from);start+=p-from;
        }
        require(block.ends.size()%4==0 && (block.bytes.empty() ||
                (!block.ends.empty()&&block.ends.back()==block.bytes.size())),"incomplete H4 FASTQ");
        return block.ends.size()/4;
    }
};

V identifier(V h){
    h.remove_prefix(1);
    auto end=h.find(' ');
    if(end!=V::npos)h=h.substr(0,end);
    end=h.find('\t');if(end!=V::npos)h=h.substr(0,end);
    if(h.size()>2 && h[h.size()-2]=='/' && (h.back()=='1'||h.back()=='2'))h.remove_suffix(2);
    return h;
}
Span field(V h,V key,size_t tag){
    auto start=h.find(key,tag);require(start!=V::npos,"missing FQT field");
    start+=key.size();
    size_t end=start;
    while(end<h.size()&&h[end]!=';'&&h[end]!=' '&&h[end]!='\t')++end;
    return {start,end};
}
size_t numeric(V h,Span s){
    size_t n=0;auto p=h.data();
    auto r=std::from_chars(p+s.first,p+s.second,n);
    require(r.ec==std::errc{}&&r.ptr==p+s.second,"invalid FQT integer");return n;
}
void number(S& dst,size_t x){
    char b[32];auto result=std::to_chars(b,b+sizeof b,x);
    require(result.ec==std::errc{},"FQT overflow");dst.append(b,result.ptr);
}
struct Record {
    V h,s,plus,q;
    size_t tag,start;
    Span sf,ef;
    Record(const Raw& b,size_t i,size_t expected):h(b.line(i)),s(b.line(i+1)),
        plus(b.line(i+2)),q(b.line(i+3)),tag(h.rfind(" FQT=v1;")){
        require(h.size()>1&&h[0]=='@'&&!plus.empty()&&plus[0]=='+'&&s.size()==q.size()&&tag!=V::npos,"malformed H4 record");
        size_t mate=numeric(h,field(h,";m=",tag));
        sf=field(h,";s=",tag);ef=field(h,";e=",tag);
        start=numeric(h,sf);size_t stop=numeric(h,ef);
        require((mate==1||mate==2)&&(!expected||expected==mate)&&sf.second<=ef.first&&stop>=start&&stop-start==s.size(),"invalid mate/span");
    }
    void append(S& out,Span span,bool newOrphan=false)const{
        auto [l,r]=span;
        size_t prev=0;
        if(newOrphan){
            auto ch=field(h,";ch=",tag);require(ch.second<=sf.first,"FQT order");
            out.append(h.substr(0,ch.first));out.append("orphan");prev=ch.second;
        }
        if(l||r!=s.size()){
            out.append(h.substr(prev,sf.first-prev));number(out,start+l);
            out.append(h.substr(sf.second,ef.first-sf.second));number(out,start+r);
            prev=ef.second;
        }
        out.append(h.substr(prev));out+='\n';
        out.append(s.substr(l,r-l));out+='\n';out.append(plus);out+='\n';
        out.append(q.substr(l,r-l));out+='\n';
    }
};
struct Mott {
    std::array<double,94> fp{};
    std::array<int64_t,94> fixed{};
    Mott(){for(int i=0;i<94;i++){
        fp[i]=std::pow(10.,-std::max(3,i)/10.);
        fixed[i]=int64_t(std::ldexp(fp[i],48));
    }}
    template<class T,class R> Span select(const R& r,const std::array<T,94>& e,T budget) const{
        T sum=0,best=0;size_t left=0;Span keep{};
        for(size_t i=0;i<r.q.size();i++){
            unsigned index=static_cast<unsigned char>(r.q[i])-33u;
            require(index<94,"invalid quality");
            sum+=budget-e[r.s[i]=='N'?0:index];
            if(sum>best){best=sum;keep={left,i+1};}
            else if(sum<0){sum=0;left=i+1;}
        }
        return keep;
    }
    Span operator()(const Record& r)const{
        return r.s.size()<=32767?select(r,fixed,int64_t(std::ldexp(.01,48))):select(r,fp,.01);
    }
};

// Claims are short and commits stay in input order. Offset reservation, not
// file writing, is serialized. Never publish files if any worker fails.
struct Pool {
    std::mutex claims,order;
    std::condition_variable cv;
    size_t issued=0,done=0;
    std::exception_ptr failure;
    std::atomic<bool> stop{false};
    template<class Commit> void commit(size_t n,Commit f){
        std::unique_lock<std::mutex> l(order);
        cv.wait(l,[&]{return stop||n==done;});
        if(stop)throw std::runtime_error("parallel trim cancelled");
        f();++done;l.unlock();cv.notify_all();
    }
    void fail(){
        std::lock_guard<std::mutex> l(order);
        if(!failure)failure=std::current_exception();
        stop=true;cv.notify_all();
    }
    template<class Work> void run(unsigned count,Work work){
        std::vector<std::thread> team;
        auto execute=[&]{try{work();}catch(...){fail();}};
        try{for(unsigned i=1;i<count;i++)team.emplace_back(execute);execute();}
        catch(...){fail();}
        for(auto& t:team)t.join();
        if(failure)std::rethrow_exception(failure);
        require(issued==done,"ticket mismatch");
    }
};
#include "short_join.hpp"
#include "mask.inc"
#include "stitch.inc"
#include "junction.inc"
#include <utility>
#include "stable.inc"
// FASTQ names are not unique. An occurrence in an original output stream
// identifies a decision even if another pair has the exact same header.
struct Action {size_t ordinal;V name,value;};
struct Change {V value;unsigned channel;};
struct Changes {
    std::deque<S> names;
    std::unordered_map<V,Change> map;
    std::array<std::vector<Action>,2> ordered;
    size_t used=0;
    size_t size()const{return ordered[0].size()+ordered[1].size();}
    void assign(Action edit,unsigned channel){
        auto& pending=ordered[channel];
        require(pending.empty()||pending.back().ordinal<edit.ordinal,"unordered trim action");
        auto it=map.find(edit.name);
        if(it==map.end()){
            names.emplace_back(edit.name);
            it=map.emplace(names.back(),Change{edit.value,channel}).first;
        }
        // Never keep a view of the worker's input buffer.
        edit.name=it->first;
        pending.push_back(edit);
    }
    const Change* lookup(V id) const {
        auto it=map.find(id);return it==map.end()?nullptr:&it->second;
    }
};

struct Outputs {
    File x,y,o;
    size_t a=0,b=0,c=0;
    explicit Outputs(const fs::path& p):x(p/"r1.fq",true),y(p/"r2.fq",true),o(p/"orphan.fq",true){}
    void closeAll(){x.finish();y.finish();o.finish();}
};
#include "sieve.inc"
static bool prefetch_votes=false;
#include "stream_dirty.inc"

#include "ordered_joins.inc"
#include "impl.inc"
void finished_outcomes(const fs::path&,const fs::path&,Changes&);
void trim(const fs::path& src,const fs::path& dst,Outputs& out,Changes& changes,const Mott& choose,junction::Journal& adds,junction::Index& shortindex,bool notify){
    const double t_begin=adaptive::tick();
    std::vector<Ref> candidates;
    std::vector<recovery::Hit> hits;
    {
        recovery::Sieve sieve(fs::file_size(src/"unmerged.refs")/sizeof(recovery::JournalRow));
        candidates=dirty_index(src,sieve);
        hits=recovery::repeats(src,sieve);
    }
    const auto t_index=adaptive::tick();
    double resolver_stall=0,gather_early=0;
    size_t reserved=0;
    bool concurrent=false;
    auto wait=[&](const supported::VoteWindow& votes){
        concurrent=votes.active;
        reserved=votes.rows.size();
        const auto start=adaptive::tick();
        gather_early=start-t_index;
        // Calls is atomically published only after the mate writer succeeds.
        auto calls=src.parent_path()/"calls";
        while(::access(calls.c_str(),F_OK)!=0){
            require(errno==ENOENT,"mate completion status");
            ::usleep(1000);
        }
        finish_votes(src,candidates,votes);
        resolver_stall=adaptive::tick()-start;
    };
    recovery::Capture capture{hits};


    File raw1(fs::canonical(src.parent_path()/"in1.fq")),raw2(fs::canonical(src.parent_path()/"in2.fq"));
    std::vector<adaptive::Entry> batch;
    std::atomic<size_t> restored{0};
    const double t_gather=adaptive::tick();
    auto plan=supported::decide(src,choose,shortindex,capture,wait,prefetch_votes);
#if defined(__GLIBC__)
    // Drop freed support-directory pages before growing the second index.
    if(plan.pages.size()>32)malloc_trim(0);
#endif
    const bool large=plan.pages.size()>32;std::unique_ptr<adaptive::Journal> journal;std::vector<adaptive::Page> storage;
    if(large){journal=std::make_unique<adaptive::Journal>();journal->reserve(plan.pages.size()*supported::block_size);}else{storage.resize(plan.pages.size());batch.reserve(plan.pages.size()*supported::block_size);}
    File a(src/"r1.fq"),b(src/"r2.fq");Source orphan(src/"orphan.fq");
    const double t_join=adaptive::tick();
    recovery::finalize_joins(plan,a,b,choose,shortindex,candidates,adds);
    if(notify)require(::write(STDOUT_FILENO,"R",1)==1,"insertion journal notification");
    const double t_recover=adaptive::tick();
    const auto ends=recovery::prepare(std::move(hits),plan,a,b,raw1,raw2,choose,shortindex,candidates);
    const double t_pages=adaptive::tick();
    Pool pool;
    pool.run(6,[&]{
        Raw x,y;
        S left,right,single;
        std::vector<Action> delta;
        while(!pool.stop){
            size_t ticket;
            {
                std::lock_guard<std::mutex> l(pool.claims);
                if(pool.issued==plan.pages.size())return;
                ticket=pool.issued++;
            }
            const auto& frame=*plan.pages[ticket];
            const size_t n=frame.records;
            supported::read_frame(frame,0,a,x);
            supported::read_frame(frame,1,b,y);
            std::vector<adaptive::Entry> staged;staged.reserve(n);
            adaptive::Journal::PageIndex refs;if(large)refs.reserve(n);
            adaptive::Page scratch;auto& page=large?scratch:storage[ticket];page.reserve(frame.bytes[0]+frame.bytes[1]);
            left.clear();right.clear();single.clear();delta.clear();
            auto hit=std::lower_bound(candidates.cbegin(),candidates.cend(),frame.offset[0],
                [](const Ref& p,uint64_t off){return p.offset<off;});
            auto proposal=shortindex.at(frame.offset[0]);
            auto extra=std::lower_bound(ends.begin(),ends.end(),frame.offset[0],
                [](auto& z,size_t off){return z.offset<off;});

            for(size_t j=0;j<4*n;j+=4){
                Record u(x,j,1),v(y,j,2);
                V id=identifier(u.h);require(identifier(v.h)==id,"mate ID mismatch");
                const auto& cut=frame.span[j/4];
                auto offset=frame.offset[0]+(j?x.ends[j-1]:0);
                while(hit!=candidates.cend()&&hit->offset<offset)++hit;
                auto p=proposal!=shortindex.end()&&proposal->left==offset?&*proposal++:nullptr;
                if(shortindex.joined(p)){
                    if(write_decisions)delta.push_back({ticket*supported::block_size+j/4,id,"merged"});
                    continue;
                }
                auto [l,r]=recovery::unmerged(u,v,cut,choose,hit!=candidates.cend()&&hit->offset==offset);
                bool ku=l.first<l.second,kv=r.first<r.second;
                if(ku&&kv){
                    if(large && (hit==candidates.cend()||hit->offset!=offset)
                       && (extra==ends.end()||extra->offset!=offset)
                       && refs.direct(u,v,l,r,offset,frame.offset[1]+(j?y.ends[j-1]:0)))continue;
                    const size_t left_start=left.size(),right_start=right.size();
                    u.append(left,l);v.append(right,r);
                    while(hit!=candidates.cend()&&hit->offset<offset)++hit;
                    while(hit!=candidates.cend()&&hit->offset==offset){
                        const Ref& item=*hit++;
                        auto x=untouched(raw1,item.a),y=untouched(raw2,item.b);
                        if(x.s.size()>255||y.s.size()>255||u.start+l.second>x.s.size()||v.start+r.second>y.s.size())continue;
                        if(x.s.compare(u.start+l.first,l.second-l.first,u.s.substr(l.first,l.second-l.first))==0||
                           y.s.compare(v.start+r.first,r.second-r.first,v.s.substr(r.first,r.second-r.first))==0)continue;
                        for(size_t i=l.first;i<l.second;++i){
                        const auto j=i+u.start;
                        if(u.s[i]==x.s[j]||u.s[i]=='N'||x.s[j]=='N')continue;
                        const original::Record a0{x.s,x.q},b0{y.s,y.q};
                        const size_t span=original::pair_veto(a0,b0,j);
                        if(!span)continue;
                        const size_t p=span-j-1;
                        if(p<v.start+r.first||p>=v.start+r.second)continue;
                        const size_t k=p-v.start;
                        if(u.s[i]!=raw_rc(v.s[k])||original::pair_veto(b0,a0,p)!=span)continue;
                        auto update=[](S& dst,const Record& z,Span span,size_t j,char base,char q){
                            const size_t n=span.second-span.first;
                            const size_t quality=dst.size()-n-1+(j-span.first);
                            const size_t site=quality-n-z.plus.size()-2;
                            require(dst[site]==z.s[j]&&dst[quality]==z.q[j],"late pair site");
                            dst[site]=base;dst[quality]=std::min({dst[quality],q,char(53)});
                        };
                        update(left,u,l,i,x.s[j],x.q[j]);update(right,v,r,k,y.s[p],y.q[p]);
                        ++restored;
                        }
                    }
                    if(extra!=ends.end()&&extra->offset==offset){
                        const auto t=extra->read();
                        recovery::append_ends(left,left_start,u,l,t[0],t[1]);
                        recovery::append_ends(right,right_start,v,r,t[2],t[3]);
                        ++extra;
                    }
                    auto &e=staged.emplace_back();
                    adaptive::capture(page,e,0,u,left,left_start);
                    adaptive::capture(page,e,1,v,right,right_start);
                    if(large)refs.add(e,u,v,offset,frame.offset[1]+(j?y.ends[j-1]:0));
                }
                else{
                    if(write_decisions)delta.push_back({ticket*supported::block_size+j/4,id,ku||kv?"orphan":"dropped"});
                    if(ku)u.append(single,l,true);else if(kv)v.append(single,r,true);
                }
            }
            size_t io;
            pool.commit(ticket,[&]{
                require(extra==ends.end()||extra->offset>=frame.offset[0]+frame.bytes[0],"unconsumed end extension");
                require(proposal==shortindex.end()||proposal->left>=frame.offset[0]+frame.bytes[0],"invalid short-join offset");
                for(auto e:delta)changes.assign(e,0u);
                io=out.c;out.c+=single.size();
                if(large){plan.pages[ticket].reset();journal->append(refs);}else for(auto& row:staged)batch.emplace_back(std::move(row));
            });
            out.o.put(single,io);
        }
    });
    const double t_model=adaptive::tick();
    // Every disposition is fixed. Endpoint selection only writes paired
    // FASTQ. Do not retain orphan records across endpoint computation.
    {
    // The oracle emits orphans from split pairs first, then original orphans.
    Raw x;
    S single;
    size_t ordinal=0;
    while(size_t n=orphan.next(x)){
        single.clear();
        for(size_t j=0;j<4*n;j+=4){
            Record r(x,j,0);Span span=choose(r);
            if(span.first<span.second)r.append(single,span);
            else if(write_decisions)changes.assign({ordinal,identifier(r.h),"dropped"},1u);
            ++ordinal;
        }
        out.o.put(single,out.c);out.c+=single.size();
    }
    }
    std::future<double> report;
    if(write_decisions && prefetch_votes && changes.size()){
        report=std::async(std::launch::async,[&src,&dst,&changes]{
            const double start=adaptive::tick();
            finished_outcomes(src,dst,changes);
            return adaptive::tick()-start;
        });
    }
    const auto candidate_count=candidates.size();

    if(large){
        plan.pages.clear();
        std::vector<Ref>().swap(candidates);
        journal->input[0]=&a;journal->input[1]=&b;
        adaptive::emit_large(*journal,out);
    }else adaptive::emit(batch,out);
    std::cerr<<"trim_stages index="<<t_index-t_begin<<" early="<<gather_early<<" overlap="<<concurrent<<" reserved="<<reserved<<" vote_join="<<resolver_stall<<" gather="<<t_join-t_gather-resolver_stall
        <<" joins="<<t_recover-t_join<<" recovery="<<t_pages-t_recover
        <<" pages="<<t_model-t_pages<<" model="<<adaptive::tick()-t_model<<"\n";
    std::cerr<<"raw_agreement paired="<<restored.load()<<" candidates="<<candidate_count<<'\n';
    if(report.valid()){const double seconds=report.get();std::cerr<<"trim_json time="<<seconds<<"\n";}

}

// For canonical H4 JSON, align byte slices to the next record. A slice can
// include the end of one long record. No whole-library line directory.
size_t next_line(const File& in,size_t boundary){
    if(!boundary||boundary>=in.size)return std::min(boundary,in.size);
    char b[2048];
    size_t i=boundary-1;
    while(i<in.size){
        size_t n=std::min(sizeof b,in.size-i);
        in.get(b,n,i);
        auto p=static_cast<const char*>(std::memchr(b,'\n',n));
        if(p)return i+size_t(p-b)+1;
        i+=n;
    }
    throw std::runtime_error("incomplete H4 outcome");
}

// H4 emits printable ASCII headers. Quoted and escaped bytes refer to the
// decoded FASTQ name. Decoding only changed rows keeps comments out of the key.
bool same_name(V row,V target){
    S header;
    for(size_t p=foresight::prefix.size();p<row.size();++p){
        char ch=row[p];
        if(ch=='"')return !header.empty()&&header[0]=='@'&&identifier(header)==target;
        if(ch=='\\'){
            require(++p<row.size(),"short header escape");
            ch=row[p];
            require(ch=='\\'||ch=='"'||ch=='/',"unexpected header escape");
        }
        header.push_back(ch);
    }
    throw std::runtime_error("incomplete outcome header");
}
struct Patch {size_t start,first,last;unsigned channel;V after;};
void outcomes(const fs::path& src,const fs::path& dst,Changes& changes){
    if(!changes.size())return;
    File in(src/"outcomes.jsonl"),out(dst/"outcomes.jsonl",true);
    constexpr size_t step=1024*1024;
    constexpr V prefix=foresight::prefix,field=foresight::field;
    Pool pool;
    size_t position=0;
    std::array<size_t,2> seen{},next{};
    pool.run(6,[&]{
        std::vector<char> buf;
        std::vector<Patch> rows;
        S updated;
        while(!pool.stop){
            size_t ticket;
            {std::lock_guard<std::mutex> l(pool.claims);
             if(pool.issued*step>=in.size)return;
             ticket=pool.issued++;}
            size_t start=next_line(in,ticket*step);
            size_t finish=next_line(in,(ticket+1)*step);
            buf.resize(finish-start);
            in.get(buf.data(),buf.size(),start);
            V all=buf.empty()?V{}:V(buf.data(),buf.size());
            rows.clear();
            for(size_t p=0;p<all.size();){
                size_t nl=all.find('\n',p);
                require(nl!=V::npos,"missing JSON newline");
                auto row=all.substr(p,nl-p);
                require(row.substr(0,prefix.size())==prefix&&row.size()>prefix.size()&&row[prefix.size()]=='@',"unexpected H4 JSON");
                const size_t key=row.rfind(field);
                require(key!=V::npos&&key+field.size()+2<=row.size()&&row.substr(row.size()-2)=="\"}","missing outcome");
                const size_t a=key+field.size(),b=row.size()-2;
                V kind=row.substr(a,b-a);
                if(kind=="unmerged"||kind=="orphan"){
                    unsigned c=kind=="orphan";
                    if(!changes.ordered[c].empty())rows.push_back({p,p+a,p+b,c,{}});
                }else require(kind=="merged"||kind=="dropped"||kind=="discarded","unexpected H4 outcome");
                p=nl+1;
            }
            size_t offset,length=all.size(),applied=0;
            pool.commit(ticket,[&]{
                offset=position;
                for(auto& row:rows){
                    const auto c=row.channel;
                    const auto& pending=changes.ordered[c];
                    size_t ordinal=seen[c]++;
                    if(next[c]==pending.size()||pending[next[c]].ordinal!=ordinal)continue;
                    const auto& action=pending[next[c]++];
                    require(same_name(all.substr(row.start,row.first-row.start),action.name),"trim action ID mismatch");
                    row.after=action.value;
                    length=length-(row.last-row.first)+row.after.size();
                    ++applied;
                }
                changes.used+=applied;
                position+=length;
            });
            if(!applied){out.put(all,offset);continue;}
            updated.clear();updated.reserve(length);
            size_t cursor=0;
            for(const auto& row:rows)if(!row.after.empty()){
                updated.append(all.substr(cursor,row.first-cursor));updated.append(row.after);
                cursor=row.last;
            }
            updated.append(all.substr(cursor));require(updated.size()==length,"outcome prefix sum");
            out.put(updated,offset);
        }
    });
    require(changes.used==changes.size(),"unmatched changed outcome");out.finish();
}
#include "validate.inc"
}
int main(int argc,char** argv){
    try{
        require(argc==3 || (argc==4 && (V(argv[3])=="--attested"||V(argv[3])=="--pipeline")),"usage: trim PRIVATE_H4_DIR NEW_OVERLAY_DIR");
        fs::path src=argv[1],dst=argv[2];
        require(fs::create_directory(dst),"new trim directory required");
        prefetch_votes=argc==4&&V(argv[3])=="--pipeline";
        Changes changes;Outputs out(dst);

        junction::Index shortindex(src,argc==4);
        junction::Journal adds(dst,shortindex);
        trim(src,dst,out,changes,Mott{},adds,shortindex,argc==4);
        out.closeAll();
        if(write_decisions && !prefetch_votes){
            if(argc==4)finished_outcomes(src,dst,changes);
            else outcomes(src,dst,changes);
        }
        if(write_decisions)std::cerr<<"mate_disposition_changes="<<changes.used<<'\n';
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
    return 0;
}
