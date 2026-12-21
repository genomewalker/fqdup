// An R1 sequence mismatch can enter via the original emission, a deferred
// family vote, or the final mate resolver. Only these rows need raw access.
// Monotone join of header/sequence byte positions to original spool offsets.
struct Ref { uint64_t offset,a,b; };
void load_call_offsets(const fs::path& src,std::vector<uint64_t>& marks){
    std::ifstream calls(src.parent_path()/"calls");
    require(bool(calls),"mate calls");
    S line;
    while(std::getline(calls,line)){
        auto p=line.rfind(' ');uint64_t value=0;
        require(p!=S::npos,"missing mate call offset");
        const auto end=line.data()+line.size();
        auto parsed=std::from_chars(line.data()+p+1,end,value);
        require(parsed.ec==std::errc{}&&parsed.ptr==end,"bad mate call offset");
        marks.push_back(value);
    }
    require(calls.eof()&&!calls.bad(),"mate calls read");
}
// The resolver reports exact R1 row starts. Each refers to one of the
// two strictly sorted journals already checked in dirty_index.
template<class Record,class Decode>
bool find_vote(const File& file,uint64_t mark,Ref& result,Decode decode){
    size_t lo=0,hi=file.size/sizeof(Record);
    while(lo<hi){
        size_t mid=lo+(hi-lo)/2;
        Record row;
        file.get(reinterpret_cast<char*>(&row),sizeof row,mid*sizeof row);
        auto ref=decode(row);
        if(ref.offset==mark){result=ref;return true;}
        if(ref.offset<mark)lo=mid+1;else hi=mid;
    }
    return false;
}
void finish_votes(const fs::path& src,std::vector<Ref>& keys,const supported::VoteWindow& votes){
    std::vector<uint64_t> marks;
    load_call_offsets(src,marks);
    if(votes.active)for(auto mark:marks)require(votes.contains(mark),"call outside reserved rows");
    if(marks.empty())return;
    std::sort(marks.begin(),marks.end());
    marks.erase(std::unique(marks.begin(),marks.end()),marks.end());
    File paired(src/"unmerged.refs"),aux(src/"late.x");
    auto order=[](const Ref& a,const Ref& b){return a.offset<b.offset;};
    const auto old=keys.size();
    for(auto offset:marks){
        Ref ref{};
        require(find_vote<recovery::JournalRow>(paired,offset,ref,[](const auto& r){
                    return Ref{r[4],r[2],r[3]};
                })||find_vote<Ref>(aux,offset,ref,[](Ref r){return r;}),"unknown vote offset");
        keys.push_back(ref);
    }
    std::inplace_merge(keys.begin(),keys.begin()+old,keys.end(),order);
    keys.erase(std::unique(keys.begin(),keys.end(),[](Ref a,Ref b){
        return a.offset==b.offset;
    }),keys.end());
}
std::vector<Ref> dirty_index(const fs::path& src,recovery::Sieve& sieve){
    std::vector<uint64_t> marks;
    auto read=[&](const char* path,auto row,auto add){
        std::ifstream in(src/path,std::ios::binary);
        require(bool(in),"agreement journal");
        while(in.read(reinterpret_cast<char*>(&row),sizeof row))add(row);
        require(in.eof()&&!in.bad()&&in.gcount()==0,"agreement journal extent");
    };
    read("late.p",uint64_t{},[&](uint64_t p){marks.push_back(p);});
    read("vote.dirty",std::array<uint64_t,2>{},[&](auto x){
        require(x[0]==2||x[0]==3,"vote channel");
        if(x[0]==2)marks.push_back(x[1]);
    });
    if(!prefetch_votes)load_call_offsets(src,marks);

    std::sort(marks.begin(),marks.end());
    std::vector<Ref> keys;
    std::ifstream aux(src/"late.x",std::ios::binary);
    require(bool(aux),"late index");
    Ref extra{},prev{};static_assert(sizeof(Ref)==24);
    auto next=[&](){
        if(aux.read(reinterpret_cast<char*>(&extra),sizeof extra))return true;
        require(aux.eof()&&!aux.bad()&&aux.gcount()==0,"late index extent");return false;
    };
    bool more=next(),seen=false;
    auto mark=marks.cbegin();
    auto finish=[&](uint64_t end){
        if(mark==marks.cend()||*mark>=end)return;
        require(seen&&*mark>=prev.offset,"late mark");
        keys.push_back(prev);
        while(mark!=marks.cend()&&*mark<end)++mark;
    };
    auto push=[&](Ref row){
        require(!seen||row.offset>prev.offset,"late offset order");
        finish(row.offset);prev=row;seen=true;
    };
    read("unmerged.refs",std::array<uint64_t,6>{},[&](auto r){
        sieve.observe(r);
        while(more&&extra.offset<r[4]){push(extra);more=next();}
        push({r[4],r[2],r[3]});
    });
    while(more){push(extra);more=next();}
    finish(fs::file_size(src/"r1.fq"));
    require(mark==marks.cend(),"unmatched mark");
    return keys;
}
struct Unmodified {S s,q;};
Unmodified untouched(const File& file,uint64_t offset){
    char buf[1024];S big;
    backing::Record saved;
    for(;;){
        char* dest=big.empty()?buf:big.data();
        size_t cap=big.empty()?sizeof buf:big.size();
        auto n=pread(file.fd,dest,cap,offset);
        if(n<0&&errno==EINTR)continue;
        require(n>0,"raw read");
        V s(dest,size_t(n));
        if(!backing::coded(s)||backing::complete(s)){
            V raw=saved.materialize(s);
            auto h=raw.find('\n'),e=raw.find('\n',h+1),p=raw.find('\n',e+1),q=raw.find('\n',p+1);
            if(h!=V::npos&&e!=V::npos&&p!=V::npos&&q!=V::npos){
                require(raw[0]=='@'&&raw[e+1]=='+'&&q-p==e-h,"invalid original");
                return {S(raw.substr(h+1,e-h-1)),S(raw.substr(p+1,q-p-1))};
            }
        }
        require(size_t(n)==cap&&cap<=SIZE_MAX/2,"short original");big.resize(cap*2);
    }
}
