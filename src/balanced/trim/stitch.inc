// Input offsets are final after the last upstream reader exits. Produce
// disjoint output blocks. Save just the bytes that cross a stripe boundary.
namespace stitch {
struct Cut {size_t at,drop;V bytes;};
struct Run {size_t end,from;const char* literal;};
void finish(const fs::path& input,const fs::path& alternate,const File& src,
            const std::vector<Cut>& edits){
    if(edits.empty())return;
    std::vector<Run> runs;
    const size_t first=edits.front().at;
    size_t read=0,total=0,right=0,left=0;
    auto append=[&](size_t n,size_t from,const char* data){
        if(!n)return;
        require(n<=size_t(INT64_MAX)-total,"splice overflow");
        total+=n;runs.push_back({total,from,data});
    };
    for(const Cut& e:edits){
        require(e.at>=read && e.at<=src.size && e.drop<=src.size-e.at,"splice range");
        append(e.at-read,read,nullptr);
        append(e.bytes.size(),0,e.bytes.data());
        read=e.at+e.drop;
        if(total>read)right=std::max(right,total-read);
        else left=std::max(left,read-total);
    }
    append(src.size-read,read,nullptr);
    constexpr size_t step=256*1024;
    size_t workers=std::min<size_t>(8,1+(total-first)/step);
    const size_t drift=std::max(left,right);
    // For mixed shifts run forwards and protect the small preceding
    // window too. Large shifts still need a separate destination.
    const bool mixed=left&&right;
    const bool reverse=right&&!left;
    bool inplace=(!mixed||right<=step)&&drift<=2*1024*1024;
    // Insert-only output can always be filled from the end, in private.
    // At most seven old 2 MiB look-behinds worth of memory, even on large shifts.
    if(reverse && !inplace &&
       std::all_of(edits.begin(),edits.end(),[](const Cut& e){return e.drop==0;})){
        workers=std::min(workers,size_t(1)+size_t(7*2*1024*1024)/drift);
        inplace=true;
    }
    File dest(inplace?input:alternate,!inplace,inplace);
    size_t start=inplace?first:0;
    const size_t stride=(total-start+workers-1)/workers;
    if(inplace&&workers>1&&stride<drift)workers=1;
    auto lo=[&](size_t i){return workers==1?(i?total:start):std::min(total,start+i*stride);};
    struct Edge{size_t pos=0;S s,carry;};
    std::vector<Edge> edge(workers);
    if(inplace && drift)for(size_t i=0;i<workers;++i){
        size_t a=lo(i),b=lo(i+1);
        auto& v=edge[i];
        if(reverse&&i){v.pos=a-std::min(a,drift);if(v.pos<src.size)v.s.resize(std::min(a,src.size)-v.pos);}
        if(left&&i+1<workers&&b<src.size){v.pos=b;v.s.resize(std::min(src.size-b,left));}
        if(mixed&&i){
            auto pos=a-std::min(a,right);
            if(pos<src.size){
                v.carry.resize(std::min(a,src.size)-pos);
                src.get(v.carry.data(),v.carry.size(),pos);
            }
        }
        if(!v.s.empty())src.get(v.s.data(),v.s.size(),v.pos);
    }
    Pool team;
    std::atomic<size_t> claim{0};
    team.run(static_cast<unsigned>(workers),[&]{
        size_t i=claim++;
        auto& saved=edge[i];S buf(step,'\0');
        const size_t a=lo(i),b=lo(i+1);
        auto copy=[&](char* out,size_t from,size_t n,size_t p){
            if(!inplace){src.get(out,n,from);return;}
            auto side=[&](size_t k){
                require(from>=saved.pos && from-saved.pos<=saved.s.size() &&
                        k<=saved.s.size()-(from-saved.pos),"splice boundary");
                std::memcpy(out,saved.s.data()+(from-saved.pos),k);out+=k;from+=k;n-=k;
            };
            if(mixed && from<p){
                auto base=p-std::min(p,right);
                size_t k=std::min(n,p-from);
                require(from>=base&&from-base<=saved.carry.size()&&
                        k<=saved.carry.size()-(from-base),"carry boundary");
                std::memcpy(out,saved.carry.data()+(from-base),k);out+=k;from+=k;n-=k;
            }
            if(n && i && from<a)side(std::min(n,a-from));
            if(n && (from<b||i+1==workers)){
                auto k=i+1==workers?n:std::min(n,b-from);
                src.get(out,k,from);out+=k;from+=k;n-=k;
            }
            if(n)side(n);
        };
        // Positive shifts run from high to low, negative from low to high.
        // Gather a complete block before writing anything into its interval.
        for(size_t done=0;done<b-a&&!team.stop;){
            auto n=std::min(step,b-a-done),p=reverse?b-done-n:a+done;
            size_t end=p+n,cursor=p;
            auto run=std::upper_bound(runs.begin(),runs.end(),p,
                [](size_t x,const Run& r){return x<r.end;});
            while(cursor<end){
                require(run!=runs.end(),"splice plan ended early");
                auto base=run==runs.begin()?0:(run-1)->end;
                auto k=std::min(run->end,end)-cursor;
                char* dst=buf.data()+(cursor-p);
                if(run->literal)std::memcpy(dst,run->literal+(cursor-base),k);
                else copy(dst,run->from+(cursor-base),k,p);
                cursor+=k;++run;
            }
            if(inplace&&mixed&&end<b){
                // Save the next block's look-behind before this block overwrites it.
                require(n>=right,"short nonterminal block");
                size_t from=end-right;
                saved.carry.resize(from<src.size?std::min(right,src.size-from):0);
                if(!saved.carry.empty())src.get(saved.carry.data(),saved.carry.size(),from);
            }
            dest.put(V(buf.data(),n),p);done+=n;
        }
    });
    if(inplace&&total<src.size)require(ftruncate(dest.fd,total)==0,"truncate stitched stream");
    struct stat info{};
    require(!fstat(dest.fd,&info)&&size_t(info.st_size)==total,"splice length");
    dest.finish();
    std::cerr<<"output_once file="<<input.filename().string()<<" edits="<<edits.size()
             <<" right="<<right<<" left="<<left<<" inplace="<<inplace<<"\n";
}
}
