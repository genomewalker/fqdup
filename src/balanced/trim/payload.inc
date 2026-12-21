// Workers build independent append-only slabs. An entry cannot cross a
// slab. Positions in a slab stay valid across moves and the final sort.
struct PartView{V seq,qual;};
struct Entry{
    size_t offset;
    const char* data;
    std::array<PartView,4> read()const{
        std::array<PartView,4> out;
        const char* p=data+4;
        for(size_t i=0;i<4;++i){
            size_t n=static_cast<unsigned char>(data[i]);
            out[i]={V(p,n),V(p+n,n)};
            p+=2*n;
        }
        return out;
    }
};
class Patches{
    static constexpr size_t capacity=65536;
    std::vector<std::unique_ptr<char[]>> pages;
    size_t used=capacity;
    std::vector<Entry> index;
public:
    size_t bases=0;
    auto begin()const{return index.begin();}
    auto end()const{return index.end();}
    size_t size()const{return index.size();}
    void sort(){
        std::sort(index.begin(),index.end(),[](auto& a,auto& b){return a.offset<b.offset;});
    }
    void push_back(const ChangeSet& z){
        static_assert(limit<=255&&4+8*limit<capacity);
        size_t n=0;
        for(const auto& part:z.parts){
            require(part.seq.size()==part.qual.size()&&part.seq.size()<=limit,"invalid extension");
            n+=part.seq.size();
        }
        const size_t bytes=4+2*n;
        if(bytes>capacity-used){
            pages.emplace_back(std::unique_ptr<char[]>(new char[capacity]));
            used=0;
        }
        char* dest=pages.back().get()+used;
        char* p=dest+4;
        for(size_t i=0;i<4;++i){
            const auto& part=z.parts[i];
            const size_t k=part.seq.size();
            dest[i]=static_cast<char>(k);
            if(!k)continue;
            std::memcpy(p,part.seq.data(),k);
            std::memcpy(p+k,part.qual.data(),k);
            p+=2*k;
        }
        index.push_back({z.offset,dest});
        used+=bytes;
        bases+=n;
    }
    void collect(Patches&& local){
        for(auto& page:local.pages)pages.push_back(std::move(page));
        index.insert(index.end(),local.begin(),local.end());
        bases+=local.bases;
        used=capacity;
    }
};
