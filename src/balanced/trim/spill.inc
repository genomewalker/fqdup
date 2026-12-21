// Scratch holds only exceptional records and mutable price blocks.
// Only the compact index, offsets and endpoints scale with library size.
// All reads are checked. Short writes fail the unpublished staging job.
class Scratch {
    FILE* file=std::tmpfile();
    int fd;
public:
    Scratch(){
        require(file!=nullptr,"cannot create trim scratch file");
        fd=fileno(file);
    }
    Scratch(const Scratch&)=delete;
    ~Scratch(){fclose(file);}
    void write_at(uint64_t off,const void* source,size_t size){
        auto src=static_cast<const char*>(source);
        while(size){
            ssize_t n=::pwrite(fd,src,size,off);
            if(n<0&&errno==EINTR)continue;
            require(n>0,"adaptive scratch write failed (check space in /tmp)");
            src+=n;off+=n;size-=n;
        }
    }
    void read_at(uint64_t off,void* target,size_t size)const{
        auto dst=static_cast<char*>(target);
        while(size){
            ssize_t n=::pread(fd,dst,size,off);
            if(n<0&&errno==EINTR)continue;
            require(n>0,"adaptive scratch read failed");
            dst+=n;off+=n;size-=n;
        }
    }
};

// A small write-back cache allows the same ordered partition and summation
// on disk as in the in-memory algorithm. No sampling or price quantization.
// The file is discarded immediately after selecting the cuts.
class Prices {
    static constexpr size_t width=16384;
    struct Line {
        size_t id=SIZE_MAX, age=0;
        bool dirty=false;
        unique_ptr<Block[]> data;
    };
    array<Line,12> lines;
    size_t age=0,count=0;
    Scratch disk;
    Line* recent=nullptr;
    size_t bytes(size_t id)const{return min(width,count-id*width)*sizeof(Block);}
    Line& fetch(size_t id){
        if(recent&&recent->id==id)return *recent;
        Line* victim=&lines.front();
        for(auto& line:lines){
            if(line.id==id){line.age=++age;recent=&line;return line;}
            if(line.age<victim->age)victim=&line;
        }
        if(!victim->data)victim->data.reset(new Block[width]);
        if(victim->dirty)disk.write_at(victim->id*width*sizeof(Block),victim->data.get(),bytes(victim->id));
        disk.read_at(id*width*sizeof(Block),victim->data.get(),bytes(id));
        victim->age=++age;victim->id=id;victim->dirty=false;recent=victim;
        return *victim;
    }
public:
    void append(const vector<Block>& v){
        disk.write_at(count*sizeof(Block),v.data(),v.size()*sizeof(Block));
        count+=v.size();
    }
    Block at(size_t i){return fetch(i/width).data[i%width];}
    void put(size_t i,Block b){
        auto& line=fetch(i/width);
        line.data[i%width]=b;line.dirty=true;
    }
    struct Ref {
        Prices* file;
        size_t i;
        operator Block()const{return file->at(i);}
        Ref(Prices* p,size_t j):file(p),i(j){}
        Ref(const Ref&)=default;
        Ref& operator=(Block b){file->put(i,b);return *this;}
        Ref& operator=(const Ref& x){return *this=Block(x);}
        friend void swap(Ref a,Ref b){Block tmp=a;a=b;b=tmp;}
    };
    struct Cursor {
        using iterator_category=random_access_iterator_tag;
        using difference_type=ptrdiff_t;
        using value_type=Block;
        using reference=Ref;
        using pointer=void;
        Prices* file=nullptr;
        ptrdiff_t i=0;
        Ref operator*()const{return {file,size_t(i)};}
        Ref operator[](ptrdiff_t d)const{return *(*this+d);}
        Cursor& operator++(){++i;return *this;}
        Cursor& operator--(){--i;return *this;}
        Cursor operator++(int){auto old=*this;++i;return old;}
        Cursor operator--(int){auto old=*this;--i;return old;}
        Cursor& operator+=(ptrdiff_t d){i+=d;return *this;}
        Cursor& operator-=(ptrdiff_t d){i-=d;return *this;}
        Cursor operator+(ptrdiff_t d)const{return {file,i+d};}
        friend Cursor operator+(ptrdiff_t d,Cursor x){return x+d;}
        Cursor operator-(ptrdiff_t d)const{return {file,i-d};}
        ptrdiff_t operator-(Cursor b)const{return i-b.i;}
        bool operator==(Cursor b)const{return i==b.i;}
        bool operator!=(Cursor b)const{return i!=b.i;}
        bool operator<(Cursor b)const{return i<b.i;}
        bool operator>(Cursor b)const{return i>b.i;}
        bool operator<=(Cursor b)const{return i<=b.i;}
        bool operator>=(Cursor b)const{return i>=b.i;}
    };
    Cursor begin(){return {this,0};}
    Cursor end(){return {this,ptrdiff_t(count)};}
};

// Keep only offsets into the two already open, immutable H4 FASTQs.
// Wider fields, an unexpected prefix, extensions and corrected calls use the
// original lossless encoding for the entire pair. No narrowing on overflow.
struct Origin {
    uint64_t off;
    uint16_t header;
    uint8_t bases,plus,start,left,right,valid;
    size_t bytes()const{return size_t(header)+2*bases+plus+4;}
    static bool fits(const Record& rec){
        return rec.h.size()<=UINT16_MAX && rec.s.size()<=UINT8_MAX &&
               rec.plus.size()<=UINT8_MAX && rec.start<=UINT8_MAX;
    }
    void assign(const Record& rec,uint64_t at,Span cut){
        off=at; header=rec.h.size(); bases=rec.s.size();plus=rec.plus.size();
        start=rec.start;left=cut.first;right=cut.second;
    }
    bool bind(const Record& rec,const Entry& entry,int j,uint64_t at){
        const auto& m=entry.row.read[j];const auto& f=entry.format[j];
        if(!fits(rec) || rec.start!=size_t(m.a) || rec.s!=m.s || rec.q!=m.q)return false;
        // A left trim rewrites only the numeric start in this prefix.
        // Confirm the exact bytes before reconstructing it at write time.
        if(m.l){
            S prefix(rec.h.substr(0,rec.sf.first));
            number(prefix,rec.start+m.l);
            prefix+=rec.h.substr(rec.sf.second,rec.ef.first-rec.sf.second);
            if(f.first!=prefix)return false;
        }else if(f.first!=rec.h.substr(0,rec.ef.first))return false;
        const V tail=rec.h.substr(rec.ef.second);
        if(f.second.size()!=tail.size()+1+rec.plus.size() ||
           f.second.substr(0,tail.size())!=tail || f.second[tail.size()]!='\n' ||
           f.second.substr(tail.size()+1)!=rec.plus)return false;
        assign(rec,at,{m.l,m.r});
        return true;
    }
};
static_assert(sizeof(Origin)==16);
#include "partition.inc"
struct Journal{
    using Keys=array<uint64_t,4>;
    using Pair=array<Origin,2>;
    Scratch data;
    uint64_t total=0;
    // Each window belongs to one worker. Once a run is delimited its
    // keys are dead, so construct the collision chain in their storage.
    union Slot {
        uint64_t word;
        Group link;
        explicit Slot(uint64_t u):word(u){}
        void commit(Group g){::new (static_cast<void*>(&link)) Group(g);}
    };
    static_assert(sizeof(Slot)==sizeof(uint64_t));
    struct Column {
        vector<Slot> slots;
        const Group& operator[](size_t i)const{return slots[i].link;}
    };
    using Columns=array<Column,4>;
    Columns index;
    vector<Pair> source;
    const File* input[2]{};
    void reserve(size_t n){for(auto& col:index)col.slots.reserve(n);source.reserve(n);}
    static void encode(S& bytes,const Entry& entry){
        for(int j:{0,1}){
            const auto& m=entry.row.read[j];const auto& fmt=entry.format[j];
            require(fmt.first.size()<=UINT32_MAX && fmt.second.size()<=UINT32_MAX,"header too long");
            uint32_t fields[]={uint32_t(m.a),uint32_t(m.l),uint32_t(m.r),uint32_t(m.s.size()),
                              uint32_t(fmt.first.size()),uint32_t(fmt.second.size())};
            bytes.append(reinterpret_cast<const char*>(fields),sizeof(fields));
            bytes+=m.s;bytes+=m.q;bytes+=fmt.first;bytes+=fmt.second;
        }
    }
    // Compute keys and encode exceptions before the ordered commit.
    struct PageIndex {
        vector<Pair> rows;
        vector<Keys> keys;
        S copies;
        void reserve(size_t n){rows.reserve(n);keys.reserve(n);}
        void anchors(Pair& p,const Row& row){
            auto& words=keys.emplace_back();
            for(int w=0;w<4;++w)
                if(anchor_key(row.read,w,words[w]))p[0].valid|=1u<<w;
        }
        // Only ordinary unedited pairs can skip serialization. Record::append
        // normalizes decimal fields when either end changes. Retain its exact
        // path for noncanonical starts, unusual widths and empty intervals.
        bool direct(const Record& a,const Record& b,Span l,Span r,uint64_t x,uint64_t y){
            auto ordinary=[](const Record& m,Span cut){
                return Origin::fits(m) && cut.first<cut.second && cut.second<=m.s.size()
                    && (m.sf.second==m.sf.first+1 || m.h[m.sf.first]!='0');
            };
            if(!ordinary(a,l)||!ordinary(b,r))return false;
            auto& p=rows.emplace_back();
            p[0].assign(a,x,l);p[1].assign(b,y,r);
            Row row;
            row.read[0]={int(a.start),int(l.first),int(l.second),a.s,a.q};
            row.read[1]={int(b.start),int(r.first),int(r.second),b.s,b.q};
            anchors(p,row);
            return true;
        }
        void add(const Entry& e,const Record& a,const Record& b,uint64_t x,uint64_t y){
            auto& p=rows.emplace_back();
            if(!p[0].bind(a,e,0,x)||!p[1].bind(b,e,1,y)){
                p[0].bases=0;p[0].off=copies.size();
                encode(copies,e);p[1].off=copies.size();
            }
            anchors(p,e.row);
        }
    };
    static Entry decode(V bytes){
        Entry e;
        auto get=[&](size_t len){
            require(bytes.size()>=len,"short scratch entry");
            auto x=bytes.substr(0,len);bytes.remove_prefix(len);return x;
        };
        for(int j:{0,1}){
            uint32_t f[6];memcpy(f,get(sizeof(f)).data(),sizeof(f));
            auto& m=e.row.read[j];
            m.a=f[0];m.l=f[1];m.r=f[2];
            require(m.l>=0&&m.l<m.r&&f[3]<=INT32_MAX&&size_t(m.r)<=f[3],"bad scratch span");
            m.s=get(f[3]);m.q=get(f[3]);e.format[j]={get(f[4]),get(f[5])};
        }
        require(bytes.empty(),"extra scratch bytes");
        return e;
    }
    void append(PageIndex& page){
        for(auto& p:page.rows)if(!p[0].bases){
            p[0].off+=total;p[1].off+=total;
        }
        source.insert(source.end(),page.rows.begin(),page.rows.end());
        for(unsigned w=0;w<4;++w){
            auto& col=index[w].slots;
            for(const auto& words:page.keys)col.emplace_back(words[w]);
        }
        data.write_at(total,page.copies.data(),page.copies.size());
        total+=page.copies.size();
    }
    Columns group(){
        size_t n=source.size();
        Columns groups=std::move(index);
        atomic<unsigned> window{0};
        Pool pool;
        pool.run(4,[&]{
            unsigned w=window.fetch_add(1);auto& g=groups[w].slots;
            partition_groups(n,[&](size_t i){return source[i][0].valid&(1u<<w);},
                [&](int i){return g[i].word;},
                [&](int i,int h,int k){g[i].commit({h,k});});
        });
        return groups;
    }
    struct Chunk{
        S mate[2],copies;
        uint64_t base[2]{},extra=0;
        // A wide gap of skipped pairs must never allocate the gap in RAM.
        // Fall back to a packed gather for that exceptional window.
        vector<array<size_t,2>> local;
    };
    void load(size_t i,size_t end,Chunk& bytes)const{
        size_t first=end,last=i;
        uint64_t extraBegin=UINT64_MAX,extraEnd=0;
        for(size_t k=i;k<end;++k){
            const auto& p=source[k];
            if(p[0].bases){first=min(first,k);last=k;}
            else{extraBegin=min(extraBegin,p[0].off);extraEnd=p[1].off;}
        }
        if(extraEnd){
            bytes.extra=extraBegin;
            bytes.copies.resize(extraEnd-extraBegin);
            data.read_at(extraBegin,bytes.copies.data(),bytes.copies.size());
        }
        bytes.local.clear();
        if(first==end)return;
        size_t span[2];
        for(int j:{0,1}){
            const auto& z=source[last][j];
            bytes.base[j]=source[first][j].off;
            span[j]=z.off+z.bytes()-bytes.base[j];
        }
        if(max(span[0],span[1])>4096*(end-i)){
            bytes.local.resize(end-i);
            for(int j:{0,1}){
                size_t len=0;
                for(size_t k=i;k<end;++k)if(source[k][0].bases){
                    bytes.local[k-i][j]=len;len+=source[k][j].bytes();
                }
                bytes.mate[j].resize(len);
                for(size_t k=i;k<end;++k)if(source[k][0].bases){
                    const auto& d=source[k][j];
                    input[j]->get(bytes.mate[j].data()+bytes.local[k-i][j],d.bytes(),d.off);
                }
            }
        }else for(int j:{0,1}){
            bytes.mate[j].resize(span[j]);
            input[j]->get(bytes.mate[j].data(),span[j],bytes.base[j]);
        }
    }
    Entry read(const Chunk& bytes,size_t first,size_t i,bool output=false)const{
        const auto& p=source[i];
        if(!p[0].bases)return decode(V(bytes.copies).substr(p[0].off-bytes.extra,p[1].off-p[0].off));
        Entry e;
        for(int j:{0,1}){
            const auto& d=p[j];
            size_t pos=bytes.local.empty()?d.off-bytes.base[j]:bytes.local[i-first][j];
            auto raw=V(bytes.mate[j]).substr(pos,d.bytes());
            size_t s=d.header+1,plus=s+d.bases+1,q=plus+d.plus+1;
            require(raw.size()==d.bytes()&&raw[s-1]=='\n'&&raw[plus-1]=='\n'&&
                    raw[q-1]=='\n'&&raw.back()=='\n',"changed FASTQ record");
            auto& m=e.row.read[j];
            m.a=d.start;m.l=d.left;m.r=d.right;
            m.s=raw.substr(s,d.bases);m.q=raw.substr(q,d.bases);
            if(output){
                auto h=raw.substr(0,d.header);
                auto ef=field(h,";e=",h.rfind(" FQT=v1;"));
                e.format[j]={h.substr(0,ef.first),h.substr(ef.second)};
                e.separator[j]=raw.substr(plus,d.plus);
            }
        }
        return e;
    }
};
