// Each batch owns its original disjoint byte interval. Compressed records
// occupy a prefix of that interval, leaving an unallocated gap on tmpfs.
// Publication of the donor table is the only ordering barrier required.
struct RangeWriter {
    static constexpr size_t capacity=64*1024;
    char data[capacity];
    int fd=-1;
    size_t cursor=0,used=0;
    Batch* batch=nullptr;
    void begin(int handle,Batch& b){
        fd=handle;batch=&b;cursor=used=0;
        if(fd>=0)b.packed.resize(b.rows);else b.packed.clear();
    }
    void send(const char* p,size_t n){
        if(cursor>batch->end || n>batch->end-cursor)fail("spool range");
        while(n){
            auto pos=batch->offset+cursor;
            if(pos<batch->offset||pos>uint64_t(INT64_MAX))fail("spool offset");
            auto z=pwrite(fd,p,n,pos);
            if(z<0&&errno==EINTR)continue;
            if(z<=0)fail("spool write");
            cursor+=size_t(z);p+=z;n-=size_t(z);
        }
    }
    void flush(){
        if(used){send(data,used);used=0;}
    }
    void add(size_t i,const Record& r,View raw){
        if(fd<0)return;
        if(cursor+used>UINT32_MAX)fail("spool address");
        batch->packed[i]=uint32_t(cursor+used);
        if(raw.size()>capacity-used)flush();
        // An oversize record is always a literal in the existing codec.
        if(raw.size()>capacity){send(raw.data(),raw.size());return;}
        used+=backing::encode(data+used,raw,r.header.size(),r.seq.size());
    }
};
