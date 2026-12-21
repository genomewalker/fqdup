// Publish only accepted insertions. The original merged offsets remain
// valid for every correction consumer until the launcher joins them.
struct SpanEdit {uint64_t before,begin,bytes;};
struct Journal {
    File extra,spans;
    const Index& index;
    uint64_t pos=0,bytes=0;
    size_t current=0;
    explicit Journal(const fs::path& dst,const Index& i):
        extra(dst/"added.fq",true),spans(dst/"insert.bin",true),index(i){}
    void put(const std::vector<Addition>& added){
        for(const auto& item:added){
            while(current<index.proposals.size()&&index.proposals[current].left<item.left)++current;
            require(current<index.proposals.size()&&index.proposals[current].left==item.left,"unmatched insertion");
            SpanEdit e{index.proposals[current++].before,pos,item.bytes.size()};
            spans.put(V(reinterpret_cast<const char*>(&e),sizeof e),bytes);bytes+=sizeof e;
            extra.put(item.bytes,pos);pos+=e.bytes;
        }
    }
    void finish(){extra.finish();spans.finish();}
};
} // namespace junction
