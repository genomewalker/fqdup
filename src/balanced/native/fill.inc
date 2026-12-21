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
void assemble(const fs::path& src,const fs::path& dst){
    File old(src/"merged.fq"),extra(dst/"added.fq"),plan(dst/"insert.bin");
    require(plan.size&&plan.size%sizeof(SpanEdit)==0,"missing splice plan");
    std::vector<SpanEdit> edits(plan.size/sizeof(SpanEdit));
    plan.get(reinterpret_cast<char*>(edits.data()),plan.size,0);
    S data(extra.size,'\0');
    extra.get(data.data(),data.size(),0);
    std::vector<stitch::Cut> cuts;
    uint64_t used=0;
    for(auto e:edits){
        require(e.begin==used && e.bytes && e.bytes<=extra.size-used,"insertion bounds");
        cuts.push_back({e.before,0,V(data).substr(used,e.bytes)});
        used+=e.bytes;
    }
    require(used==extra.size,"extra record length");
    stitch::finish(src/"merged.fq",dst/"merged.fq",old,cuts);
}
} // namespace junction
