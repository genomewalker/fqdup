struct MemberDelta {
    uint64_t offset;
    uint8_t channel, mask;
};
class MemberJournal {
    FILE* stream = nullptr;
public:
    void open(const string& directory) {
        stream = fopen((directory + "/member.xor").c_str(), "wbx");
        if (!stream || fwrite("FQMEM01\n",1,8,stream)!=8) fail("member journal open");
    }
    void put(unsigned channel, uint64_t offset, unsigned mask) {
        if (!mask) return;
        uint8_t record[10];
        record[0]=channel;
        for (unsigned i=0;i<8;++i) record[i+1]=offset>>(8*i);
        record[9]=mask;
        if (fwrite(record,1,sizeof record,stream)!=sizeof record) fail("member journal write");
    }
    void close() { if (fclose(stream)) fail("member journal close"); }
};
MemberJournal member_journal;
void record_member(vector<MemberDelta>& edits, unsigned channel, const string& out,
                   size_t header, const Record& read) {
    const size_t seq=out.find('\n',header)+1;
    const size_t length=out.find('\n',seq)-seq;
    const size_t quality=seq+length+3;
    if (!seq || length>read.seq.size() || quality+length>=out.size() ||
        out.compare(seq+length,3,"\n+\n") || out[quality+length]!='\n')
        fail("member FASTQ span");
    auto compare=[&](size_t pos,View raw) {
        if (memcmp(out.data()+pos,raw.data(),length)==0) return;
        for (size_t i=0;i<length;++i) {
            uint8_t mask=uint8_t(out[pos+i])^uint8_t(raw[i]);
            if (mask) edits.push_back({pos+i,uint8_t(channel),mask});
        }
    };
    compare(seq,read.seq);
    compare(quality,read.qual);
}
void record_single_coverage(vector<MemberDelta>& edits,const string& out,size_t header,
                            const Record& x,const Record& y) {
    const size_t seq=out.find('\n',header)+1;
    const size_t length=out.find('\n',seq)-seq;
    const size_t qual=seq+length+3;
    if (!seq || qual+length>=out.size()) fail("single coverage output span");
    auto save=[&](size_t addr,char observed) {
        const auto mask=uint8_t(uint8_t(out[addr])^uint8_t(observed));
        if(mask) edits.push_back({addr,0,mask});
    };
    for(unsigned m=0;m<2;++m){
        const auto& r=m?y:x;
        const size_t other=m?x.seq.size():y.seq.size();
        if(length<=other) continue;
        const size_t span=min(r.seq.size(),length-other);
        for(size_t cycle=0;cycle<span;++cycle){
            const auto pos=m?length-1-cycle:cycle;
            char b=r.seq[cycle];
            if(m) {switch(b){case 'A':b='T';break;case 'C':b='G';break;case 'G':b='C';break;case 'T':b='A';break;default:b='N';}}
            save(seq+pos,b);save(qual+pos,r.qual[cycle]);
        }
    }
}
