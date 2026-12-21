inline bool would_retain(const string& out, size_t header, const Record& read) {
    const size_t seq=out.find('\n',header)+1;
    const size_t length=out.find('\n',seq)-seq;
    const size_t quality=seq+length+3;
    if (!seq || length>read.seq.size() || quality+length>=out.size() ||
        out.compare(seq+length,3,"\n+\n") || out[quality+length]!='\n')
        fail("member FASTQ span");
    // A positive Mott interval exists iff at least one summand is positive.
    // The full recurrence on final corrected bases still decides what survives.
    for(size_t i=0;i<length;++i)
        if(out[seq+i]!='N' && static_cast<unsigned char>(out[quality+i])>53)return true;
    return false;
}
