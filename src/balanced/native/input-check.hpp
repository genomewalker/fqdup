#pragma once
// Validate in the worker that owns each pair, before a single merge decision.
// Fields are four single lines. Never read beyond the end of a field.
namespace input_guard {
[[noreturn]] inline void error(unsigned side, size_t number, const char* message) {
    std::fprintf(stderr, "fqdup - R%u, record %zu. %s\n", side, number, message);
    std::fflush(stderr);
    std::_Exit(2);
}
inline bool printable(View h) {
    const auto ok=[](const char* p) {
        const auto v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));
        // Printable ASCII 32..126 becomes signed 33..127.
        const auto plus = _mm256_add_epi8(v, _mm256_set1_epi8(1));
        return _mm256_movemask_epi8(_mm256_cmpgt_epi8(plus, _mm256_set1_epi8(32))) == -1;
    };
    if (h.size() < 32) {
        for (unsigned char c : h) if (c < 32 || c > 126) return false;
        return true;
    }
    const size_t last=h.size()-32;
    for (size_t i=0; i<last; i+=32) if (!ok(h.data()+i)) return false;
    return ok(h.data()+last);
}
inline bool bases_and_phred(View seq, View qual) {
    if (seq.size()<32) {
        for (size_t i=0; i<seq.size(); ++i) {
            switch(seq[i]) { case 'A':case 'C':case 'G':case 'T':case 'N': break; default:return false; }
            unsigned char q=qual[i];
            if (q<33 || q>126) return false;
        }
        return true;
    }
    // A,C,G,T,N have distinct low nibbles. Sentinel 1 cannot match any
    // other slot since byte 1 itself addresses the occupied A slot.
    const auto valid=[](const char* s, const char* q) {
        const auto table=_mm256_broadcastsi128_si256(
          _mm_setr_epi8(1,'A',1,'C','T',1,1,'G',1,1,1,1,1,1,'N',1));
        const auto dna=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s));
        const auto idx=_mm256_and_si256(dna,_mm256_set1_epi8(15));
        const auto match=_mm256_cmpeq_epi8(dna,_mm256_shuffle_epi8(table,idx));
        const auto qs=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q));
        const auto plus=_mm256_add_epi8(qs,_mm256_set1_epi8(1));
        const auto phred=_mm256_cmpgt_epi8(plus,_mm256_set1_epi8(33));
        return _mm256_movemask_epi8(_mm256_and_si256(match,phred))==-1;
    };
    const size_t last=seq.size()-32;
    for(size_t i=0; i<last; i+=32)
        if(!valid(seq.data()+i,qual.data()+i)) return false;
    return valid(seq.data()+last,qual.data()+last);
}
inline void inspect(View h, View s, View p, View q, size_t split, unsigned side, size_t number,bool certified=false) {
    if (h.empty() || h.front()!='@' || split<2 || p.empty() || p.front()!='+' || s.empty() || s.size()!=q.size())
        error(side, number, "Use four FASTQ lines with a name, bases, + and matching quality length.");
    if (!printable(h) || (p.size()>1 && !printable(p)))
        error(side, number, "Use a printable ASCII header and + line with Unix line endings.");
    const char expected=static_cast<char>('0'+side);
    if (split>=3 && h[split-2]=='/' && (h[split-1]=='1' || h[split-1]=='2')
        && h[split-1]!=expected)
        error(side, number, "Wrong mate number. Check the input order.");
    auto i=split;
    while (i<h.size() && h[i]==' ') ++i;
    if (i+4<=h.size() && (h[i]=='1' || h[i]=='2') && h[i+1]==':' &&
        (h[i+2]=='N' || h[i+2]=='Y') && h[i+3]==':' && h[i]!=expected)
        error(side, number, "Wrong mate number in the Illumina header. Check the input order.");
    if (!certified && !bases_and_phred(s,q)) {
        for (char c : s) {
            switch(c) { case 'A':case 'C':case 'G':case 'T':case 'N':break;
              default:error(side,number,"Invalid sequence. Use uppercase A, C, G, T or N."); }
        }
        error(side, number, "Invalid Phred+33 quality. Use one printable symbol per base, from ! through ~.");
    }
}
} // namespace input_guard
