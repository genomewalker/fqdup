// Every 24-letter window beginning at b+i, b divisible by eight and i in
// [0,7], includes the same 16 letters [b+7,b+23). Index both orientations
// at all eight positions. Hash collisions add probes only. The caller must
// check the complete canonical 24-mer before counting an occurrence.
namespace short_join {
struct OffsetIndex {
    static_assert(seed_length==24);
    std::vector<uint8_t> first,second;
    uint64_t mask=0;
    explicit OffsetIndex()=default;
    static uint64_t mix(uint64_t a){
        a^=a>>16;
        a*=0x9e3779b97f4a7c15ULL;
        a^=a>>31;
        a*=0xbf58476d1ce4e5b9ULL;
        return a^(a>>30);
    }
    void reset(size_t n){
        if(!n){first.clear();second.clear();mask=0;return;}
        size_t m=4096;
        while(m<(1u<<22)&&n>m/16)m*=2;
        first.assign(m,0);second.assign(m,0);mask=m-1;
    }
    // Encode the two distinguishing ASCII bit planes in one load.
    // The full canonical word and qualities are still checked on hits.
    static uint32_t planes(const char* x){
        auto a=_mm_loadu_si128(reinterpret_cast<const __m128i*>(x));
        return uint32_t(_mm_movemask_epi8(_mm_slli_epi16(a,6))) |
            (uint32_t(_mm_movemask_epi8(_mm_slli_epi16(a,5)))<<16);
    }
    void insert(uint64_t k){
        for(uint64_t word:{k,rc(k,24)}){
            for(unsigned i=0;i<8;i++){
                // Extract bases [7-i,23-i), numbering from the left.
                char letters[16];uint32_t z=uint32_t(word>>(2*(1+i)));
                for(unsigned j=0;j<16;++j){letters[15-j]="ACGT"[z&3];z>>=2;}
                auto h=mix(planes(letters));
                first[h&mask]|=uint8_t(1u<<i);
                second[(h>>32)&mask]|=uint8_t(1u<<i);
            }
        }
    }
    template<class Found>
    void visit(Text sequence,Text qualities,Found found)const{
        if(!mask)return;
        for(size_t b=0;b+24<=sequence.size();b+=8){
            // These 16 symbols are common to every anchor starting in
            // this tile. The unchanged acceptance test checks all 24.
            auto q=_mm_loadu_si128(reinterpret_cast<const __m128i*>(qualities.data()+b+7));
            if(_mm_movemask_epi8(_mm_cmplt_epi8(q,_mm_set1_epi8(53))))continue;
            const auto v=planes(sequence.data()+b+7);
            const auto h=mix(v);
            unsigned bits=first[h&mask]&second[(h>>32)&mask];
            while(bits){
                const size_t j=b+__builtin_ctz(bits);
                bits&=bits-1;
                if(j+24>sequence.size())break;
                auto f=encode(sequence.substr(j,24));
                if(f==invalid)continue;
                auto k=std::min(f,rc(f,24));
                found(k,j,f!=k);
            }
        }
    }
};
}
