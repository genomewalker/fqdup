// Two saturating two-bit counters per anchor pair, shared across slots.
// A true repeat necessarily increments both counters twice. Collisions
// can only cause extra reads. The exact raw 24+24 check is still required.
namespace recovery {
using JournalRow=std::array<uint64_t,6>;
inline uint64_t word(const JournalRow& r){
    return (r[0]*0x9e3779b97f4a7c15ULL)^r[1];
}
struct Sieve {
    std::vector<uint64_t> cells;
    size_t mask;
    explicit Sieve(size_t n) {
        size_t buckets=32;
        while(buckets<(1u<<24)&&buckets/12<n)buckets*=2;
        mask=buckets-1;
        cells.resize(buckets/16); // two disjoint tables of buckets/32 words
    }
    static uint64_t mix(uint64_t x){
        x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;
        x^=x>>27;x*=0x94d049bb133111ebULL;
        return x^(x>>31);
    }
    void increment(size_t i){
        auto& w=cells[i>>5];
        uint64_t bit=uint64_t(1)<<(2*(i&31));
        w|=bit|((w&bit)<<1);
    }
    void observe(const JournalRow& r){
        auto h=mix(word(r));
        increment(h&mask);increment((mask+1)+((h>>32)&mask));
    }
    bool repeated(size_t i)const{
        return cells[i>>5]&(uint64_t(2)<<(2*(i&31)));
    }
    bool possible(uint64_t key)const{
        auto h=mix(key);
        return repeated(h&mask)&&repeated((mask+1)+((h>>32)&mask));
    }
};
}
