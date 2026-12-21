// Experimental reference-free DS ranking on complete fragments.
#include "fqdup/fastq_common.hpp"
#include "fqdup/profile_cli.hpp"
#include "taph/ds_latent.hpp"
#include <atomic>
#include <bitset>
#include <cstring>
#include <deque>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <memory>
#include <random>
#include <thread>
#include <mutex>

namespace {
using namespace taph::latent;
using U=uint32_t;
using Clock=std::chrono::steady_clock;
constexpr size_t BLOCK=1<<20;
struct View {
    const unsigned char* data;
    int len;
    bool reverse;
    int size() const { return len; }
    int operator[](int j) const {
        int i=reverse?len-j-1:j;
        int b=(data[i/4]>>(2*(i%4)))&3;
        return reverse?3-b:b;
    }
};
// No contiguous allocation or doubling of the packed base arena.
struct Store {
    std::vector<std::unique_ptr<unsigned char[]>> arena;
    // Keep a 64-bit byte offset per group of rows. A 9-bit length
    // and 23-bit offset relative to that base fit in one 32-bit word.
    // Even an arena crossing can waste at most 74 bytes on a row.
    static constexpr unsigned shift = 15, len_bits = 9;
    static constexpr size_t group_size = size_t(1) << shift;
    static constexpr size_t largest = 300, packed_max = (largest + 3) / 4;
    static_assert(largest < (1u << len_bits));
    static_assert(group_size * (2 * packed_max - 1) < (1u << (32 - len_bits)));
    std::vector<uint64_t> bases;
    std::vector<U> rows;
    size_t tail = BLOCK;
    size_t eligible = 0;
    uint64_t position() const {
        return arena.empty() ? 0 : (arena.size() - 1) * uint64_t(BLOCK) + tail;
    }
    size_t row_bytes() const {
        return bases.capacity() * sizeof(uint64_t) + rows.capacity() * sizeof(U);
    }
    // Preserve every ordinal. Ineligible sequences never enter the
    // arena, abundance counters or the sampling heap.
    void append(const Row &r) {
        if (rows.size() >= INT32_MAX) throw std::length_error("too many FASTQ records");
        if (r.size() > largest) throw std::length_error("DS fragment exceeds storage limit");
        if ((rows.size() & (group_size - 1)) == 0) bases.push_back(position());
        if (r.empty()) {
            rows.push_back(0);
            return;
        }
        const size_t bytes = (r.size() + 3) / 4;
        if (tail + bytes > BLOCK) {
            arena.emplace_back(new unsigned char[BLOCK]);
            tail = 0;
        }
        const uint64_t delta = position() - bases.back();
        if (delta >= (1u << (32 - len_bits))) throw std::overflow_error("DS row offset overflow");
        rows.push_back((U(delta) << len_bits) | U(r.size()));
        ++eligible;
        // Assign every byte, including the zero padding used by the
        // bottom-k hash and tie-break for lengths not divisible by four.
        auto *dst = arena.back().get() + tail;
        size_t j = 0;
        for (; j + 4 <= r.size(); j += 4)
            dst[j / 4] = r[j] | (r[j + 1] << 2) | (r[j + 2] << 4) | (r[j + 3] << 6);
        if (j < r.size()) {
            unsigned last = 0;
            for (size_t k = j; k < r.size(); ++k) last |= unsigned(r[k]) << (2 * (k - j));
            dst[j / 4] = static_cast<unsigned char>(last);
        }
        tail += bytes;
    }
    View get(U q) const {
        const U i = q / 2, word = rows[i];
        if (!word) return {nullptr, 0, false};
        const uint64_t pos = bases[i >> shift] + (word >> len_bits);
        return {arena[pos / BLOCK].get() + pos % BLOCK, int(word & ((1u << len_bits) - 1)), bool(q & 1)};
    }
};

// Only exact uppercase A,C,G,T sequences of length 30..300 are eligible.
void encode_fragment(const std::string &seq, Row &row) {
    static constexpr auto code = [] {
        std::array<unsigned char, 256> table{};
        for (auto &x : table) x = 4;
        table['A'] = 0;
        table['C'] = 1;
        table['G'] = 2;
        table['T'] = 3;
        return table;
    }();
    if (seq.size() < 30 || seq.size() > Store::largest) {
        row.clear();
        return;
    }
    row.resize(seq.size());
    unsigned mask = 0;
    for (size_t i = 0; i < seq.size(); ++i) {
        const auto b = code[static_cast<unsigned char>(seq[i])];
        row[i] = b;
        mask |= b;
    }
    if (mask & 4) row.clear();
}
template<class F> void parallel(size_t n,int threads,F fn, size_t batch=256) {
    if (!batch) throw std::logic_error("empty work batch");
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    std::exception_ptr error;
    std::mutex guard;
    auto run=[&] {
        try {
            for(;;) {
                size_t start=next.fetch_add(batch);
                if(start>=n) break;
                for(size_t i=start;i<std::min(n,start+batch);++i) fn(i);
            }
        } catch(...) {
            std::lock_guard<std::mutex> lock(guard);
            error=std::current_exception(); next.store(n);
        }
    };
    try { for(int i=1;i<threads;++i) pool.emplace_back(run); }
    catch(...) { for(auto& th:pool) th.join(); throw; }
    run();
    for(auto& th:pool) th.join();
    if(error) std::rethrow_exception(error);
}
inline U seed(View r) {
    U key=0;
    for(int j=6;j<21;++j) key=(key<<2)|r[j];
    return key;
}
inline bool query(View r,U& key,bool wide=false) {
    if(r.len<30) return false;
    bool t=false;
    for(int j=0;j<6;++j) t|=r[j]==3;
    if(!t && !wide) return false;
    U flags=0; key=0;
    for(int j=6;j<21;++j) { flags|=1u<<r[j]; key=(key<<2)|r[j]; }
    return flags==15;
}
// First observed prefix (12 bits), largest relative offset (9),
// disagreements per base (6). Disagreements are always excluded, including
// conflicting copies at the same offset. No unbounded lists of matches.
void vote(std::atomic<U>& slot,U prefix,U start) {
    U old=slot.load(std::memory_order_relaxed);
    for(;;) {
        U v=old;
        if(!old) v=prefix|(start<<12);
        else {
            if(((old>>12)&511)<start) v=(old&~(511u<<12))|(start<<12);
            for(int j=0;j<6;++j) if(((old^prefix)>>(2*j))&3) v|=1u<<(22+j);
        }
        if(v==old || slot.compare_exchange_weak(old,v,std::memory_order_relaxed)) return;
    }
}
// Compact CSR. Each 32-key block has one absolute base and byte offsets.
// A rare block containing >255 retained queries uses 16-bit offsets.
// More than 128 queries in one bucket is a skip in either representation.
struct Directory {
    struct Block {
        U base=0,wide=0,skip=0;
        unsigned char pos[33]{};
    };
    using Wide=std::array<uint16_t,33>;
    std::vector<Block> blocks;
    std::vector<Wide> overflow;
    explicit Directory(U size):blocks(size/32) {}
    void count(U key) {
        auto& x=blocks[key>>5].pos[key&31];
        if(x<129) ++x;
    }
    U layout() {
        U total=0;
        for(auto& b:blocks) {
            b.base=total;
            unsigned sum=0;
            for(int j=0;j<32;++j) if(b.pos[j]<=128) sum+=b.pos[j];
            if(sum>255) {
                overflow.emplace_back();
                b.wide=U(overflow.size());
            }
            unsigned end=0;
            for(int j=0;j<=32;++j) {
                if(b.pos[j]<=128) end+=b.pos[j];
                else b.skip|=1u<<j;
                if(b.wide) overflow[b.wide-1][j]=uint16_t(end);
                else b.pos[j]=static_cast<unsigned char>(end);
            }
            total+=sum;
        }
        return total;
    }
    bool insert(U key,U q,std::vector<U>& index) {
        auto& b=blocks[key>>5];
        auto j=key&31;
        // A saturated bucket has zero allocated slots. The preceding
        // bucket cursor is mutable, so use the original skip mask.
        if(b.skip&(1u<<j)) return false;
        U offset=b.wide ? --overflow[b.wide-1][j] : --b.pos[j];
        index[b.base+offset]=q;
        return true;
    }
    std::pair<U,U> range(U key) const {
        const auto& b=blocks[key>>5];
        auto j=key&31;
        if(!b.wide) return {b.base+b.pos[j],b.base+b.pos[j+1]};
        const auto& a=overflow[b.wide-1];
        return {b.base+a[j],b.base+a[j+1]};
    }
    size_t bytes() const { return blocks.size()*sizeof(Block)+overflow.capacity()*sizeof(Wide); }
};
void collect(const Store& db,std::atomic<U>* votes,int threads,bool wide=false) {
    size_t n=db.rows.size();
    U buckets=1<<16;
    while(buckets<(1u<<30) && buckets<8*n) buckets*=2;
    const U mask=buckets-1;
    Directory ptr(buckets);
    U key;
    for(U q=0;q<2*n;++q) if(query(db.get(q),key,wide)) ptr.count(key&mask);
    U sum=ptr.layout();
    std::vector<U> index(sum);
    for(U q=0;q<2*n;++q) if(query(db.get(q),key,wide)) ptr.insert(key&mask,q,index);
    std::cerr<<"anchors="<<sum<<" buckets="<<buckets<<" index_bytes="
             <<ptr.bytes()+index.size()*sizeof(U)<<"\n";
    parallel(2*n,threads,[&](U q) {
        auto w=db.get(q);
        if(w.len<30) return;
        // A short supporting fragment can extend only a few bases beyond
        // the queried end. Never count co-starting molecules as witnesses.
        const int first=w.len<=45 ? 7 : 11;
        U code=0;
        for(int j=first;j<w.len-(wide?2:6);++j) {
            code=((code<<2)|w[j])&0x3fffffff;
            if(j<first+14) continue;
            const int start=j-20;
            auto [lo,hi]=ptr.range(code&mask);
            if(lo==hi || hi-lo>128) continue;
            U candidates[30],count=0;
            for(U k=lo;k<hi;++k) {
                U target=index[k];
                if(mask!=0x3fffffff && seed(db.get(target))!=code) continue;
                if(count==30) { count=0; break; }
                candidates[count++]=target;
            }
            for(U k=0;k<count;++k) {
                U target=candidates[k];
                if(target/2==q/2) continue;
                auto r=db.get(target);
                if(wide) {
                    // Hold four bases out for the directional test. Mask the
                    // two extra flank positions when scoring this evidence.
                    const int end=std::min(r.len-2,w.len-start-1);
                    if(end<24) continue;
                    int errors=0;
                    for(int pos=4;pos<end && errors<=1;++pos)
                        if(pos<6||pos>=21) errors+=r[pos]!=w[start+pos];
                    if(errors>1 || (errors && end<28)) continue;
                    U prefix=0;
                    for(int z=0;z<4;++z) prefix|=w[start+z]<<(2*z);
                    vote(votes[target],prefix,start);
                    votes[target].fetch_or(3u<<26,std::memory_order_relaxed);
                    continue;
                }
                // Use the available distal flank on short fragments. Require
                // 21 exact aligned bases or at least 24 with <=1 mismatch.
                // The first six target positions never enter this comparison.
                const bool near=start<5;
                int end=std::min(r.len-(near?1:3),w.len-start),errors=0;
                if(near) {
                    // Longer agreement compensates for the extra offsets.
                    if(end<29) continue;
                    if(end>32) end=std::max(32,end-3);
                } else {
                    if(end>=33) end-=3;
                    if(end<27) continue;
                }
                for(int pos=21;pos<end && errors<=1;++pos)
                    errors+=r[pos]!=w[start+pos];
                if(errors>1 || (errors && end<(near?32:30))) continue;
                U prefix=0;
                for(int z=0;z<6;++z) prefix|=w[start+z]<<(2*z);
                vote(votes[target],prefix,start);
            }
        }
    });
}
// In the oriented 5' window use A/G discordance as a reverse-complement
// control for T/C discordance. This combines variation and sequencing
// error. It cannot identify either source of disagreement separately.
// Independent of the mixture's original acceptance decision. These
// standardized contrasts are diagnostics; overlapping reads are dependent.
// A bottom-k sample keyed by sequence so reordering or deleting a
// molecule does not redraw the rest of the reservoir. Each representative
// still contributes once. Equal keys are broken by the full packed bytes.
struct StableSample {
    static constexpr size_t limit = 40000;
    struct Entry {
        uint64_t key;
        U id;
    };
    std::vector<Entry> heap;

    static uint64_t mix(uint64_t x) {
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    static uint64_t priority(View r) {
        const int n = (r.len + 3) / 4;
        uint64_t h = 0x32ebd8591f465505ULL ^ uint64_t(r.len);
        int i = 0;
        for (; i + 8 <= n; i += 8) {
            uint64_t word = 0;
            for (int j = 0; j < 8; ++j)
                word |= uint64_t(r.data[i + j]) << (8 * j);
            h = mix(h ^ word);
        }
        uint64_t tail = 0;
        for (; i < n; ++i) tail = (tail << 8) | r.data[i];
        return mix(h ^ tail);
    }
    static bool earlier(const Store &db, Entry a, Entry b) {
        if (a.key != b.key) return a.key < b.key;
        auto x = db.get(2 * a.id), y = db.get(2 * b.id);
        if (x.len != y.len) return x.len < y.len;
        return std::memcmp(x.data, y.data, (x.len + 3) / 4) < 0;
    }
    void add(const Store &db, U id) {
        auto r = db.get(2 * id);
        if (!r.len) return;
        Entry x{priority(r), id};
        auto less = [&](Entry a, Entry b) { return earlier(db, a, b); };
        if (heap.size() == limit) {
            if (!less(x, heap.front())) return;
            std::pop_heap(heap.begin(), heap.end(), less);
            heap.pop_back();
        }
        heap.push_back(x);
        std::push_heap(heap.begin(), heap.end(), less);
    }
    void finish(const Store &db, std::vector<U> &ids, std::vector<Row> &sample) {
        std::sort_heap(heap.begin(), heap.end(),
                       [&](Entry a, Entry b) { return earlier(db, a, b); });
        for (auto e : heap) {
            const auto v = db.get(2 * e.id);
            ids.push_back(e.id);
            sample.emplace_back(v.len);
            for (int j = 0; j < v.len; ++j) sample.back()[j] = v[j];
        }
    }
    // The positions used for the interior correction lie in [9,n-9).
    // Only the two outside segments choose the circular offset.
    static int interior_start(const Row &r, int side) {
        uint64_t h = 2 * r.size() + side;
        for (size_t j = 0; j < 9; ++j)
            h = (h << 4) | (r[j] << 2) | r[r.size() - 1 - j];
        return int(mix(h ^ 0x478fc0b6d2477a91ULL) % (r.size() - 18));
    }
    // Choose the end inspected first without using terminal bases or IDs.
    static int first_end(View r) {
        uint64_t h = r.len;
        for (int j = 6; j < 22; ++j) h = (h << 2) | r[j];
        return int(mix(h) & 1);
    }
};

struct WeakSignal {
    uint64_t tests=0,controls=0,hits[2]={},errors=0;
    bool directional(const std::vector<Row>& sample,const Fit& fit,bool pooled=false) const {
        if(sample.size()<10000 || fit.grid.empty()) return false;
        double amplitude=0;
        for(size_t k=0;k<fit.grid.size();++k)
            amplitude+=fit.weights[k]*fit.grid[k].amplitude;
        if(amplitude<.02) return false;
        double total=0,variance=0;
        for(int e=0;e<2;++e) {
            double loss=0,gain=0,squares=0;
            for(const auto& r:sample) {
                int x=0;
                for(int j=0;j<4;++j) {
                    const int b=e?3-r[r.size()-1-j]:r[j];
                    loss+=(b==2)-(b==1);
                    gain+=(b==3)-(b==0);
                    x+=b>=2?1:-1;
                }
                squares+=x*x;
            }
            if(loss<=0 || gain<=0 || loss+gain<(pooled?1.5:3.)*std::sqrt(squares)) return false;
            total+=loss+gain;
            variance+=squares;
        }
        return !pooled || total>=5*std::sqrt(variance);
    }
    void count(const Store& db,const std::atomic<U>* votes) {
        for(U q=0;q<2*db.rows.size();++q) {
            const U v=votes[q].load(std::memory_order_relaxed);
            if(!v) continue;
            const auto s=db.get(q);
            bool hit=false,error=false;
            for(int j=0;j<4;++j) {
                if((v>>(22+j))&1) continue;
                const int b=(v>>(2*j))&3;
                if(s[j]==3 && (b==1||b==3)) { ++tests; hit|=b==1; }
                if(s[j]==0 && (b==0||b==2)) { ++controls; error|=b==2; }
            }
            hits[q%2]+=hit;
            errors+=error;
        }
    }
    // When few confirmations are predicted, require both a marked
    // shortfall in deep witnesses and no excess over the control in
    // the wider overlap window. Neither condition alone can veto.
    bool conflict(uint64_t checked,uint64_t confirmed,double expected) const {
        if(checked<100 || expected>=20 || expected<10 ||
           confirmed+3*std::sqrt(expected)>=expected ||
           tests<100 || controls<100) return false;
        const double h=hits[0]+hits[1];
        const double p=(h+errors+1)/(tests+controls+2.);
        const double se=std::sqrt(p*(1-p)*(1./tests+1./controls));
        return h/tests-double(errors)/controls<=se;
    }
    bool supported(bool pooled=false) const {
        if(tests<100 || controls<100 || hits[0]<3 || hits[1]<3) return false;
        const double h=hits[0]+hits[1];
        const double p=(h+errors+1)/(tests+controls+2.);
        const double se=std::sqrt(p*(1-p)*(1./tests+1./controls));
        return h/tests-double(errors)/controls>std::max(.005,(pooled?2.5:3.)*se);
    }
};
// The new search may write into an original vote slot only when neither
// end already has evidence. Keep one eligibility bit per fragment, set
// serially before the workers start, so both search offsets see the same
// membership and no worker needs to inspect a changing partner slot.
struct OpenSlots {
    std::vector<uint64_t> bits;
    void resize(size_t n) { bits.assign((n + 63) / 64, 0); }
    void include(size_t i) { bits[i >> 6] |= uint64_t(1) << (i & 63); }
    bool has(size_t i) const { return (bits[i >> 6] >> (i & 63)) & 1; }
};

struct Evidence {
    // Check whether internal overlaps contradict a strong terminal signal.
    // Use at most one observation per end. The expected count uses
    // pooled composition, so this is a conservative diagnostic, not a p-value.
    uint64_t checked=0,confirmed=0;
    double expected=0;
    double fraction=1;
    bool contradicted() const {
        return checked>=100 && expected>=20 && confirmed<=checked*ag+2*std::sqrt(1+checked*ag)
               && confirmed+2<.35*expected;
    }
    void calibrate() {
        // Only shrink on a large deficit. Eight pseudo-confirmations temper
        // changes at shallow coverage. Shared witnesses are not independent.
        const double noise=checked*ag;
        if(checked>=100 && expected>=20 && confirmed+3*std::sqrt(expected)<expected) {
            fraction=std::clamp((confirmed-noise+8)/(expected+8),0.,1.);
        }
    }
    void check_ends(const Store& db,const Fit& model,const std::atomic<U>* votes) {
        double product[4]={},converted[4]={},ancestral[300]={};
        for(size_t k=0;k<model.grid.size();++k) {
            const auto& m=model.grid[k];
            const double w=model.weights[k];
            for(int j=0;j<4;++j) {
                double d=m.gc*m.amplitude*std::exp(-j/m.tau);
                product[j]+=w*(1-m.gc+d);
                converted[j]+=w*d;
            }
            for(int j=0;j<300;++j)
                ancestral[j]+=w*m.gc*(1-m.amplitude*std::exp(-j/m.tau));
        }
        double gc=0;
        for(size_t k=0;k<model.grid.size();++k) gc+=model.weights[k]*model.grid[k].gc;
        for(U i=0;i<db.rows.size();++i) {
            for(int end=0;end<2;++end) {
                U q=2*i+end,v=votes[q].load(std::memory_order_relaxed);
                if(!v) continue;
                auto s=db.get(q);
                for(int j=0;j<4;++j) {
                    int b=(v>>(2*j))&3,dist=int((v>>12)&511)+j;
                    if(dist<8 || dist>=300 || s[j]!=3 || ((v>>(22+j))&1) || (b!=1 && b!=3)) continue;
                    ++checked;
                    confirmed+=b==1;
                    expected+=converted[j]/product[j]*ancestral[dist]/gc;
                    break;
                }
            }
        }
    }

    // At distance d, bf[d][0] is the likelihood ratio for observing C
    // in the witness and bf[d][1] for observing T.
    double bf[300][2]{};
    double ag=0,ga=0;
    uint64_t a=0,g=0;
    void fit(const Store& db,const Fit& model,const std::atomic<U>* votes, const OpenSlots *open=nullptr) {
        uint64_t a_to_g=0,g_to_a=0;
        for(U q=0;q<2*db.rows.size();++q) {
            if (open && !open->has(q/2)) continue;
            U v=votes[q].load(std::memory_order_relaxed);
            if(!v) continue;
            const auto s=db.get(q);
            for(int j=0;j<6;++j) {
                if((v>>(22+j))&1) continue;
                const int b=(v>>(2*j))&3;
                if(b!=0 && b!=2) continue;
                if(s[j]==0) { ++a; a_to_g+=b==2; }
                if(s[j]==2) { ++g; g_to_a+=b==0; }
            }
        }
        // One mismatch in 100 pseudo-observations stabilizes sparse controls.
        ag=(a_to_g+1.)/(a+100.);
        ga=(g_to_a+1.)/(g+100.);
        if (open) {
            // Short matches can overstate support. Add a standard error
            // to a smoothed disagreement estimate in each control direction.
            auto conservative=[](double x,double n) {
                double p = (x + .5)/(n + 1);
                return std::min(.5,p + std::sqrt(p*(1 - p)/(n+1)));
            };
            ag=conservative(a_to_g,a);
            ga=conservative(g_to_a,g);
        }
        double gc=0;
        for(size_t k=0;k<model.grid.size();++k) gc+=model.weights[k]*model.grid[k].gc;
        for(int d=0;d<300;++d) {
            double damage=0;
            for(size_t k=0;k<model.grid.size();++k) {
                const auto& m=model.grid[k];
                damage+=model.weights[k]*m.gc*m.amplitude*std::exp(-d/m.tau);
            }
            damage/=gc;
            // Under conversion the target precursor is C. Otherwise the
            // observed T is original. A witness C may itself convert to T.
            const double pc1=(1-ga)*(1-damage),pc0=ag*(1-damage);
            bf[d][0]=pc1/pc0;
            bf[d][1]=(1-pc1)/(1-pc0);
        }
    }
};
struct Context {
    Motif motif;
    std::vector<Matrix> matrices;
    double rho=0;
    std::vector<std::array<double,300>> rates;
    void train(const Fit& fit) {
        if(!fit.resolved) return;
        rates.resize(fit.grid.size());
        for(size_t k=0;k<fit.grid.size();++k) {
            const auto& m=fit.grid[k];
            if(motif.active) matrices.push_back(motif.transition(m.gc,rho));
            for(int j=0;j<300;++j)
                rates[k][j]=m.amplitude*std::exp(-j/m.tau);
        }
    }
};

// Sample one anchor per interval, keeping both outer strands. The
// minimizer is confined to the comparison region. A possible overhang
// cannot affect the chosen seed, or enter its own comparison.
struct Anchor {
    U key = UINT32_MAX;
    int pos = -1;
    static constexpr int width = 15;
    static constexpr U mask = (1u << 30) - 1;
    static U mix(U x) {
        // A bijection of 32-bit words. Ties use the leftmost minimizer.
        x ^= x >> 16;
        x *= 0x7feb352du;
        x ^= x >> 15;
        x *= 0x846ca68bu;
        x ^= x >> 16;
        return x;
    }
    static bool diverse(U x) {
        constexpr U odd = 0x15555555u;
        U a = x & odd, b = (x >> 1) & odd;
        return (a & b) && (a & ~b) && (b & ~a) && (odd & ~(a | b));
    }
// Compare (mixed key, position) as one word so equal keys preserve
    // the leftmost minimizer. An all-ones value is never a real position.
    template <class Emit> static void scan(View r, int first, int last, int window, Emit emit) {
        if (last - first < width + window - 1) return;
        U code = 0;
        for (int j = first; j < first + width - 1; ++j)
            code = (code << 2) | r[j];
        auto next = [&](int pos) {
            code = ((code << 2) | r[pos + width - 1]) & mask;
            return diverse(code) ? (uint64_t(mix(code)) << 32) | U(pos) : UINT64_MAX;
        };
        auto output = [&](uint64_t v) { emit(Anchor{U(v >> 32), int(U(v))}); };
        const int stop = last - width + 1;
        uint64_t best = UINT64_MAX;
        // Index construction uses a single window. Avoid maintaining a
        // monotonic queue for just one minimum.
        if (stop == first + window) {
            for (int pos = first; pos < stop; ++pos)
                best = std::min(best, next(pos));
            if (best != UINT64_MAX) output(best);
            return;
        }
        // A window contains at most sixteen keys. Track only its minimum
        // until that entry expires. Other keys stay in the local ring.
        uint64_t recent[16], seen = UINT64_MAX;
        for (int pos = first; pos < stop; ++pos) {
            const uint64_t v = next(pos);
            recent[pos & 15] = v;
            const int begin = pos + 1 - window;
            if (begin > first && U(best) < U(begin)) {
                best = v;
                for (int j = begin; j < pos; ++j)
                    best = std::min(best, recent[j & 15]);
            } else {
                best = std::min(best, v);
            }
            if (begin >= first && best != UINT64_MAX && best != seen) {
                seen = best;
                output(best);
            }
        }
    }

};

inline int agreement(View r, View w, int start, int minimum) {
    // At least four bases stay outside the comparison. Recover two more
    // held-out positions when the distal region is sufficient on its own.
    if (start < 1 || r.len < 30 || w.len < 30) return 0;
    int end = std::min(r.len, w.len - start);
    if (end < minimum + 4) return 0;
    int best = 0, errors = 0;
    for (int j = 6; j < end && errors <= 3; ++j) {
        errors += r[j] != w[j + start];
        best = std::max(best, j - 5 - 4 * errors);
        if (best >= minimum) return 6;
    }
    return best >= minimum - 2 && r[4] == w[4 + start] && r[5] == w[5 + start] ? 4 : 0;
}
// Parallel construction keeps the same saturated-bucket rule and the
// same compact memory layout. Count, layout, insertion and lookup are
// disjoint phases, with a thread join between mutations and readers.
struct AnchorDirectory {
    struct Block {
        U base = 0, wide = 0, skip = 0;
        std::atomic<unsigned char> pos[33];
        Block() {
            for (auto &x : pos)
                std::atomic_init(&x, static_cast<unsigned char>(0));
        }
    };
    using Wide = std::array<std::atomic<uint16_t>, 33>;
    std::vector<Block> blocks;
    std::deque<Wide> extra;
    explicit AnchorDirectory(U n) : blocks(n / 32) {}
    static constexpr auto relaxed = std::memory_order_relaxed;
    void count(U key) {
        auto &slot = blocks[key >> 5].pos[key & 31];
        auto x = slot.load(relaxed);
        while (x <= 128 && !slot.compare_exchange_weak(x, static_cast<unsigned char>(x + 1), relaxed)) {
        }
    }
    U layout() {
        U total = 0;
        for (auto &b : blocks) {
            b.base = total;
            unsigned sum = 0;
            for (int j = 0; j < 32; ++j) {
                unsigned v = b.pos[j].load(relaxed);
                if (v <= 128)
                    sum += v;
                else
                    b.skip |= 1u << j;
            }
            if (sum > 255) {
                extra.emplace_back();
                b.wide = static_cast<U>(extra.size());
            }
            unsigned end = 0;
            for (int j = 0; j <= 32; ++j) {
                unsigned v = b.pos[j].load(relaxed);
                if (v <= 128) end += v;
                if (b.wide)
                    std::atomic_init(&extra[b.wide - 1][j], static_cast<uint16_t>(end));
                else
                    b.pos[j].store(static_cast<unsigned char>(end), relaxed);
            }
            total += sum;
        }
        return total;
    }
    U claim(U key) {
        auto &b = blocks[key >> 5];
        U j = key & 31;
        if (b.skip & (1u << j)) return UINT32_MAX;
        auto cursor =
            b.wide ? extra[b.wide - 1][j].fetch_sub(1, relaxed) : b.pos[j].fetch_sub(1, relaxed);
        return b.base + cursor - 1;
    }
    std::pair<U, U> range(U key) const {
        const auto &b = blocks[key >> 5];
        auto j = key & 31;
        if (!b.wide) return {b.base + b.pos[j].load(relaxed), b.base + b.pos[j + 1].load(relaxed)};
        const auto &a = extra[b.wide - 1];
        return {b.base + a[j].load(relaxed), b.base + a[j + 1].load(relaxed)};
    }
    size_t bytes() const { return blocks.size() * sizeof(Block) + extra.size() * sizeof(Wide); }
};
inline void warm_address(const void *ptr) {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(ptr, 0, 1);
#else
    (void)ptr;
#endif
}

int adaptive_minimum(const Store &db) {
    int minimum = 17;
    for (uint64_t limit = 32000; db.eligible > limit; limit *= 4)
        ++minimum;
    return minimum;
}

U adaptive_buckets(const Store &db) {
    U count = 1u << 16;
    while (count < (1u << 30) && count < 8 * db.eligible)
        count *= 2;
    return count;
}

// Four additional held-out positions when the anchor and validation
// both start at least ten bases from the end. Any disagreement at one
// position removes that site. A second witness never adds a second vote.
struct ExtraSites {
    using Byte = unsigned char;
    using Cell = std::atomic<Byte>;
    std::unique_ptr<Cell[]> data;
    void allocate(size_t n) {
        data.reset(new Cell[n]);
        for (size_t i = 0; i < n; ++i) data[i].store(0, std::memory_order_relaxed);
    }
    static bool independent(View r, View w, int start, int minimum) {
        const int end = std::min(r.len, w.len - start);
        if (start < 1 || end < minimum + 10) return false;
        int errors = 0;
        for (int j = 10; j < end && errors <= 3; ++j) {
            errors += r[j] != w[j + start];
            if (j - 9 - 4 * errors >= minimum) return true;
        }
        return false;
    }
    static Byte encode(View r, View w, int start) {
        unsigned value = 0;
        for (int j = 6; j < 10; ++j) {
            const unsigned change = r[j] ^ w[j + start];
            const unsigned code = change == 0 ? 1 : (change == 2 ? 2 : 3);
            value |= code << (2 * (j - 6));
        }
        return Byte(value);
    }
    Byte get(U q) const { return data ? data[q].load(std::memory_order_relaxed) : 0; }
    void add(U target, View r, View w, int start) {
        data[target].fetch_or(encode(r, w, start), std::memory_order_relaxed);
    }
};

// Choose one distal anchor on long fragments when the index only
// has one pass. Keep the earlier anchor for short sequences. The
// window fits in the low four metadata bits even at the row limit.
inline int adaptive_shift(int minimum, int offset, int length) {
    return minimum > 21 && offset == 6 && length >= minimum + 18 ? 4 : 0;
}

// Reserve the four target bases irrespective of the offset of the
// internal anchor. Check both the best sequence span and divergence
// in the rest of the tract away from the far ends.
inline bool partial_span(View r, View w, int start, int minimum, int offset) {
    if (start < 1 || r.len < 30 || w.len < 30 || offset < 4) return false;
    const int end = std::min(r.len, w.len - start);
    if (end < minimum + offset) return false;
    int errors = 0, best = 0;
    for (int j = offset; j < end && errors <= 3; ++j) {
        errors += r[j] != w[j + start];
        best = std::max(best, j + 1 - offset - 4 * errors);
    }
    if (best < minimum) return false;
    errors = 0;
    for (int j = 4; j < end - 3; ++j)
        errors += r[j] != w[j + start];
    return errors <= 1 + (end - 7) / 16;
}

// Optional side output from the ordinary staggered overlap search. Save the
// strongest independent comparison per oriented end. We hold out all tested
// positions, including when deciding between candidate spans.
struct CTMatch {
    using Word = uint64_t;
    static constexpr int width = 12;
    static constexpr auto relaxed = std::memory_order_relaxed;
    std::unique_ptr<std::atomic<Word>[]> best;
    int nominal;
    CTMatch(size_t n, int minimum) : best(new std::atomic<Word>[2 * n]), nominal(minimum) {
        for (size_t i = 0; i < 2 * n; ++i) best[i].store(0, relaxed);
    }
    void add(U target, U witness, View r, View w, int start, int left) {
        const int stop = std::min(r.len, w.len - start);
        if (start < 1 || stop < left + nominal - 2) return;
        int errors = 0, span = 0;
        for (int j = left; j < stop && errors <= 5; ++j) {
            errors += r[j] != w[start + j];
            span = std::max(span, j + 1 - left - 4 * errors);
        }
        if (span < nominal - 2) return;
        const int hold = std::min(width, left);
        // Prefer well corroborated spans, then a wider test region.
        const Word order = 8 * std::min(nominal + 6, span) + hold * 2;
        const Word value = order << 54 | Word(span) << 45 | Word(hold) << 41 |
                           Word(start) << 32 | witness;
        auto &slot = best[target];
        Word old = slot.load(relaxed);
        while (value > old && !slot.compare_exchange_weak(old, value, relaxed)) {}
    }
    struct Found {
        U witness;
        int start, hold, span;
    };
    Found get(U target) const {
        Word v = best[target].load(relaxed);
        return {U(v),int((v >> 32) & 511),int((v >> 41) & 15),int((v >> 45) & 511)};
    }
};

void adaptive_pass(const Store &db, std::atomic<U> *votes, int threads, int minimum, int offset,
                   int window, ExtraSites *extra = nullptr, const OpenSlots *open = nullptr,
                   CTMatch *ct = nullptr) {
    size_t n = db.rows.size();
    if (window < 1 || window > 16) throw std::logic_error("anchor interval");
    const U buckets = adaptive_buckets(db);
    const U mask = buckets - 1;
    if (extra && window + adaptive_shift(minimum, offset, 300) > 16)
        throw std::logic_error("anchor metadata overflow");
    const int limit = offset + Anchor::width + window - 1;
    auto visit = [&](auto emit) {
        parallel(2 * n, threads, [&](size_t i) {
            U q = static_cast<U>(i);
            auto r = db.get(q);
            const int shift = extra ? adaptive_shift(minimum, offset, r.len) : 0;
            if (r.len >= std::max(30, limit + shift))
                Anchor::scan(r, offset + shift, limit + shift, window, [&](Anchor x) { emit(q, x); });
        });
    };
    AnchorDirectory ptr(buckets);
    visit([&](U, Anchor x) { ptr.count(x.key & mask); });
    U sum = ptr.layout();
    std::vector<U> index(sum);
    std::vector<unsigned char> meta(sum);
    visit([&](U q, Anchor x) {
        U pos = ptr.claim(x.key & mask);
        if (pos != UINT32_MAX) {
            index[pos] = q;
            meta[pos] = ((x.key >> 24) & 0xf0) | U(x.pos - offset);
        }
    });
    std::cerr << "anchors=" << sum << " buckets=" << buckets
              << " index_bytes=" << ptr.bytes() + index.size() * sizeof(U) + meta.size()
              << " minimum=" << minimum << " window=" << window << " offset=" << offset << "\n";
    // Batch the unrelated random loads. The same candidate pairs and
    // the same held-out comparisons are used as in the direct loop.
    struct Request {
        U q, key, lo, hi;
        int pos;
    };
    struct Match {
        U q, target;
        int start;
        View r;
    };
    constexpr int batch = 96;
    auto scan_window = [&](size_t first, size_t last) {
        Request req[batch];
        Match hits[batch];
        int nr = 0, nh = 0;
        auto compare = [&]() {
            for (int i = 0; i < nh; ++i) {
                auto &h = hits[i];
                h.r = db.get(h.target);
                warm_address(h.r.data);
            }
            for (int i = 0; i < nh; ++i) {
                const auto &h = hits[i];
                auto w = db.get(h.q);
                if (ct) ct->add(h.target, h.q, h.r, w, h.start, offset);
                if (!votes || (open && !open->has(h.target / 2))) continue;
                const bool deep = extra && offset + adaptive_shift(minimum, offset, h.r.len) >= 10 &&
                                  ExtraSites::independent(h.r, w, h.start, minimum);
                if (deep) extra->add(h.target, h.r, w, h.start);
                const int hold = open ? (partial_span(h.r, w, h.start, minimum, offset) ? 4 : 0)
                                      : agreement(h.r, w, h.start, minimum);
                if (!hold) continue;
                U prefix = 0;
                for (int pos = 0; pos < hold; ++pos)
                    prefix |= w[h.start + pos] << (2 * pos);
                vote(votes[h.target], prefix, h.start);
                if (hold == 4) votes[h.target].fetch_or(3u << 26, std::memory_order_relaxed);
            }
            nh = 0;
        };
        auto lookup = [&]() {
            for (int i = 0; i < nr; ++i) {
                auto &r = req[i];
                const auto range = ptr.range(r.key & mask);
                r.lo = range.first;
                r.hi = range.second;
                if (r.lo == r.hi || r.hi - r.lo > 64) continue;
                warm_address(meta.data() + r.lo);
                warm_address(index.data() + r.lo);
            }
            for (int i = 0; i < nr; ++i) {
                const auto &r = req[i];
                if (r.hi - r.lo > 64) continue;
                for (U k = r.lo; k < r.hi; ++k) {
                    if ((meta[k] & 0xf0) != ((r.key >> 24) & 0xf0)) continue;
                    U target = index[k];
                    if (target / 2 == r.q / 2) continue;
                    if (open && !ct && !open->has(target / 2)) continue;
                    const int start = r.pos - offset - int(meta[k] & 15);
                    if (start < 1 || db.get(r.q).len - start < (ct ? std::min(minimum + 4, ct->nominal - 2 + offset) : minimum + 4)) continue;
                    warm_address(db.rows.data() + target / 2);
                    hits[nh++] = {r.q, target, start, {}};
                    if (nh == batch) compare();
                }
            }
            nr = 0;
        };
        for (size_t id = first; id < last; ++id) {
            const U q = static_cast<U>(id);
            auto w = db.get(q);
            if (w.len < 30) continue;
            Anchor::scan(w, offset + 1, w.len, window, [&](Anchor x) {
                warm_address(ptr.blocks.data() + ((x.key & mask) >> 5));
                req[nr++] = {q, x.key, 0, 0, x.pos};
                if (nr == batch) lookup();
            });
        }
        if (nr) lookup();
        if (nh) compare();
    };
    constexpr size_t step = 32;
    parallel((2 * n + step - 1) / step, threads,
             [&](size_t block) { scan_window(block * step, std::min(2 * n, (block + 1) * step)); });
}

void adaptive_collect(const Store &db, std::atomic<U> *votes, int threads, ExtraSites *extra = nullptr) {
    const int minimum = adaptive_minimum(db);
    if (extra) extra->allocate(2 * db.rows.size());
    adaptive_pass(db, votes, threads, minimum, 6, minimum - 16, extra);
    if (minimum <= 21) {
        adaptive_pass(db, votes, threads, minimum, 10, minimum - 16, extra);
    }
}

// Collect only after the fit and library decision are frozen. Reuse
// empty slots, leaving the original evidence and its calibration intact.
struct Supplement {
    OpenSlots open;
    Evidence model;
    bool enabled = false;

    void collect(const Store &db, std::atomic<U> *votes, const ExtraSites &extra,
                 const Fit &fit, int threads, const Evidence &unmatched) {
        const size_t n = db.rows.size();
        open.resize(n);
        for (size_t q = 0; q < 2 * n; q += 2)
            if (!votes[q].load() && !votes[q + 1].load() && !extra.get(q) && !extra.get(q + 1))
                open.include(q / 2);
        const int minimum = adaptive_minimum(db) - 2;
        for (int offset : {4, 8})
            adaptive_pass(db, votes, threads, minimum, offset, std::max(1, minimum - 16), nullptr, &open);
        model.fit(db, fit, votes, &open);
        model.fraction = unmatched.fraction;
        enabled = model.a >= 30 && model.g >= 30 && std::max(model.ag, model.ga) < .20;
        size_t used = 0;
        for (size_t q = 0; q < 2 * n; q += 2) {
            if (!open.has(q / 2) || !(votes[q].load() || votes[q + 1].load())) continue;
            ++used;
            if (!enabled) {
                votes[q].store(0);
                votes[q + 1].store(0);
            }
        }
        std::cerr << "supplement=" << used << " extra_A=" << model.a << " extra_G=" << model.g
                  << " extra_ag=" << model.ag << " extra_ga=" << model.ga << " active=" << enabled << "\n";
    }
    bool has(U id) const { return enabled && open.has(id); }
};

struct EndShape {
    // Compare the orientation-specific transition against both
    // directions of its complement. Downweight positions further from
    // the end. Multiple sites from one read are dependent.
    double net = 0, variance = 1, all = 0, ss = 1, tail = 0, tail_ss = 1;
    static constexpr double w[12] = {1.,        .77880078, .60653066, .47236655, .36787944, .28650480,
                                     .22313016, .17377394, .13533528, .10539922, .08208500, .06392786};
    void add(int j, int q, int a) {
        double x = 0;
        if (q == 3 && a == 1) x = 1;
        if ((q == 0 && a == 2) || (q == 2 && a == 0)) x = -.5;
        net += w[j] * x;
        variance += w[j] * w[j] * x * x;
    }
    void record(double x, double inside) {
        all += x;
        ss += x * x;
        tail += inside;
        tail_ss += inside * inside;
    }
    double excess() const { return net / std::sqrt(variance); }
    double shape() const { return all / std::sqrt(ss); }
    double shoulder() const { return tail / std::sqrt(tail_ss); }
    bool supports(double z, double low, double expected, double observed) const {
        if (low < 1 || shape() < 4 || z < 1.5) return false;
        if (z >= 2 && excess() >= 3) return true;
        return observed >= .1 * expected && excess() >= 2 &&
               excess() + .5 * std::clamp(shoulder(), 0., 2.) >= 3;
    }
};

// Compare T supported by C with A supported by G at the same end
// and offset. Under the working null, transition mismatch rates
// agree within each stratum. The two orientations of a molecule can
// share evidence. Do not square a separate contribution for every base.
struct StrandContrast {
    struct Cell {
        double n[2]{}, changed[2]{};
        double size() const { return n[0] + n[1]; }
        bool useful() const { return n[0] >= 20 && n[1] >= 20; }
        double contribution(int t, int mismatch) const {
            if (!useful()) return 0.;
            const double p = (changed[0] + changed[1]) / size();
            return (t - n[1] / size()) * (mismatch - p);
        }
    };
    Cell cells[2][6]{};
    double sum[2]{}, squares[2]{}, joint = 0;
    double end(int e) const { return sum[e] / std::sqrt(1. + squares[e]); }
    double combined() const { return (sum[0] + sum[1]) / std::sqrt(1. + joint); }
    // Reuse the same decision strength for oriented transition
    // corroboration. The contrasts share observations and need not
    // follow a standard normal distribution.
    static bool strong(double combined, double left, double right) {
        return combined >= 4 && left >= 1.65 && right >= 1.65;
    }
    bool supports() const { return strong(combined(), end(0), end(1)); }
    void record(double left, double right) {
        sum[0] += left;
        sum[1] += right;
        squares[0] += left * left;
        squares[1] += right * right;
        joint += (left + right) * (left + right);
    }
    void measure(const Store &db, const std::atomic<U> *votes) {
        // Run only for unresolved libraries with preliminary support.
        for (int pass = 0; pass < 2; ++pass) {
            for (U i = 0; i < db.rows.size(); ++i) {
                double d[2]{};
                for (U e = 0; e < 2; ++e) {
                    const U v = votes[2 * i + e].load(std::memory_order_relaxed);
                    if (!v) continue;
                    const auto r = db.get(2 * i + e);
                    if (!r.len) continue;
                    for (int j = 0; j < 6; ++j) {
                        if ((v >> (22 + j)) & 1) continue;
                        const int q = r[j], a = (v >> (2 * j)) & 3;
                        if ((q != 3 && q != 0) || (a != q && (a ^ q) != 2)) continue;
                        const int t = q == 3, mismatch = a != q;
                        auto &c = cells[e][j];
                        if (!pass) {
                            ++c.n[t];
                            c.changed[t] += mismatch;
                        } else {
                            d[e] += EndShape::w[j] * c.contribution(t, mismatch);
                        }
                    }
                }
                if (pass) record(d[0], d[1]);
            }
        }
    }
};

// Separate the molecules contributing the composition contrast from
// those contributing the transition contrast. No annotations enter.
struct SplitEvidence {
    using Cell = StrandContrast::Cell;
    struct Pair {
        double sum[2]{}, ss[2]{}, joint = 0;
        void add(double a, double b) {
            sum[0] += a;
            sum[1] += b;
            ss[0] += a * a;
            ss[1] += b * b;
            joint += (a + b) * (a + b);
        }
        double signal() const { return (sum[0] + sum[1]) / std::sqrt(1. + joint); }
        double side(int e) const { return sum[e] / std::sqrt(1. + ss[e]); }
        double low() const { return std::min(side(0), side(1)); }
    } outside, inside;
    Cell cells[2][10]{};
    size_t unmatched = 0, matched = 0;
    bool supports() const {
        // Both components must carry evidence in both orientations.
        // These are descriptive statistics. Witnesses may be shared.
        return unmatched >= 1000 && matched >= 500 &&
               inside.signal() >= 2.6 && outside.signal() >= 2.6 &&
               inside.low() >= 1. && outside.low() >= 1. &&
               inside.signal() + outside.signal() >= 6.;
    }
    // The unmatched end profile is sensitive to selection. Limit the
    // support it can supply, and require a transition excess conditional
    // on observed base and orientation among the matched targets.
    // These are empirical screens, not calibrated Gaussian probabilities.
    bool balanced() const {
        return unmatched >= 1000 && matched >= 500 &&
               inside.low() >= .5 && outside.low() >= .5 &&
               inside.signal() >= 2. && outside.signal() >= 2. &&
               inside.signal() + std::min(3., outside.signal()) >= 5.1;
    }
    void measure(const Store &db, const std::atomic<U> *votes, const ExtraSites &extra) {
        for (int pass = 0; pass <= 1; ++pass) {
            for (U i = 0; i < db.rows.size(); ++i) {
                if (!db.get(2 * i).len) continue;
                U obs[2], aux[2];
                for (U e = 0; e < 2; ++e) {
                    obs[e] = votes[2 * i + e].load(std::memory_order_relaxed);
                    aux[e] = extra.get(2 * i + e);
                }
                double d[2]{};
                if (!(obs[0] || obs[1] || aux[0] || aux[1])) {
                    if (pass) continue;
                    ++unmatched;
                    for (int e = 0; e < 2; ++e) {
                        auto r = db.get(2 * i + e);
                        for (int j = 0; j < 12; ++j)
                            d[e] += EndShape::w[j] * (r[j] >= 2 ? 1 : -1);
                    }
                    outside.add(d[0], d[1]);
                    continue;
                }
                if (!pass) ++matched;
                for (int e = 0; e < 2; ++e) {
                    auto r = db.get(2 * i + e);
                    for (int j = 0; j < 10; ++j) {
                        if (r[j] != 3 && r[j] != 0) continue;
                        int y = 0;
                        if (j < 6) {
                            if (!obs[e] || ((obs[e] >> (j + 22)) & 1)) continue;
                            const int z = r[j] ^ ((obs[e] >> (j * 2)) & 3);
                            if (z & 1) continue;
                            y = z == 2;
                        } else {
                            const int z = (aux[e] >> (2 * (j - 6))) & 3;
                            if (z != 1 && z != 2) continue;
                            y = z == 2;
                        }
                        auto &c = cells[e][j];
                        const int t = r[j] == 3;
                        if (!pass) {
                            ++c.n[t];
                            c.changed[t] += y;
                        } else {
                            d[e] += EndShape::w[j] * c.contribution(t, y);
                        }
                    }
                }
                if (pass) inside.add(d[0], d[1]);
            }
        }
    }
};

// An auxiliary screen for libraries with a weak signal on a strong
// end-composition gradient. Only transitions among independently held-out
// positions are eligible. Count each site once, even with multiple matches.
// All of these are relative diagnostics. Neighbouring bases are correlated.
struct TransitionBalance {
    struct Cell {
        uint64_t same[4]{}, swap[4]{};
        void add(unsigned observed, unsigned code) {
            if (code == 1) ++same[observed];
            if (code == 2) ++swap[observed];
        }
    };
    Cell by_end[2][10]{};
    double background = 0, contrast = 0, side[2]{}, pair = 0;
    // A broad terminal rise in other transitions can produce an apparent
    // target excess even at high depth. Compare sites 0..3 with 6..9
    // within each end and observed base. Under an exchangeable null the
    // outer mismatch count conditional on the margins is hypergeometric.
    // These sites may be correlated. This is a safeguard, not a p-value.
    double control_rise = 0, control_side[2]{};
    bool background_rises() const {
        return control_rise >= 3 && control_side[0] >= 1 && control_side[1] >= 1;
    }
    void check_background() {
        double residual[2]{}, variance[2]{};
        for (int e = 0; e < 2; ++e) {
            for (int b = 0; b < 3; ++b) {
                double n[2]{}, x[2]{};
                for (int j = 0; j < 10; ++j) {
                    if (j == 4 || j == 5) continue;
                    const auto &c = by_end[e][j];
                    const int inner = j >= 6;
                    x[inner] += c.swap[b];
                    n[inner] += c.same[b] + c.swap[b];
                }
                if (!n[0] || !n[1]) continue;
                const double total = n[0] + n[1], rate = (x[0] + x[1]) / total;
                residual[e] += x[0] - n[0] * rate;
                variance[e] += n[0] * n[1] * rate * (1 - rate) / (total - 1);
            }
            control_side[e] = residual[e] / std::sqrt(variance[e] + .25);
        }
        control_rise = (residual[0] + residual[1]) / std::sqrt(variance[0] + variance[1] + .5);
    }

    void measure(const Store &db, const std::atomic<U> *votes, const ExtraSites &extra) {
        for (U q = 0; q < 2 * db.rows.size(); ++q) {
            const U v = votes[q].load(std::memory_order_relaxed), aug = extra.get(q);
            if (!v && !aug) continue;
            const auto r = db.get(q);
            if (v) {
                for (int j = 0; j < 6; ++j) {
                    if ((v >> (j + 22)) & 1) continue;
                    const U step = r[j] ^ ((v >> (2 * j)) & 3);
                    by_end[q & 1][j].add(r[j], step == 0 ? 1 : (step == 2 ? 2 : 0));
                }
            }
            if (aug) {
                for (int j = 6; j < 10; ++j)
                    by_end[q & 1][j].add(r[j], (aug >> (2 * (j - 6))) & 3);
            }
        }
        finish();
    }
    void finish() {
        check_background();
        // The three other transition directions give an estimate of
        // discordance independent of the T-with-C count.
        double other = 0, count = 0;
        for (const auto &end : by_end)
            for (const auto &cell : end)
                for (int b = 0; b < 3; ++b) {
                    other += cell.same[b];
                    count += cell.swap[b];
                }
        background = other > 0 ? count / other : 0;
        const double guard = std::clamp((background - .005) / .010, 0., 1.);
        double change[2]{}, var[2] = {.25, .25}, agree = 0, variance = .5;
        for (int e = 0; e < 2; ++e) {
            for (int j = 0; j < 10; ++j) {
                const auto &cell = by_end[e][j];
                const auto &n = cell.same;
                const auto &s = cell.swap;
                const double m = s[0] + s[1] + s[2] + s[3];
                if (!m) continue;
                // With symmetric transitions, compare the two products
                // within A/T and the precursors within C/G. Raise the
                // reference fraction toward the larger of the two when
                // local divergence makes end selection more influential.
                const double t = (n[3] + 8.) / (n[3] + n[0] + 16.);
                const double c = (n[1] + 8.) / (n[1] + n[2] + 16.);
                const double p = .25 * (t + c + guard * std::abs(t - c));
                const double w = EndShape::w[j];
                change[e] += w * (s[3] - p * m);
                var[e] += w * w * m * p * (1 - p);
                // Require the C/T pair as a whole to exceed the A/G
                // pair after accounting for the matched base counts.
                const double u = (n[3] + n[1] + 16.) / (n[0] + n[1] + n[2] + n[3] + 32.);
                agree += w * (s[3] + s[1] - u * m);
                variance += w * w * m * u * (1 - u);
            }
            side[e] = change[e] / std::sqrt(var[e]);
        }
        contrast = (change[0] + change[1]) / std::sqrt(var[0] + var[1]);
        pair = agree / std::sqrt(variance);
    }
    bool supports() const {
        return StrandContrast::strong(contrast, side[0], side[1]) && pair >= 1 && !background_rises();
    }
};

struct Direction {
    EndShape profile;
    struct LengthCell {
        double n = 0, s = 0, ss = 0, hit = 0, noise = 0, t = 0, a = 0;
    };
    std::array<LengthCell, 301> length{};
    struct Moment {
        double n = 0, s = 0, ss = 0;
        void add(double a) {
            ++n;
            s += a;
            ss += a * a;
        }
        double mean() const { return s / std::max(1., n); }
        double variance_mean() const {
            return std::max(0., ss / std::max(1., n) - mean() * mean()) / std::max(1., n);
        }
        double signal() const { return s / std::sqrt(std::max(1., ss)); }
    };
    Moment side[2], both, by_overlap[2], tail;
    double all_products = 0, all_controls = 0, all_hits = 0, all_noise = 0, extended = 0;
    double products = 0, control = 0, hit[2]{}, noise = 0, expected = 0;
    double z = 0, shift = 0, delta = 0, observed = 0, deficit = 0, fraction[2] = {1, 1};
    double source_weight = 1;
    // Count each base at most once. Same-coordinate duplicates without
    // an overhang do not corroborate each other. These standardized
    // contrasts are screening diagnostics, not independent-sample tests.
    void measure(const Store &db, const Fit &fit, const std::atomic<U> *votes) {
        double change[300]{}, gc = 0;
        uint64_t opportunities[4][300]{};
        for (size_t k = 0; k < fit.grid.size(); ++k) {
            const auto &m = fit.grid[k];
            const double w = fit.weights[k] * m.gc;
            gc += w;
            for (int j = 0; j < 300; ++j)
                change[j] += w * m.amplitude * std::exp(-j / m.tau);
        }
        for (U i = 0; i < db.rows.size(); ++i) {
            if (!db.get(2 * i).len) continue;
            int x = 0, interior = 0;
            double overall = 0, inner = 0;
            auto &cell = length[db.get(2 * i).len];
            bool overlaps = false;
            for (U e = 0; e < 2; ++e) {
                const auto r = db.get(2 * i + e);
                U v = votes[2 * i + e].load(std::memory_order_relaxed);
                overlaps |= v != 0;
                int value = 0;
                for (int j = 4; j < 12; ++j) {
                    const int sign = r[j] >= 2 ? 1 : -1;
                    interior += sign;
                    inner += EndShape::w[j] * sign;
                }
                for (int j = 0; j < 6; ++j) {
                    const int observed_base = r[j];
                    if (j < 4) overall += EndShape::w[j] * (observed_base >= 2 ? 1 : -1);
                    if (v && !((v >> (j + 22)) & 1)) {
                        const int a = (v >> (2 * j)) & 3;
                        profile.add(j, observed_base, a);
                        if (observed_base == 3 && (a == 1 || a == 3)) {
                            ++all_products;
                            all_hits += a == 1;
                        }
                        if ((observed_base == 0 || observed_base == 2) && (a == 0 || a == 2)) {
                            ++all_controls;
                            all_noise += observed_base != a;
                        }
                    }
                    if (j >= 4) continue;
                    const int b = r[j];
                    value += b >= 2 ? 1 : -1;
                    if (!v || ((v >> (j + 22)) & 1)) continue;
                    const int a = (v >> (2 * j)) & 3;
                    if (b == 3 && (a == 1 || a == 3)) {
                        ++products;
                        hit[e] += a == 1;
                        ++cell.t;
                        cell.hit += a == 1;
                        const int d = ((v >> 12) & 511) + j;
                        ++opportunities[j][d];
                    }
                    if (b == 0 && (a == 0 || a == 2)) {
                        ++control;
                        noise += a == 2;
                        ++cell.a;
                        cell.noise += a == 2;
                    }
                }
                side[e].add(value);
                x += value;
            }
            profile.record(overall + inner, inner);
            ++cell.n;
            cell.s += x;
            cell.ss += x * x;
            both.add(x);
            tail.add(interior);
            by_overlap[overlaps].add(x);
        }
        // Reduce in the same order even when input records move.
        for (int j = 0; j < 4; ++j)
            for (int d = 0; d < 300; ++d)
                expected += opportunities[j][d] * (change[j] / (1 - gc + change[j])) *
                            (1 - change[d] / gc);
        if (products < 1 || control < 1) return;
        const double hits = hit[0] + hit[1];
        const double p = (hits + noise + 1) / (products + control + 2);
        z = (hits / products - noise / control) / std::sqrt(p * (1 - p) * (1 / products + 1 / control));
        const double q = (all_hits + all_noise + 1) / (all_products + all_controls + 2);
        extended = (all_hits / all_products - all_noise / all_controls) /
                   std::sqrt(q * (1 - q) * (1 / all_products + 1 / all_controls));
        const double baseline = products * (noise + 1) / (control + 100);
        observed = hits - baseline;
        deficit = (expected - observed) / std::sqrt(1 + expected + baseline);
        if (by_overlap[0].n >= 500 && by_overlap[1].n >= 500) {
            delta = by_overlap[0].mean() - by_overlap[1].mean();
            shift =
                delta / std::sqrt(1e-12 + by_overlap[0].variance_mean() + by_overlap[1].variance_mean());
        }
        if (deficit > 3 && expected > 10) {
            const double ratio = std::clamp((observed + 8) / (expected + 8), 0., 1.);
            fraction[1] = std::pow(ratio, .7);
            // Recover signal in the less frequently overlapping stratum
            // only if the two termini give a larger net excess there.
            // A large difference in standard errors can still be a small
            // fraction of the library signal. Attribute only the excess
            // itself to the unmatched stratum. A common selection effect
            // must still be subtracted from both groups.
            const double effect = std::max(.02, both.mean());
            const double excess = std::max(0., delta) / effect * std::clamp(shift / 1.5, 0., 1.);
            fraction[0] = std::min(1., fraction[1] + excess);
            const double matched = by_overlap[1].n / std::max(1., both.n);
            source_weight = 1 + matched * (fraction[0] - fraction[1]);
        }
    }
    bool strong_ends() const {
        return both.signal() >= 4 && std::min(side[0].signal(), side[1].signal()) >= 1.;
    }
    bool resolve() const {
        const double low = std::min(side[0].signal(), side[1].signal());
        const bool ends = strong_ends() || (both.signal() >= 2.5 && low > 0 && z >= 6);
        // A lower first-four-base contrast can be supported by a longer
        // directional tail and a transition control in both orientations.
        // Require an appreciable share of the predicted signal even then.
        const bool decay = z >= 1 && observed >= .1 * expected && extended >= 2 && tail.signal() >= 1.5 &&
                           (extended + tail.signal()) >= 4.5;
        const bool overlap = z >= 2.6 || (z >= 2. && shift >= 1.5 && delta >= .05) || decay;
        const bool shape = profile.supports(z, low, expected, observed);
        return ((ends && overlap) || shape) && expected > 0 && products >= 100 && control >= 100 &&
               hit[0] >= 3 && hit[1] >= 3;
    }
    // Do not call a strongly reversed terminal profile on the strength
    // of the four-base sum. A conflict is a reason to withhold scores,
    // not evidence that the underlying library is free of damage.
    bool shape_conflict() const {
        const double shape = profile.shape();
        if (profile.shoulder() >= -3.) return false;
        // A smaller library can lose the strong shape contrast while
        // retaining a pronounced reversal further in. Require both a
        // negative shape and a shift away from supported molecules.
        return shape < -3. || (shape < 0 && tail.signal() < -3. && shift < -3.);
    }
    bool conditional(const Store &db, const std::atomic<U> *votes, const ExtraSites &extra) const {
        // This extra check addresses large terminal gradients. The
        // overlap contrasts share sites, so a chance excess of transitions
        // should not rescue a weak or one-sided terminal signal.
        if (expected <= 0 || products < 100 || control < 100 || hit[0] < 3 || hit[1] < 3 ||
            z <= 0 || profile.shape() < 2 || profile.shoulder() <= -3 || !strong_ends())
            return false;
        TransitionBalance t;
        t.measure(db, votes, extra);
        std::cerr << "transition_balance=" << t.contrast << " transition_ends=" << t.side[0] << ","
                  << t.side[1] << " transition_pair=" << t.pair << " background=" << t.background
                  << " control_rise=" << t.control_rise << " control_ends=" << t.control_side[0]
                  << "," << t.control_side[1] << " control_conflict=" << t.background_rises()
                  << " conditional_support=" << t.supports() << "\n";
        return t.supports();
    }
    bool disjoint(const Store &db, const std::atomic<U> *votes, const ExtraSites &extra) const {
        // Consider the split only in libraries with actual excess on
        // earlier comparisons, in both orientations and at a meaningful
        // share of the expected rate. This guards against site selection.
        if (expected <= 0 || products < 100 || control < 100 || hit[0] < 3 || hit[1] < 3 ||
            z < 1.5 || observed < .2 * expected)
            return false;
        SplitEvidence test;
        test.measure(db, votes, extra);
        std::cerr << "split_out=" << test.outside.signal() << " split_in=" << test.inside.signal()
                  << " left_right_out=" << test.outside.side(0) << "," << test.outside.side(1)
                  << " left_right_in=" << test.inside.side(0) << "," << test.inside.side(1)
                  << " split_support=" << test.supports()
                  << " balanced_support=" << test.balanced() << "\n";
        return test.supports() || test.balanced();
    }
    bool corroborated(const Store &db, const std::atomic<U> *votes) const {
        if (expected <= 0 || products < 100 || control < 100 || hit[0] < 3 || hit[1] < 3) return false;
        // A terminal shift alone is ambiguous under selection. Require at
        // least a quarter of the fitted signal and no strong opposite end.
        if (profile.shape() < 2 || std::min(side[0].signal(), side[1].signal()) < -1 ||
            z < 2.6 || profile.excess() < 3 || observed < .25 * expected)
            return false;
        StrandContrast test;
        test.measure(db, votes);
        std::cerr << "strand_contrast=" << test.combined() << " strand_ends=" << test.end(0) << ","
                  << test.end(1) << " corroborated=" << test.supports() << "\n";
        return test.supports();
    }
    void report() const {
        std::cerr << "shape=" << profile.shape() << " shoulder=" << profile.shoulder()
                  << " complementary=" << profile.excess() << "\n";
        std::cerr << "overlap_reads=" << by_overlap[1].n << " tests=" << products
                  << " control=" << control << " hit=" << hit[0] << "," << hit[1] << " noise=" << noise
                  << " expected=" << expected << "\n";
        std::cerr << "direction=" << both.signal() << " ends=" << side[0].signal() << ","
                  << side[1].signal() << " extended=" << extended << " tail=" << tail.signal()
                  << " witness=" << z << " shift=" << shift << " delta=" << delta
                  << " deficit=" << deficit << "\n";
        std::cerr << "retained_outside=" << fraction[0] << " retained_inside=" << fraction[1]
                  << " source_weight=" << source_weight << "\n";
    }
};

struct Score {
    double ranked = -1, base = -1;
    int support = 0;
};
Score score(const Store &db, U id, const Fit &fit, const std::atomic<U> *votes, const Evidence &evidence,
            const Context *context = nullptr) {
    auto r = db.get(2 * id);
    if (!r.len || !fit.resolved) return {};
    int gc = 0, sites[12], ns = 0;
    double factors[12];
    int positions[12];
    for (int j = 0; j < r.len; ++j)
        gc += r[j] == 1 || r[j] == 2;
    for (int e = 0; e < 2; ++e) {
        U v = votes[2 * id + e].load(std::memory_order_relaxed);
        if (!v) continue;
        auto s = db.get(2 * id + e);
        for (int j = 0; j < 6; ++j) {
            int b = (v >> (2 * j)) & 3;
            if (s[j] != 3 || ((v >> (22 + j)) & 1) || (b != 1 && b != 3)) continue;
            // Use one likelihood ratio per site irrespective of copy count.
            int distance = int((v >> 12) & 511) + j;
            positions[ns] = e ? r.len - 1 - j : j;
            sites[ns] = j;
            factors[ns++] = evidence.bf[distance][b == 3] - 1;
        }
    }
    double clean = 0, base = 0, rank = 0;
    if (context && (context->rho > 0 || context->motif.active || evidence.fraction < 1)) {
        unsigned char bases[300];
        // Split each apparent event path into true conversion (f)
        // and selection (1-f). Only the former gets a witness likelihood.
        double ratios[300], selection[300];
        const double f = evidence.fraction;
        if (f < 1) std::fill_n(selection, r.len, 1 - f);
        for (int j = 0; j < r.len; ++j)
            bases[j] = r[j];
        if (ns) {
            std::fill_n(ratios, r.len, 1.);
            for (int j = 0; j < ns; ++j)
                ratios[positions[j]] = 1 + f * factors[j];
        }
        for (size_t k = 0; k < fit.grid.size(); ++k) {
            const auto gc0 = fit.grid[k].gc;
            auto run = [&](const double *obs) {
                return forward(bases, r.len, gc0, context->rates[k].data(), context->rho, obs,
                               context->motif.active ? &context->matrices[k] : nullptr);
            };
            auto a = run(nullptr);
            clean += fit.weights[k] * (f < 1 ? run(selection).total : a.intact);
            base += fit.weights[k] * a.total;
            rank += fit.weights[k] * (ns ? run(ratios).total : a.total);
        }
    } else
        for (size_t k = 0; k < fit.grid.size(); ++k) {
            const auto &m = fit.grid[k];
            double gain;
            double logp = m.logp(r, gain) + gc * m.bg[0] + (r.len - gc) * m.bg[1];
            double weight = fit.weights[k] * std::exp(logp);
            base += weight;
            clean += weight * std::exp(-gain);
            for (int j = 0; j < ns; ++j)
                weight *= 1 + factors[j] * m.odds[sites[j]];
            rank += weight;
        }
    if (!(base > 0 && rank > 0)) throw std::runtime_error("invalid DS likelihood");
    return {std::clamp(1 - clean / rank, 0., 1.), std::clamp(1 - clean / base, 0., 1.), ns};
}
// Moment-matched exposure mixture. A low-count GC stratum should not
// imply a certain regional damage rate for a single molecule.
// Learn conditional C/T odds from interior pseudo-sites. The observation
// under prediction is omitted from all sufficient statistics. This is a
// background model. There is no training target for damage itself.
struct Interior {
    static constexpr int K = 26;
    using Vec = std::array<double, K>;
    struct PairCounts {
        int n[16]{}, l[4]{}, r[4]{};
        int size = 0;
        void add(int a, int b, int k) {
            n[a * 4 + b] += k;
            l[a] += k;
            r[b] += k;
            size += k;
        }
        template <class V> void count(const V &s) {
            for (int j = 5; j + 1 < int(s.size()) - 5; ++j)
                add(s[j], s[j + 1], 1);
        }
        double residual(int a, int b) const {
            return (n[4 * a + b] - l[a] * r[b] / double(size)) / std::sqrt(size * .05);
        }
    };
    struct Event {
        Vec x{};
        double offset = 0;
        int target = 0;
        double dot(const Vec &w) const {
            double sum = 0;
            for (int i = 0; i < K; ++i)
                sum += x[i] * w[i];
            return sum;
        }
    };
    struct Predictor {
        Vec w{};
        double scale = 0;
        static double loss(double eta, int y) {
            return std::log1p(std::exp(std::clamp(y ? -eta : eta, -40., 40.)));
        }
        void fit(const std::vector<Event> &data) {
            const size_t n = data.size(), train = n * 4 / 5;
            if (n < 10000) return;
            for (int it = 0; it < 4; ++it) {
                double h[K][K]{};
                Vec g{};
                for (int a = 0; a < K; ++a) {
                    const double ridge = a < 4 ? 180 : 450;
                    g[a] = -ridge * w[a];
                    h[a][a] = ridge;
                }
                for (size_t i = 0; i < train; ++i) {
                    const Event &r = data[i];
                    const double p = 1 / (1 + std::exp(-std::clamp(r.offset + r.dot(w), -20., 20.)));
                    for (int a = 0; a < K; ++a) {
                        if (r.x[a] == 0) continue;
                        g[a] += r.x[a] * (r.target - p);
                        const double t = r.x[a] * p * (1 - p);
                        for (int b = 0; b <= a; ++b)
                            h[a][b] += t * r.x[b];
                    }
                }
                // Cholesky solve of the regularized logistic Newton step.
                for (int a = 0; a < K; ++a) {
                    for (int b = 0; b <= a; ++b) {
                        for (int j = 0; j < b; ++j)
                            h[a][b] -= h[a][j] * h[b][j];
                        if (a == b) {
                            if (!(h[a][a] > 0)) return;
                            h[a][a] = std::sqrt(h[a][a]);
                        } else
                            h[a][b] /= h[b][b];
                    }
                    for (int b = 0; b < a; ++b)
                        g[a] -= h[a][b] * g[b];
                    g[a] /= h[a][a];
                }
                for (int a = K - 1; a >= 0; --a) {
                    for (int b = a + 1; b < K; ++b)
                        g[a] -= h[b][a] * g[b];
                    g[a] /= h[a][a];
                    w[a] += g[a];
                }
            }
            double gain = 0, ss = 0;
            for (size_t i = train; i < n; ++i) {
                const auto &r = data[i];
                const double change = loss(r.offset, r.target) - loss(r.offset + r.dot(w), r.target);
                gain += change;
                ss += change * change;
            }
            scale = .8 * std::clamp((gain / std::sqrt(ss + 1.e-10) - 1.) / 3., 0., 1.);
            std::cerr << " interior_n=" << n << " gain=" << gain << " ss=" << ss << " weight=" << scale
                      << "\n";
        }
    } fit[2];
    bool enabled = false;
    template <class V>
    static Event features(const V &s, int j, const PairCounts &counts, int group, bool left) {
        const int right = s[j + 1], prev = left ? s[j - 1] : 0;
        const int length = int(s.size());
        PairCounts t = counts;
        if (j >= 6 && j < length - 5) t.add(s[j - 1], s[j], -1);
        if (j >= 5 && j < length - 6) t.add(s[j], right, -1);
        Event e;
        auto &x = e.x;
        x[0] = 1;
        x[1] = (group - 50) * .05;
        x[2] = (t.l[1] - t.l[2]) / std::sqrt(t.size * .5);
        x[3] = (t.l[3] - t.l[0]) / std::sqrt(t.size * .5);
        x[4 + right] = 1;
        if (left) x[8 + prev] = 1;
        x[12] = right == s[j + 2];
        x[13] = left && right == prev;
        x[14] = t.residual(1, right);
        x[15] = t.residual(3, right);
        x[16] = t.residual(3 - right, 2);
        x[17] = t.residual(3 - right, 0);
        if (left) {
            x[18] = t.residual(prev, 1);
            x[19] = t.residual(prev, 3);
            x[20] = t.residual(2, 3 - prev);
            x[21] = t.residual(0, 3 - prev);
        }
        x[22] = x[1] * (right == 1);
        x[23] = x[1] * (right == 3);
        x[24] = x[1] * (left && prev == 1);
        x[25] = x[1] * (left && prev == 3);
        return e;
    }
    template <class E> void learn(const std::vector<Row> &sample, const E &exposure, const Context &ctx) {
        for (int left = 0; left < 2; ++left) {
            std::vector<Event> obs;
            obs.reserve(sample.size() * 4);
            // The reservoir is already in deterministic pseudorandom order.
            for (const auto &row : sample) {
                int n = int(row.size());
                int gc = 0;
                for (int a : row)
                    gc += a == 1 || a == 2;
                Row rev(row.rbegin(), row.rend());
                for (auto &a : rev)
                    a = 3 - a;
                PairCounts count[2];
                count[0].count(row);
                count[1].count(rev);
                const int start = StableSample::interior_start(row, left);
                for (int k = 0; k < 4; ++k) {
                    int j = 9 + (start + k * (n - 18) / 4) % (n - 18);
                    bool rc = row[j] == 0 || row[j] == 2;
                    const Row &s = rc ? rev : row;
                    if (rc) j = n - 1 - j;
                    const int y = s[j] == 1;
                    const int group = std::clamp(
                        int(100 * (gc - y + exposure.correction + exposure.precision * exposure.gc) /
                                (n + exposure.precision) +
                            .5),
                        10, 90);
                    auto e = features(s, j, count[rc], group, left);
                    const double b = .01 * group;
                    auto freq = [&](int a) { return (a == 1 || a == 2) ? b : (1 - b); };
                    auto tr = [&](int a, int t) {
                        return ctx.motif.active ? exposure.bin[group].transition[4 * a + t]
                                                : (1 - ctx.rho) * freq(t) + (a == t ? 2 * ctx.rho : 0);
                    };
                    auto joint = [&](int t) {
                        return (left ? tr(s[j - 1], t) : freq(t)) * tr(t, s[j + 1]);
                    };
                    e.offset = std::log(joint(1) / joint(3));
                    e.target = y;
                    obs.push_back(e);
                }
            }
            fit[left].fit(obs);
            enabled |= fit[left].scale > 0;
        }
    }
    template <class V>
    double correction(const V &r, int j, const PairCounts &counts, int group, bool left) const {
        const auto &model = fit[left];
        if (!model.scale)
            return 1.;
        double change = features(r, j, counts, group, left).dot(model.w);
        return std::exp(std::clamp(model.scale * change, -1.5, 1.5));
    }
    void ratios(const Store &db, U id, int group, double *raw) const {
        for (U e = 0; e < 2; ++e) {
            auto r = db.get(2 * id + e);
            PairCounts counts;
            counts.count(r);
            for (int j = 0; j < 10; ++j)
                if (r[j] == 3) {
                    raw[e ? r.len - 1 - j : j] = correction(r, j, counts, group, j > 0);
                }
        }
    }
};

// Additional sequence context is learned on interior C/T pseudo-sites.
// The central base is never a feature. Fit each boundary layout separately.
struct FlankPrior {
    // Right-only at the first base, one base to the left at the
    // second, two thereafter. Each layout uses seven neighbours.
    static constexpr int K = 7, SIZE = 1 << (2 * K);
    struct RowCount {
        double sum = 0;
        unsigned n = 0, c = 0;
    };
    std::array<std::vector<double>, 3> table;
    double factor[3]{};
    bool enabled = false;
    static double logit(double p) { return std::log(p / (1 - p)); }
    static double inv(double t) { return 1 / (1 + std::exp(-t)); }
    template <class S> static unsigned key(const S &r, int j, int l) {
        unsigned v = r[j + 1];
        if (l)
            v = (v << 2) + r[j - 1];
        v = (v << 2) + r[j + 2];
        if (l == 2)
            v = (v << 2) + r[j - 2];
        for (int d = 3; d <= K - l; ++d)
            v = (v << 2) + r[j + d];
        return v;
    }
    template <class Model>
    void learn(const std::vector<Row> &sample, const Context &ctx, const Model &m) {
        if (sample.size() < 10000)
            return;
        const size_t split = sample.size() * 4 / 5;
        for (int l = 0; l <= 2; ++l) {
            std::vector<RowCount> fitted(SIZE);
            double grad = 0, info = 0, ss = 0;
            size_t examples = 0;
            // Stable sequence-hash order gives a reproducible 80/20 split.
            for (size_t i = 0; i < sample.size(); ++i) {
                if (i == split) {
                    // Prefix pooling shrinks rarer contexts toward their shorter parent.
                    std::vector<double> previous(1);
                    for (int k = 1; k <= K; ++k) {
                        const int count = 1 << (2 * k);
                        std::vector<RowCount> pooled(count);
                        for (int q = 0; q < SIZE; ++q) {
                            auto &cell = pooled[q >> (2 * (K - k))];
                            cell.n += fitted[q].n;
                            cell.c += fitted[q].c;
                            cell.sum += fitted[q].sum;
                        }
                        std::vector<double> next(count);
                        for (int u = 0; u < count; ++u) {
                            const auto &cell = pooled[u];
                            double parent = previous[u >> 2];
                            if (!cell.n) {
                                next[u] = parent;
                                continue;
                            }
                            double offset = logit(std::clamp(cell.sum / cell.n, .02, .98));
                            const double weight = 160. + 40. * k;
                            double f = (cell.c + weight * inv(offset + parent)) / (cell.n + weight);
                            next[u] = std::clamp(logit(f) - offset, -1.5, 1.5);
                        }
                        previous.swap(next);
                    }
                    table[l].swap(previous);
                }
                const auto &row = sample[i];
                const int n = int(row.size());
                Row rev(row.rbegin(), row.rend());
                int gc = 0;
                for (auto &x : rev) {
                    gc += x == 1 || x == 2;
                    x = 3 - x;
                }
                double cluster = 0;
                Interior::PairCounts counts[2];
                if (m.interior.enabled) {
                    counts[0].count(row);
                    counts[1].count(rev);
                }
                // All ten end positions in both orientations are
                // excluded as training and validation targets.
                for (int pos = 10; pos < n - 10; ++pos) {
                    bool rc = row[pos] == 0 || row[pos] == 2;
                    const Row &s = rc ? rev : row;
                    int j = rc ? n - 1 - pos : pos;
                    const int y = s[j] == 1;
                    const int g = std::clamp(
                        int(100 * (gc - y + m.correction + m.precision * m.gc) / (n + m.precision) + .5),
                        10, 90);
                    auto freq = [&](int a) { return (a == 1 || a == 2) ? g * .01 : 1 - g * .01; };
                    auto tr = [&](int a, int b) {
                        return ctx.motif.active ? m.bin[g].transition[4 * a + b]
                                                : (1 - ctx.rho) * freq(b) + (a == b ? 2 * ctx.rho : 0);
                    };
                    auto joint = [&](int a) { return (l ? tr(s[j - 1], a) : freq(a)) * tr(a, s[j + 1]); };
                    // Learn a residual on top of the existing sequence model.
                    // Subtract the held-out C from the GC count. A T in
                    // this position has already lost that GC contribution.
                    const double prior =
                        m.interior.enabled ? m.interior.correction(s, j, counts[rc], g, l != 0) : 1.;
                    const double c = joint(1) * prior;
                    const double p = c / (c + joint(3));
                    const unsigned code = key(s, j, l);
                    if (i < split) {
                        auto &cell = fitted[code];
                        ++cell.n;
                        cell.c += y;
                        cell.sum += p;
                    } else {
                        const double h = table[l][code];
                        cluster += (y - p) * h;
                        info += p * (1 - p) * h * h;
                        ++examples;
                    }
                }
                if (i >= split) {
                    grad += cluster;
                    ss += cluster * cluster;
                }
            }
            // A one-step held-out logistic slope. Cluster the score
            // by fragment. This is a conservative weight, not a p-value.
            double z = grad / std::sqrt(ss + 1.e-10);
            factor[l] = std::clamp(grad / (info + 2.), 0., 1.) * std::clamp((z - 2.) / 3., 0., 1.);
            enabled |= factor[l] > 0;
            std::cerr << "flank=" << l << " held=" << examples << " grad=" << grad << " info=" << info
                      << " z=" << z << " factor=" << factor[l] << "\n";
            for (auto &value : table[l])
                value = std::exp(factor[l] * value);
        }
    }
    void apply(const Store &db, U id, double *raw) const {
        for (U e = 0; e < 2; ++e) {
            auto r = db.get(2 * id + e);
            for (int j = 0; j < 10; j++)
                if (r[j] == 3) {
                    const int l = std::min(j, 2);
                    raw[e ? r.len - 1 - j : j] *= table[l][key(r, j, l)];
                }
        }
    }
};

struct Exposure {
    FlankPrior flank;
    ExtraSites extra;
    Interior interior;
    struct Component {
        Matrix transition{};
        std::array<double, 300> rate{};
        double p = 0;
    };
    Component bin[101];
    double gc = 0, precision = 0, correction = 0;
    void train(const Fit &fit, const Context &ctx, double bandwidth = 1, double stabilizer = 0) {
        double g2 = 0;
        for (size_t k = 0; k < fit.grid.size(); ++k) {
            const auto &m = fit.grid[k];
            const double w = fit.weights[k];
            gc += w * m.gc;
            g2 += w * m.gc * m.gc;
            correction += w * m.gc * m.amplitude / (1 - std::exp(-1 / m.tau));
        }
        precision = std::clamp(gc * (1 - gc) / std::max(.0001, g2 - gc * gc) - 1., 8., 300.);
        correction = std::min(correction, 4.);
        for (int i = 10; i <= 90; ++i) {
            auto &out = bin[i];
            const double b = .01 * i;
            if (ctx.motif.active) out.transition = ctx.motif.transition(b, ctx.rho);
            double sum = 0, mean = 0, second = 0;
            for (size_t k = 0; k < fit.grid.size(); ++k) {
                const auto &m = fit.grid[k];
                const double dx = (m.gc - b) / bandwidth;
                const double w = fit.weights[k] * m.gc * (.04 + std::exp(-.5 * dx * dx));
                sum += w;
                mean += w * m.amplitude;
                second += w * m.amplitude * m.amplitude;
                for (int j = 0; j < 300; ++j)
                    out.rate[j] += w * m.amplitude * std::exp(-j / m.tau);
            }
            if (!(mean > 0 && sum > 0)) continue;
            const double a = std::max(mean / sum, (1 - stabilizer) * second / mean + stabilizer * .30);
            out.p = std::min(1., mean / sum / a);
            for (int j = 0; j < 300; ++j)
                out.rate[j] =
                    a * ((1 - stabilizer) * out.rate[j] / mean + stabilizer * std::exp(-j / 4.));
        }
    }
    // An interior predictor does not necessarily transfer to fragment
    // ends. Check it on actual, unconflicted staggered overlaps using
    // the likelihood of an observed C at one T site per molecule.
    void check_transfer(const Store &db, const std::vector<U> &ids, const std::atomic<U> *votes,
                        const Evidence &ev, const Context &ctx) {
        if (!interior.enabled) return;
        double delta = 0, ss = 0;
        size_t used = 0, events = 0;
        for (U id : ids) {
            const int first = StableSample::first_end(db.get(2 * id));
            for (int t = 0; t < 12; ++t) {
                const int e = (t ^ first) & 1, j = t / 2;
                const auto r = db.get(2 * id + e);
                const U v = votes[2 * id + e].load(std::memory_order_relaxed);
                if (!v || ((v >> (22 + j)) & 1) || r[j] != 3) continue;
                const int a = (v >> (2 * j)) & 3;
                if (a != 1 && a != 3) continue;
                const int d = ((v >> 12) & 511) + j;
                const double b1 = ev.bf[d][0], b0 = ev.bf[d][1];
                if (!(b1 > 1 && b0 < 1)) continue;
                const double pc0 = (1 - b0) / (b1 - b0), pc1 = pc0 * b1;
                const int i = e ? r.len - 1 - j : j;
                auto loss = [&](bool use) {
                    auto p = estimate_read(db, id, votes, ev, ctx, 1, i, use);
                    double prob = std::clamp(pc0 + (pc1 - pc0) * p.base, 1.e-7, 1 - 1.e-7);
                    return -std::log(a == 1 ? prob : 1 - prob);
                };
                const double diff = loss(false) - loss(true);
                delta += diff;
                ss += diff * diff;
                used++;
                events += a == 1;
                break;
            }
        }
        const double z = delta / std::sqrt(ss + 1.e-12);
        // Prefer the shared motif model when there is no support for
        // applying an additional molecule-specific correction to it.
        const bool enough = used >= 1000 && events >= 50;
        double weight = 1;
        if (ctx.motif.active)
            weight = enough ? std::clamp((z - 1) / 2, 0., 1.) : 0.;
        else if (enough)
            weight = std::clamp((z + 2) / 2, 0., 1.);
        for (auto &head : interior.fit)
            head.scale *= weight;
        interior.enabled = weight > 0;
        std::cerr << "transfer_sites=" << used << " observed_c=" << events << " gain=" << delta
                  << " standardized=" << z << " transfer_weight=" << weight
                  << " use_interior=" << interior.enabled << "\n";
    }

    Score estimate_read(const Store &db, U id, const std::atomic<U> *votes, const Evidence &ev,
                        const Context &ctx, double weight, int event_site = -1, bool use = true) const {
        auto r = db.get(2 * id);
        if (!r.len) return {};
        double f = ev.fraction;
        unsigned char seq[300];
        double adjusted[300], nocall[300], raw[300];
        int sites = 0;
        int n_gc = 0;
        for (int j = 0; j < r.len; ++j) {
            seq[j] = r[j];
            n_gc += seq[j] == 1 || seq[j] == 2;
            adjusted[j] = 1;
            nocall[j] = 1 - f;
        }
        const int group = std::clamp(
            int(100 * (n_gc + correction + precision * gc) / (r.len + precision) + .5), 10, 90);
        const auto &c = bin[group];
        if ((interior.enabled || flank.enabled) && use) {
            std::fill_n(raw, r.len, 1.);
            if(interior.enabled) interior.ratios(db, id, group, raw);
            if(flank.enabled) flank.apply(db,id,raw);
            for (int j = 0; j < r.len; ++j) {
                adjusted[j] = raw[j];
                nocall[j] *= raw[j];
            }
        }
        const double g = group * .01;
        for (U e = 0; e < 2; ++e) {
            U v = votes[2 * id + e].load(std::memory_order_relaxed);
            auto s = db.get(2 * id + e);
            for (int j = 0; v && j < 6; ++j) {
                int b = (v >> (2 * j)) & 3;
                if (s[j] != 3 || ((v >> (22 + j)) & 1) || (b != 1 && b != 3)) continue;
                int distance = int((v >> 12) & 511) + j;
                adjusted[e ? r.len - 1 - j : j] *= 1 + f * (ev.bf[distance][b == 3] - 1);
                ++sites;
            }
            const auto code = extra.get(2 * id + e);
            if (code) {
                for (int j = 6; j < 10; ++j) {
                    const int state = (code >> (2 * (j - 6))) & 3;
                    if (s[j] != 3 || state == 0 || state == 3) continue;
                    // The confirming overhang may differ from the
                    // longest six-site match. Use the shortest possible
                    // overhang to avoid overstating a negative vote.
                    const int distance = 1 + j;
                    adjusted[e ? r.len - 1 - j : j] *= 1 + f * (ev.bf[distance][state == 1] - 1);
                    ++sites;
                }
            }
        }
        auto run = [&](const double *rates, const double *ratios) {
            return forward(seq, r.len, g, rates, ctx.rho, ratios,
                           ctx.motif.active ? &c.transition : nullptr);
        };
        static constexpr double zero[300] = {};
        const auto all = run(c.rate.data(), (interior.enabled || flank.enabled) && use ? raw : nullptr);
        const double exposure = std::min(1., c.p * weight);
        const double none = (1 - exposure) * run(zero, nullptr).total;
        if (event_site >= 0) {
            double at[300];
            if ((interior.enabled || flank.enabled) && use)
                std::copy_n(raw, r.len, at);
            else
                std::fill_n(at, r.len, 1.);
            at[event_site] *= (1 - f);
            const double p = std::clamp(1 - (none + exposure * run(c.rate.data(), at).total) /
                                                (none + exposure * all.total),
                                        0., 1.);
            return {p, p, 0};
        }
        const double clean = none + exposure * (f < 1 ? run(c.rate.data(), nocall).total : all.intact);
        const double base = none + exposure * all.total;
        const double rank = sites ? none + exposure * run(c.rate.data(), adjusted).total : base;
        if (!(base > 0 && rank > 0)) throw std::runtime_error("invalid exposure likelihood");
        return {std::clamp(1 - clean / rank, 0., 1.), std::clamp(1 - clean / base, 0., 1.), sites};
    }
};
// Ask whether directional excess changes with interior composition.
// A large, consistent covariance can indicate that exposure is restricted
// to one part of a heterogeneous mixture. This is not a taxon assignment.
struct Composition {
    double center = 0, scale = 0, slope = 0, offset = 0;
    template <class RowType> double gc(const RowType &r) const {
        int count = 0;
        for (int j = 6; j < int(r.size()) - 6; ++j)
            count += r[j] == 1 || r[j] == 2;
        return double(count) / double(r.size() - 12);
    }
    static double tilt(double p, double odds) { return p * odds / (1 - p + p * odds); }
    void learn(const Store &db, const std::vector<U> &ids, const std::atomic<U> *votes,
               const Direction &d, const Exposure &model, const Context &ctx, const Evidence &unmatched,
               const Evidence &matched) {
        const size_t n = ids.size();
        if (n < 10000 || d.fraction[0] <= 0) return;
        Vec x(n), g(n), pred(n);
        double mean = 0;
        for (size_t i = 0; i < n; ++i) {
            const U id = ids[i];
            g[i] = gc(db.get(2 * id));
            center += g[i];
            for (int e = 0; e < 2; ++e) {
                auto r = db.get(2 * id + e);
                for (int j = 0; j < 4; ++j)
                    x[i] += r[j] >= 2 ? 1 : -1;
            }
            mean += x[i];
        }
        mean /= n;
        center /= n;
        if (mean <= .02) return;
        double sum = 0, sq = 0;
        for (size_t i = 0; i < n; ++i) {
            const double a = g[i] - center, v = a * (x[i] - mean);
            scale += a * a;
            sum += v;
            sq += v * v;
        }
        scale = std::sqrt(scale / n);
        if (scale < .025 || sq <= 0) return;
        const double z = sum / std::sqrt(sq);
        const double lift = std::clamp(sum / (scale * n * mean * d.fraction[0]), -1.2, 1.2);
        const double trust =
            std::clamp((std::abs(z) - 3) / 3, 0., 1.) * std::clamp((std::abs(lift) - .2) / .4, 0., 1.);
        if (!trust) return;
        double mass = 0, estimated = 0;
        for (size_t i = 0; i < n; ++i) {
            const U id = ids[i];
            bool m = votes[2 * id].load() != 0 || votes[2 * id + 1].load() != 0;
            auto p =
                model.estimate_read(db, id, votes, m ? matched : unmatched, ctx, m ? 1 : d.source_weight);
            pred[i] = p.base;
            double v = (g[i] - center) / scale;
            mass += pred[i];
            estimated += v * pred[i];
            g[i] = std::clamp(v, -2.5, 2.5);
        }
        if (!(mass > 0 && mass < double(n))) return;
        slope = .8 * trust * std::clamp(lift - estimated / mass, -1., 1.);
        if (!slope) return;
        // Hold the average latent risk in this reservoir fixed.
        double l = -3, r = 3;
        for (auto &q : g)
            q = std::exp(slope * q);
        for (int iter = 0; iter < 32; ++iter) {
            double mid = (l + r) / 2, b = std::exp(mid), value = 0;
            for (size_t i = 0; i < n; ++i)
                value += tilt(pred[i], g[i] * b);
            if (value < mass)
                l = mid;
            else
                r = mid;
        }
        offset = (l + r) / 2;
        std::cerr << "composition_z=" << z << " lift=" << lift << " slope=" << slope
                  << " offset=" << offset << "\n";
    }
    void adjust(Score &p, View r) const {
        if (!slope || p.base < 0) return;
        double factor = std::exp(offset + slope * std::clamp((gc(r) - center) / scale, -2.5, 2.5));
        p.ranked = tilt(p.ranked, factor);
        p.base = tilt(p.base, factor);
    }
};
// Independent signs of length-dependent exposure. Use the same oriented
// contrasts in terminal counts and in supported transitions. Neither a
// shorter nor a longer fragment is presumed more altered.
struct FragmentPrior {
    std::array<double, 301> factor{};
    bool enabled = false;
    static double tilt(double p, double f) { return p * f / (1 - p + p * f); }
    void learn(const Store &db, const std::vector<U> &ids, const std::atomic<U> *votes,
               const Direction &d, const Exposure &model, const Context &ctx, const Evidence &unmatched,
               const Evidence &matched, const Composition &gc) {
        const double count = d.both.n;
        if (count < 10000 || d.products < 500 || d.control < 500 || d.both.mean() <= .02) return;
        const double pt = (d.hit[0] + d.hit[1]) / d.products, pa = d.noise / d.control;
        if (!(pt > pa)) return;
        double center = 0, var = 0, ct = 0, ca = 0;
        std::array<double, 301> x{};
        for (int l = 30; l <= 300; ++l) {
            const auto &m = d.length[l];
            x[l] = std::log(double(l));
            center += x[l] * m.n / count;
            ct += x[l] * m.t / d.products;
            ca += x[l] * m.a / d.control;
        }
        double num = 0, st = 0, vt = 0, va = 0, nt = 0, na = 0;
        for (int l = 30; l <= 300; ++l) {
            const auto &m = d.length[l];
            const double v = x[l] - center;
            const double a = x[l] - ca, t = x[l] - ct;
            var += v * v * m.n / count;
            num += v * (m.s - d.both.mean() * m.n);
            st += v * v *
                  std::max(0., m.ss - 2 * d.both.mean() * m.s + d.both.mean() * d.both.mean() * m.n);
            vt += t * t * m.t;
            va += a * a * m.a;
            nt += t * (m.hit - pt * m.t);
            na += a * (m.noise - pa * m.a);
        }
        if (var < .0025 || vt < 50 || va < 50) return;
        const double sd = std::sqrt(var);
        const double ends = num / std::sqrt(1 + st), end_lift = num / (sd * d.both.s);
        const double change = nt / vt - na / va;
        const double verified = change / std::sqrt((pt * (1 - pt) + 1 / d.products) / vt +
                                                   (pa * (1 - pa) + 1 / d.control) / va);
        const double site_lift = change * sd / (pt - pa);
        const double trust = std::clamp((std::min(std::abs(ends), std::abs(verified)) - 2.5) / 3, 0., 1.);
        if (verified * ends <= 0 || !trust) return;
        const double target = std::clamp(.5 * (end_lift + site_lift), -.75, .75);
        if (std::abs(target) < .06) return;
        for (int l = 30; l <= 300; ++l)
            x[l] = std::clamp((x[l] - center) / sd, -2.5, 2.5);
        double total = 0, predicted = 0;
        std::vector<double> p;
        p.reserve(ids.size());
        for (U id : ids) {
            bool m = votes[2 * id].load() != 0 || votes[2 * id + 1].load() != 0;
            auto score =
                model.estimate_read(db, id, votes, m ? matched : unmatched, ctx, m ? 1 : d.source_weight);
            const auto r = db.get(2 * id);
            gc.adjust(score, r);
            p.push_back(score.base);
            total += score.base;
            predicted += score.base * x[r.len];
        }
        if (!(total > 0 && total < double(ids.size()))) return;
        const double slope =
            .9 * trust *
            std::clamp((target - predicted / total) / std::max(.4, 1 - total / ids.size()), -.8, .8);
        if (std::abs(slope) < .02) return;
        // Hold the average pre-site score fixed on the reservoir.
        for (int l = 30; l <= 300; ++l)
            factor[l] = std::exp(slope * x[l]);
        double lo = -3, hi = 3;
        std::vector<double> w;
        for (U id : ids)
            w.push_back(factor[db.get(2 * id).len]);
        for (int j = 0; j < 32; ++j) {
            const double mid = (lo + hi) / 2, offset = std::exp(mid);
            double sum = 0;
            for (size_t i = 0; i < ids.size(); ++i)
                sum += tilt(p[i], w[i] * offset);
            if (sum < total)
                lo = mid;
            else
                hi = mid;
        }
        const double offset = std::exp((lo + hi) / 2);
        for (int l = 30; l <= 300; ++l)
            factor[l] *= offset;
        enabled = true;
        std::cerr << "length_z=" << ends << " length_witness=" << verified
                  << " estimated=" << predicted / total << " target=" << target << " slope=" << slope
                  << " offset=" << offset << "\n";
    }
    void adjust(Score &p, View r) const {
        if (!enabled || p.base < 0) return;
        p.base = tilt(p.base, factor[r.len]);
        p.ranked = tilt(p.ranked, factor[r.len]);
    }
};

} // namespace
// The fragment store and overlap machinery above are shared with the
// production read evidence path. Only the research binary exposes ranking.
#ifdef FQDUP_RESEARCH_CLI
int ds_rank_main(int argc, char **argv) try {
    const bool help = argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h");
    std::string path;
    bool more = false, adaptive = false, sparse = false, recover = false, separate = false, seen_threads = false,
         valid = argc >= 2 && !help;
    int threads = 1;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if ((arg == "-i" || arg == "--input") && path.empty() && i+1 < argc)
            path = argv[++i];
        else if (arg == "--adaptive" && !adaptive)
            adaptive = true;
        else if (arg == "--extra-overlaps" && !more)
            more = true;
        else if (arg == "--separate-selection" && !separate)
            separate = true;
        else if (arg == "--recover-weak" && !recover)
            recover = true;
        else if (arg == "--sparse-sources" && !sparse)
            sparse = true;
        else if ((arg == "-p" || arg == "--threads") && !seen_threads && i + 1 < argc) {
            seen_threads = true;
            threads = profile_cli::integer(argv[++i], 1, 128);
        } else
            valid = false;
    }
    if (more && !adaptive) valid = false;
    if (adaptive && (separate || sparse || recover)) valid = false;
    if (adaptive) separate = true;
    if (sparse) {
        recover = true;
        separate = true;
    }
    if (!valid || path.empty() || (recover && !separate)) {
        (help ? std::cout : std::cerr)
            << "Usage: fqdup-research ds-rank -i FILE [options]\n\n"
               "  -i, --input FILE       Merged, deduplicated FASTQ (required)\n"
               "  -p, --threads N        Worker threads (default: 1)\n"
               "  --separate-selection [--recover-weak] | --sparse-sources |\n"
               "  --adaptive [--extra-overlaps]\n\n"
            << "Experimental DS only. TSV: ordinal, rank score, pre-site score, supported sites.\n"
            << "Optional overlap correction can abstain. Scores are not absolute damage probabilities.\n";
        return help ? 0 : 2;
    }
    auto last = Clock::now();
    auto report = [&](const char *phase) {
        auto now = Clock::now();
        std::cerr << phase << "_seconds=" << std::chrono::duration<double>(now - last).count() << "\n";
        last = now;
    };
    Store db;
    std::vector<Row> sample;
    std::vector<U> reservoir;
    std::mt19937_64 rng(41342);
    StableSample fixed;
    auto input = make_fastq_reader(path);
    FastqRecord rec;
    Row row;
    while (input->read(rec)) {
        profile_cli::check_record(rec);
        encode_fragment(rec.seq, row);
        db.append(row);
        if (row.empty()) continue;
        if (adaptive) {
            fixed.add(db, U(db.rows.size() - 1));
            continue;
        }
        if (db.eligible <= 40000) {
            sample.push_back(row);
        } else {
            auto j = std::uniform_int_distribution<size_t>(0, db.eligible - 1)(rng);
            if (j < 40000) {
                sample[j] = row;
            }
        }
    }
    input.reset();
    if (adaptive) fixed.finish(db, reservoir, sample);
    size_t n = db.rows.size();
    std::cerr << "records=" << n << " eligible=" << db.eligible
              << " packed_bytes=" << db.arena.size() * BLOCK
              << " row_bytes=" << db.row_bytes() << "\n";
    report("input");
    Context context;
    if (sample.size() >= 10000) context.rho = persistence(sample);
    if (sample.size() >= 10000) context.motif.learn(sample, context.rho);
    std::cerr << "motif=" << context.motif.active << "\n";
    auto fit = estimate(sample, context.rho, context.motif.active ? &context.motif : nullptr, adaptive);
    std::cerr << (separate ? "mixture_resolved=" : "resolved=") << fit.resolved
              << " patterns=" << fit.grid.size() << " gap=" << fit.gap << "\n";
    WeakSignal weak;
    const bool probe = recover && !fit.resolved && weak.directional(sample, fit);
    std::cerr << "persistence=" << context.rho << "\n";
    report("fit");
    std::unique_ptr<std::atomic<U>[]> votes;
    Evidence evidence;
    Direction direction;
    Exposure exposure;
    Composition composition;
    FragmentPrior fragment;
    if (adaptive && !fit.grid.empty()) {
        votes.reset(new std::atomic<U>[2 * n]);
        for (size_t i = 0; i < 2 * n; ++i)
            votes[i].store(0);
        adaptive_collect(db, votes.get(), threads, &exposure.extra);
        direction.measure(db, fit, votes.get());
        direction.report();
        fit.resolved = direction.resolve() || direction.corroborated(db, votes.get()) ||
                       direction.disjoint(db, votes.get(), exposure.extra) ||
                       direction.conditional(db, votes.get(), exposure.extra);
        if (fit.resolved && direction.shape_conflict()) {
            fit.resolved = false;
            std::cerr << "selection_check=opposite_end_profile\n";
        }
    }
    if (!adaptive && (fit.resolved || probe)) {
        votes.reset(new std::atomic<U>[2 * n]);
        for (size_t i = 0; i < 2 * n; ++i)
            votes[i].store(0);
        collect(db, votes.get(), threads);
        if (probe) {
            weak.count(db, votes.get());
            fit.resolved = weak.supported();
            std::cerr << "weak_tests=" << weak.tests << " hits=" << weak.hits[0] << "," << weak.hits[1]
                      << " controls=" << weak.controls << " errors=" << weak.errors
                      << " supported=" << fit.resolved << "\n";
        }
    }
    if (sparse && !fit.resolved && weak.directional(sample, fit, true)) {
        if (!votes) votes.reset(new std::atomic<U>[2 * n]);
        for (size_t i = 0; i < 2 * n; ++i)
            votes[i].store(0);
        collect(db, votes.get(), threads, true);
        weak = WeakSignal{};
        weak.count(db, votes.get());
        fit.resolved = weak.supported(true);
        std::cerr << "sparse_tests=" << weak.tests << " hits=" << weak.hits[0] << "," << weak.hits[1]
                  << " controls=" << weak.controls << " errors=" << weak.errors
                  << " candidate=" << fit.resolved << "\n";
    }
    if (fit.resolved) {
        evidence.fit(db, fit, votes.get());
        if (separate && !adaptive) {
            evidence.check_ends(db, fit, votes.get());
            evidence.calibrate();
            std::cerr << "retained_event_fraction=" << evidence.fraction << "\n";
            std::cerr << "checked=" << evidence.checked << " confirmed=" << evidence.confirmed
                      << " expected=" << evidence.expected << " contradicted=" << evidence.contradicted()
                      << "\n";
            if (evidence.contradicted()) fit.resolved = false;
            if (recover && evidence.expected >= 10 && evidence.expected < 20 && evidence.checked >= 100) {
                if (!weak.tests && !weak.controls) weak.count(db, votes.get());
                if (weak.conflict(evidence.checked, evidence.confirmed, evidence.expected)) {
                    fit.resolved = false;
                    std::cerr << "selection_check=conflict_across_offsets\n";
                }
            }
            if (fit.resolved && (evidence.checked < 100 || evidence.expected < 20))
                std::cerr << "selection_check=insufficient_overlap\n";
        }
        std::cerr << "control_A=" << evidence.a << " control_G=" << evidence.g
                  << " A_to_G=" << evidence.ag << " G_to_A=" << evidence.ga << "\n";
    }
    Evidence unmatched = evidence;
    std::vector<unsigned char> outside;
    if (adaptive && fit.resolved) {
        unmatched.fraction = direction.fraction[0];
        evidence.fraction = direction.fraction[1];
        double mean = 0, gc = 0;
        for (size_t k = 0; k < fit.grid.size(); ++k) {
            const double w = fit.weights[k] * fit.grid[k].gc;
            mean += w * fit.grid[k].amplitude;
            gc += w;
        }
        const double concentration = std::clamp(mean / gc * direction.fraction[0] / .32, 0., 1.);
        const double width = .05 + .16 * (1 - concentration);
        exposure.train(fit, context, width, 0);
        exposure.interior.learn(sample, exposure, context);
        exposure.check_transfer(db, reservoir, votes.get(), evidence, context);
        exposure.flank.learn(sample,context,exposure);
        composition.learn(db, reservoir, votes.get(), direction, exposure, context, unmatched, evidence);
        fragment.learn(db, reservoir, votes.get(), direction, exposure, context, unmatched, evidence,
                       composition);
        std::cerr << "bandwidth=" << width << "\n";
    }
    if (sparse && fit.resolved && evidence.fraction < 1) {
        // Test the difference on whole molecules with symmetric indexing.
        std::unique_ptr<std::atomic<U>[]> aux(new std::atomic<U>[2 * n]);
        for (size_t i = 0; i < 2 * n; ++i)
            aux[i].store(0);
        collect(db, aux.get(), threads, true);
        double count[2] = {}, sum[2] = {}, sq[2] = {};
        for (U i = 0; i < n; ++i) {
            if (!db.get(2 * i).len) continue;
            const int h = aux[2 * i].load() != 0 || aux[2 * i + 1].load() != 0;
            int x = 0;
            for (int e = 0; e < 2; ++e)
                for (int j = 0; j < 4; ++j)
                    x += db.get(2 * i + e)[j] >= 2 ? 1 : -1;
            ++count[h];
            sum[h] += x;
            sq[h] += x * x;
        }
        if (count[0] >= 500 && count[1] >= 500) {
            double diff = sum[0] / count[0] - sum[1] / count[1];
            double se = std::sqrt(sq[0] / (count[0] * count[0]) + sq[1] / (count[1] * count[1]));
            if (diff > std::max(.05, 3 * se)) {
                outside.resize(n);
                for (U i = 0; i < n; ++i)
                    outside[i] = !aux[2 * i].load() && !aux[2 * i + 1].load();
                unmatched.fraction = 1;
            }
            std::cerr << "sparse_contrast=" << diff << " scale=" << se << " split=" << !outside.empty()
                      << "\n";
        }
    }
    if (separate)
        std::cerr << "resolved=" << fit.resolved << " patterns=" << fit.grid.size() << " gap=" << fit.gap
                  << "\n";
    context.train(fit);
    Supplement supplement;
    if (more && fit.resolved)
        supplement.collect(db, votes.get(), exposure.extra, fit, threads, unmatched);
    report("overlap");
    size_t supported = 0;
    // Keep the text format and the original row order. Format complete
    // chunks on scoring threads; the writer only publishes complete
    // chunks in order and checks both short writes and the final flush.
    constexpr size_t rows_per_chunk = 256, batch_rows = 65536;
    struct TextChunk {
        char data[64 * rows_per_chunk];
        size_t used, supported;
    };
    std::unique_ptr<TextChunk[]> out(new TextChunk[batch_rows / rows_per_chunk]);
    for (size_t start = 0; start < n; start += batch_rows) {
        const size_t count = std::min(n - start, batch_rows);
        const size_t chunks = (count + rows_per_chunk - 1) / rows_per_chunk;
        parallel(chunks, threads, [&](size_t i) {
            auto &o = out[i];
            o.used = o.supported = 0;
            const size_t end = std::min(count, (i + 1) * rows_per_chunk);
            for (size_t j = i * rows_per_chunk; j < end; ++j) {
                const U id = U(start + j);
                Score s;
                if (adaptive && fit.resolved) {
                    const bool any = votes[2 * id].load(std::memory_order_relaxed) ||
                                     votes[2 * id + 1].load(std::memory_order_relaxed);
                    const bool added = any && supplement.has(id);
                    const bool match = any && !added;
                    const auto &ev = added ? supplement.model : (match ? evidence : unmatched);
                    s = exposure.estimate_read(db, id, votes.get(), ev,
                                               context, match ? 1 : direction.source_weight);
                    composition.adjust(s, db.get(2 * id));
                    fragment.adjust(s, db.get(2 * id));
                } else {
                    s = score(db, id, fit, votes.get(),
                              !outside.empty() && outside[id] ? unmatched : evidence, &context);
                }
                o.supported += s.support > 0;
                const size_t room = sizeof(o.data) - o.used;
                int rc = s.base < 0
                             ? std::snprintf(o.data + o.used, room, "%zu\tNA\tNA\t0\n", start + j + 1)
                             : std::snprintf(o.data + o.used, room, "%zu\t%.9g\t%.9g\t%d\n",
                                             start + j + 1, s.ranked, s.base, s.support);
                if (rc < 0 || size_t(rc) >= room) throw std::runtime_error("output formatting failed");
                o.used += size_t(rc);
            }
        }, 1);
        for (size_t i = 0; i < chunks; ++i) {
            const auto &o = out[i];
            if (std::fwrite(o.data, 1, o.used, stdout) != o.used)
                throw std::runtime_error("output write failed");
            supported += o.supported;
        }
    }
    if (std::fflush(stdout)) throw std::runtime_error("output flush failed");
    report("score_output");
    std::cerr << "supported=" << supported << "\n";
    return 0;
} catch (const std::exception &e) {
    std::cerr << "ds-rank: " << e.what() << "\n";
    return 1;
}

#else
#include "read_damage.inc"
#endif
