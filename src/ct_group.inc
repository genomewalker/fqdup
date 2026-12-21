// Load only the four or five bytes containing this 15-mer. The
// packed arena stores the leftmost base in its least significant pair.
inline U ct_seed(View v,int pos) {
    const int left = v.reverse ? v.len-pos-Anchor::width : pos;
    const auto *p = v.data + left/4;
    const int shift = 2*(left & 3);
    U x = U(p[0]) | (U(p[1]) << 8) | (U(p[2]) << 16) | (U(p[3]) << 24);
    x >>= shift;
    if (shift > 2) x |= U(p[4]) << (32-shift);
    x &= Anchor::mask;
    if (v.reverse) return x ^ Anchor::mask;
    x = ((x & 0x33333333u) << 2) | ((x >> 2) & 0x33333333u);
    x = ((x & 0x0f0f0f0fu) << 4) | ((x >> 4) & 0x0f0f0f0fu);
    x = ((x & 0x00ff00ffu) << 8) | ((x >> 8) & 0x00ff00ffu);
    return ((x >> 16) | (x << 16)) >> 2;
}

inline U ct_code(View v,int p,int first,U code) {
    if (p==first) return ct_seed(v,first);
    return ((code << 2) | v[p+Anchor::width-1]) & Anchor::mask;
}

template<class Emit>
inline void ct_target(View v,int offset,int window,Emit emit) {
    if (offset+Anchor::width+window-1>v.len) return;
    uint64_t best = UINT64_MAX;
    U code=0;
    for (int j=0; j<window; ++j) {
        code=ct_code(v,offset+j,offset,code);
        if (Anchor::diverse(code))
            best=std::min(best,(uint64_t(Anchor::mix(code))<<32) | U(j));
    }
    if (best!=UINT64_MAX) emit(U(best>>32),U(best));
}

// Offsets using the same window share one search. The last window
// that emits a minimizer determines which offset scans would see it.
// A query at offset d starts at d+1, so membership is last_begin > d.
template<class Emit> inline void ct_windows(View r, int first, int window, Emit emit) {
    const int limit = r.len - Anchor::width + 1;
    if (limit - first < window) return;
    U code = 0;
    uint64_t recent[16], best = UINT64_MAX;
    for (int p = first; p < limit; ++p) {
        code=ct_code(r,p,first,code);
        const uint64_t val = Anchor::diverse(code) ? (uint64_t(Anchor::mix(code)) << 32) | U(p)
                                                   : UINT64_MAX;
        recent[p & 15] = val;
        const int begin = p - window + 1;
        const uint64_t old = best;
        best = std::min(best, val);
        if (begin > first && U(old) < U(begin)) {
            best = val;
            for (int x = begin; x < p; ++x) best = std::min(best, recent[x & 15]);
        }
        if (begin > first && old != best && old != UINT64_MAX)
            emit(U(old >> 32), int(U(old)), begin - 1);
    }
    if (best != UINT64_MAX) emit(U(best >> 32), int(U(best)), limit - window);
}

// Sixteen adjacent original buckets share one range and a small negative
// lookup filter. A tag retains the exact original low bits and high nibble.
// The filter can skip only absent tags. Never pool the saturation decision.
struct CTDirectory {
    static constexpr auto relaxed = std::memory_order_relaxed;
    struct Segment {
        std::atomic<U> start{0};
        U end = 0;
        uint64_t filter = 0;
    };
    std::vector<Segment> dir;
    std::unique_ptr<U[]> items;
    std::unique_ptr<uint8_t[]> tags;
    U mask, total = 0;
    explicit CTDirectory(U buckets) : dir(buckets >> 4), mask(buckets-1) {}
    static uint8_t tag(U key) { return uint8_t(((key >> 28) << 4) | (key & 15)); }
    static uint64_t bit(uint8_t tag) { return uint64_t(1) << (tag & 63); }
    U segment(U key) const { return (key & mask) >> 4; }
    void count(U key) { dir[segment(key)].start.fetch_add(1, relaxed); }
    void allocate() {
        for (auto &s : dir) {
            total += s.start.load(relaxed);
            s.end = total;
            s.start.store(total,relaxed);
        }
        items.reset(new U[total]);
        tags.reset(new uint8_t[total]);
    }
    void add(U key, U word) {
        const U slot = dir[segment(key)].start.fetch_sub(1,relaxed) - 1;
        items[slot] = word;
        tags[slot] = tag(key);
    }
    void seal(int threads) {
        parallel(dir.size(),threads,[&](size_t k) {
            auto &s = dir[k];
            const U begin = s.start.load(relaxed), end = s.end;
            if (end - begin > 64) {
                unsigned freq[4 * 16]{};
                auto original = [&](U j) {
                    return ((items[j] >> 3) & 3) * 16 + (tags[j] & 15);
                };
                for (U j = begin; j < end; ++j) ++freq[original(j)];
                U next = begin;
                for (U j = begin; j < end; ++j) {
                    if (freq[original(j)] <= 64) {
                        tags[next] = tags[j];
                        items[next++] = items[j];
                    }
                }
                s.end = next;
            }
            uint64_t bits = 0;
            for (U j = begin; j < s.end; ++j) bits |= bit(tags[j]);
            s.filter = bits;
        });
    }
};

// A compile-time sink keeps the v4-only path free of CT match state.
// Its nominal span gives the existing v4 filter for d=6/10 and d=4.
struct VotesOnly {
    int nominal;
    void add(U,U,View,View,int,int) const {}
};
template<size_t Lanes, class Sink>
void ct_pass(const Store &db, std::atomic<U> *votes, int threads, int minimum,
             std::array<int,Lanes> offsets, int window, const OpenSlots *open, Sink &ct) {
    static_assert(Lanes >= 1 && Lanes <= 4);
    const size_t n = db.rows.size();
    if (window < 1 || window > 8 || n > (size_t(1)<<26))
        throw std::logic_error("CT index width");
    const U buckets = adaptive_buckets(db);
    CTDirectory table(buckets);
    // Each oriented ordinal uses at most 27 bits. Three bits hold
    // the within-window position and two the offset lane.
    auto visit = [&](auto emit) {
        constexpr size_t step = 64;
        parallel((2*n+step-1)/step,threads,[&](size_t block) {
            struct Entry { U key, word; };
            Entry entries[Lanes*step];
            size_t count = 0;
            const size_t last=std::min(2*n,(block+1)*step);
            for (size_t i=step*block; i<last; ++i) {
                const U q=U(i);
                const View v=db.get(q);
                if (!v.len) continue;
                for (U k=0;k<Lanes;++k) {
                    ct_target(v,offsets[k],window,[&](U key,U pos) {
                        auto *p=table.dir.data()+table.segment(key);
#if defined(__GNUC__) || defined(__clang__)
                        __builtin_prefetch(p,1,1);
#else
                        (void)p;
#endif
                        entries[count++]={key,(q<<5)|(k<<3)|pos};
                    });
                }
            }
            for (size_t j=0;j<count;++j) emit(entries[j].key,entries[j].word);
        },16);
    };
    visit([&](U key,U) { table.count(key); });
    table.allocate();
    visit([&](U key,U id) { table.add(key,id); });
    table.seal(threads);
    std::cerr << "ct_offsets=" << Lanes << " anchors=" << table.total
              << " index_bytes=" << table.dir.size() * sizeof(CTDirectory::Segment)
                                   + size_t(table.total) * 5
              << " minimum=" << minimum << " window=" << window << "\n";
    struct Probe { U q, key; int pos, last; };
    struct Hit { U query, target; int start, d; View ref; };
    constexpr unsigned batch = 96;
    auto scan = [&](size_t first, size_t last) {
        Probe req[batch];
        Hit hits[batch];
        unsigned count = 0, found = 0;
        auto compare = [&]() {
            for (unsigned j = 0; j < found; ++j) {
                auto &h = hits[j];
                h.ref = db.get(h.target);
                warm_address(h.ref.data);
            }
            for (unsigned j = 0; j < found; ++j) {
                const auto &h = hits[j];
                auto w = db.get(h.query);
                ct.add(h.target,h.query,h.ref,w,h.start,h.d);
                if (!votes || (open && (h.d != 4 || !open->has(h.target / 2)))) continue;
                const int hold = open ? (partial_span(h.ref,w,h.start,minimum,h.d) ? 4 : 0)
                                      : agreement(h.ref,w,h.start,minimum);
                if (!hold) continue;
                U prefix = 0;
                for (int p = 0; p < hold; ++p) prefix |= w[h.start + p] << (2*p);
                vote(votes[h.target],prefix,h.start);
                if (hold == 4) votes[h.target].fetch_or(3u << 26, std::memory_order_relaxed);
            }
            found = 0;
        };
        auto lookup = [&]() {
            unsigned active = 0;
            for (unsigned i = 0; i < count; ++i) {
                const Probe r = req[i];
                const auto &s = table.dir[table.segment(r.key)];
                if (!(s.filter & CTDirectory::bit(CTDirectory::tag(r.key)))) continue;
                const U lo = s.start.load(CTDirectory::relaxed);
                warm_address(table.tags.get() + lo);
                warm_address(table.items.get() + lo);
                req[active++] = r;
            }
            for (unsigned i = 0; i < active; ++i) {
                const Probe &r = req[i];
                const auto &s = table.dir[table.segment(r.key)];
                const uint8_t tag = CTDirectory::tag(r.key);
                for (U k = s.start.load(CTDirectory::relaxed); k < s.end; ++k) {
                    if (table.tags[k] != tag) continue;
                    const U word = table.items[k], target = word >> 5;
                    const int d = offsets[(word >> 3) & 3];
                    if (r.last <= d || target / 2 == r.q / 2) continue;
                    const int start = r.pos - d - int(word & 7);
                    if (start < 1 || db.get(r.q).len - start <
                        std::min(minimum+4,ct.nominal-2+d)) continue;
                    warm_address(db.rows.data()+target/2);
                    hits[found++] = {r.q,target,start,d,{}};
                    if (found==batch) compare();
                }
            }
            count = 0;
        };
        for (size_t id = first; id < last; ++id) {
            auto w = db.get(U(id));
            if (!w.len) continue;
            ct_windows(w,offsets[0]+1,window,[&](U key,int pos,int end) {
                warm_address(table.dir.data()+table.segment(key));
                req[count++] = {U(id),key,pos,end};
                if (count==batch) lookup();
            });
        }
        if (count) lookup();
        if (found) compare();
    };
    constexpr size_t step = 32;
    parallel((2*n+step-1)/step,threads,[&](size_t b) {
        scan(b*step,std::min(2*n,(b+1)*step));
    });
}
