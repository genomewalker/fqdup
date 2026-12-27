#pragma once
#include "quality_families.hpp"
#include <fstream>
#include <iomanip>
#include <numeric>

// Read-only diagnostic. No component, score or decision can modify a family.
namespace fqdup::derep_detail::capture_evidence {
using Id = uint32_t;
constexpr Id none = UINT32_MAX;
constexpr int cycles = 16;
constexpr double phi = 5.3e-7;
constexpr char dna[] = "ACGT";

// Orient exact groups relative to one another. A conflicting cycle means
// there is no consistent strand for the component, so omit it as a whole.
struct Node {
    Id parent, size = 1;
    bool reverse = false, conflict = false;
};
class Frames {
    std::vector<Node> nodes;

  public:
    explicit Frames(size_t n) {
        nodes.reserve(n);
        for (size_t i = 0; i < n; ++i)
            nodes.push_back({Id(i)});
    }
    Id root(Id i) {
        auto &v = nodes[i];
        if (v.parent != i) {
            const auto r = root(v.parent);
            v.reverse ^= nodes[v.parent].reverse;
            v.parent = r;
        }
        return v.parent;
    }
    bool flip(Id i) const { return nodes[i].reverse; }
    const Node &at(Id i) const { return nodes[i]; }
    void connect(Id i, Id j, bool rc) {
        Id a = root(i), b = root(j);
        const bool flip = nodes[i].reverse ^ nodes[j].reverse ^ rc;
        if (a == b) {
            if (flip)
                nodes[a].conflict = true;
            return;
        }
        if (nodes[a].size < nodes[b].size)
            std::swap(a, b);
        nodes[b].parent = a;
        nodes[b].reverse = flip;
        nodes[a].size += nodes[b].size;
        nodes[a].conflict |= nodes[b].conflict;
    }
};

inline int base(const SeqArena &seq, Id i, int j, bool reverse) {
    const auto *p = seq.data(i);
    return reverse ? 3 - quality_families::code(p, seq.length(i) - 1 - j) : quality_families::code(p, j);
}

// One omitted position at a time gives a complete distance-one index.
// A substitution changes only one XOR term. Check every hit against the
// packed bases. Hash collisions affect cost but cannot create a link.
inline uint64_t term(int pos, int b) {
    uint64_t x = uint64_t(4 * pos + b) + 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
inline void neighbors(const SeqArena &seq, const std::vector<Id> &ids, bool both, Frames &graph) {
    const size_t n = ids.size();
    if (n < 2)
        return;
    const int L = seq.length(ids.front());
    std::vector<std::array<uint64_t, 2>> keys(n);
    for (size_t i = 0; i < n; ++i) {
        for (int j = 0; j < L; ++j) {
            const int b = base(seq, ids[i], j, false);
            keys[i][0] ^= term(j, b);
            if (both)
                keys[i][1] ^= term(L - 1 - j, 3 - b);
        }
    }
    std::vector<Id> head(2 * n), next(n);
    for (int j = 0; j < L; ++j) {
        std::fill(head.begin(), head.end(), none);
        for (size_t i = 0; i < n; ++i) {
            size_t slot = 0;
            for (int r = both ? 1 : 0; r >= 0; --r) {
                const int b = base(seq, ids[i], j, r);
                const auto key = keys[i][r] ^ term(j, b);
                slot = key % head.size();
                for (Id k = head[slot]; k != none; k = next[k]) {
                    const int other = base(seq, ids[k], j, false);
                    if (other == b || (keys[k][0] ^ term(j, other)) != key)
                        continue;
                    int t = 0;
                    while (t < L && (t == j || base(seq, ids[i], t, r) == base(seq, ids[k], t, false)))
                        ++t;
                    if (t == L)
                        graph.connect(ids[i], ids[k], r);
                }
            }
            next[i] = head[slot];
            head[slot] = Id(i);
        }
    }
}

// Sparse Phred histograms. Reads contribute once in the existing emit pass.
struct Bin {
    uint16_t key;
    uint32_t n;
};
struct Site {
    uint16_t pos;
    std::array<Id, 4> representative{};
    std::array<bool, 4> reverse{};
    std::vector<Bin> bins;
    explicit Site(uint16_t j) : pos(j) {}
    void observe(int b, unsigned q) {
        if (b > 3 || q >= 94)
            throw std::runtime_error("Invalid capture evidence observation");
        const auto key = uint16_t(94 * b + q);
        for (auto &bin : bins)
            if (bin.key == key) {
                ++bin.n;
                return;
            }
        bins.push_back({key, 1});
    }
};
struct Frame {
    Id anchor, groups, depth = 0;
    int length;
    std::vector<Site> sites;
};
inline double add_logs(double a, double b) {
    if (a < b)
        std::swap(a, b);
    return std::isinf(a) ? a : a + std::log1p(std::exp(b - a));
}

// Evidence ratios from benchmarks/derep/capture/calibrated/alleles.
// Divide every likelihood by the common product of e/3. Average over both
// founder orientations and one fraction per doubling. The PCR alternative
// conditions on zero or one substitution among the 2^cycles-1 new copies.
inline void emit(std::ostream &out, const Frame &frame, Site &site) {
    std::sort(site.bins.begin(), site.bins.end(), [](Bin a, Bin b) { return a.key < b.key; });
    double v[4][cycles + 1][2]{};
    std::array<Id, 4> depth{};
    for (auto bin : site.bins) {
        const int a = bin.key / 94;
        depth[a] += bin.n;
        const double e = quality_families::error[bin.key % 94], d = 3 * (1 - e) / e - 1;
        for (int g = 0; g <= cycles; ++g) {
            const auto p = std::ldexp(1., -g);
            v[a][g][0] += bin.n * std::log1p(p * d);
            v[a][g][1] += bin.n * std::log1p((1 - p) * d);
        }
    }
    double single = -INFINITY, branch = -INFINITY, two[4][4]{};
    for (int a = 0; a < 4; a++) {
        single = add_logs(single, v[a][0][0] - std::log(4.));
        for (int b = a + 1; b < 4; b++) {
            double joint = -INFINITY;
            for (int g = 1; g <= cycles; g++) {
                const double ll = add_logs(v[a][g][0] + v[b][g][1], v[b][g][0] + v[a][g][1]) - std::log(2.);
                joint = add_logs(joint, ll - std::log(double(cycles)));
                branch = add_logs(branch, ll + std::log(std::ldexp(1., g - 1) / ((1 << cycles) - 1) / 6));
            }
            two[a][b] = joint;
        }
    }
    const double odds = ((1 << cycles) - 1) * phi / (1 - phi);
    const double inherited = add_logs(single, branch + std::log(odds)) - std::log1p(odds);
    const double cut = std::log(6. * frame.length);
    for (int a = 0; a < 4; a++)
        for (int b = a + 1; b < 4; b++) {
            if (!site.representative[a] || !site.representative[b])
                continue;
            if (!depth[a] || !depth[b])
                throw std::runtime_error("Missing capture representative support");
            const double quality = two[a][b] - single, pcr = two[a][b] - inherited;
            out << frame.anchor << '\t' << frame.length << '\t' << site.pos + 1 << '\t' << frame.groups
                << '\t' << frame.depth;
            for (int x : {a, b})
                out << '\t' << dna[x] << '\t' << depth[x] << '\t' << site.representative[x] << '\t'
                    << (site.reverse[x] ? '-' : '+');
            out << '\t' << quality << '\t' << pcr << '\t' << (std::min(depth[a], depth[b]) >= 2) << '\t'
                << (quality > cut) << '\t' << (pcr > cut) << '\n';
        }
}

class Report {
    std::string path;
    ChunkedVec<Id> retained;
    std::vector<bool> reverse, first_reverse, flip;
    std::vector<Id> frame_id;
    std::vector<Frame> frames;
    size_t cursor = 0;

  public:
    explicit Report(std::string target) : path(std::move(target)) {}
    void remember(Id i, bool forward) {
        if (i == first_reverse.size())
            first_reverse.push_back(!forward);
        retained.push_back(i);
        reverse.push_back(!forward);
    }
    size_t prepare(const SeqArena &seq, const std::vector<bool> &removed, bool both) {
        const auto n = seq.size();
        if (n != first_reverse.size())
            throw std::runtime_error("Capture evidence index mismatch");
        Frames graph(n);
        std::vector<std::vector<Id>> bins(65536);
        for (Id i = 0; i < n; ++i)
            if (seq.is_eligible(i) && seq.length(i) >= 30)
                bins[seq.length(i)].push_back(i);
        for (const auto &ids : bins)
            neighbors(seq, ids, both, graph);
        std::vector<Id> head(n, none), next(n), ordinal(n);
        Id output = 0;
        size_t conflicts = 0;
        for (Id i = 0; i < n; i++) {
            Id r = graph.root(i);
            if (!removed[i])
                ordinal[i] = ++output;
            if (graph.at(r).size == 1)
                continue;
            if (graph.at(r).conflict) {
                ++conflicts;
                continue;
            }
            next[i] = head[r];
            head[r] = i;
        }
        frame_id.assign(n, none);
        flip.resize(n);
        // seq_id order is the order of first appearance. Capture never
        // changes the chosen record of a retained exact sequence.
        for (Id anchor = 0; anchor < n; anchor++) {
            if (!ordinal[anchor])
                continue;
            Id r = graph.root(anchor), first = head[r];
            if (first == none)
                continue;
            head[r] = none;
            const int L = seq.length(anchor);
            Frame frame{ordinal[anchor], graph.at(r).size, 0, L, {}};
            const bool rc = first_reverse[anchor] ^ graph.flip(anchor);
            std::vector<unsigned> masks(L);
            for (Id i = first; i != none; i = next[i]) {
                flip[i] = graph.flip(i) ^ rc;
                if (ordinal[i])
                    for (int j = 0; j < L; ++j)
                        masks[j] |= 1u << base(seq, i, j, flip[i]);
            }
            for (int j = 0; j < L; ++j)
                if (masks[j] & (masks[j] - 1))
                    frame.sites.emplace_back(j);
            if (frame.sites.empty())
                continue;
            for (Id i = first; i != none; i = next[i]) {
                frame_id[i] = Id(frames.size());
                if (!ordinal[i])
                    continue;
                for (auto &site : frame.sites) {
                    int b = base(seq, i, site.pos, flip[i]);
                    site.representative[b] = ordinal[i];
                    site.reverse[b] = flip[i] ^ first_reverse[i];
                }
            }
            frames.push_back(std::move(frame));
        }
        return conflicts;
    }
    void observe(const std::string &seq, const std::string &quality) {
        if (cursor == retained.size())
            throw std::runtime_error("Excess capture evidence input");
        const Id i = retained[cursor];
        bool rc = reverse[cursor++] ^ flip[i];
        if (frame_id[i] == none)
            return;
        auto &f = frames[frame_id[i]];
        if (seq.size() != size_t(f.length))
            throw std::runtime_error("Capture evidence replay length mismatch");
        ++f.depth;
        for (auto &site : f.sites) {
            const int j = rc ? f.length - 1 - site.pos : site.pos;
            int b = kEnc2bit[static_cast<unsigned char>(seq[j])];
            if (b > 3)
                throw std::runtime_error("Non-ACGT capture evidence replay");
            site.observe(rc ? 3 - b : b, static_cast<unsigned char>(quality[j]) - 33u);
        }
    }
    void finish() {
        if (cursor != retained.size())
            throw std::runtime_error("Incomplete capture evidence replay");
        std::ofstream out(path);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << std::setprecision(17)
            << "anchor_row\tlength\tposition\tgroups\tdepth"
               "\tbase_a\tcopies_a\trow_a\tstrand_a\tbase_b\tcopies_b\trow_b\tstrand_b"
               "\tlog_bf_quality\tlog_bf_pcr\ttwo_copies\tquality_support\tpcr_support\n";
        for (auto &frame : frames)
            for (auto &site : frame.sites)
                emit(out, frame, site);
        out.close();
    }
};
} // namespace fqdup::derep_detail::capture_evidence
