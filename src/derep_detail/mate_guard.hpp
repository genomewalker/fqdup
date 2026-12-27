#pragma once
#include "oriented.hpp"
#include "mate_evidence.hpp"
#include "quality_families.hpp"
#include "fqdup/fastq_common.hpp"
#include "fqdup/profile_cli.hpp"
#include <bitset>
#include <list>

// Original mates must start at the two ends of the ungapped insert.
// The join is by sorted ID. Never materialize a library-wide read map.
namespace fqdup::derep_detail {
class MateGuard {
    std::unique_ptr<FastqReaderBase> one_, two_;
    std::unique_ptr<mate_evidence::Reader> evidence_;
    FastqRecord a_, b_;
    std::string last_, merged_;
    std::vector<size_t> offsets_;
    std::vector<uint8_t> support_;
    // Paired scores never exceed 64 bits. The high bit denotes a site
    // physically outside the overlap, never a disagreement inside it.
    static constexpr unsigned single = mate_evidence::single;

    static std::string id(const FastqRecord &r, char mate) {
        auto key = trim_id(r.header);
        if (key.size() >= 2 && key[key.size() - 2] == '/' && (key.back() == '1' || key.back() == '2')) {
            if (mate && key.back() != mate)
                throw std::invalid_argument("Wrong mate suffix for " + key);
            key.resize(key.size() - 2);
        }
        if (key.empty())
            throw std::invalid_argument("Empty mate identifier");
        return key;
    }

    bool advance() {
        const bool more = one_->read(a_);
        if (more != two_->read(b_))
            throw std::invalid_argument("Different mate file sizes");
        if (!more)
            return false;
        profile_cli::check_record(a_);
        profile_cli::check_record(b_);
        for (const auto *r : {&a_, &b_})
            if (std::any_of(r->qual.begin(), r->qual.end(),
                            [](unsigned char q) { return q < 33 || q > 126; }))
                throw std::invalid_argument("Invalid Phred+33 in raw mate");
        auto key = id(a_, '1');
        if (key != id(b_, '2') || key <= last_ || a_.seq.empty() || b_.seq.empty())
            throw std::invalid_argument("Expected nonempty, paired, strictly ID-sorted mates at " + key);
        last_ = std::move(key);
        return true;
    }

    // A particular subset of k copies and d substituted sites. Give each
    // positive size m prior mass 1/(m*(m+1)), then choose uniformly.
    static bool joint_support(uint64_t mass, uint64_t length, uint64_t k,
                              uint64_t d, uint64_t score) {
        if (!score || !d || (k == 1 && d == 1))
            return false;
        long double cost = std::log2(static_cast<long double>(k) * (k + 1) * d * (d + 1))
                         + d * std::log2(3.L);
        auto charge_subset = [&](uint64_t n, uint64_t size) {
            size = std::min(size, n - size);
            for (uint64_t j = 1; j <= size && cost < score; ++j)
                cost += std::log2(static_cast<long double>(n - size + j) / j);
        };
        charge_subset(mass, k);
        charge_subset(length, d);
        return score > cost;
    }

    // Only the strongest pair at each queried word and offset counts.
    // Even in repetitive input there are at most k offsets per word.
    struct Witness {
        int offset, left = 0, right = 0;
        unsigned score = 0;
        void observe(int l, int r, unsigned b) {
            if (b > score || (b == score && (l < left || (l == left && r < right)))) {
                left = l;
                right = r;
                score = b;
            }
        }
    };

    // An isolated two-copy family has no majority. A second fragment can
    // break the tie, but must never add an edge or split a family.
    void choose_representatives(const SeqArena &arena, const std::vector<uint64_t> &mass,
                                std::vector<quality_families::Link> &links) const {
        using oriented::k;
        using quality_families::code;
        struct Tie {
            uint32_t child;
            int pos;
            std::array<Witness *, 4> evidence;
        };
        std::vector<Tie> ties;
        std::unordered_map<uint64_t, std::list<Witness>> words;
        auto at = [&](size_t i, int j) { return unsigned(support_[offsets_[i] + j]); };
        for (uint32_t i = 0; i < links.size(); ++i) {
            const auto &edge = links[i];
            if (edge.distance != 1 || mass[edge.parent] != 2 || arena.length(i) < k)
                continue;
            const auto p = edge.parent;
            const int n = arena.length(i);
            int j = 0;
            while (j < n && code(arena.data(i), j) == code(arena.data(p), j))
                ++j;
            if (j == n || !(at(i, j) & at(p, j) & single))
                continue;
            const int start = std::clamp(j - k / 2, 0, n - k);
            oriented::Window window;
            for (int a = start; a < start + k; ++a)
                window.push(code(arena.data(i), a));
            Tie tie{i, j, {}};
            const int offset = j - start, shift = 2 * (k - 1 - offset);
            for (uint64_t b = 0; b < 4; ++b) {
                auto &list = words[(window.f & ~(3ULL << shift)) | (b << shift)];
                auto it = std::find_if(list.begin(), list.end(), [offset](const Witness &w) {
                    return w.offset == offset;
                });
                if (it == list.end()) {
                    list.push_back({offset});
                    it = std::prev(list.end());
                }
                tie.evidence[b] = &*it;
            }
            ties.push_back(tie);
        }
        if (ties.empty())
            return;

        // Most insert windows have no query. A shared bit for a word
        // and its reverse complement can rule both out in one lookup.
        auto slot = [](uint64_t word) { return (word * 0x9e3779b97f4a7c15ULL) >> 46; };
        std::bitset<1 << 18> possible;
        for (const auto &entry : words) {
            uint64_t word = entry.first, reverse = 0;
            for (int j = 0; j < k; ++j, word >>= 2)
                reverse = (reverse << 2) | ((word & 3) ^ 3);
            possible.set(slot(std::min(entry.first, reverse)));
        }
        for (size_t i = 0; i < links.size(); ++i) {
            const int n = arena.length(i);
            if (n < k || !arena.is_eligible(i))
                continue;
            auto probe = [&](uint64_t word, int end, bool reverse) {
                auto it = words.find(word);
                if (it == words.end())
                    return;
                for (auto &w : it->second) {
                    const int j = reverse ? end - w.offset : end + 1 - k + w.offset;
                    const unsigned b = at(i, j);
                    if (b & single)
                        continue;
                    const int left = reverse ? n - 1 - j : j;
                    w.observe(left, n - 1 - left, b);
                }
            };
            oriented::Window window;
            for (int end = 0; end < n; ++end) {
                const auto canonical = window.push(code(arena.data(i), end));
                if (end >= k - 1 && possible[slot(canonical)]) {
                    probe(window.f, end, false);
                    probe(window.r, end, true);
                }
            }
        }

        for (const auto &tie : ties) {
            const auto i = tie.child, p = links[i].parent;
            const int n = arena.length(i), j = tie.pos;
            const auto *best = tie.evidence[code(arena.data(i), j)];
            const double cost = std::log2(6.0 * n);
            if (std::any_of(tie.evidence.begin(), tie.evidence.end(),
                            [&](const Witness *w) { return w != best && w->score > cost; }))
                continue;

            // Under a single template the other sites cancel in the odds
            // ratio. Subtract an extra bit for rounding down the incumbent.
            // A positive margin then guarantees odds above two to one.
            const int margin = int(at(i, j)) - int(at(p, j)) - 1;
            const bool shifted = best->left != j && best->right != n - 1 - j &&
                                 best->left + best->right != n - 1;
            if (margin <= 0 && !(shifted && best->score > cost - margin))
                continue;
            links[p] = links[i];
            links[p].parent = i;
            links[i] = {};
        }
    }

  public:
    MateGuard(const std::string &r1, const std::string &r2)
        : one_(make_fastq_reader(r1)), two_(make_fastq_reader(r2)) {}

    explicit MateGuard(const std::string &path) : evidence_(std::make_unique<mate_evidence::Reader>(path)) {}

    // Replace only the internal scratch qualities, after hashing the
    // original FASTQ record for FQCL. The output pass reads the originals.
    void encode(const FastqRecord &r, char *out) {
        if (evidence_) return evidence_->read(r.header, r.seq, r.qual, out);
        auto key = id(r, 0);
        if (key <= merged_)
            throw std::invalid_argument("Duplicate or unsorted merged ID " + key);
        while (last_ < key)
            if (!advance())
                break;
        if (key != last_)
            throw std::invalid_argument("Missing raw mates for " + key);
        merged_ = std::move(key);
        mate_evidence::encode(r.seq, a_.seq, a_.qual, b_.seq, b_.qual, out, true);
    }

    void finish() {
        if (evidence_) return evidence_->finish();
        while (advance()) {
        }
        one_.reset();
        two_.reset();
    }

    void add(uint32_t bin, const char *q, size_t n) {
        if (bin == offsets_.size()) {
            offsets_.push_back(support_.size());
            support_.insert(support_.end(), q, q + n);
        } else {
            auto *dst = support_.data() + offsets_.at(bin);
            for (size_t j = 0; j < n; ++j) {
                const unsigned a = dst[j], b = uint8_t(q[j]);
                // Variable read lengths can give mixed coverage. Any
                // overlap takes precedence over single-mate evidence.
                if ((a & b) & single)
                    dst[j] = std::min(255u, a + b - single);
                else if ((a | b) & single)
                    dst[j] = std::min(a, b);
                else
                    dst[j] = std::max(a, b);
            }
        }
    }

    size_t refine(const SeqArena &arena, const std::vector<IndexEntry *> &entries,
                  std::vector<quality_families::Link> &links) const {
        std::vector<uint64_t> mass(links.size());
        for (size_t i = 0; i < links.size(); ++i)
            mass.at(links[i].distance ? links[i].parent : i) += entries[i]->count;
        size_t kept = 0;
        for (size_t i = 0; i < links.size(); ++i) {
            auto &edge = links[i];
            if (!edge.distance)
                continue;
            const auto p = edge.parent;
            const int n = arena.length(i);
            // One alternate among N observations, L sites, three bases.
            // One term alone must exceed the entire null likelihood.
            const uint64_t trials = 3ull * n * mass[p];
            uint64_t score = 0, sites = 0;
            bool all_single = true;
            for (int j = 0; j < n; ++j) {
                if (quality_families::code(arena.data(i), j) == quality_families::code(arena.data(p), j))
                    continue;
                auto b = support_[offsets_[i] + j];
                if (b & single) {
                    score += b - single;
                    ++sites;
                    continue;
                }
                all_single = false;
                if (b >= 64 || (uint64_t{1} << b) > trials) {
                    edge = {};
                    ++kept;
                    break;
                }
            }
            if (all_single && joint_support(mass[p], n, entries[i]->count, sites, score)) {
                edge = {};
                ++kept;
            }
        }
        choose_representatives(arena, mass, links);
        return kept;
    }
};
} // namespace fqdup::derep_detail
