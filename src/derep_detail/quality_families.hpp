#pragma once
#include "arena.hpp"
#include "phred.hpp"
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <future>
#include <string>
#include <vector>
#include <xxhash.h>
// Only a repeated exact group can absorb a singleton. Use the original
// counts throughout, so a correction cannot manufacture a new founder.
namespace fqdup::derep_detail::quality_families {
struct Link {
    uint32_t parent = UINT32_MAX;
    uint16_t distance = 0;
    bool reverse = false;
    float log_bf = 0;
    uint16_t first = UINT16_MAX, second = UINT16_MAX;
    bool oxidation = false;
};

inline int code(const uint8_t* p, int i) { return (p[i / 4] >> (6 - 2 * (i % 4))) & 3; }


// One alternate among the observed copies at a particular site. Under the
// equal-substitution model a matching copy contributes e/(3*(1-e)) to the
// variant likelihood ratio. Store a lower bound on 1 minus this value for
// every site. Rounding down keeps decisions independent of ingestion order.
constexpr uint64_t support_scale = 1u << 24;
inline void add_support(std::vector<uint64_t>& support, uint32_t id, const char* q, size_t length) {
    if (id == support.size())
        support.push_back(0);
    if (!length)
        return;
    const auto lo = static_cast<unsigned char>(*std::min_element(q, q + length));
    const double e = error.at(lo - 33u);
    support.at(id) += uint64_t((1 - e / (3 * (1 - e))) * support_scale);
}

inline uint64_t alternate(uint32_t parent, int pos, int base) {
    return (uint64_t(parent) << 18) | (uint64_t(pos) << 2) | unsigned(base);
}

// Every non-exact candidate has a mismatch. Even at the least reliable
// site its contribution to L * R1 is at least (3-e_max)/(3*e_max).
// If that alone rejects, no placement or strand can pass. The sequence
// still participates as a founder, rival and chance-match trial.
inline bool needs_qualities(const char* data, int length) {
    if (length < 30)
        return false;
    unsigned char lo = 126, hi = 33;
    for (int i = 0; i < length; ++i) {
        const auto q = static_cast<unsigned char>(data[i]);
        lo = std::min(lo, q);
        hi = std::max(hi, q);
    }
    if (lo < 33 || hi > 126)
        return true;  // Leave malformed qualities to the normal validation path.
    const double e = error[lo - 33];
    return (3 - e) / (3 * e) < length;
}

// Under a shared template the probability of this particular second
// observation is y. Changing one true base to a random different base
// gives (1-y)/3 at that site. Marginalize its unknown location uniformly.
// Condition on a fixed, repeatedly observed template. The relative
// likelihood against a perfect match is a product over discordant sites.
inline double error_at(const std::string& child, bool reverse, int j) {
    auto q = static_cast<unsigned char>(child[reverse ? child.size() - 1 - j : j]);
    return error.at(q - 33u);
}

inline double relative_likelihood(const std::string& child, bool reverse, int first, int second) {
    double p = 1;
    for (int j : {first, second})
        if (j >= 0) {
            double e = error_at(child, reverse, j);
            p *= e / (3 * (1 - e));
        }
    return p;
}

// Elementary symmetric sums marginalize the variant likelihood over one
// and two distinct uniformly chosen positions without subtractive cancellation.
inline double variant_ratio(const std::string& child, bool reverse, int first, int second) {
    const int L = static_cast<int>(child.size());
    double sum = 0, pairs = 0;
    for (int j = 0; j < L; ++j) {
        const double e = error_at(child, reverse, j);
        const double ratio = (j == first || j == second) ? (3 - e) / (3 * e) : e / (3 * (1 - e));
        pairs += sum * ratio;
        sum += ratio;
        if (sum >= L)
            return 1;
    }
    return std::max(sum / L, 2 * pairs / (double(L) * (L - 1)));
}

inline double log_permutations(const std::string& bases, const std::vector<double>& log_factorial) {
    int count[4]{};
    for (unsigned char b : bases)
        ++count[b];
    double h = log_factorial[bases.size()];
    std::sort(count, count + 4);
    for (int c : count)
        h -= log_factorial[c];
    return h;
}

inline int channel_mask(const std::string& bases, const uint8_t* p, int first, int second) {
    // In the packed encoding, XOR 2 is a transition and XOR 1 is A/C or G/T.
    int result = 1 << (bases[first] ^ code(p, first));
    if (second >= 0)
        result |= 1 << (bases[second] ^ code(p, second));
    return result;
}

// A hash collision must not create an edge. Count a neighbour exactly once,
// in the first of the three segments that genuinely matches.
inline bool first_match(int k, int L, int first, int second) {
    for (int t = 0; t <= k; ++t) {
        const int start = t * L / 3, stop = (t + 1) * L / 3;
        if ((first < start || first >= stop) && (second < start || second >= stop))
            return t == k;
    }
    return false;
}

inline void resolve(const SeqArena& seq, const QualArena& quality, const std::vector<IndexEntry*>& entries,
                    bool both, unsigned threads, std::vector<Link>& links,
                    const std::vector<uint64_t>* support = nullptr) {
    constexpr uint32_t none = UINT32_MAX;
    std::vector<std::vector<uint32_t>> bins(65536);
    std::vector<uint32_t> counts(bins.size());
    for (uint32_t i = 0; i < entries.size(); ++i) {
        if (!entries[i] || !seq.is_eligible(i) || seq.length(i) < 30)
            continue;
        const auto length = seq.length(i);
        ++counts[length];
        if (support || entries[i]->count > 1 || quality.lengths[i])
            bins[length].push_back(i);
    }

    // Against chance matches under a composition-preserving shuffle:
    // union-bound all same-length unordered pairs and both orientations.
    long double trials = 0;
    std::vector<int> jobs;
    for (int L = 30; L <= 65535; ++L) {
        auto n = counts[L];
        if (n < 2)
            continue;
        trials += static_cast<long double>(n) * (n - 1) * (both ? 1.L : .5L);
        if (bins[L].size() >= 2)
            jobs.push_back(L);
    }
    if (jobs.empty())
        return;
    // Some libm implementations share signgam between lgamma calls. Compute
    // this small immutable table once before starting the length workers.
    std::vector<double> log_factorial(jobs.back() + 1);
    for (size_t i = 0; i < log_factorial.size(); ++i)
        log_factorial[i] = std::lgamma(i + 1.);
    const double penalty = std::log(trials / 0.01L);
    std::sort(jobs.begin(), jobs.end(), [&](int a, int b) { return bins[a].size() > bins[b].size(); });
    std::atomic<size_t> cursor{0};
    auto worker = [&] {
        std::string cq;
        for (;;) {
            size_t job = cursor.fetch_add(1);
            if (job >= jobs.size())
                break;
            int L = jobs[job];
            const auto& ids = bins[L];
            const size_t n = ids.size();
            const double h1 = penalty + std::log(1. + 3. * L);
            const double h2 = penalty + std::log(1. + 3. * L + 4.5 * L * (L - 1));
            // Three disjoint keys are complete for <=2 substitutions.
            // Postings store indices into the repeated groups. Hash collisions
            // only add comparisons. Verify the full sequence before scoring.
            std::vector<uint32_t> founders;
            for (auto id : ids)
                if (entries[id]->count > 1)
                    founders.push_back(id);
            if (founders.empty() || founders.size() == n)
                continue;
            // Keep the table sparse in memory, but do not let tiny founder
            // sets force a full comparison per singleton for every part.
            const size_t slots_count = std::max<size_t>(64, 2 * founders.size());
            std::vector<std::array<uint32_t, 3>> heads(slots_count, {none, none, none}),
                next(founders.size());
            std::vector<double> complexity(founders.size());
            std::string bases(L, ' ');
            auto slots = [&](uint32_t id, bool rc) {
                const auto* p = seq.data(id);
                for (int j = 0; j < L; ++j)
                    bases[j] = static_cast<char>(rc ? 3 - code(p, L - 1 - j) : code(p, j));
                std::array<size_t, 3> result{};
                for (int k = 0; k < 3; ++k) {
                    const int start = k * L / 3;
                    result[k] = XXH3_64bits(bases.data() + start, (k + 1) * L / 3 - start) % slots_count;
                }
                return result;
            };
            // Even composition-filtered founders can be plausible rivals.
            for (uint32_t b = 0; b < founders.size(); ++b) {
                auto key = slots(founders[b], false);
                complexity[b] = log_permutations(bases, log_factorial);
                for (int k = 0; k < 3; ++k) {
                    next[b][k] = heads[key[k]][k];
                    heads[key[k]][k] = b;
                }
            }
            auto visit = [&](uint32_t x, auto&& hit) {
                for (int rc = 0; rc <= (both ? 1 : 0); ++rc) {
                    auto key = slots(x, rc);
                    for (int k = 0; k < 3; ++k) {
                        for (auto b = heads[key[k]][k]; b != none; b = next[b][k]) {
                            const auto y = founders[b];
                            if (x == y)
                                continue;
                            const auto* p = seq.data(y);
                            int first = -1, second = -1, d = 0;
                            for (int j = 0; j < L; ++j)
                                if (bases[j] != code(p, j)) {
                                    if (++d > 2)
                                        break;
                                    if (d == 1)
                                        first = j;
                                    else
                                        second = j;
                                }
                            if (!d || d > 2 || !first_match(k, L, first, second))
                                continue;
                            hit(b, y, p, rc != 0, first, second, d);
                        }
                    }
                }
            };
            for (auto x : ids) {
                if (entries[x]->count != 1 || !quality.lengths[x])
                    continue;
                unsigned supported = 0;
                double entropy = -1;

                double best = 0, runner_up = 0, winner = 0, budget = 0;
                cq.clear();

                visit(x, [&](uint32_t b, uint32_t y, const uint8_t* p, bool rc, int first, int second, int d) {
                    if (cq.empty())
                        quality.read_sequence(x, cq);
                    if (cq.size() != size_t(L))
                        throw std::runtime_error("Mismatched quality length");
                    // Competing templates contribute before any eligibility
                    // test, even when they could never win themselves.
                    const double relative = relative_likelihood(cq, rc, first, second);
                    runner_up = std::max(runner_up, std::min(best, relative));
                    best = std::max(best, relative);
                    if (entropy < 0)
                        entropy = log_permutations(bases, log_factorial);
                    if (std::min(entropy, complexity[b]) < (d == 1 ? h1 : h2))
                        return;
                    const auto channels = channel_mask(bases, p, first, second);
                    if (channels & (1 << 2))
                        return;
                    const double variant = variant_ratio(cq, rc, first, second);
                    if (variant >= 1)
                        return;
                    ++supported;
                    winner = relative;
                    budget = 1 - variant;
                    links[x] = Link{y,
                                    uint8_t(d),
                                    bool(rc),
                                    float(-std::log(variant)),
                                    uint16_t(first),
                                    uint16_t(second),
                                    bool(channels & (1 << 1))};
                });
                // Compare equal weights on the strongest competing template
                // and the stronger alternative to the proposed founder.
                if (supported != 1 || winner != best || winner * budget <= runner_up)
                    links[x] = Link{};
                // Apply the capture veto only to the selected link. Removing
                // a candidate before competition could change the winner.
                if (support && links[x].distance) {
                    const auto& l = links[x];
                    const double deficit = double((*support)[l.parent]) / support_scale;
                    for (int j : {l.first, l.second}) {
                        if (j == UINT16_MAX)
                            continue;
                        const double e = error_at(cq, l.reverse, j);
                        if ((3 - e) / (3 * e) - 1 >= deficit) {
                            links[x] = Link{};
                            break;
                        }
                    }
                }
            }
            if (!support)
                continue;

            // Index only sites from provisional links. A second sequence
            // carrying the same alternate protects it, including a rival
            // founder, a high-quality singleton or an ambiguous placement.
            // One or two keys per proposal, irrespective of posting depth.
            struct Site {
                uint64_t key;
                uint32_t child;
            };
            std::vector<Site> sites;
            for (auto x : ids) {
                const auto& l = links[x];
                if (!l.distance)
                    continue;
                const auto* p = seq.data(x);
                for (int j : {l.first, l.second}) {
                    if (j == UINT16_MAX)
                        continue;
                    const int base = l.reverse ? 3 - code(p, L - 1 - j) : code(p, j);
                    sites.push_back({alternate(l.parent, j, base), x});
                }
            }
            if (sites.empty())
                continue;
            std::sort(sites.begin(), sites.end(), [](const Site& a, const Site& b) { return a.key < b.key; });
            // Collapse tied sites once so even a large pile has a single lookup.
            size_t used = 0;
            for (const Site site : sites) {
                if (used && sites[used - 1].key == site.key) {
                    links[sites[used - 1].child] = Link{};
                    links[site.child] = Link{};
                } else {
                    sites[used++] = site;
                }
            }
            sites.resize(used);
            // Reuse the in-memory postings, limiting the second search to
            // parents with proposed links. No further FASTQ or quality I/O.
            std::fill(heads.begin(), heads.end(), std::array<uint32_t, 3>{none, none, none});
            size_t si = 0;
            for (uint32_t b = 0; b < founders.size(); ++b) {
                while (si < used && (sites[si].key >> 18) < founders[b])
                    ++si;
                if (si == used)
                    break;
                if ((sites[si].key >> 18) == founders[b]) {
                    auto key = slots(founders[b], false);
                    for (int k = 0; k < 3; ++k) {
                        next[b][k] = heads[key[k]][k];
                        heads[key[k]][k] = b;
                    }
                }
            }
            for (auto x : ids) {
                visit(x, [&](uint32_t, uint32_t y, const uint8_t*, bool, int first, int second, int) {
                    for (int j : {first, second}) {
                        if (j < 0)
                            continue;
                        const auto key = alternate(y, j, bases[j]);
                        const auto it = std::lower_bound(sites.begin(), sites.end(), key,
                            [](const Site& site, uint64_t value) { return site.key < value; });
                        if (it != sites.end() && it->key == key && it->child != x)
                            links[it->child] = Link{};
                    }
                });
            }
        }
    };
    std::vector<std::future<void>> tasks;
    const size_t workers = std::min<size_t>(jobs.size(), std::max(1u, threads));
    for (size_t t = 1; t < workers; ++t)
        tasks.emplace_back(std::async(std::launch::async, worker));
    worker();
    for (auto& task : tasks)
        task.get();

    // Evaluate witnesses only after resolving ambiguous founders. Keep track
    // of which unprotected sites have support from distinct singletons.
    std::vector<uint32_t> head(entries.size(), none), next(entries.size());
    for (uint32_t i = 0; i < links.size(); ++i) {
        const auto& l = links[i];
        if (l.distance && !l.oxidation && entries[l.parent]->count > 1) {
            next[i] = head[l.parent];
            head[l.parent] = i;
        }
    }
    for (auto& l : links)
        if (l.oxidation) {
            bool witnessed = false;
            for (auto i = head[l.parent]; i != none; i = next[i]) {
                const auto& w = links[i];
                if (l.first != w.first && l.first != w.second &&
                    (l.distance == 1 || (l.second != w.first && l.second != w.second))) {
                    witnessed = true;
                    break;
                }
            }
            if (!witnessed)
                l = Link{};
        }
}
} // namespace fqdup::derep_detail::quality_families
