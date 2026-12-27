#pragma once
#include "packed_ops.hpp"
#include "quality_families.hpp"
#include <numeric>
#include <unordered_map>

// Forward exact bins form a graph within each read length. After finding its
// components, split them at sites with recurrent evidence on both alleles.
namespace fqdup::derep_detail::oriented {
using quality_families::code;
constexpr int k = 21;
using Ids = std::vector<uint32_t>;

// At most one length can be excluded by a query. Three witnesses suffice.
struct Witnesses {
    std::array<uint16_t, 3> lengths{};
    void add(uint16_t length) {
        for (auto &x : lengths) {
            if (x == length)
                return;
            if (!x) {
                x = length;
                return;
            }
        }
    }
    bool supports(uint16_t length) const {
        return lengths[2] || (lengths[1] && lengths[0] != length && lengths[1] != length);
    }
};
using Words = std::unordered_map<uint64_t, Witnesses>;

struct Window {
    uint64_t f = 0, r = 0;
    uint64_t push(int b) {
        f = ((f << 2) | b) & ((1ULL << (2 * k)) - 1);
        r = (r >> 2) | (uint64_t(b ^ 3) << (2 * k - 2));
        return std::min(f, r);
    }
};

inline uint64_t context(const uint8_t *s, int p, int len) {
    const int start = std::clamp(p - k / 2, 0, len - k);
    Window w;
    for (int j = start; j < start + k; ++j)
        w.push(code(s, j));
    return std::min(w.f, w.r);
}

inline uint32_t root(Ids &parent, uint32_t i) {
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

// XOR out the masked position from each full fingerprint. Open addressing
// keeps only one bin per masked string. Verify hits against the packed bases
// so even a fingerprint collision cannot join or hide a component.
inline void connect(const SeqArena &arena, const Ids &ids, int len, Ids &parent) {
    if (ids.size() < 2)
        return;
    std::vector<std::array<uint64_t, 4>> salt(len);
    for (int p = 0; p < len; ++p)
        for (unsigned b = 0; b < 4; ++b) {
            const unsigned v = 4 * p + b;
            salt[p][b] = XXH3_64bits(&v, sizeof(v));
        }
    std::vector<uint64_t> full(ids.size());
    for (size_t j = 0; j < ids.size(); ++j) {
        const auto *s = arena.data(ids[j]);
        for (int p = 0; p < len; ++p)
            full[j] ^= salt[p][code(s, p)];
    }
    size_t size = 4;
    while (size < 2 * ids.size())
        size *= 2;
    struct Slot {
        uint32_t tag, id;
    };
    std::vector<Slot> slots(size);
    for (int p = 0; p < len; ++p) {
        std::fill(slots.begin(), slots.end(), Slot{0, UINT32_MAX});
        for (size_t j = 0; j < ids.size(); ++j) {
            auto id = ids[j];
            const auto *s = arena.data(id);
            const uint64_t h = full[j] ^ salt[p][code(s, p)];
            const auto tag = uint32_t(h >> 32);
            for (size_t t = h & (size - 1);; t = (t + 1) & (size - 1)) {
                auto &slot = slots[t];
                if (slot.id == UINT32_MAX) {
                    slot = {tag, id};
                    break;
                }
                if (slot.tag != tag)
                    continue;
                const auto *other = arena.data(slot.id);
                if (code(s, p) == code(other, p) || packed_hamming(s, other, 0, len, 1) != 1)
                    continue;
                auto a = root(parent, id), b = root(parent, slot.id);
                parent[std::max(a, b)] = std::min(a, b);
                break;
            }
        }
    }
}

// The four disjoint pieces guarantee one exact match at distance <=3.
// Limit each key to 32 bases. Shortening a piece only adds candidates.
// Each posting is verified before use. Overflow means abstain, never
// accept the best member of a truncated list.
enum class Role : uint8_t { regular, isolated, protected_site };
inline void rescue(const SeqArena &arena, const Ids &ids, int len, const Ids &parent,
                   const std::vector<IndexEntry *> &entries, const std::vector<Role> &role,
                   std::vector<quality_families::Link> &links) {
    if (len < 30 || ids.size() < 2)
        return;
    Ids anchors, queries;
    for (auto id : ids) {
        if (role[id] == Role::isolated)
            queries.push_back(id);
        else if (entries[id]->count >= 2)
            anchors.push_back(id);
    }
    if (anchors.empty() || queries.empty())
        return;

    constexpr uint32_t none = UINT32_MAX;
    struct Hit {
        uint32_t target = none;
        unsigned postings = 0;
        bool veto = false;
    };
    std::vector<Hit> hits(queries.size());
    Ids next(anchors.size());
    size_t size = 4;
    while (size < 2 * anchors.size())
        size *= 2;
    Ids heads(size);
    std::vector<uint64_t> keys(size);
    for (int part = 0; part < 4; ++part) {
        std::fill(heads.begin(), heads.end(), none);
        const int start = part * len / 4, stop = std::min(start + 32, (part + 1) * len / 4);
        auto slot = [&](uint32_t id) {
            const auto *s = arena.data(id);
            uint64_t key = 0;
            for (int p = start; p < stop; ++p)
                key = (key << 2) | code(s, p);
            size_t t = XXH3_64bits(&key, sizeof(key)) & (size - 1);
            while (heads[t] != none && keys[t] != key)
                t = (t + 1) & (size - 1);
            keys[t] = key;
            return t;
        };
        for (size_t j = 0; j < anchors.size(); ++j) {
            auto t = slot(anchors[j]);
            next[j] = heads[t];
            heads[t] = static_cast<uint32_t>(j);
        }
        for (size_t j = 0; j < queries.size(); ++j) {
            auto &hit = hits[j];
            if (hit.veto)
                continue;
            const auto *s = arena.data(queries[j]);
            for (auto u = heads[slot(queries[j])]; u != none; u = next[u]) {
                if (++hit.postings > 4096) {
                    hit.veto = true;
                    break;
                }
                const auto a = anchors[u];
                if (packed_hamming(s, arena.data(a), 0, len, 3) > 3)
                    continue;
                if (role[a] == Role::protected_site ||
                    (hit.target != none && parent[a] != parent[hit.target])) {
                    hit.veto = true;
                    break;
                }
                hit.target = a;
            }
        }
    }
    for (size_t j = 0; j < queries.size(); ++j) {
        const auto &hit = hits[j];
        if (hit.veto || hit.target == none)
            continue;
        const auto a = hit.target;
        auto &link = links[queries[j]];
        link.parent = links[a].distance ? links[a].parent : a;
        link.distance = static_cast<uint16_t>(
            packed_hamming(arena.data(queries[j]), arena.data(link.parent), 0, len, len));
    }
}

inline void resolve(const SeqArena &arena, const std::vector<IndexEntry *> &entries, int threads,
                    std::vector<quality_families::Link> &links) {
    Ids parent(entries.size());
    std::iota(parent.begin(), parent.end(), 0u);
    std::vector<Ids> bins;
    for (uint32_t i = 0; i < entries.size(); ++i) {
        const auto len = arena.length(i);
        if (!arena.is_eligible(i) || len < k)
            continue;
        if (len >= bins.size())
            bins.resize(size_t(len) + 1);
        bins[len].push_back(i);
    }
    // Lengths have disjoint parent slots. Never split the same length across workers.
    std::atomic<size_t> next{0};
    auto worker = [&] {
        for (;;) {
            size_t len = next.fetch_add(1);
            if (len >= bins.size())
                return;
            auto &ids = bins[len];
            connect(arena, ids, int(len), parent);
            for (auto id : ids)
                parent[id] = root(parent, id);
            std::sort(ids.begin(), ids.end(), [&](auto a, auto b) { return parent[a] < parent[b]; });
        }
    };
    std::vector<std::future<void>> tasks;
    for (int i = 1; i < threads && size_t(i) < bins.size(); ++i)
        tasks.emplace_back(std::async(std::launch::async, worker));
    worker();
    for (auto &task : tasks)
        task.get();

    std::vector<Role> role(entries.size());
    Words words;
    // Keep only queried contexts. Recompute variable positions on the
    // second visit instead of retaining a per-read list of sites.
    auto visit = [&](bool assign) {
        std::vector<int> sites;
        for (auto &ids : bins) {
            for (auto first = ids.begin(), last = first; first != ids.end(); first = last) {
                for (++last; last != ids.end() && parent[*last] == parent[*first]; ++last) {
                }
                if (last - first < 2) {
                    if (assign && entries[*first]->count == 1)
                        role[*first] = Role::isolated;
                    continue;
                }
                int len = arena.length(*first);
                sites.clear();
                for (int p = 0; p < len; ++p) {
                    const int base = code(arena.data(*first), p);
                    if (std::all_of(first + 1, last,
                                    [&](auto id) { return code(arena.data(id), p) == base; }))
                        continue;
                    unsigned mask = 0;
                    for (auto it = first; it != last; ++it) {
                        auto s = arena.data(*it);
                        auto key = context(s, p, len);
                        if (!assign)
                            words.try_emplace(key);
                        else if (words.at(key).supports(len))
                            mask |= 1u << code(s, p);
                    }
                    if (mask & (mask - 1))
                        sites.push_back(p);
                }
                if (!assign)
                    continue;
                auto less = [&](auto a, auto b) {
                    for (int p : sites) {
                        auto x = code(arena.data(a), p), y = code(arena.data(b), p);
                        if (x != y)
                            return x < y;
                    }
                    return false;
                };
                if (!sites.empty())
                    std::sort(first, last, less);
                bool protect = !sites.empty();
                std::vector<int> extra;
                for (auto left = first, right = first; left != last; left = right) {
                    for (++right; right != last && !less(*left, *right); ++right) {
                    }
                    // A repeated word here and at one other length can also
                    // establish two lengths. Check within each prior partition.
                    extra.clear();
                    if (std::count_if(left, right, [&](auto id) { return entries[id]->count >= 2; }) > 1) {
                        for (int p = 0; p < len; ++p) {
                            unsigned bases = 0;
                            for (auto it = left; it != right; ++it)
                                if (entries[*it]->count >= 2)
                                    bases |= 1u << code(arena.data(*it), p);
                            if (!(bases & (bases - 1)))
                                continue;
                            unsigned supported = 0;
                            for (auto it = left; it != right; ++it) {
                                if (entries[*it]->count < 2)
                                    continue;
                                const auto *s = arena.data(*it);
                                const auto &w = words.at(context(s, p, len));
                                if (w.lengths[1])
                                    supported |= 1u << code(s, p);
                            }
                            if (supported & (supported - 1))
                                extra.push_back(p);
                        }
                    }
                    auto precedes = [&](auto a, auto b) {
                        for (int p : extra) {
                            auto x = code(arena.data(a), p), y = code(arena.data(b), p);
                            if (x != y)
                                return x < y;
                        }
                        return false;
                    };
                    if (!extra.empty()) {
                        protect = true;
                        std::sort(left, right, precedes);
                    }
                    for (auto lo = left, hi = left; lo != right; lo = hi) {
                        for (++hi; hi != right && !precedes(*lo, *hi); ++hi) {
                        }
                        auto best = *lo;
                        for (auto it = lo + 1; it != hi; ++it) {
                            auto x = entries[*it]->count, y = entries[best]->count;
                            if (x > y || (x == y && *it < best))
                                best = *it;
                        }
                        for (auto it = lo; it != hi; ++it)
                            if (*it != best) {
                                auto &l = links[*it];
                                l.parent = best;
                                l.distance = static_cast<uint16_t>(
                                    packed_hamming(arena.data(best), arena.data(*it), 0, len, len));
                                if (!l.distance)
                                    throw std::runtime_error("Oriented graph contains duplicate packed bins");
                            }
                    }
                }
                if (protect)
                    for (auto it = first; it != last; ++it)
                        role[*it] = Role::protected_site;
            }
        }
    };
    visit(false);
    for (const auto &ids : bins)
        for (auto id : ids) {
            if (entries[id]->count < 2)
                continue;
            Window w;
            auto s = arena.data(id);
            const int len = arena.length(id);
            for (int p = 0; p < len; ++p) {
                auto key = w.push(code(s, p));
                if (p < k - 1)
                    continue;
                auto it = words.find(key);
                if (it != words.end())
                    it->second.add(len);
            }
        }
    visit(true);
    Words().swap(words);
    next = 0;
    tasks.clear();
    auto recover = [&] {
        for (;;) {
            size_t len = next.fetch_add(1);
            if (len >= bins.size())
                return;
            rescue(arena, bins[len], int(len), parent, entries, role, links);
        }
    };
    for (int i = 1; i < threads && size_t(i) < bins.size(); ++i)
        tasks.emplace_back(std::async(std::launch::async, recover));
    recover();
    for (auto &task : tasks)
        task.get();
}
} // namespace fqdup::derep_detail::oriented
