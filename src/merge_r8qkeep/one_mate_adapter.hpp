#pragma once
#include "family.hpp"
#include <algorithm>
#include <string>
#include <vector>
namespace fqdup::r8qkeep {
struct AdapterPositions { std::vector<int> passing, near; };
// Inspect the full observed adapter prefix, never extrapolated stubs. Two
// substitutions (including N) conservatively count as near-passing even when
// quality prevents the position from qualifying as an anchor.
inline AdapterPositions one_mate_positions(const std::string& seq,
                                          const std::string& qual,
                                          const std::string& adapter) {
    AdapterPositions out;
    if (adapter.size() < 12 || seq.size() != qual.size()) return out;
    for (int p = 0; p + 12 <= int(seq.size()); ++p) {
        const int observed = std::min(int(adapter.size()), int(seq.size()) - p);
        int mismatches = 0;
        bool anchor = true;
        for (int j = 0; j < observed; ++j) {
            const char base = seq[p + j];
            const bool acgt = base == 'A' || base == 'C' || base == 'G' || base == 'T';
            if (!acgt || base != adapter[j]) {
                ++mismatches;
                if (!acgt || int(static_cast<unsigned char>(qual[p + j])) - 33 >= 20)
                    anchor = false;
                if (mismatches > 2) break;
            }
        }
        if (mismatches <= 2) out.near.push_back(p);
        if (anchor && mismatches <= 1) out.passing.push_back(p);
    }
    return out;
}
struct OneMateAdapterClip { int boundary = -1, mate = 0; };
inline OneMateAdapterClip one_mate_adapter_boundary(const FamilyPair& raw,
                                                   const std::string& adapter1,
                                                   const std::string& adapter2,
                                                   int minimum) {
    const auto a = one_mate_positions(raw.r[0].s, raw.r[0].q, adapter1);
    const auto b = one_mate_positions(raw.r[1].s, raw.r[1].q, adapter2);
    // Two independently passing mates retain existing paired-adapter behavior.
    if (a.passing.size() + b.passing.size() != 1) return {};
    const int n = a.passing.empty() ? b.passing.front() : a.passing.front();
    if (n < minimum || n >= int(raw.r[0].s.size()) || n >= int(raw.r[1].s.size())) return {};
    for (const auto* positions : {&a, &b})
        for (int p : positions->near) if (p != n) return {};
    return {n, a.passing.empty() ? 1 : 2};
}
}
