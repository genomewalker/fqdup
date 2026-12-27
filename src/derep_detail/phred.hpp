#pragma once
#include <algorithm>
#include <array>
#include <cmath>

namespace fqdup::derep_detail::quality_families {
inline const auto error = [] {
    std::array<double, 94> e{};
    for (size_t q = 0; q < e.size(); ++q)
        e[q] = std::min(0.75, std::pow(10., -double(q) / 10));
    return e;
}();
} // namespace fqdup::derep_detail::quality_families
