#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace fqdup {

struct SplitDiagnostic {
    float event = 0;
    float other = 0;
};

// Each hard class has its own informative-site denominator. Whole-read class
// proportions cancel only if both classes have identical opportunity rates.
inline SplitDiagnostic split_diagnostic(std::int64_t events, std::int64_t sites,
                                         std::int64_t damaged_events, std::int64_t damaged_sites) {
    constexpr std::int64_t min_sites = 100;
    constexpr double floor = 1e-4; // FQDM finite log-ratio policy
    const auto other_sites = sites - damaged_sites;
    if (damaged_sites < min_sites || other_sites < min_sites) return {};
    const double pd = std::clamp(double(damaged_events) / damaged_sites, floor, 1.0 - floor);
    const double pu = std::clamp(double(events - damaged_events) / other_sites, floor, 1.0 - floor);
    return {static_cast<float>(std::log(pd / pu)), static_cast<float>(std::log((1.0 - pd) / (1.0 - pu)))};
}

} // namespace fqdup
