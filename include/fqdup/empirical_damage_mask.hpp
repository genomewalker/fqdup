#pragma once

#include <algorithm>
#include <cmath>
#include <iterator>

#include "taph/damage_profile.hpp"

namespace fqdup {

// The fitted exponential can extend beyond the observed end counts. Only
// the latter support an empirical mask. Leave gaps and missing bins unmasked.
inline void set_empirical_mask(taph::BulkDamageProfile& out,
                               const taph::SampleDamageProfile& sample) {
    // Operating floor on channel coverage. This is not a significance test.
    constexpr double min_opportunities = 100;
    std::fill(std::begin(out.mask_pos), std::end(out.mask_pos), false);
    const auto count = std::min({std::size(out.mask_pos), sample.tc_total_5prime.size(),
        sample.t_freq_5prime.size(), sample.ag_total_3prime.size(),
        sample.a_freq_3prime.size(), sample.tc_total_3prime.size(),
        sample.t_freq_3prime.size()});

    const auto supported = [&](double total, double fraction, double background) {
        return std::isfinite(total) && total >= min_opportunities &&
               fraction >= 0 && fraction <= 1 && background >= 0 && background <= 1 &&
               fraction - background > out.mask_threshold;
    };
    for (std::size_t p = 0; p < count; ++p) {
        // libtaph normalizes the T5 and A3 counts, but leaves T3 as a count.
        bool mask = supported(sample.tc_total_5prime[p], sample.t_freq_5prime[p],
                              sample.fit_baseline_5prime);
        if (out.mode_3prime == taph::Damage3PrimeMode::ds_ga) {
            mask |= supported(sample.ag_total_3prime[p], sample.a_freq_3prime[p],
                              sample.fit_baseline_3prime);
        } else if (out.mode_3prime == taph::Damage3PrimeMode::ss_ct) {
            const double n = sample.tc_total_3prime[p];
            const double bg = sample.baseline_t_freq + sample.baseline_c_freq;
            if (n >= min_opportunities && std::isfinite(bg) && bg > 0) {
                mask |= supported(n, sample.t_freq_3prime[p] / n, sample.baseline_t_freq / bg);
            }
        }
        out.mask_pos[p] = mask;
    }
}

} // namespace fqdup
