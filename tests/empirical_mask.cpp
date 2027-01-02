#include "fqdup/split_diagnostic.hpp"
#include "fqdup/empirical_damage_mask.hpp"
#include <iostream>
#include <limits>

int main() {
    // 80/100 versus 60/300 opportunities. Read fractions cannot recover this ratio.
    const auto d = fqdup::split_diagnostic(140, 400, 80, 100);
    if (std::abs(d.event - std::log(4.0)) > 1e-6 ||
        std::abs(d.other - std::log(0.25)) > 1e-6) return 1;
    for (auto short_class : {fqdup::split_diagnostic(100, 199, 80, 100),
                             fqdup::split_diagnostic(100, 199, 80, 99)})
        if (short_class.event != 0 || short_class.other != 0) return 1;
    const auto extreme = fqdup::split_diagnostic(100, 200, 100, 100);
    if (!std::isfinite(extreme.event) || !std::isfinite(extreme.other) ||
        extreme.event <= 0 || extreme.other >= 0) return 1;
    using Mode = taph::Damage3PrimeMode;
    taph::SampleDamageProfile sample{};
    taph::BulkDamageProfile out{};
    constexpr int last = taph::SampleDamageProfile::N_POS - 1;
    static_assert(last >= 5 && last + 1 < taph::BulkDamageProfile::MASK_POSITIONS);
    out.mask_threshold = 0.125;
    sample.fit_baseline_5prime = sample.fit_baseline_3prime = 0.5;
    sample.tc_total_5prime[0] = 100;
    sample.t_freq_5prime[0] = 0.625; // exactly on the effect-size boundary
    sample.tc_total_5prime[last] = sample.tc_total_5prime[last-2] = 100;
    sample.t_freq_5prime[last] = sample.t_freq_5prime[last-2] = 0.75;
    sample.tc_total_5prime[last-1] = 99; // no imputation from the neighbours
    sample.t_freq_5prime[last-1] = 1;
    sample.ag_total_3prime[1] = 100;
    sample.a_freq_3prime[1] = 0.75;
    sample.tc_total_3prime[2] = sample.tc_total_3prime[3] = 200;
    sample.t_freq_3prime[2] = 150;
    sample.t_freq_3prime[3] = 125;
    sample.baseline_t_freq = sample.baseline_c_freq = 0.25;
    auto check = [&](Mode mode, int additional) {
        out.mode_3prime = mode;
        std::fill(std::begin(out.mask_pos), std::end(out.mask_pos), true);
        fqdup::set_empirical_mask(out, sample);
        for (int p = 0; p < out.MASK_POSITIONS; ++p) {
            if (out.mask_pos[p] != (p == last || p == last-2 || p == additional)) {
                std::cerr << "Unexpected mask at " << p << " for mode " << int(mode) << '\n';
                return false;
            }
        }
        return true;
    };
    if (!check(Mode::ds_ga, 1) || !check(Mode::ss_ct, 2) || !check(Mode::neutral, -1)) return 1;
    sample.baseline_t_freq = sample.baseline_c_freq = 0;
    sample.a_freq_3prime[1] = std::numeric_limits<double>::infinity();
    if (!check(Mode::ss_ct, -1) || !check(Mode::ds_ga, -1)) return 1;
    return 0;
}
