#include "fqdup/errcor_empirical.hpp"
#include <cmath>
#include <cstdint>
#include <limits>

int main() {
    using namespace fqdup::errcor_emp;
    ErrCorEmpiricalModel model{};
    // Jeffreys predictive frequency times a fixed decision weight.
    for (uint64_t total : {0, 1, 99, 100, 10000}) {
        const double unseen = recurrence_weight(0, total);
        const double common = recurrence_weight(total, total);
        if (!(unseen > 0 && common < 1.0 / 101.0) ||
            std::abs(unseen * (total + 1) * 202.0 - 1) > 1e-12 ||
            std::abs((common + unseen) * 101.0 - 1) > 1e-12) return 4;
    }
    EdgeCandidate repeated{};
    repeated.bundle_key = 13;
    repeated.child_len = 45;
    repeated.bundle_occ = 1;
    repeated.n_mm = 2;
    repeated.mm[0] = {19, 0, 3, 24};
    repeated.mm[1] = {23, 0, 3, 24};
    model.fit({repeated, repeated}, 1);
    const int bin = bin_index(subst_class(0, 3), term_dist_bin(19, 45), occ_bin(1));
    if (!model.fitted || model.p_real_bin[bin] != recurrence_weight(1, 1)) return 5;
    model.fit({}, 0);
    if (model.fitted || model.p_real_global != recurrence_weight(0, 0)) return 6;
    model.fitted = true;
    model.log_p_real_bin.fill(std::log(0.0099));
    EdgeCandidate e{};
    e.child_len = 45;
    e.bundle_occ = 1;
    e.mm[0] = {19, 0, 3, 24};
    e.mm[1] = {23, 1, 2, 24};
    for (const int m : {1, 2}) {
        e.n_mm = m;
        const double base = model.score(e);
        const double count = model.substitution_score(e, 3, 1, 0);
        const double adjusted = model.substitution_score(e, 3, 1, -0.35);
        if (std::abs(count - base - std::log(2.0)) > 1e-12 ||
            std::abs(count - adjusted - 0.35) > 1e-12) return 1;
        if (!std::isfinite(model.substitution_score(e, std::numeric_limits<uint64_t>::max(), 1, 0)))
            return 2;
        // The second count term used in 2.3.0 would reverse this decision.
        if (m == 2 && !(count < 0 && count + std::log(2.0) > 0)) return 3;
    }
}
