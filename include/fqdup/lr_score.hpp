#pragma once

#include <cmath>
#include <cstdint>

namespace fqdup::lr {

// Preserve the standard score's Q1..Q60 clamp, including Q0 → Q1.
inline double phred_to_perr(uint8_t q) {
    if (q < 1)  q = 1;
    if (q > 60) q = 60;
    return std::pow(10.0, -static_cast<double>(q) / 10.0);
}

} // namespace fqdup::lr
