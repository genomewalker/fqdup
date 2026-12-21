#pragma once

#include <cstdint>
#include <string_view>
#include "taph/read_evidence.hpp"

namespace joint_split {

// A pair of votes differing in both components exists iff both projections
// contain at least two values. If neither vote differs in both from the
// first vote, the two votes differing in one component differ from each other.
struct FirstBaseSupport {
    std::uint32_t owner = 0;
    int start = -1;
    bool different_owner = false, different_start = false;

    void observe(std::uint32_t donor, int position) {
        if (start < 0) {
            owner = donor;
            start = position;
        } else {
            different_owner |= owner != donor;
            different_start |= start != position;
        }
    }
    bool replicated() const { return different_owner && different_start; }
};

// The output pass reopens the input. Verify the record identity and plus
// line as well as the observations, without retaining full FASTQ headers.
struct ReplayFingerprint : taph::ends::Fingerprint {
    template<class Row> void record(const Row& r) {
        field(r.header);
        field(r.plus);
        add(r.seq, r.qual);
    }
};
} // namespace joint_split
