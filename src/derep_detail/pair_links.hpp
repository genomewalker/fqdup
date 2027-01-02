#pragma once
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace fqdup::derep_detail {
struct LengthRange {
    std::size_t minimum = 0, maximum = 0;
    bool contains(std::size_t length) const {
        return length >= minimum && (!maximum || length <= maximum);
    }
};

// Dense zero-based family numbers in the same order as the FQCL roots.
// The report has no access to the mutable family index or FASTQ writer.
void report_pair_links(const std::string &merged, const std::string &mate1, const std::string &mate2,
                       const std::vector<uint32_t> &groups, LengthRange lengths,
                       const std::string &output);
} // namespace fqdup::derep_detail
