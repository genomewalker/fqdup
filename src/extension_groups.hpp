#pragma once
#include <cstdint>
#include <string>
#include <vector>
#include "taph/sample_damage_profile.hpp"

namespace fqdup {
void build_extensions(const std::string& input, const std::string& output, unsigned threads,
                      taph::SampleDamageProfile::LibraryType type);

class ExtensionInputs {
    std::string directory_;
public:
    ExtensionInputs();
    ~ExtensionInputs();
    ExtensionInputs(const ExtensionInputs&) = delete;
    ExtensionInputs& operator=(const ExtensionInputs&) = delete;
    void prepare(const std::string& input, std::string extended, bool revcomp,
                 unsigned threads, taph::SampleDamageProfile::LibraryType type);
    std::string representatives() const { return directory_ + "/representatives.fq"; }
    // Aligned with physical records, even when later length filters skip a row.
    std::vector<uint32_t> counts;
};
} // namespace fqdup
