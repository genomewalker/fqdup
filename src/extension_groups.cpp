// Group by extension and write only the original representatives, in input order.
#include "extension_groups.hpp"
#include "derep_detail/damage_keys.hpp"
#include "flat_hash_map.hpp"
#include "fqdup/fastq_common.hpp"
#include "fqdup/logger.hpp"
#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <thread>

namespace {
std::string_view read_id(std::string_view header) {
    if (!header.empty() && header.front() == '@') header.remove_prefix(1);
    return header.substr(0, header.find_first_of(" \t"));
}

struct Group {
    uint64_t representative;
    uint32_t length;
    uint32_t count;
};

template<class Visit>
uint64_t scan(const std::string& input, const std::string& extensions,
              bool revcomp, unsigned threads, Visit visit) {
    auto originals = make_fastq_reader(input, threads);
    auto extended = make_fastq_reader(extensions, threads);
    FastqRecord original, extension;
    std::vector<char> scratch;
    uint64_t row = 0;
    for (;;) {
        const bool ok = originals->read(original);
        if (extended->read(extension) != ok)
            throw std::runtime_error("Different record counts in -i and --extended at record " +
                                     std::to_string(row + 1));
        if (!ok) return row;
        if (read_id(original.header).empty() || read_id(original.header) != read_id(extension.header))
            throw std::runtime_error("Read ID mismatch in -i and --extended at record " +
                                     std::to_string(row + 1) + ". Use identical read order.");
        if (original.seq.empty() || extension.seq.empty() ||
            original.seq.size() != original.qual.size() || extension.seq.size() != extension.qual.size())
            throw std::runtime_error("Invalid FASTQ sequence or quality length at record " +
                                     std::to_string(row + 1));
        if (scratch.size() < extension.seq.size()) scratch.resize(extension.seq.size());
        const auto h = fqdup::derep_detail::canonical_hash_noalloc(extension.seq, revcomp, scratch.data());
        visit(SequenceFingerprint(h, extension.seq.size()), original, row++);
    }
}
} // namespace

namespace fqdup {
ExtensionInputs::ExtensionInputs() {
    auto base = std::filesystem::temp_directory_path();
    std::string pattern = (base / "fqdup-derep-XXXXXX").string();
    if (!mkdtemp(pattern.data()))
        throw std::system_error(errno, std::generic_category(), "Create private derep directory");
    directory_ = std::move(pattern);
}

ExtensionInputs::~ExtensionInputs() {
    std::error_code ec;
    std::filesystem::remove_all(directory_, ec);
    if (ec) log_warn("Could not remove scratch directory " + directory_);
}

void ExtensionInputs::prepare(const std::string& input, std::string extended, bool revcomp,
                              unsigned threads, taph::SampleDamageProfile::LibraryType type) {
    namespace fs = std::filesystem;
    if (!fs::is_regular_file(input))
        throw std::invalid_argument("Extension mode requires a regular FASTQ input file");
    if (extended.empty()) {
        extended = directory_ + "/extended.fq";
        build_extensions(input, extended, threads, type);
    } else {
        if (!fs::is_regular_file(extended) || fs::equivalent(input, extended))
            throw std::invalid_argument("--extended requires a separate regular FASTQ file");
    }
    const unsigned workers = threads ? threads : std::max(1u, std::thread::hardware_concurrency());
    const auto readers = std::clamp(workers / 2, 1u, 8u);
    ska::flat_hash_map<SequenceFingerprint, Group, SequenceFingerprintHash> groups;
    const auto records = scan(input, extended, revcomp, readers,
        [&](const SequenceFingerprint& key, const FastqRecord& read, uint64_t row) {
            if (read.seq.size() > UINT32_MAX) throw std::overflow_error("Read length exceeds 32 bits");
            const auto length = static_cast<uint32_t>(read.seq.size());
            auto [it, inserted] = groups.emplace(key, Group{row, length, 1});
            if (inserted) return;
            auto& g = it->second;
            if (g.count == UINT32_MAX) throw std::overflow_error("Extension group exceeds 32 bits");
            ++g.count;
            if (length > g.length) { // First occurrence wins ties.
                g.length = length;
                g.representative = row;
            }
        });
    counts.reserve(groups.size());
    FastqWriter writer(representatives(), false, 1);
    const auto replay = scan(input, extended, revcomp, readers,
        [&](const SequenceFingerprint& key, const FastqRecord& read, uint64_t row) {
            const auto it = groups.find(key);
            if (it == groups.end()) throw std::runtime_error("Extension changed between passes");
            if (it->second.representative != row) return;
            writer.write(read);
            counts.push_back(it->second.count);
        });
    writer.close();
    if (records != replay || counts.size() != groups.size())
        throw std::runtime_error("Extension inputs changed between passes");
    log_info("Extension groups: " + std::to_string(counts.size()) +
             " from " + std::to_string(records) + " reads");
}
} // namespace fqdup
