#pragma once

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace profile_cli {
template<class Record>
inline void check_record(const Record& r) {
    if (r.header.empty() || r.header.front() != '@' || r.plus.empty() ||
        r.plus.front() != '+' || r.seq.size() != r.qual.size())
        throw std::runtime_error("Malformed four-line FASTQ record: " + r.header.substr(0, 100));
}

inline void check_paths(std::vector<std::string> paths, const std::vector<std::string>& outputs) {
    namespace fs = std::filesystem;
    for (const auto& out : outputs) {
        if (out.empty()) continue;
        // Reject dangling output symlinks before another output can create
        // their target. equivalent also checks hard links and device aliases.
        if (fs::is_symlink(out) && !fs::exists(out))
            throw std::invalid_argument("Dangling output symlink: " + out);
        for (const auto& path : paths) {
            if (path.empty()) continue;
            if (fs::weakly_canonical(fs::absolute(out)) == fs::weakly_canonical(fs::absolute(path)) ||
                (fs::exists(path) && fs::exists(out) && fs::equivalent(path, out)))
                throw std::invalid_argument("Overlapping input or output paths: " + path + " and " + out);
        }
        paths.push_back(out);
    }
}

inline long long integer(const std::string& value, long long lo = 0,
                         long long hi = std::numeric_limits<int>::max()) {
    size_t end = 0;
    const auto n = std::stoll(value, &end);
    if (end != value.size() || n < lo || n > hi)
        throw std::invalid_argument("Invalid integer: " + value);
    return n;
}

inline double number(const std::string& value) {
    size_t end = 0;
    const double n = std::stod(value, &end);
    if (end != value.size() || !std::isfinite(n) || std::abs(n) > std::numeric_limits<float>::max())
        throw std::invalid_argument("Invalid number: " + value);
    return n;
}

// Keep regular-file results private until the input and every writer have
// finished. Rename beside the destination so each replacement is atomic.
class PendingOutput {
    std::string destination_, staging_;
public:
    explicit PendingOutput(const std::string& path) : destination_(path) {
        namespace fs = std::filesystem;
        if (path.empty() || path == "-") return;
        if (fs::is_symlink(path))
            throw std::invalid_argument("Use the real output path instead of a symlink: " + path);
        if (fs::exists(path) && !fs::is_regular_file(path)) {
            if (fs::is_directory(path)) throw std::invalid_argument("Output is a directory: " + path);
            return;
        }
        auto pattern = (fs::path(path).parent_path() / ".fqdup-XXXXXX").string();
        if (!::mkdtemp(pattern.data())) throw std::runtime_error("Cannot stage output: " + path);
        staging_ = pattern;
    }
    PendingOutput(const PendingOutput&) = delete;
    std::string path() const {
        return staging_.empty() ? destination_ :
            (std::filesystem::path(staging_) / std::filesystem::path(destination_).filename()).string();
    }
    void publish() {
        if (!staging_.empty()) std::filesystem::rename(path(), destination_);
    }
    ~PendingOutput() {
        if (!staging_.empty()) {
            std::error_code ec;
            std::filesystem::remove(path(), ec);
            std::filesystem::remove(staging_, ec);
        }
    }
};
} // namespace profile_cli
