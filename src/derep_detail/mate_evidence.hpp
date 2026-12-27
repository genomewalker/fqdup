#pragma once
#include "phred.hpp"
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string_view>
#include <xxhash.h>

namespace fqdup::derep_detail::mate_evidence {
inline constexpr unsigned single = 128;
inline char complement(char b) {
    switch (b) {
    case 'A':
        return 'T';
    case 'C':
        return 'G';
    case 'G':
        return 'C';
    case 'T':
        return 'A';
    default:
        return 0;
    }
}

// Lower bound in whole bits for the likelihood ratio of an agreeing
// pair under the observed base versus any specific different base.
inline uint8_t bits(char a, char b) {
    static const auto table = [] {
        std::array<std::array<uint8_t, 94>, 94> t{};
        const auto &e = quality_families::error;
        for (size_t i = 0; i < t.size(); ++i)
            for (size_t j = 0; j < t.size(); ++j)
                if (e[i] < 0.75 && e[j] < 0.75)
                    t[i][j] = uint8_t(std::floor(std::log2(9 * (1 - e[i]) * (1 - e[j]) / (e[i] * e[j]))));
        return t;
    }();
    return table.at(unsigned(a) - 33).at(unsigned(b) - 33);
}

inline uint8_t single_score(char q) {
    static const auto table = [] {
        std::array<uint8_t, 94> t{};
        for (size_t i = 0; i < t.size(); ++i) {
            double e = quality_families::error[i];
            t[i] = single + uint8_t(std::floor(std::log2(3 * (1 - e) / e)));
        }
        return t;
    }();
    return table.at(unsigned(q) - 33);
}

// Both sources use the same end-anchored, ungapped coordinate system.
// A final consensus can introduce a base absent in the two original
// reads. It has no mate support. An external raw join remains strict.
inline void encode(std::string_view seq, std::string_view a, std::string_view qa,
                   std::string_view b, std::string_view qb, char *out, bool strict) {
    const size_t n = seq.size();
    if (n >= a.size() + b.size())
        throw std::invalid_argument("Expected overlapping mates");
    for (size_t j = 0; j < n; ++j) {
        const size_t k = n - 1 - j;
        const bool x = j < a.size() && a[j] == seq[j];
        const bool y = k < b.size() && complement(b[k]) == seq[j];
        if (strict && !x && !y && std::string_view("ACGT").find(seq[j]) != std::string_view::npos)
            throw std::invalid_argument("Merged base absent from both mates");
        if (x && k >= b.size())
            out[j] = static_cast<char>(single_score(qa[j]));
        else if (y && j >= a.size())
            out[j] = static_cast<char>(single_score(qb[k]));
        else
            out[j] = x && y ? bits(qa[j], qb[k]) : 0;
    }
}

// FQME v1. One support byte per base, in final merged FASTQ order.
// A chained checksum covers the original fields, order and support bytes.
// This detects accidental mixups and truncation, not malicious tampering.
inline constexpr std::string_view magic = "FQME0001";
inline uint64_t update(uint64_t state, std::string_view field) {
    return XXH3_64bits_withSeed(field.data(), field.size(), state);
}
inline uint64_t record(uint64_t state, std::string_view header, std::string_view seq,
                       std::string_view qual, std::string_view support) {
    return update(update(update(update(state, header), seq), qual), support);
}
inline std::array<char, 8> footer(uint64_t state) {
    std::array<char, 8> bytes{};
    for (unsigned i = 0; i < bytes.size(); ++i)
        bytes[i] = static_cast<char>(state >> (i * 8));
    return bytes;
}

class Reader {
    std::ifstream in_;
    uint64_t state_ = 0;
    std::string support_;
  public:
    explicit Reader(const std::string &path) : in_(path, std::ios::binary) {
        char header[magic.size()];
        if (!in_.read(header, sizeof header) || std::string_view(header, sizeof header) != magic)
            throw std::invalid_argument("Missing or unsupported merge evidence file");
    }
    void read(std::string_view header, std::string_view seq, std::string_view qual, char *out) {
        support_.resize(seq.size());
        if (!in_.read(support_.data(), support_.size()))
            throw std::invalid_argument("Truncated merge evidence");
        state_ = record(state_, header, seq, qual, support_);
        std::copy(support_.begin(), support_.end(), out);
    }
    void finish() {
        std::array<char, 8> sum{};
        if (!in_.read(sum.data(), sum.size()) || sum != footer(state_) ||
            in_.peek() != std::char_traits<char>::eof() || in_.bad())
            throw std::invalid_argument("Merge evidence does not match this FASTQ. Use the original merged.fq in order");
    }
};
} // namespace fqdup::derep_detail::mate_evidence
