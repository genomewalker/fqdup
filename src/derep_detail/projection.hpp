#pragma once

#include <cstdint>
#include <xxhash.h>

namespace fqdup::derep_detail {

// All allowed mismatches flip both bits (A/T or C/G). Their parity
// at each position is therefore invariant. The input is a normalized
// packed interior, including zero padding in the last byte.
inline uint64_t substitution_class(const uint8_t* packed, int bytes, uint8_t* scratch) {
    for (int i = 0; i < bytes; ++i)
        scratch[i] = (packed[i] ^ (packed[i] >> 1)) & 0x55u;
    return XXH3_64bits(scratch, bytes);
}

inline bool refine_class(const uint32_t* offsets) {
    return offsets[1] - offsets[0] > 64 / sizeof(uint32_t);
}

// XOR-fold the low bit of each nucleotide by position modulo 64.
// One substitution flips at most one bit. Two at the same residue
// may cancel, so popcount is a lower bound, never a proof of a match.
// Inputs have zero padding, including when the byte count is not a
// multiple of 16. The loop never reads beyond the interior slab.
inline uint64_t folded_alleles(const uint8_t* packed, int bytes) {
    uint64_t bits = 0;
    for (int i = 0; i < bytes; ++i) {
        const unsigned x = packed[i] & 0x55u;
        const unsigned pairs = (x | (x >> 1)) & 0x33u;
        const unsigned nibble = (pairs | (pairs >> 2)) & 0x0fu;
        bits ^= uint64_t(nibble) << (4 * (i % 16));
    }
    return bits;
}

}  // namespace fqdup::derep_detail
