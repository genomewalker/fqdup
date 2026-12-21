#pragma once
#include <cstdint>
// Private temporary transport. Primary sequence start or paired R1 header.
// A supported span fixes k uniquely. Never store names, reads or decisions.
struct Protection {
 std::uint64_t offset;
 std::uint16_t span;
 std::uint8_t j;
 char base,q1,q2;
 std::uint8_t reserved[2];
};
static_assert(sizeof(Protection)==16);
inline char raw_rc(char c){
 switch(c){case 'A':return 'T';case 'T':return 'A';case 'C':return 'G';case 'G':return 'C';default:return 'N';}
}
