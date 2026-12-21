#include "joint_integrity.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <utility>
int main() {
    using namespace joint_split;
    std::array<std::pair<unsigned, int>, 3> votes{{{1, 8}, {1, 9}, {2, 8}}};
    do {
        FirstBaseSupport evidence;
        for (auto v : votes) evidence.observe(v.first, v.second);
        if (!evidence.replicated()) return 1;
    } while (std::next_permutation(votes.begin(), votes.end()));
    FirstBaseSupport one_owner, one_start;
    for (unsigned i = 1; i < 10; ++i) {
        one_owner.observe(1, i);
        one_start.observe(i, 8);
    }
    if (one_owner.replicated() || one_start.replicated()) return 2;
    struct Record { std::string header, seq, plus, qual; };
    const Record r{"@r1", "ACGT", "+", "IIII"};
    auto signature = [](const Record& row) {
        ReplayFingerprint fp;
        fp.record(row);
        return fp.digest();
    };
    for (auto member : {&Record::header, &Record::seq, &Record::plus, &Record::qual}) {
        auto changed = r;
        (changed.*member).back() = 'x';
        if (signature(r) == signature(changed)) return 3;
    }
    std::cout << "All witness permutations, negative controls and FASTQ identity passed\n";
}
