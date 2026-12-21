#pragma once

#include <stdexcept>
#include <string>

namespace fqdup {
// A single-use option may have short and long spellings. Accept "-" as stdin.
inline void take_once(int& i, int argc, char** argv, std::string& value) {
    const std::string option = argv[i];
    if (!value.empty()) throw std::invalid_argument("Repeated option " + option);
    if (i + 1 >= argc || !argv[i+1][0] ||
        (argv[i+1][0] == '-' && argv[i+1][1]))
        throw std::invalid_argument("Missing value for " + option);
    value = argv[++i];
}
} // namespace fqdup
