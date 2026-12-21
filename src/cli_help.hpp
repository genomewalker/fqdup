#pragma once
#include <ostream>
#include <string_view>

namespace fqdup {
void command_help(std::ostream&, std::string_view command, bool advanced = false);
}
