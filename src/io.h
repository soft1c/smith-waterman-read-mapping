#pragma once

#include "types.h"

#include <iosfwd>
#include <string>
#include <vector>

namespace sw {

std::vector<Sequence> read_fasta(const std::string& path);
std::string csv_escape(const std::string& value);
void print_usage(std::ostream& out);
Options parse_options(int argc, char** argv);

}  // namespace sw
