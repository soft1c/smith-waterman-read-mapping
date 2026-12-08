#pragma once

#include <cstddef>
#include <string>

namespace sw {

struct Sequence {
    std::string name;
    std::string bases;
};

struct Scoring {
    int match = 2;
    int mismatch = -1;
    int gap = -2;
};

struct Alignment {
    int score = 0;
    std::size_t reference_start = 0;
    std::size_t reference_end = 0;
    std::size_t read_start = 0;
    std::size_t read_end = 0;
};

struct Options {
    std::string reference_path;
    std::string reads_path;
    std::string mode = "auto";
    std::size_t threads = 0;
    std::size_t tile_rows = 0;
    std::size_t tile_columns = 0;
    Scoring scoring;
};

}  // namespace sw
