#pragma once

#include <cstddef>

namespace sw {

struct WavefrontTile {
    std::size_t height = 0;
    std::size_t width = 0;
    int best_score = 0;
    std::size_t best_read_end = 0;
    std::size_t best_reference_end = 0;
};

}  // namespace sw
