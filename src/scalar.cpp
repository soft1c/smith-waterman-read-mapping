#include "alignment.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace sw {

namespace {

struct Cell {
    int score = 0;
    std::size_t read_start = 0;
    std::size_t reference_start = 0;
};

int substitution_score(char read_base, char reference_base,
                       const Scoring& scoring) {
    return read_base == reference_base ? scoring.match : scoring.mismatch;
}

Cell choose_cell(const Cell& diagonal, const Cell& up, const Cell& left,
                 int diagonal_score, int up_score, int left_score,
                 std::size_t read_index, std::size_t reference_index) {
    Cell result;
    result.score = std::max({0, diagonal_score, up_score, left_score});
    if (result.score == 0) {
        // Coordinates are boundaries between bases. A positive diagonal
        // starting here will convert these to zero-based inclusive starts.
        result.read_start = read_index;
        result.reference_start = reference_index;
    } else if (diagonal_score == result.score) {
        if (diagonal.score > 0) {
            result.read_start = diagonal.read_start;
            result.reference_start = diagonal.reference_start;
        } else {
            result.read_start = read_index - 1;
            result.reference_start = reference_index - 1;
        }
    } else if (up_score == result.score) {
        result.read_start = up.read_start;
        result.reference_start = up.reference_start;
    } else {
        result.read_start = left.read_start;
        result.reference_start = left.reference_start;
    }
    return result;
}

void consider_best(const Cell& cell, std::size_t read_end,
                   std::size_t reference_end, Alignment& best) {
    if (cell.score > best.score) {
        best.score = cell.score;
        best.read_start = cell.read_start;
        best.reference_start = cell.reference_start;
        best.read_end = read_end;
        best.reference_end = reference_end;
    }
}

}  // namespace

Alignment smith_waterman_full(const std::string& read,
                              const std::string& reference,
                              const Scoring& scoring,
                              double& dp_seconds) {
    const std::size_t rows = read.size() + 1;
    const std::size_t columns = reference.size() + 1;
    if (columns > std::numeric_limits<std::size_t>::max() / rows) {
        throw std::length_error("Matrica je prevelika");
    }
    std::vector<Cell> matrix(rows * columns);
    const auto at = [&matrix, columns](std::size_t i, std::size_t j) -> Cell& {
        return matrix[i * columns + j];
    };

    Alignment best;
    const auto dp_start = std::chrono::steady_clock::now();
    for (std::size_t i = 1; i < rows; ++i) {
        for (std::size_t j = 1; j < columns; ++j) {
            const Cell& diagonal = at(i - 1, j - 1);
            const Cell& up = at(i - 1, j);
            const Cell& left = at(i, j - 1);
            Cell& current = at(i, j);
            current = choose_cell(
                diagonal, up, left,
                diagonal.score + substitution_score(read[i - 1], reference[j - 1], scoring),
                up.score + scoring.gap,
                left.score + scoring.gap,
                i, j);
            consider_best(current, i, j, best);
        }
    }
    dp_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - dp_start).count();
    return best;
}

Alignment smith_waterman_rolling(const std::string& read,
                                 const std::string& reference,
                                 const Scoring& scoring,
                                 double& dp_seconds) {
    std::vector<Cell> previous(reference.size() + 1);
    std::vector<Cell> current(reference.size() + 1);
    Alignment best;

    const auto dp_start = std::chrono::steady_clock::now();
    for (std::size_t i = 1; i <= read.size(); ++i) {
        current[0] = Cell{0, i, 0};
        for (std::size_t j = 1; j <= reference.size(); ++j) {
            const Cell& diagonal = previous[j - 1];
            const Cell& up = previous[j];
            const Cell& left = current[j - 1];
            current[j] = choose_cell(
                diagonal, up, left,
                diagonal.score + substitution_score(read[i - 1], reference[j - 1], scoring),
                up.score + scoring.gap,
                left.score + scoring.gap,
                i, j);
            consider_best(current[j], i, j, best);
        }
        std::swap(previous, current);
    }
    dp_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - dp_start).count();
    return best;
}

Alignment smith_waterman_trace(const std::string& read,
                               const std::string& reference,
                               const Scoring& scoring,
                               double& dp_seconds) {
    const std::size_t rows = read.size() + 1;
    const std::size_t columns = reference.size() + 1;
    const std::size_t direction_bytes_per_row =
        reference.size() / 4 + (reference.size() % 4 != 0);
    if (direction_bytes_per_row >
        std::numeric_limits<std::size_t>::max() / read.size()) {
        throw std::length_error("Traceback matrica je prevelika");
    }
    const std::size_t direction_bytes = read.size() * direction_bytes_per_row;
    // Every packed byte is assigned during the DP pass, so avoid zeroing the
    // entire traceback buffer before writing it.
    std::unique_ptr<std::uint8_t[]> directions(new std::uint8_t[direction_bytes]);
    std::uint8_t* direction_data = directions.get();
    const char* read_bases = read.data();
    const char* reference_bases = reference.data();
    std::vector<int> previous(columns, 0), current(columns, 0);
    Alignment best;

    const auto dp_start = std::chrono::steady_clock::now();
    const auto process_cell = [&](std::size_t j, std::size_t i,
                                  const char read_base, int* previous_scores,
                                  int* current_scores) {
        const int substitution = read_base == reference_bases[j - 1]
            ? scoring.match : scoring.mismatch;
        const int diagonal_score = previous_scores[j - 1] + substitution;
        const int up_score = previous_scores[j] + scoring.gap;
        const int left_score = current_scores[j - 1] + scoring.gap;
        int score = diagonal_score;
        if (up_score > score) score = up_score;
        if (left_score > score) score = left_score;
        if (score < 0) score = 0;

        std::uint8_t direction = 0;
        if (score > 0) {
            if (diagonal_score == score) direction = 1;
            else if (up_score == score) direction = 2;
            else direction = 3;
        }
        current_scores[j] = score;
        if (score > best.score) {
            best.score = score;
            best.read_end = i;
            best.reference_end = j;
        }
        return direction;
    };

    for (std::size_t i = 1; i < rows; ++i) {
        int* previous_scores = previous.data();
        int* current_scores = current.data();
        const char read_base = read_bases[i - 1];
        current_scores[0] = 0;
        const std::size_t direction_row_offset = (i - 1) * direction_bytes_per_row;
        std::size_t j = 1;
        for (; j + 3 < columns; j += 4) {
            std::uint8_t packed_directions = process_cell(
                j, i, read_base, previous_scores, current_scores);
            packed_directions |= static_cast<std::uint8_t>(
                process_cell(j + 1, i, read_base, previous_scores, current_scores) << 2);
            packed_directions |= static_cast<std::uint8_t>(
                process_cell(j + 2, i, read_base, previous_scores, current_scores) << 4);
            packed_directions |= static_cast<std::uint8_t>(
                process_cell(j + 3, i, read_base, previous_scores, current_scores) << 6);
            direction_data[direction_row_offset + (j - 1) / 4] = packed_directions;
        }
        if (j < columns) {
            std::uint8_t packed_directions = 0;
            unsigned int shift = 0;
            const std::size_t first_column = j;
            for (; j < columns; ++j, shift += 2) {
                packed_directions |= static_cast<std::uint8_t>(
                    process_cell(j, i, read_base, previous_scores, current_scores) << shift);
            }
            direction_data[direction_row_offset + (first_column - 1) / 4] =
                packed_directions;
        }
        std::swap(previous, current);
    }

    std::size_t read_index = best.read_end;
    std::size_t reference_index = best.reference_end;
    while (read_index > 0 && reference_index > 0) {
        const std::size_t direction_row_offset =
            (read_index - 1) * direction_bytes_per_row;
        const std::size_t direction_index = reference_index - 1;
        const unsigned int shift = static_cast<unsigned int>((direction_index % 4) * 2);
        const std::uint8_t direction =
            static_cast<std::uint8_t>((direction_data[
                direction_row_offset + direction_index / 4] >> shift) & 0x3);
        if (direction == 0) break;
        if (direction == 1) {
            --read_index;
            --reference_index;
        } else if (direction == 2) {
            --read_index;
        } else {
            --reference_index;
        }
    }
    best.read_start = read_index;
    best.reference_start = reference_index;
    dp_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - dp_start).count();
    return best;
}

}  // namespace sw
