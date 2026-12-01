#include <algorithm>
#include <atomic>
#include <chrono>
#include <cctype>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>
#include <omp.h>

#if defined(__aarch64__) || defined(__arm64__)
#include <arm_neon.h>
#endif

namespace {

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

struct Cell {
    int score = 0;
    std::size_t read_start = 0;
    std::size_t reference_start = 0;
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

std::string trim(const std::string& value) {
    const auto first = value.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return {};
    }
    const auto last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

std::vector<Sequence> read_fasta(const std::string& path) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Ne mogu otvoriti FASTA fajl: " + path);
    }

    std::vector<Sequence> sequences;
    std::string line;
    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty()) {
            continue;
        }
        if (line.front() == '>') {
            sequences.push_back({trim(line.substr(1)), {}});
            if (sequences.back().name.empty()) {
                throw std::runtime_error("FASTA zaglavlje ne sadrži ime sekvence");
            }
            continue;
        }
        if (sequences.empty()) {
            throw std::runtime_error("FASTA sekvenca mora početi zaglavljem '>'");
        }
        for (const unsigned char ch : line) {
            if (!std::isspace(ch)) {
                sequences.back().bases.push_back(
                    static_cast<char>(std::toupper(ch)));
            }
        }
    }

    if (sequences.empty()) {
        throw std::runtime_error("FASTA fajl ne sadrži sekvence: " + path);
    }
    for (const auto& sequence : sequences) {
        if (sequence.bases.empty()) {
            throw std::runtime_error("Prazna sekvenca u FASTA fajlu: " + sequence.name);
        }
    }
    return sequences;
}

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

struct WavefrontTile {
    std::size_t height = 0;
    std::size_t width = 0;
    int best_score = 0;
    std::size_t best_read_end = 0;
    std::size_t best_reference_end = 0;
};

struct WavefrontTask {
    std::size_t tile_row;
    std::size_t tile_column;
};

Alignment smith_waterman_wavefront(const std::string& read,
                                   const std::string& reference,
                                   const Scoring& scoring,
                                   std::size_t requested_threads,
                                   std::size_t tile_rows,
                                   std::size_t tile_columns,
                                   double& dp_seconds) {
    // Tile dimensions are tuned to expose enough independent work without
    // creating too many tiny tasks. Long reads use wider tiles; keeping 64
    // rows bounds border storage on very large inputs.
    const std::size_t effective_tile_rows = tile_rows == 0
        ? (read.size() <= 160 ? 8
           : read.size() <= 512 ? 16 : 64)
        : tile_rows;
    const std::size_t effective_tile_columns = tile_columns == 0
        ? (read.size() > 512 && reference.size() >= 200'000 ? 4096 : 2048)
        : tile_columns;
    if (effective_tile_columns % 4 != 0) {
        throw std::runtime_error(
            "Wavefront tile columns moraju biti pozitivan višekratnik broja 4");
    }

    const std::size_t tile_row_count =
        read.size() / effective_tile_rows +
        (read.size() % effective_tile_rows != 0);
    const std::size_t tile_column_count =
        reference.size() / effective_tile_columns +
        (reference.size() % effective_tile_columns != 0);
    if (tile_column_count >
        std::numeric_limits<std::size_t>::max() / tile_row_count) {
        throw std::length_error("Wavefront tile grid is too large");
    }
    const std::size_t tile_count = tile_row_count * tile_column_count;
    const std::size_t bottom_stride = effective_tile_columns + 1;
    const std::size_t right_stride = effective_tile_rows + 1;
    if (bottom_stride == 0 || right_stride == 0 ||
        tile_count > std::numeric_limits<std::size_t>::max() / bottom_stride ||
        tile_count > std::numeric_limits<std::size_t>::max() / right_stride) {
        throw std::length_error("Wavefront border storage is too large");
    }

    const std::size_t direction_bytes_per_row =
        reference.size() / 4 + (reference.size() % 4 != 0);
    if (direction_bytes_per_row >
        std::numeric_limits<std::size_t>::max() / read.size()) {
        throw std::length_error("Traceback matrica je prevelika");
    }
    const std::size_t direction_bytes = read.size() * direction_bytes_per_row;
    std::unique_ptr<std::uint8_t[]> directions(new std::uint8_t[direction_bytes]);
    std::uint8_t* direction_data = directions.get();
    const char* read_bases = read.data();
    const char* reference_bases = reference.data();

    std::vector<WavefrontTile> tiles(tile_count);
    // These borders are fully written by their producing tile before any
    // dependent tile reads them, so avoid value-initializing the large buffers.
    std::unique_ptr<int[]> bottom_borders(new int[tile_count * bottom_stride]);
    std::unique_ptr<int[]> right_borders(new int[tile_count * right_stride]);
    for (std::size_t tile_row = 0; tile_row < tile_row_count; ++tile_row) {
        const std::size_t read_begin = tile_row * effective_tile_rows;
        const std::size_t height =
            std::min(effective_tile_rows, read.size() - read_begin);
        for (std::size_t tile_column = 0; tile_column < tile_column_count;
             ++tile_column) {
            const std::size_t reference_begin = tile_column * effective_tile_columns;
            const std::size_t width =
                std::min(effective_tile_columns,
                         reference.size() - reference_begin);
            tiles[tile_row * tile_column_count + tile_column] =
                WavefrontTile{height, width, 0, 0, 0};
        }
    }

    const std::size_t maximum_wavefront_size =
        std::min(tile_row_count, tile_column_count);
    std::size_t worker_count = requested_threads;
    if (worker_count == 0) {
        worker_count = std::thread::hardware_concurrency();
    }
    worker_count = std::max<std::size_t>(1,
        std::min(worker_count, maximum_wavefront_size));
    const std::size_t background_worker_count = worker_count - 1;

    std::unique_ptr<int[]> main_previous(new int[effective_tile_columns + 1]);
    std::unique_ptr<int[]> main_current(new int[effective_tile_columns + 1]);
    // Each active scratch-row range is filled or copied before it is read.
    std::vector<std::unique_ptr<int[]>> worker_previous;
    std::vector<std::unique_ptr<int[]>> worker_current;
    worker_previous.reserve(background_worker_count);
    worker_current.reserve(background_worker_count);
    for (std::size_t worker = 0; worker < background_worker_count; ++worker) {
        worker_previous.emplace_back(new int[effective_tile_columns + 1]);
        worker_current.emplace_back(new int[effective_tile_columns + 1]);
    }

    std::unique_ptr<std::atomic<unsigned int>[]> dependencies(
        new std::atomic<unsigned int>[tile_count]);
    for (std::size_t tile_row = 0; tile_row < tile_row_count; ++tile_row) {
        for (std::size_t tile_column = 0;
             tile_column < tile_column_count; ++tile_column) {
            const std::size_t tile_index = tile_row * tile_column_count + tile_column;
            const unsigned int dependency_count =
                static_cast<unsigned int>(tile_row > 0) +
                static_cast<unsigned int>(tile_column > 0);
            dependencies[tile_index].store(dependency_count,
                                           std::memory_order_relaxed);
        }
    }

    // Bounded ring queue for tiles whose north and west dependencies are done.
    std::vector<std::size_t> ready_queue(tile_count);
    std::size_t queue_head = 0;
    std::size_t queue_tail = 0;
    std::size_t queue_size = 0;
    ready_queue[queue_tail] = 0;
    queue_tail = (queue_tail + 1) % tile_count;
    ++queue_size;
    std::mutex queue_mutex;
    std::condition_variable work_available;
    std::size_t completed_tiles = 0;
    bool stopping = false;

    const auto process_tile = [&](const WavefrontTask& task,
                                  int*& previous,
                                  int*& current) {
        const std::size_t tile_row = task.tile_row;
        const std::size_t tile_column = task.tile_column;
        const std::size_t tile_index = tile_row * tile_column_count + tile_column;
        const std::size_t read_begin = tile_row * effective_tile_rows;
        const std::size_t reference_begin =
            tile_column * effective_tile_columns;
        const WavefrontTile& tile = tiles[tile_index];
        int* bottom = bottom_borders.get() + tile_index * bottom_stride;
        int* right = right_borders.get() + tile_index * right_stride;

        if (tile_row == 0) {
            std::fill_n(previous, tile.width + 1, 0);
        } else {
            const int* north = bottom_borders.get() +
                (tile_index - tile_column_count) * bottom_stride;
            std::copy_n(north, tile.width + 1, previous);
        }
        right[0] = previous[tile.width];

        int tile_best_score = 0;
        std::size_t tile_best_read_end = 0;
        std::size_t tile_best_reference_end = 0;
        for (std::size_t local_row = 1; local_row <= tile.height; ++local_row) {
            const std::size_t read_index = read_begin + local_row;
            const std::size_t direction_row_offset =
                (read_index - 1) * direction_bytes_per_row;
            if (tile_column == 0) {
                current[0] = 0;
            } else {
                const int* west = right_borders.get() +
                    (tile_index - 1) * right_stride;
                current[0] = west[local_row];
            }

            const char read_base = read_bases[read_index - 1];
            std::size_t local_column = 1;
            for (; local_column + 3 <= tile.width; local_column += 4) {
                std::uint8_t packed_directions = 0;
                for (unsigned int packed_cell = 0; packed_cell < 4; ++packed_cell) {
                    const std::size_t column = local_column + packed_cell;
                    const std::size_t reference_index = reference_begin + column;
                    const int substitution = read_base == reference_bases[reference_index - 1]
                        ? scoring.match : scoring.mismatch;
                    const int diagonal_score = previous[column - 1] + substitution;
                    const int up_score = previous[column] + scoring.gap;
                    const int left_score = current[column - 1] + scoring.gap;
                    int score = std::max({0, diagonal_score, up_score, left_score});

                    std::uint8_t direction = 0;
                    if (score > 0) {
                        if (diagonal_score == score) direction = 1;
                        else if (up_score == score) direction = 2;
                        else direction = 3;
                    }
                    current[column] = score;
                    packed_directions |= static_cast<std::uint8_t>(
                        direction << (packed_cell * 2));
                    if (score > tile_best_score) {
                        tile_best_score = score;
                        tile_best_read_end = read_index;
                        tile_best_reference_end = reference_index;
                    }
                }
                const std::size_t first_reference_index =
                    reference_begin + local_column;
                direction_data[direction_row_offset +
                    (first_reference_index - 1) / 4] = packed_directions;
            }

            if (local_column <= tile.width) {
                std::uint8_t packed_directions = 0;
                unsigned int shift = 0;
                const std::size_t first_reference_index =
                    reference_begin + local_column;
                for (; local_column <= tile.width; ++local_column, shift += 2) {
                    const std::size_t reference_index = reference_begin + local_column;
                    const int substitution = read_base == reference_bases[reference_index - 1]
                        ? scoring.match : scoring.mismatch;
                    const int diagonal_score = previous[local_column - 1] + substitution;
                    const int up_score = previous[local_column] + scoring.gap;
                    const int left_score = current[local_column - 1] + scoring.gap;
                    int score = std::max({0, diagonal_score, up_score, left_score});

                    std::uint8_t direction = 0;
                    if (score > 0) {
                        if (diagonal_score == score) direction = 1;
                        else if (up_score == score) direction = 2;
                        else direction = 3;
                    }
                    current[local_column] = score;
                    packed_directions |= static_cast<std::uint8_t>(direction << shift);
                    if (score > tile_best_score) {
                        tile_best_score = score;
                        tile_best_read_end = read_index;
                        tile_best_reference_end = reference_index;
                    }
                }
                direction_data[direction_row_offset +
                    (first_reference_index - 1) / 4] = packed_directions;
            }
            right[local_row] = current[tile.width];
            std::swap(previous, current);
        }

        std::copy_n(previous, tile.width + 1, bottom);
        tiles[tile_index].best_score = tile_best_score;
        tiles[tile_index].best_read_end = tile_best_read_end;
        tiles[tile_index].best_reference_end = tile_best_reference_end;
    };

    const auto take_ready_tile = [&](std::size_t& tile_index) {
        std::unique_lock<std::mutex> lock(queue_mutex);
        work_available.wait(lock, [&]() {
            return stopping || queue_size > 0 || completed_tiles == tile_count;
        });
        if (stopping || queue_size == 0) return false;
        tile_index = ready_queue[queue_head];
        queue_head = (queue_head + 1) % tile_count;
        --queue_size;
        return true;
    };

    const auto finish_tile = [&](std::size_t tile_index) {
        const std::size_t tile_row = tile_index / tile_column_count;
        const std::size_t tile_column = tile_index % tile_column_count;
        std::size_t newly_ready[2];
        std::size_t newly_ready_count = 0;
        if (tile_row + 1 < tile_row_count) {
            const std::size_t south_index = tile_index + tile_column_count;
            if (dependencies[south_index].fetch_sub(
                    1, std::memory_order_acq_rel) == 1) {
                newly_ready[newly_ready_count++] = south_index;
            }
        }
        if (tile_column + 1 < tile_column_count) {
            const std::size_t east_index = tile_index + 1;
            if (dependencies[east_index].fetch_sub(
                    1, std::memory_order_acq_rel) == 1) {
                newly_ready[newly_ready_count++] = east_index;
            }
        }

        bool all_tiles_finished = false;
        {
            std::lock_guard<std::mutex> lock(queue_mutex);
            for (std::size_t i = 0; i < newly_ready_count; ++i) {
                ready_queue[queue_tail] = newly_ready[i];
                queue_tail = (queue_tail + 1) % tile_count;
                ++queue_size;
            }
            ++completed_tiles;
            all_tiles_finished = completed_tiles == tile_count;
        }
        for (std::size_t i = 0; i < newly_ready_count; ++i) {
            work_available.notify_one();
        }
        if (all_tiles_finished) work_available.notify_all();
    };

    const auto run_ready_tiles = [&](int*& previous, int*& current) {
        std::size_t tile_index = 0;
        while (take_ready_tile(tile_index)) {
            process_tile({tile_index / tile_column_count,
                          tile_index % tile_column_count}, previous, current);
            finish_tile(tile_index);
        }
    };

    std::vector<std::thread> workers;
    workers.reserve(background_worker_count);
    const auto dp_start = std::chrono::steady_clock::now();
    try {
        for (std::size_t worker = 0;
             worker < background_worker_count; ++worker) {
            workers.emplace_back([&, worker]() {
                int* previous = worker_previous[worker].get();
                int* current = worker_current[worker].get();
                run_ready_tiles(previous, current);
            });
        }
    } catch (...) {
        {
            std::lock_guard<std::mutex> lock(queue_mutex);
            stopping = true;
        }
        work_available.notify_all();
        for (auto& worker : workers) worker.join();
        throw;
    }

    int* previous = main_previous.get();
    int* current = main_current.get();
    run_ready_tiles(previous, current);
    for (auto& worker : workers) worker.join();

    Alignment best;
    for (const auto& tile : tiles) {
        if (tile.best_score > best.score ||
            (tile.best_score == best.score && tile.best_score > 0 &&
             (tile.best_read_end < best.read_end ||
              (tile.best_read_end == best.read_end &&
               tile.best_reference_end < best.reference_end)))) {
            best.score = tile.best_score;
            best.read_end = tile.best_read_end;
            best.reference_end = tile.best_reference_end;
        }
    }

    std::size_t read_index = best.read_end;
    std::size_t reference_index = best.reference_end;
    while (read_index > 0 && reference_index > 0) {
        const std::size_t direction_row_offset =
            (read_index - 1) * direction_bytes_per_row;
        const std::size_t direction_index = reference_index - 1;
        const unsigned int shift = static_cast<unsigned int>((direction_index % 4) * 2);
        const std::uint8_t direction = static_cast<std::uint8_t>(
            (direction_data[direction_row_offset + direction_index / 4] >> shift) & 0x3);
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

#if defined(__aarch64__) || defined(__arm64__)
bool smith_waterman_simd_wavefront_score_safe(const std::string& read,
                                             const std::string& reference,
                                             const Scoring& scoring) {
    if (scoring.match <= 0 ||
        scoring.match > std::numeric_limits<std::int16_t>::max() ||
        scoring.mismatch < std::numeric_limits<std::int16_t>::min() ||
        scoring.gap < std::numeric_limits<std::int16_t>::min()) {
        return false;
    }
    return std::min(read.size(), reference.size()) <=
        static_cast<std::size_t>(std::numeric_limits<std::int16_t>::max() /
                                 scoring.match);
}

Alignment smith_waterman_simd_wavefront(const std::string& read,
                                        const std::string& reference,
                                        const Scoring& scoring,
                                        std::size_t requested_threads,
                                        std::size_t tile_rows,
                                        std::size_t tile_columns,
                                        double& dp_seconds) {
    // Unlike simd-omp (which vectorizes across independent reads), this kernel
    // vectorizes independent cells on an anti-diagonal within one read. OpenMP
    // tasks share the read-only reference and publish only tile borders.
    const std::size_t effective_tile_rows = tile_rows == 0
        ? (read.size() <= 32 ? 8
           : read.size() <= 160 ? 32
           : read.size() <= 512 ? 64
           : read.size() > 4096 ? 192 : 128)
        : tile_rows;
    const std::size_t effective_tile_columns = tile_columns == 0
        ? (read.size() > 512
               ? (reference.size() >= 200'000 ? 4096 : 1024)
               : 2048)
        : tile_columns;
    if (effective_tile_rows == 0 || effective_tile_columns == 0 ||
        effective_tile_columns % 4 != 0) {
        throw std::runtime_error(
            "SIMD wavefront tile rows moraju biti pozitivni, a kolone višekratnik broja 4");
    }
    const std::size_t size_limit = std::numeric_limits<std::size_t>::max();
    if (effective_tile_rows > size_limit - 2 ||
        effective_tile_columns > size_limit - 3) {
        throw std::length_error("SIMD wavefront tile dimensions are too large");
    }

    const std::size_t tile_row_count =
        read.size() / effective_tile_rows +
        (read.size() % effective_tile_rows != 0);
    const std::size_t tile_column_count =
        reference.size() / effective_tile_columns +
        (reference.size() % effective_tile_columns != 0);
    if (tile_row_count != 0 && tile_column_count >
        std::numeric_limits<std::size_t>::max() / tile_row_count) {
        throw std::length_error("SIMD wavefront tile grid is too large");
    }
    const std::size_t tile_count = tile_row_count * tile_column_count;
    const std::size_t bottom_stride = effective_tile_columns + 1;
    const std::size_t right_stride = effective_tile_rows + 1;
    if (tile_count > std::numeric_limits<std::size_t>::max() / bottom_stride ||
        tile_count > std::numeric_limits<std::size_t>::max() / right_stride) {
        throw std::length_error("SIMD wavefront border storage is too large");
    }
    const std::size_t direction_bytes_per_row =
        reference.size() / 4 + (reference.size() % 4 != 0);
    if (direction_bytes_per_row >
        std::numeric_limits<std::size_t>::max() / read.size()) {
        throw std::length_error("Traceback matrica je prevelika");
    }

    const int worker_limit = requested_threads == 0
        ? omp_get_max_threads()
        : static_cast<int>(std::min<std::size_t>(
              requested_threads,
              static_cast<std::size_t>(std::numeric_limits<int>::max())));
    const std::size_t maximum_wavefront_size =
        std::min(tile_row_count, tile_column_count);
    const int worker_count = std::max(1, std::min(
        worker_limit, static_cast<int>(std::min<std::size_t>(
            maximum_wavefront_size,
            static_cast<std::size_t>(std::numeric_limits<int>::max())))));

    const bool use_16bit_scores =
        smith_waterman_simd_wavefront_score_safe(read, reference, scoring);

    std::unique_ptr<std::uint8_t[]> directions(
        new std::uint8_t[read.size() * direction_bytes_per_row]);
    std::unique_ptr<int[]> bottom_borders(new int[tile_count * bottom_stride]);
    std::unique_ptr<int[]> right_borders(new int[tile_count * right_stride]);
    std::vector<WavefrontTile> tiles(tile_count);
    for (std::size_t row = 0; row < tile_row_count; ++row) {
        const std::size_t height = std::min(
            effective_tile_rows, read.size() - row * effective_tile_rows);
        for (std::size_t column = 0; column < tile_column_count; ++column) {
            const std::size_t width = std::min(
                effective_tile_columns,
                reference.size() - column * effective_tile_columns);
            tiles[row * tile_column_count + column] =
                WavefrontTile{height, width, 0, 0, 0};
        }
    }

    // Each OpenMP worker owns reusable diagonal, boundary, and packed-direction
    // scratch. Tasks are tied and do not suspend while processing a tile.
    const std::size_t diagonal_stride = effective_tile_rows + 2;
    const std::size_t tile_direction_stride =
        (effective_tile_columns + 3) / 4;
    if (effective_tile_columns > size_limit - effective_tile_rows - 2 ||
        diagonal_stride > size_limit / 3 ||
        static_cast<std::size_t>(worker_count) >
            size_limit / (3 * diagonal_stride) ||
        static_cast<std::size_t>(worker_count) >
            size_limit / (effective_tile_columns + effective_tile_rows + 2) ||
        effective_tile_rows > size_limit / tile_direction_stride ||
        static_cast<std::size_t>(worker_count) >
            size_limit / (effective_tile_rows * tile_direction_stride) ||
        tile_row_count == size_limit || tile_column_count == size_limit ||
        tile_row_count + 1 > size_limit / (tile_column_count + 1)) {
        throw std::length_error("SIMD wavefront scratch storage is too large");
    }
    std::vector<std::int16_t> diagonal_scratch(
        static_cast<std::size_t>(worker_count) * 3 * diagonal_stride, 0);
    std::vector<std::int32_t> diagonal_scratch32(
        static_cast<std::size_t>(worker_count) * 3 * diagonal_stride, 0);
    std::vector<int> boundary_scratch(static_cast<std::size_t>(worker_count) *
        (effective_tile_columns + effective_tile_rows + 2), 0);
    std::vector<std::uint8_t> packed_direction_scratch(
        static_cast<std::size_t>(worker_count) * effective_tile_rows *
        tile_direction_stride, 0);
    std::unique_ptr<unsigned char[]> dependency_tokens(
        new unsigned char[(tile_row_count + 1) * (tile_column_count + 1)]);
    int* bottom_data = bottom_borders.get();
    int* right_data = right_borders.get();
    std::uint8_t* direction_data = directions.get();
    const char* read_bases = read.data();
    const char* reference_bases = reference.data();

    const auto process_tile = [&](std::size_t tile_row,
                                  std::size_t tile_column,
                                  std::size_t worker) {
        const std::size_t tile_index = tile_row * tile_column_count + tile_column;
        const std::size_t read_begin = tile_row * effective_tile_rows;
        const std::size_t reference_begin = tile_column * effective_tile_columns;
        const WavefrontTile& tile = tiles[tile_index];
        const std::size_t height = tile.height;
        const std::size_t width = tile.width;
        int* bottom = bottom_data + tile_index * bottom_stride;
        int* right = right_data + tile_index * right_stride;
        const int* north = tile_row == 0
            ? nullptr
            : bottom_data + (tile_index - tile_column_count) * bottom_stride;
        const int* west = tile_column == 0
            ? nullptr
            : right_data + (tile_index - 1) * right_stride;

        // Zero is the local-alignment boundary for the top/left edge tiles.
        int* worker_boundaries = boundary_scratch.data() + worker *
            (effective_tile_columns + effective_tile_rows + 2);
        int* top_boundary = worker_boundaries;
        int* left_boundary = top_boundary + effective_tile_columns + 1;
        std::fill_n(top_boundary, width + 1, 0);
        std::fill_n(left_boundary, height + 1, 0);
        if (north != nullptr) std::copy_n(north, width + 1, top_boundary);
        if (west != nullptr) std::copy_n(west, height + 1, left_boundary);
        bottom[0] = left_boundary[height];
        right[0] = top_boundary[width];

        const std::size_t tile_direction_bytes = (width + 3) / 4;
        std::uint8_t* tile_directions = packed_direction_scratch.data() +
            worker * effective_tile_rows * tile_direction_stride;
        std::fill_n(tile_directions, height * tile_direction_stride, 0);

        int tile_best_score = 0;
        std::size_t tile_best_read_end = 0;
        std::size_t tile_best_reference_end = 0;
        if (use_16bit_scores) {
        std::int16_t* diagonal_zero = diagonal_scratch.data() +
            worker * 3 * diagonal_stride;
        std::int16_t* diagonal_one = diagonal_zero + diagonal_stride;
        std::int16_t* diagonal_current = diagonal_one + diagonal_stride;
        std::fill_n(diagonal_zero, 3 * diagonal_stride, 0);
        diagonal_zero[0] = static_cast<std::int16_t>(top_boundary[0]);
        if (width >= 1) diagonal_one[0] = static_cast<std::int16_t>(top_boundary[1]);
        if (height >= 1) diagonal_one[1] = static_cast<std::int16_t>(left_boundary[1]);

        const int16x8_t zero = vdupq_n_s16(0);
        const int16x8_t match_score = vdupq_n_s16(static_cast<std::int16_t>(scoring.match));
        const int16x8_t mismatch_score = vdupq_n_s16(static_cast<std::int16_t>(scoring.mismatch));
        const int16x8_t gap_score = vdupq_n_s16(static_cast<std::int16_t>(scoring.gap));
        const std::size_t last_diagonal = height + width;
        for (std::size_t diagonal = 2; diagonal <= last_diagonal; ++diagonal) {
            diagonal_current[0] = static_cast<std::int16_t>(diagonal <= width
                ? top_boundary[diagonal] : 0);
            if (diagonal <= height) {
                diagonal_current[diagonal] =
                    static_cast<std::int16_t>(left_boundary[diagonal]);
            }
            const std::size_t first_row = std::max<std::size_t>(
                1, diagonal > width ? diagonal - width : 1);
            const std::size_t last_row = std::min(height, diagonal - 1);
            std::size_t local_read_end = first_row;
            for (; local_read_end + 7 <= last_row; local_read_end += 8) {
                const std::size_t local_reference_end = diagonal - local_read_end;
                const uint8x8_t read_lanes = vld1_u8(
                    reinterpret_cast<const std::uint8_t*>(
                        read_bases + read_begin + local_read_end - 1));
                const uint8x8_t reference_lanes = vrev64_u8(vld1_u8(
                    reinterpret_cast<const std::uint8_t*>(reference_bases +
                        reference_begin + local_reference_end - 8)));
                const int16x8_t match_mask = vmovl_s8(vreinterpret_s8_u8(
                    vceq_u8(read_lanes, reference_lanes)));
                const int16x8_t substitutions = vbslq_s16(
                    match_mask, match_score, mismatch_score);
                const int16x8_t diagonal_scores = vaddq_s16(
                    vld1q_s16(diagonal_zero + local_read_end - 1), substitutions);
                const int16x8_t up_scores = vaddq_s16(
                    vld1q_s16(diagonal_one + local_read_end - 1), gap_score);
                const int16x8_t left_scores = vaddq_s16(
                    vld1q_s16(diagonal_one + local_read_end), gap_score);
                const int16x8_t scores = vmaxq_s16(zero,
                    vmaxq_s16(diagonal_scores,
                              vmaxq_s16(up_scores, left_scores)));
                const uint16x8_t positive = vreinterpretq_u16_s16(
                    vcgtq_s16(scores, zero));
                const uint16x8_t choose_diagonal = vandq_u16(
                    vreinterpretq_u16_s16(vceqq_s16(diagonal_scores, scores)),
                    positive);
                const uint16x8_t choose_up = vandq_u16(
                    vandq_u16(
                        vreinterpretq_u16_s16(vceqq_s16(up_scores, scores)),
                        positive), vmvnq_u16(choose_diagonal));
                const uint16x8_t choose_left = vandq_u16(
                    vandq_u16(
                        vreinterpretq_u16_s16(vceqq_s16(left_scores, scores)),
                        positive),
                    vmvnq_u16(vorrq_u16(choose_diagonal, choose_up)));
                const uint16x8_t directions_vector = vaddq_u16(
                    vaddq_u16(vandq_u16(choose_diagonal, vdupq_n_u16(1)),
                              vandq_u16(choose_up, vdupq_n_u16(2))),
                    vandq_u16(choose_left, vdupq_n_u16(3)));
                std::int16_t score_values[8];
                std::uint16_t direction_values[8];
                vst1q_s16(score_values, scores);
                vst1q_u16(direction_values, directions_vector);
                vst1q_s16(diagonal_current + local_read_end, scores);
                const std::int16_t vector_best = vmaxvq_s16(scores);
                if (vector_best >= tile_best_score && vector_best > 0) {
                    for (std::size_t lane = 0; lane < 8; ++lane) {
                        if (score_values[lane] != vector_best) continue;
                        const std::size_t i = local_read_end + lane;
                        const std::size_t j = diagonal - i;
                        const std::size_t global_i = read_begin + i;
                        const std::size_t global_j = reference_begin + j;
                        if (vector_best > tile_best_score ||
                            global_i < tile_best_read_end ||
                            (global_i == tile_best_read_end &&
                             global_j < tile_best_reference_end)) {
                            tile_best_score = vector_best;
                            tile_best_read_end = global_i;
                            tile_best_reference_end = global_j;
                        }
                    }
                }
                for (std::size_t lane = 0; lane < 8; ++lane) {
                    const std::size_t i = local_read_end + lane;
                    const std::size_t j = diagonal - i;
                    tile_directions[(i - 1) * tile_direction_stride +
                                    (j - 1) / 4] |= static_cast<std::uint8_t>(
                        direction_values[lane] << (((j - 1) % 4) * 2));
                    if (i == height) bottom[j] = score_values[lane];
                    if (j == width) right[i] = score_values[lane];
                }
            }

            for (; local_read_end <= last_row; ++local_read_end) {
                const std::size_t local_reference_end = diagonal - local_read_end;
                const std::int32_t diagonal_score =
                    diagonal_zero[local_read_end - 1] +
                    (read_bases[read_begin + local_read_end - 1] ==
                     reference_bases[reference_begin + local_reference_end - 1]
                         ? scoring.match : scoring.mismatch);
                const std::int32_t up_score =
                    diagonal_one[local_read_end - 1] + scoring.gap;
                const std::int32_t left_score =
                    diagonal_one[local_read_end] + scoring.gap;
                const std::int32_t score = std::max(
                    {0, diagonal_score, up_score, left_score});
                const unsigned int direction = score == 0 ? 0
                    : diagonal_score == score ? 1
                    : up_score == score ? 2 : 3;
                diagonal_current[local_read_end] = static_cast<std::int16_t>(score);
                tile_directions[(local_read_end - 1) * tile_direction_stride +
                                (local_reference_end - 1) / 4] |=
                    static_cast<std::uint8_t>(
                        direction << (((local_reference_end - 1) % 4) * 2));
                if (local_read_end == height) bottom[local_reference_end] = score;
                if (local_reference_end == width) right[local_read_end] = score;
                const std::size_t global_i = read_begin + local_read_end;
                const std::size_t global_j = reference_begin + local_reference_end;
                if (score > tile_best_score ||
                    (score == tile_best_score && score > 0 &&
                     (global_i < tile_best_read_end ||
                      (global_i == tile_best_read_end &&
                       global_j < tile_best_reference_end)))) {
                    tile_best_score = static_cast<int>(score);
                    tile_best_read_end = global_i;
                    tile_best_reference_end = global_j;
                }
            }

            std::swap(diagonal_zero, diagonal_one);
            std::swap(diagonal_one, diagonal_current);
        }
        } else {
            std::int32_t* diagonal_zero = diagonal_scratch32.data() +
                worker * 3 * diagonal_stride;
            std::int32_t* diagonal_one = diagonal_zero + diagonal_stride;
            std::int32_t* diagonal_current = diagonal_one + diagonal_stride;
            std::fill_n(diagonal_zero, 3 * diagonal_stride, 0);
            diagonal_zero[0] = top_boundary[0];
            if (width >= 1) diagonal_one[0] = top_boundary[1];
            if (height >= 1) diagonal_one[1] = left_boundary[1];

            const int32x4_t zero = vdupq_n_s32(0);
            const int32x4_t match_score = vdupq_n_s32(scoring.match);
            const int32x4_t mismatch_score = vdupq_n_s32(scoring.mismatch);
            const int32x4_t gap_score = vdupq_n_s32(scoring.gap);
            const std::size_t last_diagonal = height + width;
            for (std::size_t diagonal = 2; diagonal <= last_diagonal; ++diagonal) {
                diagonal_current[0] = diagonal <= width
                    ? top_boundary[diagonal] : 0;
                if (diagonal <= height) {
                    diagonal_current[diagonal] = left_boundary[diagonal];
                }
                const std::size_t first_row = std::max<std::size_t>(
                    1, diagonal > width ? diagonal - width : 1);
                const std::size_t last_row = std::min(height, diagonal - 1);
                std::size_t local_read_end = first_row;
                for (; local_read_end + 3 <= last_row; local_read_end += 4) {
                    const std::size_t local_reference_end =
                        diagonal - local_read_end;
                    std::uint32_t packed_read = 0;
                    std::uint32_t packed_reference = 0;
                    std::memcpy(&packed_read,
                        read_bases + read_begin + local_read_end - 1,
                        sizeof(packed_read));
                    std::memcpy(&packed_reference,
                        reference_bases + reference_begin + local_reference_end - 4,
                        sizeof(packed_reference));
                    const uint8x8_t read_lanes = vreinterpret_u8_u32(
                        vcreate_u32(static_cast<std::uint64_t>(packed_read)));
                    const uint8x8_t reference_lanes = vrev32_u8(
                        vreinterpret_u8_u32(
                            vcreate_u32(static_cast<std::uint64_t>(packed_reference))));
                    const int8x8_t match_bytes = vreinterpret_s8_u8(
                        vceq_u8(read_lanes, reference_lanes));
                    const int16x8_t match_words = vmovl_s8(match_bytes);
                    const int32x4_t match_mask =
                        vmovl_s16(vget_low_s16(match_words));
                    const int32x4_t substitutions = vbslq_s32(
                        vreinterpretq_u32_s32(match_mask), match_score, mismatch_score);
                    const int32x4_t diagonal_scores = vaddq_s32(
                        vld1q_s32(diagonal_zero + local_read_end - 1), substitutions);
                    const int32x4_t up_scores = vaddq_s32(
                        vld1q_s32(diagonal_one + local_read_end - 1), gap_score);
                    const int32x4_t left_scores = vaddq_s32(
                        vld1q_s32(diagonal_one + local_read_end), gap_score);
                    const int32x4_t scores = vmaxq_s32(zero,
                        vmaxq_s32(diagonal_scores,
                                  vmaxq_s32(up_scores, left_scores)));
                    const uint32x4_t positive = vreinterpretq_u32_s32(
                        vcgtq_s32(scores, zero));
                    const uint32x4_t choose_diagonal = vandq_u32(
                        vreinterpretq_u32_s32(vceqq_s32(diagonal_scores, scores)),
                        positive);
                    const uint32x4_t choose_up = vandq_u32(
                        vandq_u32(
                            vreinterpretq_u32_s32(vceqq_s32(up_scores, scores)),
                            positive), vmvnq_u32(choose_diagonal));
                    const uint32x4_t choose_left = vandq_u32(
                        vandq_u32(
                            vreinterpretq_u32_s32(vceqq_s32(left_scores, scores)),
                            positive),
                        vmvnq_u32(vorrq_u32(choose_diagonal, choose_up)));
                    const uint32x4_t directions_vector = vaddq_u32(
                        vaddq_u32(vandq_u32(choose_diagonal, vdupq_n_u32(1)),
                                  vandq_u32(choose_up, vdupq_n_u32(2))),
                        vandq_u32(choose_left, vdupq_n_u32(3)));
                    std::int32_t score_values[4];
                    std::uint32_t direction_values[4];
                    vst1q_s32(score_values, scores);
                    vst1q_u32(direction_values, directions_vector);
                    vst1q_s32(diagonal_current + local_read_end, scores);
                    const std::int32_t vector_best = vmaxvq_s32(scores);
                    if (vector_best >= tile_best_score && vector_best > 0) {
                        for (std::size_t lane = 0; lane < 4; ++lane) {
                            if (score_values[lane] != vector_best) continue;
                            const std::size_t i = local_read_end + lane;
                            const std::size_t j = diagonal - i;
                            const std::size_t global_i = read_begin + i;
                            const std::size_t global_j = reference_begin + j;
                            if (vector_best > tile_best_score ||
                                global_i < tile_best_read_end ||
                                (global_i == tile_best_read_end &&
                                 global_j < tile_best_reference_end)) {
                                tile_best_score = vector_best;
                                tile_best_read_end = global_i;
                                tile_best_reference_end = global_j;
                            }
                        }
                    }
                    for (std::size_t lane = 0; lane < 4; ++lane) {
                        const std::size_t i = local_read_end + lane;
                        const std::size_t j = diagonal - i;
                        tile_directions[(i - 1) * tile_direction_stride +
                                        (j - 1) / 4] |= static_cast<std::uint8_t>(
                            direction_values[lane] << (((j - 1) % 4) * 2));
                        if (i == height) bottom[j] = score_values[lane];
                        if (j == width) right[i] = score_values[lane];
                    }
                }

                for (; local_read_end <= last_row; ++local_read_end) {
                    const std::size_t local_reference_end =
                        diagonal - local_read_end;
                    const std::int32_t diagonal_score =
                        diagonal_zero[local_read_end - 1] +
                        (read_bases[read_begin + local_read_end - 1] ==
                         reference_bases[reference_begin + local_reference_end - 1]
                             ? scoring.match : scoring.mismatch);
                    const std::int32_t up_score =
                        diagonal_one[local_read_end - 1] + scoring.gap;
                    const std::int32_t left_score =
                        diagonal_one[local_read_end] + scoring.gap;
                    const std::int32_t score = std::max(
                        {0, diagonal_score, up_score, left_score});
                    const unsigned int direction = score == 0 ? 0
                        : diagonal_score == score ? 1
                        : up_score == score ? 2 : 3;
                    diagonal_current[local_read_end] = score;
                    tile_directions[(local_read_end - 1) * tile_direction_stride +
                                    (local_reference_end - 1) / 4] |=
                        static_cast<std::uint8_t>(
                            direction << (((local_reference_end - 1) % 4) * 2));
                    if (local_read_end == height) bottom[local_reference_end] = score;
                    if (local_reference_end == width) right[local_read_end] = score;
                    const std::size_t global_i = read_begin + local_read_end;
                    const std::size_t global_j = reference_begin + local_reference_end;
                    if (score > tile_best_score ||
                        (score == tile_best_score && score > 0 &&
                         (global_i < tile_best_read_end ||
                          (global_i == tile_best_read_end &&
                           global_j < tile_best_reference_end)))) {
                        tile_best_score = score;
                        tile_best_read_end = global_i;
                        tile_best_reference_end = global_j;
                    }
                }

                std::swap(diagonal_zero, diagonal_one);
                std::swap(diagonal_one, diagonal_current);
            }
        }

        for (std::size_t local_row = 0; local_row < height; ++local_row) {
            const std::size_t row_offset =
                (read_begin + local_row) * direction_bytes_per_row +
                reference_begin / 4;
            std::copy_n(tile_directions + local_row * tile_direction_stride,
                        tile_direction_bytes, direction_data + row_offset);
        }

        tiles[tile_index].best_score = tile_best_score;
        tiles[tile_index].best_read_end = tile_best_read_end;
        tiles[tile_index].best_reference_end = tile_best_reference_end;
    };

    const auto dp_start = std::chrono::steady_clock::now();
    #pragma omp parallel num_threads(worker_count)
    {
        #pragma omp single
        {
            for (std::size_t row = 0; row < tile_row_count; ++row) {
                for (std::size_t column = 0; column < tile_column_count; ++column) {
                    const std::size_t token_index =
                        (row + 1) * (tile_column_count + 1) + column + 1;
                    const std::size_t north_token =
                        row * (tile_column_count + 1) + column + 1;
                    const std::size_t west_token =
                        (row + 1) * (tile_column_count + 1) + column;
                    #pragma omp task firstprivate(row, column, token_index, north_token, west_token) \
                        depend(in: dependency_tokens[north_token], dependency_tokens[west_token]) \
                        depend(out: dependency_tokens[token_index])
                    {
                        process_tile(row, column,
                            static_cast<std::size_t>(omp_get_thread_num()));
                    }
                }
            }
            #pragma omp taskwait
        }
    }

    Alignment best;
    for (const auto& tile : tiles) {
        if (tile.best_score > best.score ||
            (tile.best_score == best.score && tile.best_score > 0 &&
             (tile.best_read_end < best.read_end ||
              (tile.best_read_end == best.read_end &&
               tile.best_reference_end < best.reference_end)))) {
            best.score = tile.best_score;
            best.read_end = tile.best_read_end;
            best.reference_end = tile.best_reference_end;
        }
    }

    std::size_t read_index = best.read_end;
    std::size_t reference_index = best.reference_end;
    while (read_index > 0 && reference_index > 0) {
        const std::size_t direction_row_offset =
            (read_index - 1) * direction_bytes_per_row;
        const std::size_t direction_index = reference_index - 1;
        const unsigned int shift = static_cast<unsigned int>((direction_index % 4) * 2);
        const std::uint8_t direction = static_cast<std::uint8_t>(
            (direction_data[direction_row_offset + direction_index / 4] >> shift) & 0x3);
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

void smith_waterman_simd_wavefront_batch(
    const std::vector<Sequence>& reads, const std::string& reference,
    const Scoring& scoring, std::size_t requested_threads,
    std::size_t tile_rows, std::size_t tile_columns,
    std::vector<Alignment>& alignments, double& dp_seconds) {
    if (reads.empty()) return;

    std::size_t total_threads = requested_threads == 0
        ? static_cast<std::size_t>(std::max(1, omp_get_max_threads()))
        : requested_threads;
    total_threads = std::max<std::size_t>(1, std::min<std::size_t>(
        total_threads, static_cast<std::size_t>(std::numeric_limits<int>::max())));

    // Keep concurrent traceback matrices bounded. The direction matrix is the
    // dominant per-read allocation; reserve a 512 MiB ceiling for this mode.
    constexpr std::size_t traceback_budget = 512ULL * 1024 * 1024;
    const std::size_t direction_bytes_per_row =
        reference.size() / 4 + (reference.size() % 4 != 0);
    std::size_t largest_direction_matrix = 0;
    for (const auto& read : reads) {
        if (direction_bytes_per_row != 0 && read.bases.size() >
            std::numeric_limits<std::size_t>::max() / direction_bytes_per_row) {
            largest_direction_matrix = std::numeric_limits<std::size_t>::max();
            break;
        }
        largest_direction_matrix = std::max(
            largest_direction_matrix, read.bases.size() * direction_bytes_per_row);
    }
    const std::size_t memory_limited_workers = largest_direction_matrix == 0
        ? total_threads
        : std::max<std::size_t>(1, traceback_budget / largest_direction_matrix);
    const std::size_t worker_count = std::max<std::size_t>(1, std::min({
        reads.size(), total_threads, memory_limited_workers}));

    const auto process_read = [&](std::size_t read_index, std::size_t team_size) {
        double read_dp_seconds = 0.0;
        alignments[read_index] = smith_waterman_simd_wavefront(
            reads[read_index].bases, reference, scoring, team_size,
            tile_rows, tile_columns, read_dp_seconds);
    };

    const auto start = std::chrono::steady_clock::now();
    if (worker_count == 1) {
        for (std::size_t i = 0; i < reads.size(); ++i) {
            process_read(i, total_threads);
        }
    } else {
        std::atomic<bool> cancelled{false};
        std::exception_ptr failure;
        const int previous_active_levels = omp_get_max_active_levels();
        // Each read gets a share of the existing thread budget for its tile tasks.
        omp_set_max_active_levels(std::max(2, previous_active_levels));
        #pragma omp parallel for default(none) \
            shared(process_read, reads, total_threads, cancelled, failure) \
            schedule(dynamic, 1) num_threads(worker_count)
        for (std::size_t i = 0; i < reads.size(); ++i) {
            if (cancelled.load(std::memory_order_relaxed)) continue;
            const auto active_workers = static_cast<std::size_t>(omp_get_num_threads());
            const auto worker = static_cast<std::size_t>(omp_get_thread_num());
            const std::size_t team_size = total_threads / active_workers +
                static_cast<std::size_t>(worker < total_threads % active_workers);
            try {
                process_read(i, team_size);
            } catch (...) {
                cancelled.store(true, std::memory_order_relaxed);
                #pragma omp critical(swm_wavefront_failure)
                {
                    if (!failure) failure = std::current_exception();
                }
            }
        }
        omp_set_max_active_levels(previous_active_levels);
        if (failure) std::rethrow_exception(failure);
    }
    dp_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
}

bool smith_waterman_simd8_supported(const std::vector<Sequence>& reads,
                                    const std::string& reference,
                                    const Scoring& scoring) {
    if (reads.empty()) return false;
    const auto& longest_read = std::max_element(
        reads.begin(), reads.end(), [](const Sequence& lhs, const Sequence& rhs) {
            return lhs.bases.size() < rhs.bases.size();
        })->bases;
    return longest_read.size() <= std::numeric_limits<std::uint16_t>::max() &&
        reference.size() <= std::numeric_limits<std::uint16_t>::max() &&
        smith_waterman_simd_wavefront_score_safe(longest_read, reference, scoring);
}

template <typename ProcessGroup>
void run_simd_groups(std::size_t read_count, std::size_t lanes,
                     std::size_t requested_threads, bool parallel,
                     const ProcessGroup& process_group, double& dp_seconds) {
    const std::size_t group_count = read_count / lanes + (read_count % lanes != 0);
    if (group_count == 0) return;
    const auto process_job = [&](std::size_t group) {
        const std::size_t base = group * lanes;
        process_group(base, std::min(lanes, read_count - base));
    };

    const auto dp_start = std::chrono::steady_clock::now();
    const std::size_t thread_limit = requested_threads == 0
        ? static_cast<std::size_t>(omp_get_max_threads())
        : requested_threads;
    const int worker_count = static_cast<int>(std::min({
        thread_limit, group_count,
        static_cast<std::size_t>(std::numeric_limits<int>::max())}));
    if (parallel) {
        std::exception_ptr failure;
        // Each job reads the shared reference and writes its own output slots.
        // Start with the longest reads to reduce idle time at the end.
        #pragma omp parallel for default(none) shared(process_job, group_count, failure) \
            schedule(dynamic, 1) num_threads(worker_count) if(worker_count > 1)
        for (std::size_t job = 0; job < group_count; ++job) {
            try {
                process_job(group_count - 1 - job);
            } catch (...) {
                #pragma omp critical(swm_simd_failure)
                {
                    if (!failure) failure = std::current_exception();
                }
            }
        }
        if (failure) std::rethrow_exception(failure);
    } else {
        for (std::size_t job = 0; job < group_count; ++job) {
            process_job(job);
        }
    }
    dp_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - dp_start).count();
}

template <typename Base, std::size_t Lanes>
std::vector<Base> interleave_reads(const std::vector<Sequence>& reads,
                                   const std::size_t* indices, std::size_t count,
                                   std::size_t (&lengths)[Lanes]) {
    std::size_t max_length = 0;
    for (std::size_t lane = 0; lane < count; ++lane) {
        lengths[lane] = reads[indices[lane]].bases.size();
        max_length = std::max(max_length, lengths[lane]);
    }
    if (max_length > std::numeric_limits<std::size_t>::max() / Lanes) {
        throw std::length_error("SIMD read batch is too large");
    }
    std::vector<Base> bases(max_length * Lanes, 0);
    for (std::size_t lane = 0; lane < count; ++lane) {
        const std::string& read = reads[indices[lane]].bases;
        for (std::size_t i = 0; i < read.size(); ++i) {
            bases[i * Lanes + lane] = static_cast<unsigned char>(read[i]);
        }
    }
    return bases;
}

void smith_waterman_simd8_batch(const std::vector<Sequence>& reads,
                                const std::string& reference,
                                const Scoring& scoring,
                                std::vector<Alignment>& alignments,
                                double& dp_seconds,
                                std::size_t requested_threads,
                                bool parallel) {
    constexpr std::size_t lanes = 8;
    std::vector<std::size_t> read_order(reads.size());
    std::iota(read_order.begin(), read_order.end(), 0);
    std::sort(read_order.begin(), read_order.end(),
        [&reads](std::size_t lhs, std::size_t rhs) {
            return reads[lhs].bases.size() < reads[rhs].bases.size();
        });

    const int16x8_t zero = vdupq_n_s16(0);
    const auto process_group = [&](std::size_t base, std::size_t count) {
        std::size_t lane_read_lengths[lanes]{};
        const auto interleaved_bases = interleave_reads<std::uint16_t>(
            reads, read_order.data() + base, count, lane_read_lengths);
        const std::size_t max_read_length = interleaved_bases.size() / lanes;
        const char* reference_bases = reference.data();

        struct Column {
            int16x8_t score;
            uint16x8_t read_start;
            uint16x8_t reference_start;
        };
        const uint16x8_t coordinate_zero = vdupq_n_u16(0);
        // A zero-score cell starts at its own coordinates. This also applies
        // to the top and left boundaries so a diagonal can copy them directly.
        std::vector<Column> row(reference.size());
        for (std::size_t j = 0; j < row.size(); ++j) {
            row[j] = {zero, coordinate_zero,
                      vdupq_n_u16(static_cast<std::uint16_t>(j + 1))};
        }
        int16x8_t best_score = zero;
        uint16x8_t best_read_start = coordinate_zero;
        uint16x8_t best_reference_start = coordinate_zero;
        uint16x8_t best_read_end = coordinate_zero;
        uint16x8_t best_reference_end = coordinate_zero;
        const int16x8_t match_score =
            vdupq_n_s16(static_cast<std::int16_t>(scoring.match));
        const int16x8_t mismatch_score =
            vdupq_n_s16(static_cast<std::int16_t>(scoring.mismatch));
        const int16x8_t gap_score =
            vdupq_n_s16(static_cast<std::int16_t>(scoring.gap));

        for (std::size_t i = 1; i <= max_read_length; ++i) {
            const uint16x8_t read_end =
                vdupq_n_u16(static_cast<std::uint16_t>(i));
            Column left{zero, read_end, coordinate_zero};
            Column diagonal{zero, vdupq_n_u16(static_cast<std::uint16_t>(i - 1)),
                            coordinate_zero};
            std::int16_t active_lane_values[lanes];
            for (std::size_t lane = 0; lane < lanes; ++lane) {
                active_lane_values[lane] = i <= lane_read_lengths[lane] ? -1 : 0;
            }
            const int16x8_t active = vld1q_s16(active_lane_values);
            const uint16x8_t read_base_lanes = vld1q_u16(
                interleaved_bases.data() + (i - 1) * lanes);

            // Overwrite each column after saving its previous-row state.
            for (std::size_t j = 0; j < row.size(); ++j) {
                const uint16x8_t match_mask = vceqq_u16(read_base_lanes,
                    vdupq_n_u16(static_cast<unsigned char>(reference_bases[j])));
                const int16x8_t substitution =
                    vbslq_s16(match_mask, match_score, mismatch_score);
                const Column up = row[j];
                const int16x8_t diagonal_score = vaddq_s16(diagonal.score, substitution);
                const int16x8_t up_score = vaddq_s16(up.score, gap_score);
                const int16x8_t left_score = vaddq_s16(left.score, gap_score);
                const int16x8_t cell_score = vandq_s16(active,
                    vmaxq_s16(zero, vmaxq_s16(diagonal_score, vmaxq_s16(up_score, left_score))));

                const uint16x8_t positive = vcgtq_s16(cell_score, zero);
                const uint16x8_t choose_diagonal = vceqq_s16(diagonal_score, cell_score);
                const uint16x8_t choose_up = vceqq_s16(up_score, cell_score);
                const uint16x8_t reference_end =
                    vdupq_n_u16(static_cast<std::uint16_t>(j + 1));
                const uint16x8_t read_start = vbslq_u16(positive,
                    vbslq_u16(choose_diagonal, diagonal.read_start,
                        vbslq_u16(choose_up, up.read_start, left.read_start)), read_end);
                const uint16x8_t reference_start = vbslq_u16(positive,
                    vbslq_u16(choose_diagonal, diagonal.reference_start,
                        vbslq_u16(choose_up, up.reference_start, left.reference_start)),
                    reference_end);

                left = {cell_score, read_start, reference_start};
                row[j] = left;
                diagonal = up;

                const uint16x8_t new_best = vcgtq_s16(cell_score, best_score);
                best_score = vbslq_s16(new_best, cell_score, best_score);
                best_read_start = vbslq_u16(new_best, read_start, best_read_start);
                best_reference_start = vbslq_u16(new_best, reference_start, best_reference_start);
                best_read_end = vbslq_u16(new_best, read_end, best_read_end);
                best_reference_end = vbslq_u16(new_best, reference_end, best_reference_end);
            }
        }

        std::int16_t scores[lanes];
        std::uint16_t read_starts[lanes], reference_starts[lanes];
        std::uint16_t read_ends[lanes], reference_ends[lanes];
        vst1q_s16(scores, best_score);
        vst1q_u16(read_starts, best_read_start);
        vst1q_u16(reference_starts, best_reference_start);
        vst1q_u16(read_ends, best_read_end);
        vst1q_u16(reference_ends, best_reference_end);
        for (std::size_t lane = 0; lane < count; ++lane) {
            const std::size_t read_index = read_order[base + lane];
            alignments[read_index] = Alignment{
                static_cast<int>(scores[lane]),
                static_cast<std::size_t>(reference_starts[lane]),
                static_cast<std::size_t>(reference_ends[lane]),
                static_cast<std::size_t>(read_starts[lane]),
                static_cast<std::size_t>(read_ends[lane])};
        }
    };
    run_simd_groups(reads.size(), lanes, requested_threads, parallel,
                    process_group, dp_seconds);
}
#endif

void smith_waterman_simd_batch(const std::vector<Sequence>& reads,
                               const std::string& reference,
                               const Scoring& scoring,
                               std::vector<Alignment>& alignments,
                               double& dp_seconds,
                               std::size_t requested_threads,
                               bool parallel) {
#if defined(__aarch64__) || defined(__arm64__)
    if (smith_waterman_simd8_supported(reads, reference, scoring)) {
        smith_waterman_simd8_batch(
            reads, reference, scoring, alignments, dp_seconds,
            requested_threads, parallel);
        return;
    }

    constexpr std::size_t lanes = 4;
    const int32x4_t zero = vdupq_n_s32(0);
    std::vector<std::size_t> read_order(reads.size());
    std::iota(read_order.begin(), read_order.end(), 0);
    std::sort(read_order.begin(), read_order.end(),
        [&reads](std::size_t lhs, std::size_t rhs) {
            return reads[lhs].bases.size() < reads[rhs].bases.size();
        });
    const auto process_group = [&](std::size_t base, std::size_t count) {
        std::size_t lane_read_lengths[lanes]{};
        const auto interleaved_bases = interleave_reads<std::uint32_t>(
            reads, read_order.data() + base, count, lane_read_lengths);
        const std::size_t max_read_length = interleaved_bases.size() / lanes;
        const char* reference_bases = reference.data();

        struct Column {
            int32x4_t score;
            uint32x4_t read_start;
            uint32x4_t reference_start;
        };
        const uint32x4_t coordinate_zero = vdupq_n_u32(0);
        int32x4_t best_score = zero;
        uint32x4_t best_read_start = coordinate_zero;
        uint32x4_t best_reference_start = coordinate_zero;
        uint32x4_t best_read_end = coordinate_zero;
        uint32x4_t best_reference_end = coordinate_zero;
        const int32x4_t match_score =
            vdupq_n_s32(static_cast<std::int32_t>(scoring.match));
        const int32x4_t mismatch_score =
            vdupq_n_s32(static_cast<std::int32_t>(scoring.mismatch));
        const int32x4_t gap_score =
            vdupq_n_s32(static_cast<std::int32_t>(scoring.gap));

        const auto active_at = [&](std::size_t read_index) {
            std::int32_t active_lanes[lanes];
            for (std::size_t lane = 0; lane < lanes; ++lane) {
                active_lanes[lane] = read_index < lane_read_lengths[lane] ? -1 : 0;
            }
            return vld1q_s32(active_lanes);
        };
        const auto read_bases_at = [&](std::size_t read_index) {
            return vld1q_u32(interleaved_bases.data() + read_index * lanes);
        };

        const auto traverse = [&](auto reference_first_tag) {
            constexpr bool reference_first = decltype(reference_first_tag)::value;
            const std::size_t outer_length =
                reference_first ? reference.size() : max_read_length;
            const std::size_t inner_length =
                reference_first ? max_read_length : reference.size();
            std::vector<Column> frontier(inner_length);
            std::vector<int32x4_t> active_by_read;
            if constexpr (reference_first) active_by_read.resize(inner_length);
            for (std::size_t inner = 0; inner < inner_length; ++inner) {
                const auto position = vdupq_n_u32(static_cast<std::uint32_t>(inner + 1));
                // Initialize every zero-score boundary to its own coordinates.
                if constexpr (reference_first) {
                    frontier[inner] = {zero, position, coordinate_zero};
                    active_by_read[inner] = active_at(inner);
                } else {
                    frontier[inner] = {zero, coordinate_zero, position};
                }
            }

            for (std::size_t outer = 0; outer < outer_length; ++outer) {
                const auto outer_end = vdupq_n_u32(static_cast<std::uint32_t>(outer + 1));
                const auto outer_begin = vdupq_n_u32(static_cast<std::uint32_t>(outer));
                const auto outer_base = reference_first
                    ? vdupq_n_u32(static_cast<unsigned char>(reference_bases[outer]))
                    : read_bases_at(outer);
                const auto outer_active = reference_first ? zero : active_at(outer);
                Column adjacent{zero,
                    reference_first ? coordinate_zero : outer_end,
                    reference_first ? outer_end : coordinate_zero};
                Column diagonal{zero,
                    reference_first ? coordinate_zero : outer_begin,
                    reference_first ? outer_begin : coordinate_zero};

                for (std::size_t inner = 0; inner < inner_length; ++inner) {
                    const Column previous = frontier[inner];
                    const Column& up = reference_first ? adjacent : previous;
                    const Column& left = reference_first ? previous : adjacent;
                    const auto inner_end = vdupq_n_u32(static_cast<std::uint32_t>(inner + 1));
                    const auto read_end = reference_first ? inner_end : outer_end;
                    const auto reference_end = reference_first ? outer_end : inner_end;
                    const auto inner_base = reference_first ? read_bases_at(inner)
                        : vdupq_n_u32(static_cast<unsigned char>(reference_bases[inner]));
                    const auto active = reference_first ? active_by_read[inner] : outer_active;
                    const auto matches = vceqq_u32(outer_base, inner_base);
                    const auto substitution = vbslq_s32(matches, match_score, mismatch_score);
                    const auto diagonal_score = vaddq_s32(diagonal.score, substitution);
                    const auto up_score = vaddq_s32(up.score, gap_score);
                    const auto left_score = vaddq_s32(left.score, gap_score);
                    const auto cell_score = vandq_s32(active, vmaxq_s32(zero,
                        vmaxq_s32(diagonal_score, vmaxq_s32(up_score, left_score))));

                    const auto positive = vcgtq_s32(cell_score, zero);
                    const auto choose_diagonal = vceqq_s32(diagonal_score, cell_score);
                    const auto choose_up = vceqq_s32(up_score, cell_score);
                    const auto read_start = vbslq_u32(positive,
                        vbslq_u32(choose_diagonal, diagonal.read_start,
                            vbslq_u32(choose_up, up.read_start, left.read_start)), read_end);
                    const auto reference_start = vbslq_u32(positive,
                        vbslq_u32(choose_diagonal, diagonal.reference_start,
                            vbslq_u32(choose_up, up.reference_start, left.reference_start)),
                        reference_end);

                    adjacent = {cell_score, read_start, reference_start};
                    frontier[inner] = adjacent;
                    diagonal = previous;

                    auto new_best = vcgtq_s32(cell_score, best_score);
                    if constexpr (reference_first) {
                        // Preserve the first optimum in read-major order on a tie.
                        new_best = vorrq_u32(new_best,
                            vandq_u32(vceqq_s32(cell_score, best_score),
                                      vcltq_u32(read_end, best_read_end)));
                    }
                    best_score = vbslq_s32(new_best, cell_score, best_score);
                    best_read_start = vbslq_u32(new_best, read_start, best_read_start);
                    best_reference_start = vbslq_u32(new_best, reference_start, best_reference_start);
                    best_read_end = vbslq_u32(new_best, read_end, best_read_end);
                    best_reference_end = vbslq_u32(new_best, reference_end, best_reference_end);
                }
            }
        };

        // A large reference-sized frontier per worker competes for cache.
        if (reference.size() >= 65'536 && max_read_length <= reference.size() / 8 &&
            (omp_get_num_threads() >= 8 || reference.size() >= 1'000'000)) {
            traverse(std::true_type{});
        } else {
            traverse(std::false_type{});
        }

        std::int32_t scores[lanes];
        std::uint32_t read_starts[lanes], reference_starts[lanes];
        std::uint32_t read_ends[lanes], reference_ends[lanes];
        vst1q_s32(scores, best_score);
        vst1q_u32(read_starts, best_read_start);
        vst1q_u32(reference_starts, best_reference_start);
        vst1q_u32(read_ends, best_read_end);
        vst1q_u32(reference_ends, best_reference_end);
        for (std::size_t lane = 0; lane < count; ++lane) {
            const std::size_t read_index = read_order[base + lane];
            alignments[read_index] = Alignment{
                scores[lane],
                static_cast<std::size_t>(reference_starts[lane]),
                static_cast<std::size_t>(reference_ends[lane]),
                static_cast<std::size_t>(read_starts[lane]),
                static_cast<std::size_t>(read_ends[lane])};
        }
    };
    run_simd_groups(reads.size(), lanes, requested_threads, parallel,
                    process_group, dp_seconds);
#else
    (void)reads;
    (void)reference;
    (void)scoring;
    (void)alignments;
    (void)dp_seconds;
    (void)requested_threads;
    (void)parallel;
    throw std::runtime_error(
        "--mode simd i --mode simd-omp dostupni su samo na ARM64 procesorima sa NEON podrškom");
#endif
}

void smith_waterman_parallel_batch(const std::vector<Sequence>& reads,
                                   const std::string& reference,
                                   const Scoring& scoring,
                                   std::size_t requested_threads,
                                   std::vector<Alignment>& alignments,
                                   double& dp_seconds) {
    if (reads.empty()) return;

    std::size_t worker_count = requested_threads;
    if (worker_count == 0) worker_count = std::thread::hardware_concurrency();
    if (worker_count == 0) worker_count = 1;
    worker_count = std::min(worker_count, reads.size());

    std::atomic<std::size_t> next_read{0};
    std::atomic<bool> cancelled{false};
    std::exception_ptr failure;
    std::mutex failure_mutex;
    const auto dp_start = std::chrono::steady_clock::now();

    const auto run_worker = [&]() {
        double worker_dp_seconds = 0.0;
        try {
            while (!cancelled.load(std::memory_order_relaxed)) {
                const std::size_t read_index =
                    next_read.fetch_add(1, std::memory_order_relaxed);
                if (read_index >= reads.size()) break;
                alignments[read_index] = smith_waterman_trace(
                    reads[read_index].bases, reference, scoring,
                    worker_dp_seconds);
            }
        } catch (...) {
            cancelled.store(true, std::memory_order_relaxed);
            std::lock_guard<std::mutex> lock(failure_mutex);
            if (!failure) failure = std::current_exception();
        }
    };

    std::vector<std::thread> workers;
    workers.reserve(worker_count - 1);
    try {
        for (std::size_t worker = 1; worker < worker_count; ++worker) {
            workers.emplace_back(run_worker);
        }
    } catch (...) {
        cancelled.store(true, std::memory_order_relaxed);
        for (auto& worker : workers) worker.join();
        throw;
    }

    run_worker();
    for (auto& worker : workers) worker.join();
    if (failure) std::rethrow_exception(failure);

    // In batch mode DP time is elapsed wall time for the parallel batch, not
    // the sum of overlapping per-read durations from all worker threads.
    dp_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - dp_start).count();
}

std::string csv_escape(const std::string& value) {
    if (value.find_first_of(",\"\n\r") == std::string::npos) {
        return value;
    }
    std::string escaped = "\"";
    for (const char ch : value) {
        if (ch == '\"') {
            escaped += "\"\"";
        } else {
            escaped += ch;
        }
    }
    escaped += '\"';
    return escaped;
}

void print_usage(std::ostream& out) {
    out << "Upotreba: sw_mapper --reference ref.fa --reads reads.fa [opcije]\n"
           "Opcije:\n"
           "  --mode auto|full|rolling|trace|wavefront|simd|simd-omp|simd-wavefront|batch   način poravnanja\n"
           "  --threads N                   broj radnika (0 = automatski)\n"
           "  --tile-rows N                 redovi po pločici (0 = automatski)\n"
           "  --tile-columns N              kolone po pločici, višekratnik 4 (0 = automatski)\n"
           "  --match N                    bodovi za podudaranje (default 2)\n"
           "  --mismatch N                 kazna za nepodudaranje (default -1)\n"
           "  --gap N                      linearna kazna za gap (default -2)\n"
           "  --help                       prikaz ove poruke\n";
}

int parse_int(const std::string& value, const std::string& option) {
    std::size_t parsed = 0;
    int result = 0;
    try {
        result = std::stoi(value, &parsed);
    } catch (const std::exception&) {
        throw std::runtime_error("Neispravan broj za " + option + ": " + value);
    }
    if (parsed != value.size()) {
        throw std::runtime_error("Neispravan broj za " + option + ": " + value);
    }
    return result;
}

std::size_t parse_size(const std::string& value, const std::string& option) {
    std::size_t parsed = 0;
    unsigned long long result = 0;
    try {
        if (value.empty() || value.front() == '-') {
            throw std::invalid_argument("negative or empty size");
        }
        result = std::stoull(value, &parsed);
    } catch (const std::exception&) {
        throw std::runtime_error("Neispravan broj za " + option + ": " + value);
    }
    if (parsed != value.size() || result > std::numeric_limits<std::size_t>::max()) {
        throw std::runtime_error("Neispravan broj za " + option + ": " + value);
    }
    return static_cast<std::size_t>(result);
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--help") {
            print_usage(std::cout);
            std::exit(0);
        }
        if (i + 1 >= argc) {
            throw std::runtime_error("Nedostaje vrijednost za opciju " + arg);
        }
        const std::string value = argv[++i];
        if (arg == "--reference") options.reference_path = value;
        else if (arg == "--reads") options.reads_path = value;
        else if (arg == "--mode") options.mode = value;
        else if (arg == "--threads") options.threads = parse_size(value, arg);
        else if (arg == "--tile-rows") options.tile_rows = parse_size(value, arg);
        else if (arg == "--tile-columns") options.tile_columns = parse_size(value, arg);
        else if (arg == "--match") options.scoring.match = parse_int(value, arg);
        else if (arg == "--mismatch") options.scoring.mismatch = parse_int(value, arg);
        else if (arg == "--gap") options.scoring.gap = parse_int(value, arg);
        else throw std::runtime_error("Nepoznata opcija: " + arg);
    }

    if (options.reference_path.empty() || options.reads_path.empty()) {
        throw std::runtime_error("Opcije --reference i --reads su obavezne");
    }
    if (options.mode != "auto" && options.mode != "full" &&
        options.mode != "rolling" &&
        options.mode != "trace" && options.mode != "wavefront" &&
        options.mode != "simd" && options.mode != "simd-omp" &&
        options.mode != "simd-wavefront" &&
        options.mode != "batch") {
        throw std::runtime_error(
            "--mode mora biti auto, full, rolling, trace, wavefront, simd, simd-omp, simd-wavefront ili batch");
    }
    if (options.mode == "wavefront" &&
        (options.tile_columns != 0 && options.tile_columns % 4 != 0)) {
        throw std::runtime_error(
            "Wavefront tile columns moraju biti pozitivan višekratnik broja 4");
    }
    if (options.scoring.match <= 0 || options.scoring.mismatch > 0 ||
        options.scoring.gap >= 0) {
        throw std::runtime_error("Očekuje se match > 0, mismatch <= 0 i gap < 0");
    }
    return options;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const Options options = parse_options(argc, argv);
        const auto reference_records = read_fasta(options.reference_path);
        if (reference_records.size() != 1) {
            throw std::runtime_error("Referentni FASTA mora sadržavati tačno jednu sekvencu");
        }
        const auto reads = read_fasta(options.reads_path);
        const std::string& reference = reference_records.front().bases;
        std::string mode = options.mode;
        if (mode == "auto") {
#if defined(__aarch64__) || defined(__arm64__)
            const std::size_t workers = options.threads == 0
                ? static_cast<std::size_t>(omp_get_max_threads())
                : options.threads;
            const std::size_t lanes =
                smith_waterman_simd8_supported(reads, reference, options.scoring) ? 8 : 4;
            const std::size_t groups = reads.size() / lanes + (reads.size() % lanes != 0);
            const std::size_t shortest_read = std::min_element(
                reads.begin(), reads.end(), [](const Sequence& lhs, const Sequence& rhs) {
                    return lhs.bases.size() < rhs.bases.size();
                })->bases.size();
            // Tile parallelism helps when the read groups are too few to occupy
            // the OpenMP team. Longer reads can amortize more tile tasks.
            const bool long_reads = shortest_read >= 512;
            const std::size_t group_limit = std::max<std::size_t>(
                1, workers / (long_reads ? 2 : 4));
            const bool use_simd_wavefront = reference.size() >= 20'000 &&
                shortest_read >= 32 && ((workers > 1 && groups <= group_limit) ||
                                       (long_reads && reads.size() == 1));
            mode = use_simd_wavefront ? "simd-wavefront" : "simd-omp";
#else
            const std::size_t worker_count = options.threads == 0
                ? std::max<std::size_t>(1, std::thread::hardware_concurrency())
                : options.threads;
            const std::size_t small_batch_limit =
                std::max<std::size_t>(1, worker_count / 4);
            mode = reads.size() <= small_batch_limit ? "wavefront" : "batch";
#endif
        }
        std::vector<Alignment> alignments(reads.size());
        double dp_seconds = 0.0;

        const auto start = std::chrono::steady_clock::now();
        if (mode == "simd-wavefront") {
#if defined(__aarch64__) || defined(__arm64__)
            smith_waterman_simd_wavefront_batch(
                reads, reference, options.scoring, options.threads,
                options.tile_rows, options.tile_columns,
                alignments, dp_seconds);
#else
            for (std::size_t i = 0; i < reads.size(); ++i) {
                alignments[i] = smith_waterman_wavefront(
                    reads[i].bases, reference, options.scoring, options.threads,
                    options.tile_rows, options.tile_columns, dp_seconds);
            }
#endif
        } else if (mode == "simd" || mode == "simd-omp") {
            smith_waterman_simd_batch(
                reads, reference, options.scoring, alignments, dp_seconds,
                options.threads, mode == "simd-omp");
        } else if (mode == "batch") {
            smith_waterman_parallel_batch(
                reads, reference, options.scoring, options.threads,
                alignments, dp_seconds);
        } else {
            for (std::size_t i = 0; i < reads.size(); ++i) {
                if (mode == "full") {
                    alignments[i] = smith_waterman_full(
                        reads[i].bases, reference, options.scoring, dp_seconds);
                } else if (mode == "trace") {
                    alignments[i] = smith_waterman_trace(
                        reads[i].bases, reference, options.scoring, dp_seconds);
                } else if (mode == "wavefront") {
                    alignments[i] = smith_waterman_wavefront(
                        reads[i].bases, reference, options.scoring, options.threads,
                        options.tile_rows, options.tile_columns, dp_seconds);
                } else {
                    alignments[i] = smith_waterman_rolling(
                        reads[i].bases, reference, options.scoring, dp_seconds);
                }
            }
        }
        const auto end = std::chrono::steady_clock::now();
        const double seconds = std::chrono::duration<double>(end - start).count();

        std::cout << "read_id,score,reference_start,reference_end,read_start,read_end\n";
        for (std::size_t i = 0; i < reads.size(); ++i) {
            const auto& a = alignments[i];
            std::cout << csv_escape(reads[i].name) << ',' << a.score << ','
                      << a.reference_start << ',' << a.reference_end << ','
                      << a.read_start << ',' << a.read_end << '\n';
        }

        long double cells = 0;
        for (const auto& read : reads) {
            cells += static_cast<long double>(reference.size()) * read.bases.size();
        }
        const double gcups = seconds > 0.0
            ? static_cast<double>(cells / seconds / 1'000'000'000.0L) : 0.0;
        std::cerr << std::fixed << std::setprecision(6)
                  << "mode=" << mode
                  << (options.mode == "auto" ? " requested_mode=auto" : "")
                  << " reads=" << reads.size()
                  << " reference_length=" << reference.size()
                  << " seconds=" << seconds
                  << " dp_seconds=" << dp_seconds
                  << " GCUPS=" << gcups;
        std::cerr << '\n';
    } catch (const std::exception& error) {
        std::cerr << "Greška: " << error.what() << '\n';
        print_usage(std::cerr);
        return 1;
    }
    return 0;
}
