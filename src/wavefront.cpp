#include "alignment.h"
#include "wavefront_tile.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

namespace sw {

namespace {

struct WavefrontTask {
    std::size_t tile_row;
    std::size_t tile_column;
};

}  // namespace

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

}  // namespace sw
