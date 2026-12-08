#include "alignment.h"
#include "wavefront_tile.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>
#include <omp.h>

#if defined(__aarch64__) || defined(__arm64__)
#include <arm_neon.h>
#endif

namespace sw {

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

static Alignment smith_waterman_simd_wavefront(const std::string& read,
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

#endif

}  // namespace sw
