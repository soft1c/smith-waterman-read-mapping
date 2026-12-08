#include "alignment.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <exception>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>
#include <omp.h>

#if defined(__aarch64__) || defined(__arm64__)
#include <arm_neon.h>
#endif

namespace sw {

#if defined(__aarch64__) || defined(__arm64__)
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

static void smith_waterman_simd8_batch(const std::vector<Sequence>& reads,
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

}  // namespace sw
