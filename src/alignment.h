#pragma once

#include "types.h"

#include <string>
#include <vector>

namespace sw {

Alignment smith_waterman_full(const std::string& read, const std::string& reference,
                              const Scoring& scoring, double& dp_seconds);
Alignment smith_waterman_rolling(const std::string& read, const std::string& reference,
                                 const Scoring& scoring, double& dp_seconds);
Alignment smith_waterman_trace(const std::string& read, const std::string& reference,
                               const Scoring& scoring, double& dp_seconds);
Alignment smith_waterman_wavefront(const std::string& read, const std::string& reference,
                                   const Scoring& scoring, std::size_t requested_threads,
                                   std::size_t tile_rows, std::size_t tile_columns,
                                   double& dp_seconds);
void smith_waterman_parallel_batch(const std::vector<Sequence>& reads,
                                   const std::string& reference, const Scoring& scoring,
                                   std::size_t requested_threads,
                                   std::vector<Alignment>& alignments, double& dp_seconds);
void smith_waterman_simd_batch(const std::vector<Sequence>& reads,
                               const std::string& reference, const Scoring& scoring,
                               std::vector<Alignment>& alignments, double& dp_seconds,
                               std::size_t requested_threads, bool parallel);

#if defined(__aarch64__) || defined(__arm64__)
bool smith_waterman_simd_wavefront_score_safe(const std::string& read,
                                             const std::string& reference,
                                             const Scoring& scoring);
bool smith_waterman_simd8_supported(const std::vector<Sequence>& reads,
                                    const std::string& reference, const Scoring& scoring);
void smith_waterman_simd_wavefront_batch(
    const std::vector<Sequence>& reads, const std::string& reference,
    const Scoring& scoring, std::size_t requested_threads,
    std::size_t tile_rows, std::size_t tile_columns,
    std::vector<Alignment>& alignments, double& dp_seconds);
#endif

}  // namespace sw
