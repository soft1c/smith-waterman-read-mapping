#include "alignment.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace sw {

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

}  // namespace sw
