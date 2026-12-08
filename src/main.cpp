#include "alignment.h"
#include "io.h"

#include <algorithm>
#include <chrono>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include <omp.h>

namespace {

std::string choose_auto_mode(const std::vector<sw::Sequence>& reads,
                             const std::string& reference,
                             const sw::Options& options) {
#if defined(__aarch64__) || defined(__arm64__)
    const std::size_t workers = options.threads == 0
        ? static_cast<std::size_t>(omp_get_max_threads())
        : options.threads;
    const std::size_t lanes =
        sw::smith_waterman_simd8_supported(reads, reference, options.scoring) ? 8 : 4;
    const std::size_t groups = reads.size() / lanes + (reads.size() % lanes != 0);
    const std::size_t shortest_read = std::min_element(
        reads.begin(), reads.end(), [](const sw::Sequence& lhs, const sw::Sequence& rhs) {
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
    return use_simd_wavefront ? "simd-wavefront" : "simd-omp";
#else
    (void)reference;
    const std::size_t worker_count = options.threads == 0
        ? std::max<std::size_t>(1, std::thread::hardware_concurrency())
        : options.threads;
    const std::size_t small_batch_limit =
        std::max<std::size_t>(1, worker_count / 4);
    return reads.size() <= small_batch_limit ? "wavefront" : "batch";
#endif
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const sw::Options options = sw::parse_options(argc, argv);
        const auto reference_records = sw::read_fasta(options.reference_path);
        if (reference_records.size() != 1) {
            throw std::runtime_error("Referentni FASTA mora sadržavati tačno jednu sekvencu");
        }
        const auto reads = sw::read_fasta(options.reads_path);
        const std::string& reference = reference_records.front().bases;
        const std::string mode = options.mode == "auto"
            ? choose_auto_mode(reads, reference, options)
            : options.mode;
        std::vector<sw::Alignment> alignments(reads.size());
        double dp_seconds = 0.0;

        const auto start = std::chrono::steady_clock::now();
        if (mode == "simd-wavefront") {
#if defined(__aarch64__) || defined(__arm64__)
            sw::smith_waterman_simd_wavefront_batch(
                reads, reference, options.scoring, options.threads,
                options.tile_rows, options.tile_columns,
                alignments, dp_seconds);
#else
            for (std::size_t i = 0; i < reads.size(); ++i) {
                alignments[i] = sw::smith_waterman_wavefront(
                    reads[i].bases, reference, options.scoring, options.threads,
                    options.tile_rows, options.tile_columns, dp_seconds);
            }
#endif
        } else if (mode == "simd" || mode == "simd-omp") {
            sw::smith_waterman_simd_batch(
                reads, reference, options.scoring, alignments, dp_seconds,
                options.threads, mode == "simd-omp");
        } else if (mode == "batch") {
            sw::smith_waterman_parallel_batch(
                reads, reference, options.scoring, options.threads,
                alignments, dp_seconds);
        } else {
            for (std::size_t i = 0; i < reads.size(); ++i) {
                if (mode == "full") {
                    alignments[i] = sw::smith_waterman_full(
                        reads[i].bases, reference, options.scoring, dp_seconds);
                } else if (mode == "trace") {
                    alignments[i] = sw::smith_waterman_trace(
                        reads[i].bases, reference, options.scoring, dp_seconds);
                } else if (mode == "wavefront") {
                    alignments[i] = sw::smith_waterman_wavefront(
                        reads[i].bases, reference, options.scoring, options.threads,
                        options.tile_rows, options.tile_columns, dp_seconds);
                } else {
                    alignments[i] = sw::smith_waterman_rolling(
                        reads[i].bases, reference, options.scoring, dp_seconds);
                }
            }
        }
        const auto end = std::chrono::steady_clock::now();
        const double seconds = std::chrono::duration<double>(end - start).count();

        std::cout << "read_id,score,reference_start,reference_end,read_start,read_end\n";
        for (std::size_t i = 0; i < reads.size(); ++i) {
            const auto& a = alignments[i];
            std::cout << sw::csv_escape(reads[i].name) << ',' << a.score << ','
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
        sw::print_usage(std::cerr);
        return 1;
    }
    return 0;
}
