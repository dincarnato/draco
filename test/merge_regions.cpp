// Fuzz test of merge_windows_and_add_window_results: random sequences of
// per-window cluster counts must give regions that (a) lie within the span of
// the windows, (b) never share the same end with the same number of
// clusters, (c) are never nested with the same number of clusters.
// Plus one fixed case on a transcript longer than 65,535 nt: the coordinates
// of the regions must be those of the windows (they were 16-bit and wrapped).
#include "draco.hpp"
#include "results/transcript.hpp"
#include "ringmap_matrix.hpp"
#include "test/args.hpp"
#include "weighted_clusters.hpp"

#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string_view>
#include <vector>

static int run_case(std::vector<unsigned> const &counts, unsigned window_size,
                    unsigned step, float min_windows_overlap, bool verbose,
                    unsigned first_base = 0) {
  test::Args args;
  args.min_windows_overlap() = min_windows_overlap;
  auto const n = static_cast<unsigned>(counts.size());
  auto const sequence_size = first_base + (n - 1) * step + window_size;
  std::vector<Window> windows;
  std::vector<std::vector<unsigned>> reads_indices;
  for (unsigned i = 0; i < n; ++i) {
    windows.push_back(
        Window{.start_base = first_base + i * step,
               .weights = WeightedClusters(window_size, counts[i]),
               .coverages = std::vector<unsigned>(window_size)});
    reads_indices.push_back({i});
  }
  std::string sequence(sequence_size, 'A');
  RingmapMatrix ringmap_matrix(n, sequence_size);
  RingmapData ringmap_data(sequence, std::move(ringmap_matrix), 0,
                           sequence_size, args);
  results::Transcript transcript_results(1);
  merge_windows_and_add_window_results(windows, reads_indices, ringmap_data,
                                       transcript_results, window_size, 0,
                                       args);
  int problems = 0;
  if (not transcript_results.windows[0].has_value()) {
    return 0;
  }
  auto const &regions = *transcript_results.windows[0];
  for (auto const &region : regions) {
    // every region lies within the span of the windows
    if (region.begin_index < first_base or region.end_index > sequence_size or
        region.begin_index >= region.end_index) {
      ++problems;
      if (verbose) {
        std::printf("  region %u-%u outside the windows (%u-%u)\n",
                    region.begin_index, region.end_index, first_base,
                    sequence_size);
      }
    }
  }
  for (std::size_t a = 0; a < regions.size(); ++a) {
    for (std::size_t b = a + 1; b < regions.size(); ++b) {
      auto const &ra = regions[a];
      auto const &rb = regions[b];
      if (ra.weighted_clusters.getClustersSize() !=
          rb.weighted_clusters.getClustersSize()) {
        continue;
      }
      bool const same_end = ra.end_index == rb.end_index;
      bool const nested =
          (ra.begin_index <= rb.begin_index and rb.end_index <= ra.end_index) or
          (rb.begin_index <= ra.begin_index and ra.end_index <= rb.end_index);
      if (same_end or nested) {
        ++problems;
        if (verbose) {
          std::printf("  regions %zu (%u-%u) and %zu (%u-%u) with %zu "
                      "clusters: %s\n",
                      a, ra.begin_index, ra.end_index, b, rb.begin_index,
                      rb.end_index, ra.weighted_clusters.getClustersSize(),
                      same_end ? "same end" : "nested");
        }
      }
    }
  }
  if (verbose and std::getenv("MERGE_FUZZ_PRINT")) {
    std::printf("  regions:");
    for (std::size_t i = 0; i < regions.size(); ++i) {
      auto const &r = regions[i];
      auto const &range = transcript_results.window_ranges[i];
      std::printf(" (%u-%u:%zu windows %zu..%zu)", r.begin_index, r.end_index,
                  r.weighted_clusters.getClustersSize(),
                  range.window_index_begin, range.window_index_end);
    }
    std::printf("\n");
  }
  if (verbose and problems > 0) {
    std::printf("  counts:");
    for (auto c : counts)
      std::printf(" %u", c);
    std::printf("\n  regions:");
    for (auto const &r : regions) {
      std::printf(" (%u-%u:%zu)", r.begin_index, r.end_index,
                  r.weighted_clusters.getClustersSize());
    }
    std::printf("\n");
  }
  return problems;
}

int main(int argc, char **argv) {
  if (argc > 4 and std::string_view(argv[1]) == "case") {
    // case <window size> <step> <min overlap> <counts...>
    unsigned const window_size = static_cast<unsigned>(std::atoi(argv[2]));
    unsigned const step = static_cast<unsigned>(std::atoi(argv[3]));
    float const overlap = static_cast<float>(std::atof(argv[4]));
    std::vector<unsigned> counts;
    for (int i = 5; i < argc; ++i) {
      counts.push_back(static_cast<unsigned>(std::atoi(argv[i])));
    }
    int const problems = run_case(counts, window_size, step, overlap, true);
    std::printf("problems: %d\n", problems);
    return problems == 0 ? 0 : 1;
  }
  {
    // windows straddling and beyond base 65,535 of a long transcript
    std::vector<unsigned> counts;
    for (unsigned i = 0; i < 40; ++i) {
      counts.push_back(i >= 14 and i < 28 ? 2u : 1u);
    }
    int const problems = run_case(counts, 100, 50, 0.5f, true, 65000);
    if (problems > 0) {
      std::printf("long transcript: %d problems\n", problems);
      return 1;
    }
  }
  unsigned const seed =
      argc > 1 ? static_cast<unsigned>(std::atoi(argv[1])) : 1u;
  std::mt19937 rng(seed);
  int failures = 0;
  int shown = 0;
  for (int trial = 0; trial < 20000; ++trial) {
    unsigned const n = std::uniform_int_distribution<unsigned>(3, 40)(rng);
    unsigned const max_k = std::uniform_int_distribution<unsigned>(1, 4)(rng);
    std::vector<unsigned> counts(n);
    // runs of equal counts, like real data
    unsigned k = std::uniform_int_distribution<unsigned>(1, max_k)(rng);
    for (unsigned i = 0; i < n; ++i) {
      if (std::bernoulli_distribution(0.3)(rng)) {
        k = std::uniform_int_distribution<unsigned>(0, max_k)(rng);
      }
      counts[i] = k;
    }
    unsigned const window_size =
        std::uniform_int_distribution<unsigned>(10, 30)(rng);
    unsigned const step = std::uniform_int_distribution<unsigned>(1, 4)(rng);
    float const overlap = std::uniform_real_distribution<float>(0.f, 1.f)(rng);
    if (std::getenv("MERGE_FUZZ_TRACE")) {
      std::fprintf(
          stderr,
          "trial %d: window size %u, step %u, min overlap %.3f, counts:", trial,
          window_size, step, overlap);
      for (auto c : counts)
        std::fprintf(stderr, " %u", c);
      std::fprintf(stderr, "\n");
    }
    int const problems =
        run_case(counts, window_size, step, overlap, shown < 5);
    if (problems > 0) {
      ++failures;
      if (shown < 5) {
        std::printf("trial %d: window size %u, step %u, min overlap %.2f\n",
                    trial, window_size, step, overlap);
        ++shown;
      }
    }
  }
  std::printf("failures: %d / 20000\n", failures);
  return failures == 0 ? 0 : 1;
}
