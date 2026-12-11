#include "draco.hpp"
#include "args.hpp"
#include "logger.hpp"
#include "mutation_map.hpp"
#include "mutation_map_transcript.hpp"
#include "mutation_map_transcript_read.hpp"
#include "results/analysis.hpp"
#include "results/jsonify.hpp"
#include "results/transcript.hpp"
#include "results/window.hpp"
#include "ringmap_matrix.hpp"
#include "test/args.hpp"
#include "weighted_clusters.hpp"
#include "window_clusters_with_confidence.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <memory>
#include <optional>
#include <ranges>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h>
#include <utility>
#include <vector>

void test_merge_windows_and_add_window_results_not_merging() {
  Args args;
  constexpr std::size_t SEQUENCE_SIZE = 40uz;
  constexpr std::size_t WINDOW_SIZE = 20uz;
  std::vector<Window> windows{
      Window{.start_base = 0,
             .weights = WeightedClusters(WINDOW_SIZE, 1),
             .coverages = std::vector<unsigned>(WINDOW_SIZE)},
      Window{.start_base = 2,
             .weights = WeightedClusters(WINDOW_SIZE, 2),
             .coverages = std::vector<unsigned>(WINDOW_SIZE)},
      Window{.start_base = 4,
             .weights = WeightedClusters(WINDOW_SIZE, 1),
             .coverages = std::vector<unsigned>(WINDOW_SIZE)},
      Window{.start_base = 6,
             .weights = WeightedClusters(WINDOW_SIZE, 2),
             .coverages = std::vector<unsigned>(WINDOW_SIZE)},
  };
  constexpr unsigned WINDOWS = 4u;
  constexpr unsigned READS_PER_WINDOW = 10u;
  auto windows_reads_indices =
      std::views::iota(0u, WINDOWS) |
      std::views::transform([&](auto window_index) {
        return std::views::iota(0u, READS_PER_WINDOW) |
               std::views::transform([&](auto window_read_index) {
                 return window_index * READS_PER_WINDOW + window_read_index;
               }) |
               std::ranges::to<std::vector>();
      }) |
      std::ranges::to<std::vector>();
  auto sequence = std::views::repeat('A') | std::views::take(SEQUENCE_SIZE) |
                  std::ranges::to<std::string>();
  RingmapMatrix ringmap_matrix(WINDOWS * READS_PER_WINDOW, SEQUENCE_SIZE);
  RingmapData ringmap_data(sequence, std::move(ringmap_matrix), 0,
                           SEQUENCE_SIZE, args);

  results::Transcript transcript_results(1);
  merge_windows_and_add_window_results(windows, windows_reads_indices,
                                       ringmap_data, transcript_results,
                                       WINDOW_SIZE, 0, args);

  assert(transcript_results.windows[0].has_value());
  assert(std::size(*transcript_results.windows[0]) == WINDOWS);
  assert(std::ranges::equal(
      *transcript_results.windows[0] |
          std::views::transform([](auto const &window) {
            return window.weighted_clusters.getClustersSize();
          }),
      std::array{1, 2, 1, 2}));
}

void test_make_windows_and_reads_indices_range_same_clusters() {
  constexpr std::size_t n_clusters = 2;
  constexpr std::size_t window_size = 17;
  constexpr std::size_t window_stride = 3;

  auto windows =
      std::views::iota(static_cast<std::uint16_t>(0),
                       static_cast<std::uint16_t>(30)) |
      std::views::filter(
          [&](auto index) { return index % window_stride == 0; }) |
      std::views::transform([](auto start_base) {
        return Window{.start_base = start_base,
                      .weights = WeightedClusters(window_size, n_clusters),
                      .coverages = {}};
      }) |
      std::ranges::to<std::vector>();
  auto windows_reads_indices =
      std::views::iota(0u, 30u) | std::views::filter([&](auto index) {
        return index % window_stride == 0;
      }) |
      std::views::transform([](auto start_base) {
        return std::views::iota(start_base, start_base + window_size) |
               std::ranges::to<std::vector>();
      }) |
      std::ranges::to<std::vector>();

  auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
      std::ranges::cbegin(windows), std::ranges::cbegin(windows),
      std::ranges::cend(windows), std::ranges::cbegin(windows_reads_indices),
      std::ranges::cend(windows_reads_indices), 0);

  assert(std::ranges::begin(windows_and_reads_indices_range) !=
         std::ranges::end(windows_and_reads_indices_range));
  assert(std::addressof(std::get<1>(
             *std::ranges::begin(windows_and_reads_indices_range))) ==
         std::addressof(*std::begin(windows)));
  assert(std::ranges::distance(windows_and_reads_indices_range) ==
         std::ranges::distance(windows));
}

void test_make_windows_and_reads_indices_range_separated_clusters() {
  constexpr std::size_t n_clusters = 2;
  constexpr std::size_t window_size = 17;
  constexpr std::size_t window_stride = 3;

  auto windows =
      std::views::iota(static_cast<std::uint16_t>(0),
                       static_cast<std::uint16_t>(90)) |
      std::views::filter(
          [&](auto index) { return index % window_stride == 0; }) |
      std::views::transform([](auto start_base) {
        std::size_t actual_clusters;
        if (start_base < 30 || start_base >= 60) {
          actual_clusters = n_clusters;
        } else {
          actual_clusters = n_clusters + 1;
        }

        return Window{.start_base = start_base,
                      .weights = WeightedClusters(window_size, actual_clusters),
                      .coverages = {}};
      }) |
      std::ranges::to<std::vector>();
  auto windows_reads_indices =
      std::views::iota(0u, 90u) | std::views::filter([&](auto index) {
        return index % window_stride == 0;
      }) |
      std::views::transform([](auto start_base) {
        return std::views::iota(start_base, start_base + window_size) |
               std::ranges::to<std::vector>();
      }) |
      std::ranges::to<std::vector>();

  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), std::ranges::cbegin(windows),
        std::ranges::cend(windows), std::ranges::cbegin(windows_reads_indices),
        std::ranges::cend(windows_reads_indices), 0);

    assert(std::ranges::begin(windows_and_reads_indices_range) !=
           std::ranges::end(windows_and_reads_indices_range));
    assert(std::addressof(std::get<1>(
               *std::ranges::begin(windows_and_reads_indices_range))) ==
           std::addressof(*std::begin(windows)));
    assert(std::ranges::distance(windows_and_reads_indices_range) == 11);
  }

  {
    auto windows_iter = std::ranges::next(std::ranges::cbegin(windows), 10);
    auto windows_reads_indices_iter =
        std::ranges::next(std::ranges::cbegin(windows_reads_indices), 10);
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        0);

    assert(std::ranges::begin(windows_and_reads_indices_range) !=
           std::ranges::end(windows_and_reads_indices_range));
    assert(std::addressof(std::get<1>(
               *std::ranges::begin(windows_and_reads_indices_range))) ==
           std::addressof(*windows_iter));
    assert(std::ranges::distance(windows_and_reads_indices_range) == 11);
  }

  {
    auto windows_iter = std::ranges::next(std::ranges::cbegin(windows), 20);
    auto windows_reads_indices_iter =
        std::ranges::next(std::ranges::cbegin(windows_reads_indices), 20);
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        0);

    assert(std::ranges::begin(windows_and_reads_indices_range) !=
           std::ranges::end(windows_and_reads_indices_range));
    assert(std::addressof(std::get<1>(
               *std::ranges::begin(windows_and_reads_indices_range))) ==
           std::addressof(*windows_iter));
    assert(std::ranges::distance(windows_and_reads_indices_range) == 10);
  }
}

void test_make_windows_and_reads_indices_range_overlapping_clusters() {
  constexpr std::size_t n_clusters = 2;
  constexpr std::size_t window_size = 17;
  constexpr std::size_t window_stride = 3;

  auto windows =
      std::views::iota(static_cast<std::uint16_t>(0),
                       static_cast<std::uint16_t>(90)) |
      std::views::filter(
          [&](auto index) { return index % window_stride == 0; }) |
      std::views::transform([](auto start_base) {
        std::size_t actual_clusters;
        if (start_base < 30 || (start_base > 39 && start_base <= 51)) {
          actual_clusters = n_clusters;
        } else {
          actual_clusters = n_clusters + 1;
        }

        return Window{.start_base = start_base,
                      .weights = WeightedClusters(window_size, actual_clusters),
                      .coverages = {}};
      }) |
      std::ranges::to<std::vector>();
  auto windows_reads_indices =
      std::views::iota(0u, 90u) | std::views::filter([&](auto index) {
        return index % window_stride == 0;
      }) |
      std::views::transform([](auto start_base) {
        return std::views::iota(start_base, start_base + window_size) |
               std::ranges::to<std::vector>();
      }) |
      std::ranges::to<std::vector>();

  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), std::ranges::cbegin(windows),
        std::ranges::cend(windows), std::ranges::cbegin(windows_reads_indices),
        std::ranges::cend(windows_reads_indices), 2);

    assert(std::ranges::begin(windows_and_reads_indices_range) !=
           std::ranges::end(windows_and_reads_indices_range));
    assert(std::addressof(std::get<1>(
               *std::ranges::begin(windows_and_reads_indices_range))) ==
           std::addressof(*std::begin(windows)));
    assert(std::ranges::distance(windows_and_reads_indices_range) == 19);
  }
}

void test_update_iters_and_region_same_clusters() {
  constexpr std::size_t n_clusters = 2;
  constexpr std::size_t window_size = 17;
  constexpr std::size_t window_stride = 3;

  auto windows =
      std::views::iota(static_cast<std::uint16_t>(0),
                       static_cast<std::uint16_t>(30)) |
      std::views::filter(
          [&](auto index) { return index % window_stride == 0; }) |
      std::views::transform([](auto start_base) {
        return Window{.start_base = start_base,
                      .weights = WeightedClusters(window_size, n_clusters),
                      .coverages = {}};
      }) |
      std::ranges::to<std::vector>();
  auto windows_reads_indices =
      std::views::iota(0u, 30u) | std::views::filter([&](auto index) {
        return index % window_stride == 0;
      }) |
      std::views::transform([](auto start_base) {
        return std::views::iota(start_base, start_base + window_size) |
               std::ranges::to<std::vector>();
      }) |
      std::ranges::to<std::vector>();

  std::vector<std::optional<std::uint32_t>> previous_region_ends(n_clusters);
  auto windows_iter = std::ranges::cbegin(windows);
  auto windows_reads_indices_iter = std::ranges::cbegin(windows_reads_indices);

  auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
      std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
      windows_reads_indices_iter, std::ranges::cend(windows_reads_indices), 0);

  update_iters_and_region(windows_iter, windows_reads_indices_iter,
                          windows_and_reads_indices_range, previous_region_ends,
                          0);

  assert(windows_iter == std::ranges::cend(windows));
  assert(windows_reads_indices_iter ==
         std::ranges::cend(windows_reads_indices));
  assert(std::size(previous_region_ends) == n_clusters);
  assert(
      std::ranges::all_of(previous_region_ends, [](auto &&previous_region_end) {
        return not previous_region_end.has_value();
      }));
}

void test_update_iters_and_region_separated_clusters() {
  constexpr std::size_t n_clusters = 2;
  constexpr std::size_t window_size = 17;
  constexpr std::size_t window_stride = 3;

  auto windows =
      std::views::iota(static_cast<std::uint16_t>(0),
                       static_cast<std::uint16_t>(90)) |
      std::views::filter(
          [&](auto index) { return index % window_stride == 0; }) |
      std::views::transform([](auto start_base) {
        std::size_t actual_clusters;
        if (start_base < 30 || start_base >= 60) {
          actual_clusters = n_clusters;
        } else {
          actual_clusters = n_clusters + 1;
        }

        return Window{.start_base = start_base,
                      .weights = WeightedClusters(window_size, actual_clusters),
                      .coverages = {}};
      }) |
      std::ranges::to<std::vector>();
  auto windows_reads_indices =
      std::views::iota(0u, 90u) | std::views::filter([&](auto index) {
        return index % window_stride == 0;
      }) |
      std::views::transform([](auto start_base) {
        return std::views::iota(start_base, start_base + window_size) |
               std::ranges::to<std::vector>();
      }) |
      std::ranges::to<std::vector>();

  std::vector<std::optional<std::uint32_t>> previous_region_ends(n_clusters +
                                                                 1);
  auto windows_iter = std::ranges::cbegin(windows);
  auto windows_reads_indices_iter = std::ranges::cbegin(windows_reads_indices);

  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        0);

    update_iters_and_region(windows_iter, windows_reads_indices_iter,
                            windows_and_reads_indices_range,
                            previous_region_ends, 0);
  }

  assert(windows_iter == std::ranges::next(std::ranges::cbegin(windows), 10));
  assert(windows_iter->weights.getClustersSize() == n_clusters + 1);
  assert(windows_reads_indices_iter ==
         std::ranges::next(std::ranges::cbegin(windows_reads_indices), 10));
  assert(not previous_region_ends[0].has_value());
  assert(previous_region_ends[1].has_value());
  assert(*previous_region_ends[1] == 27);
  assert(not previous_region_ends[2].has_value());

  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        0);

    update_iters_and_region(windows_iter, windows_reads_indices_iter,
                            windows_and_reads_indices_range,
                            previous_region_ends, 0);
  }

  assert(windows_iter == std::ranges::next(std::ranges::cbegin(windows), 20));
  assert(windows_iter->weights.getClustersSize() == n_clusters);
  assert(windows_reads_indices_iter ==
         std::ranges::next(std::ranges::cbegin(windows_reads_indices), 20));
  assert(not previous_region_ends[0].has_value());
  assert(previous_region_ends[1].has_value());
  assert(*previous_region_ends[1] == 27);
  assert(previous_region_ends[2].has_value());
  assert(*previous_region_ends[2] == 57);

  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        0);

    update_iters_and_region(windows_iter, windows_reads_indices_iter,
                            windows_and_reads_indices_range,
                            previous_region_ends, 0);
  }

  assert(windows_iter == std::ranges::cend(windows));
  assert(windows_reads_indices_iter ==
         std::ranges::cend(windows_reads_indices));
  assert(not previous_region_ends[0].has_value());
  assert(previous_region_ends[1].has_value());
  assert(*previous_region_ends[1] == 27);
  assert(previous_region_ends[2].has_value());
  assert(*previous_region_ends[2] == 57);
}

void test_update_iters_and_region_overlapping_clusters() {
  constexpr std::size_t n_clusters = 2;
  constexpr std::size_t window_size = 17;
  constexpr std::size_t window_stride = 3;

  auto windows =
      std::views::iota(static_cast<std::uint16_t>(0),
                       static_cast<std::uint16_t>(60)) |
      std::views::filter(
          [&](auto index) { return index % window_stride == 0; }) |
      std::views::transform([](auto start_base) {
        std::size_t actual_clusters;
        if (start_base < 30 || (start_base > 39 && start_base <= 51)) {
          actual_clusters = n_clusters;
        } else {
          actual_clusters = n_clusters + 1;
        }

        return Window{.start_base = start_base,
                      .weights = WeightedClusters(window_size, actual_clusters),
                      .coverages = {}};
      }) |
      std::ranges::to<std::vector>();
  auto windows_reads_indices =
      std::views::iota(0u, 60u) | std::views::filter([&](auto index) {
        return index % window_stride == 0;
      }) |
      std::views::transform([](auto start_base) {
        return std::views::iota(start_base, start_base + window_size) |
               std::ranges::to<std::vector>();
      }) |
      std::ranges::to<std::vector>();
  std::vector<std::optional<std::uint32_t>> previous_region_ends(n_clusters +
                                                                 1);
  auto windows_iter = std::ranges::cbegin(windows);
  auto windows_reads_indices_iter = std::ranges::cbegin(windows_reads_indices);

  constexpr auto min_bases_overlap = 8u;
  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        min_bases_overlap);

    update_iters_and_region(windows_iter, windows_reads_indices_iter,
                            windows_and_reads_indices_range,
                            previous_region_ends, min_bases_overlap);
  }

  assert(windows_iter == std::ranges::next(std::ranges::cbegin(windows), 10));
  assert(windows_reads_indices_iter ==
         std::ranges::next(std::ranges::cbegin(windows_reads_indices), 10));
  assert(not previous_region_ends[0].has_value());
  assert(previous_region_ends[1].has_value());
  assert(*previous_region_ends[1] == 27);
  assert(not previous_region_ends[2].has_value());

  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        min_bases_overlap);

    update_iters_and_region(windows_iter, windows_reads_indices_iter,
                            windows_and_reads_indices_range,
                            previous_region_ends, min_bases_overlap);
  }

  assert(windows_iter == std::ranges::next(std::ranges::cbegin(windows), 14));
  assert(windows_reads_indices_iter ==
         std::ranges::next(std::ranges::cbegin(windows_reads_indices), 14));
  assert(not previous_region_ends[0].has_value());
  assert(previous_region_ends[1].has_value());
  assert(*previous_region_ends[1] == 27);
  assert(previous_region_ends[2].has_value());
  assert(*previous_region_ends[2] == 39);

  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        min_bases_overlap);

    update_iters_and_region(windows_iter, windows_reads_indices_iter,
                            windows_and_reads_indices_range,
                            previous_region_ends, min_bases_overlap);
  }

  assert(windows_iter == std::ranges::next(std::ranges::cbegin(windows), 18));
  assert(windows_reads_indices_iter ==
         std::ranges::next(std::ranges::cbegin(windows_reads_indices), 18));
  assert(not previous_region_ends[0].has_value());
  assert(previous_region_ends[1].has_value());
  assert(*previous_region_ends[1] == 51);
  assert(previous_region_ends[2].has_value());
  assert(*previous_region_ends[2] == 39);

  {
    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        0);

    update_iters_and_region(windows_iter, windows_reads_indices_iter,
                            windows_and_reads_indices_range,
                            previous_region_ends, 0);
  }

  assert(windows_iter == std::ranges::cend(windows));
  assert(windows_reads_indices_iter ==
         std::ranges::cend(windows_reads_indices));
  assert(not previous_region_ends[0].has_value());
  assert(previous_region_ends[1].has_value());
  assert(*previous_region_ends[1] == 51);
  assert(previous_region_ends[2].has_value());
  assert(*previous_region_ends[2] == 39);
}

void test_get_best_pre_collapsing_clusters_one_window() {
  constexpr std::size_t window_size = 10;
  constexpr std::size_t window_offset = 1;

  auto const make_window = [&](std::uint8_t n_clusters,
                               std::uint32_t start_base) {
    return Window{
        .start_base = start_base,
        .weights = WeightedClusters(window_size, n_clusters),
        .coverages = std::vector<unsigned>(),
    };
  };

  std::vector ptba_on_replicate_results{
      PtbaOnReplicate{.pre_collapsing_clusters = std::vector{3u, 5u},
                      .windows =
                          std::vector{
                              make_window(3, 0),
                              make_window(5, 5),
                          },
                      .window_size = window_size,
                      .window_offset = window_offset},
      PtbaOnReplicate{
          .pre_collapsing_clusters = std::vector{1u, 1u},
          .windows =
              std::vector{
                  make_window(1, 0),
                  make_window(1, 5),
              },
          .window_size = window_size,
          .window_offset = window_offset,
      },
      PtbaOnReplicate{
          .pre_collapsing_clusters = std::vector{4u, 2u},
          .windows =
              std::vector{
                  make_window(4, 0),
                  make_window(2, 5),
              },
          .window_size = window_size,
          .window_offset = window_offset,
      },
      PtbaOnReplicate{
          .pre_collapsing_clusters = std::vector{2u, 1u},
          .windows =
              std::vector{
                  make_window(2, 0),
                  make_window(1, 5),
              },
          .window_size = window_size,
          .window_offset = window_offset,
      },
  };

  {
    auto results = get_best_pre_collapsing_clusters(ptba_on_replicate_results,
                                                    "transcript");
    assert(std::size(results) == 2);
    assert(results[0].n_clusters == 2);
    assert(results[0].confidence == 1. / 4.);

    assert(results[0].n_clusters == 1);
    assert(results[0].confidence == 1. / 2.);
  }

  ptba_on_replicate_results.emplace_back(PtbaOnReplicate{
      .pre_collapsing_clusters = std::vector{6u, 6u},
      .windows =
          std::vector{
              make_window(6, 0),
              make_window(6, 5),
          },
      .window_size = window_size,
      .window_offset = window_offset,
  });
  {
    auto results = get_best_pre_collapsing_clusters(ptba_on_replicate_results,
                                                    "transcript");
    assert(std::size(results) == 2);
    assert(results[0].n_clusters == 3);
    assert(results[0].confidence == 1. / 5.);
    assert(results[1].n_clusters == 2);
    assert(results[0].confidence == 1. / 5.);
  }
}

void test_window_info_get_n_windows_and_precise_offset() {
  {
    std::array<unsigned, 1> window_sizes{7u};
    auto n_windows_and_precise_offset = get_n_windows_and_precise_offsets(
        29, window_sizes, window_offset::Single(3));
    assert(std::size(n_windows_and_precise_offset.all_n_windows) == 1);
    assert(n_windows_and_precise_offset.all_n_windows[0] == 8);
    assert(std::size(n_windows_and_precise_offset.window_precise_offsets) == 1);
    assert(std::abs(n_windows_and_precise_offset.window_precise_offsets[0] -
                    3.142857143) < 0.0001);
  }

  {
    std::array<unsigned, 1> window_sizes{7u};
    auto n_windows_and_precise_offset = get_n_windows_and_precise_offsets(
        28, window_sizes, window_offset::Single(3));
    assert(std::size(n_windows_and_precise_offset.all_n_windows) == 1);
    assert(n_windows_and_precise_offset.all_n_windows[0] == 8);
    assert(std::size(n_windows_and_precise_offset.window_precise_offsets) == 1);
    assert(n_windows_and_precise_offset.window_precise_offsets[0] == 3);
  }

  {
    std::array<unsigned, 1> window_sizes{4u};
    auto n_windows_and_precise_offset = get_n_windows_and_precise_offsets(
        5, window_sizes, window_offset::Single(3));
    assert(std::size(n_windows_and_precise_offset.all_n_windows) == 1);
    assert(n_windows_and_precise_offset.all_n_windows[0] == 1);
    assert(std::size(n_windows_and_precise_offset.window_precise_offsets) == 1);
    assert(n_windows_and_precise_offset.window_precise_offsets[0] == 0.);
  }

  {
    std::array<unsigned, 1> window_sizes{5u};
    auto n_windows_and_precise_offset = get_n_windows_and_precise_offsets(
        5, window_sizes, window_offset::Single(3));
    assert(std::size(n_windows_and_precise_offset.all_n_windows) == 1);
    assert(n_windows_and_precise_offset.all_n_windows[0] == 1);
    assert(std::size(n_windows_and_precise_offset.window_precise_offsets) == 1);
    assert(n_windows_and_precise_offset.window_precise_offsets[0] == 0.);
  }

  {
    std::array<unsigned, 1> window_sizes{9u};
    auto n_windows_and_precise_offset = get_n_windows_and_precise_offsets(
        10, window_sizes, window_offset::Single(1));
    assert(std::size(n_windows_and_precise_offset.all_n_windows) == 1);
    assert(n_windows_and_precise_offset.all_n_windows[0] == 2);
    assert(std::size(n_windows_and_precise_offset.window_precise_offsets) == 1);
    assert(n_windows_and_precise_offset.window_precise_offsets[0] == 1.);
  }
}

void test_window_info_get_start_base() {
  {
    auto windows_info_all_sizes =
        WindowsInfoAllWindowSizes::from_sizes_and_offset(
            29, {7u}, window_offset::Single(3));
    auto windows_info = windows_info_all_sizes.window_size_info(0);
    assert(windows_info.get_start_base(0) == 0);
    assert(windows_info.get_start_base(1) == 3);
    assert(windows_info.get_start_base(4) == 13);
    assert(windows_info.get_start_base(7) == 22);
  }

  {
    auto windows_info_all_sizes =
        WindowsInfoAllWindowSizes::from_sizes_and_offset(
            28, {7u}, window_offset::Single(3));
    auto windows_info = windows_info_all_sizes.window_size_info(0);
    assert(windows_info.get_start_base(0) == 0);
    assert(windows_info.get_start_base(1) == 3);
    assert(windows_info.get_start_base(4) == 12);
    assert(windows_info.get_start_base(7) == 21);
  }
}

void test_add_detected_clusters_with_confidence() {
  auto pre_collapsing_clusters =
      std::views::repeat(PreCollapsingClusters{
          .n_clusters = 999, .confidence = 1., .heterogeneity = 1.}) |
      std::views::take(10) | std::ranges::to<std::vector>();
  std::ranges::for_each(
      std::views::repeat(PreCollapsingClusters{
          .n_clusters = 1, .confidence = 1, .heterogeneity = 1.}) |
          std::views::take(5) | std::views::as_rvalue,
      [&](auto &&value) {
        pre_collapsing_clusters.push_back(std::move(value));
      });
  std::ranges::for_each(
      std::views::repeat(PreCollapsingClusters{
          .n_clusters = 1, .confidence = 0.5, .heterogeneity = 1.}) |
          std::views::take(3) | std::views::as_rvalue,
      [&](auto &&value) {
        pre_collapsing_clusters.push_back(std::move(value));
      });
  std::ranges::for_each(
      std::views::repeat(PreCollapsingClusters{
          .n_clusters = 2, .confidence = 0.5, .heterogeneity = 1.}) |
          std::views::take(4) | std::views::as_rvalue,
      [&](auto &&value) {
        pre_collapsing_clusters.push_back(std::move(value));
      });
  std::ranges::for_each(
      std::views::repeat(PreCollapsingClusters{
          .n_clusters = 2, .confidence = 1, .heterogeneity = 1.}) |
          std::views::take(2) | std::views::as_rvalue,
      [&](auto &&value) {
        pre_collapsing_clusters.push_back(std::move(value));
      });
  std::ranges::for_each(
      std::views::repeat(PreCollapsingClusters{
          .n_clusters = 999, .confidence = 1, .heterogeneity = 1.}) |
          std::views::take(5) | std::views::as_rvalue,
      [&](auto &&value) {
        pre_collapsing_clusters.push_back(std::move(value));
      });

  std::vector<WindowClustersWithConfidence> detected_clusters_with_confidence;
  std::size_t window_size = 17;
  std::size_t window_offset = 5;
  auto windows_info_all_sizes =
      WindowsInfoAllWindowSizes::from_sizes_and_offset(
          165, {static_cast<unsigned>(window_size)},
          window_offset::Single(static_cast<unsigned>(window_offset)));
  auto windows_info = windows_info_all_sizes.window_size_info(0);
  add_detected_clusters_with_confidence(
      detected_clusters_with_confidence,
      results::WindowRange{.window_index_begin = 10, .window_index_end = 24},
      pre_collapsing_clusters, windows_info);

  assert(std::size(detected_clusters_with_confidence) == 4);

  assert(detected_clusters_with_confidence[0].n_clusters == 1);
  assert(detected_clusters_with_confidence[0].confidence == 1.);
  assert(detected_clusters_with_confidence[0].start_base ==
         windows_info.get_start_base(10));
  assert(detected_clusters_with_confidence[0].end_base ==
         windows_info.get_start_base(14) + window_size);

  assert(detected_clusters_with_confidence[1].n_clusters == 1);
  assert(detected_clusters_with_confidence[1].confidence == 0.5);
  assert(detected_clusters_with_confidence[1].start_base ==
         windows_info.get_start_base(15));
  assert(detected_clusters_with_confidence[1].end_base ==
         windows_info.get_start_base(17) + window_size);

  assert(detected_clusters_with_confidence[2].n_clusters == 2);
  assert(detected_clusters_with_confidence[2].confidence == 0.5);
  assert(detected_clusters_with_confidence[2].start_base ==
         windows_info.get_start_base(18));
  assert(detected_clusters_with_confidence[2].end_base ==
         windows_info.get_start_base(21) + window_size);

  assert(detected_clusters_with_confidence[3].n_clusters == 2);
  assert(detected_clusters_with_confidence[3].confidence == 1.);
  assert(detected_clusters_with_confidence[3].start_base ==
         windows_info.get_start_base(22));
  assert(detected_clusters_with_confidence[3].end_base ==
         windows_info.get_start_base(23) + window_size);
}

void test_handle_transcripts_clusters_confidences() {
  constexpr std::string_view sequence = "ACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr unsigned n_reads = 1000;
  constexpr unsigned window_size = 10;
  constexpr unsigned window_offset = 3;
  constexpr std::array<unsigned, 1> window_sizes{window_size};
  const auto n_windows =
      get_n_windows_and_precise_offsets(std::size(sequence), window_sizes,
                                        window_offset::Single(window_offset))
          .all_n_windows[0];

  assert((std::size(sequence) - window_size) % window_offset == 0);

  std::vector<MutationMapTranscript> owned_transcripts{
      MutationMapTranscript(MutationMap(), "test_1", 0),
      MutationMapTranscript(MutationMap(), "test_2", 0),
      MutationMapTranscript(MutationMap(), "test_3", 0),
  };

  for (auto &transcript : owned_transcripts) {
    transcript.setSequence(sequence);
    transcript.setReads(n_reads);
  }

  auto transcripts = owned_transcripts |
                     std::views::transform(
                         [](auto const &transcript) { return &transcript; }) |
                     std::ranges::to<std::vector>();

  test::Args args;
  args.window_size().assign(1, window_size);
  args.window_shift().assign(1, window_offset);

  auto make_ringmap_matrix = [&] {
    RingmapMatrix data_matrix(std::size(sequence));
    for (std::size_t read_index = 0; read_index < n_reads; ++read_index) {
      data_matrix.addRead(MutationMapTranscriptRead{
          .begin = 0, .end = std::size(sequence), .indices = {}});
    }
    return data_matrix;
  };

  std::vector<RingmapData> owned_ringmap_data{
      RingmapData(sequence, make_ringmap_matrix(), 0, std::size(sequence),
                  args),
      RingmapData(sequence, make_ringmap_matrix(), 0, std::size(sequence),
                  args),
      RingmapData(sequence, make_ringmap_matrix(), 0, std::size(sequence),
                  args),
  };
  std::vector<std::optional<std::uint16_t>> owned_forced_window_lengths(
      std::size(owned_ringmap_data), std::optional<std::uint16_t>{});
  auto ringmap_data =
      owned_ringmap_data |
      std::views::transform([](auto &ringmap_data) { return &ringmap_data; }) |
      std::ranges::to<std::vector>();

  results::Analysis analysis_result;

  std::optional<std::ofstream> raw_n_clusters_stream = std::nullopt;
  std::mutex raw_n_clusters_stream_mutex;

  auto const make_window = [&](std::uint8_t n_clusters,
                               std::uint32_t start_base) {
    return Window{
        .start_base = start_base,
        .weights = WeightedClusters(window_size, n_clusters),
        .coverages = std::vector<unsigned>(),
    };
  };

  HandleTranscripts{.transcripts = transcripts,
                    .ringmaps_data = ringmap_data,
                    .forced_window_length = {},
                    .analysis_result = analysis_result,
                    .args = args,
                    .raw_n_clusters_stream = raw_n_clusters_stream,
                    .raw_n_clusters_stream_mutex = raw_n_clusters_stream_mutex,
                    .use_logger = false}(
      [&](auto replicate_index, auto const &, auto &,
          auto const &windows_info) {
        assert(windows_info.window_size == window_size);

        std::vector<unsigned> pre_collapsing_clusters(n_windows, 1);
        switch (replicate_index) {
        case 0:
          break;
        case 1:
          std::ranges::fill_n(
              std::next(std::ranges::begin(pre_collapsing_clusters),
                        static_cast<std::ptrdiff_t>(n_windows) / 3),
              static_cast<std::ptrdiff_t>(n_windows) / 3, 2);
          break;
        case 2:
          std::ranges::fill(
              pre_collapsing_clusters | std::views::drop(n_windows / 2), 2);
          break;
        default:
          throw new std::runtime_error("unexpected replicate index");
        }

        auto windows = std::views::iota(0u, n_windows) |
                       std::views::transform([&](auto window_index) {
                         auto start_base = static_cast<std::uint32_t>(
                             window_index * window_offset);
                         return make_window(1, start_base);
                       }) |
                       std::ranges::to<std::vector>();

        return PtbaOnReplicate{
            .pre_collapsing_clusters = pre_collapsing_clusters,
            .windows = windows,
            .window_size = window_size,
            .window_offset = window_offset,
        };
      },
      [&](std::uint8_t n_clusters,
          std::vector<arma::mat> const &replicates_covariance,
          results::Transcript const &, unsigned) {
        return WeightedClusters(replicates_covariance[0].n_rows, n_clusters);
      });

  auto &analysis_transcripts = analysis_result.transcripts();
  assert(std::size(analysis_transcripts) == 1);
  auto const &transcript = analysis_transcripts.front();
  assert(std::size(transcript.detected_clusters_with_confidence) == 4);

  assert(transcript.detected_clusters_with_confidence[0].start_base == 0);
  assert(transcript.detected_clusters_with_confidence[0].end_base ==
         (n_windows / 3 - 1) * window_offset + window_size);
  assert(transcript.detected_clusters_with_confidence[0].confidence == 1.);
  assert(transcript.detected_clusters_with_confidence[0].n_clusters == 1);

  assert(transcript.detected_clusters_with_confidence[1].start_base ==
         n_windows / 3 * window_offset);
  assert(transcript.detected_clusters_with_confidence[1].end_base ==
         (n_windows / 2 - 1) * window_offset + window_size);
  assert(std::abs(transcript.detected_clusters_with_confidence[1].confidence -
                  2. / 3.) < 0.0001);
  assert(transcript.detected_clusters_with_confidence[1].n_clusters == 1);

  assert(transcript.detected_clusters_with_confidence[2].start_base ==
         n_windows / 2 * window_offset);
  assert(transcript.detected_clusters_with_confidence[2].end_base ==
         (n_windows * 2 / 3 - 1) * window_offset + window_size);
  assert(std::abs(transcript.detected_clusters_with_confidence[2].confidence -
                  2. / 3.) < 0.0001);
  assert(transcript.detected_clusters_with_confidence[2].n_clusters == 2);

  assert(transcript.detected_clusters_with_confidence[3].start_base ==
         n_windows * 2 / 3 * window_offset);
  assert(transcript.detected_clusters_with_confidence[3].end_base ==
         (n_windows - 1) * window_offset + window_size);
  assert(std::abs(transcript.detected_clusters_with_confidence[3].confidence -
                  2. / 3.) < 0.0001);
  assert(transcript.detected_clusters_with_confidence[3].n_clusters == 1);
}

static void test_handle_overlapping_regions_should_break() {
  std::vector<Window> windows{Window{.start_base = 23,
                                     .weights = WeightedClusters(100, 2),
                                     .coverages = std::vector<unsigned>()}};
  auto windows_iter = std::ranges::cbegin(windows);
  std::vector<std::vector<unsigned>> windows_reads_indices(
      2, std::vector<unsigned>{0, 1, 2});
  std::span windows_reads_indices_span(windows_reads_indices);
  auto windows_reads_indices_iter =
      std::ranges::begin(windows_reads_indices_span);

  std::optional<std::uint32_t> previous_overlapping_region_end;
  auto result = handle_overlapping_regions(
      previous_overlapping_region_end, windows_iter, std::ranges::cend(windows),
      windows_reads_indices_iter, 2, 5);
  assert(result == HandleOverlappingRegionsResult::Break);
  assert(not previous_overlapping_region_end.has_value());
  assert(windows_iter == std::ranges::cbegin(windows));
  assert(windows_reads_indices_iter ==
         std::ranges::begin(windows_reads_indices_span));

  previous_overlapping_region_end = 15;
  result = handle_overlapping_regions(previous_overlapping_region_end,
                                      windows_iter, std::ranges::cend(windows),
                                      windows_reads_indices_iter, 2, 5);
  assert(result == HandleOverlappingRegionsResult::Break);
  assert(*previous_overlapping_region_end == 15);
  assert(windows_iter == std::ranges::cbegin(windows));
  assert(windows_reads_indices_iter ==
         std::ranges::begin(windows_reads_indices_span));
}

static void test_handle_overlapping_regions_advance_iters_and_region_end() {
  std::vector<Window> windows{
      Window{.start_base = 23,
             .weights = WeightedClusters(100, 2),
             .coverages = std::vector<unsigned>()},
      Window{.start_base = 25,
             .weights = WeightedClusters(100, 2),
             .coverages = std::vector<unsigned>()},
      Window{.start_base = 27,
             .weights = WeightedClusters(100, 1),
             .coverages = std::vector<unsigned>()},
      Window{.start_base = 29,
             .weights = WeightedClusters(100, 1),
             .coverages = std::vector<unsigned>()},
      Window{.start_base = 31,
             .weights = WeightedClusters(100, 2),
             .coverages = std::vector<unsigned>()},
  };

  auto windows_iter = std::ranges::cbegin(windows);
  std::vector<std::vector<unsigned>> windows_reads_indices(std::size(windows));
  std::span windows_reads_indices_span(windows_reads_indices);
  auto windows_reads_indices_iter =
      std::ranges::begin(windows_reads_indices_span);

  std::vector<std::optional<std::uint32_t>> previous_overlapping_region_ends{
      31, 27};
  auto result = handle_overlapping_regions(
      previous_overlapping_region_ends[1], windows_iter,
      std::ranges::cend(windows), windows_reads_indices_iter, 2, 5);
  assert(result == HandleOverlappingRegionsResult::Continue);
  assert(previous_overlapping_region_ends[1] == 27);
  assert(windows_iter == std::ranges::next(std::ranges::cbegin(windows), 2));
  assert(windows_reads_indices_iter ==
         std::ranges::next(std::ranges::begin(windows_reads_indices_span), 2));

  result = handle_overlapping_regions(previous_overlapping_region_ends[0],
                                      windows_iter, std::ranges::cend(windows),
                                      windows_reads_indices_iter, 1, 5);
  assert(result == HandleOverlappingRegionsResult::Continue);
  assert(previous_overlapping_region_ends[0] == 31);
  assert(windows_iter == std::ranges::next(std::ranges::cbegin(windows), 4));
  assert(windows_reads_indices_iter ==
         std::ranges::next(std::ranges::begin(windows_reads_indices_span), 4));

  // The window at 31 with 2 clusters starts after the last window merged
  // into the previous region with 2 clusters (27): it starts a new region.
  result = handle_overlapping_regions(previous_overlapping_region_ends[1],
                                      windows_iter, std::ranges::cend(windows),
                                      windows_reads_indices_iter, 2, 5);
  assert(result == HandleOverlappingRegionsResult::Break);
  assert(previous_overlapping_region_ends[1] == 27);
  assert(windows_iter == std::ranges::next(std::ranges::cbegin(windows), 4));
  assert(windows_reads_indices_iter ==
         std::ranges::next(std::ranges::begin(windows_reads_indices_span), 4));
}

static void test_get_min_median_window_size() {
  constexpr std::string_view sequence = "ACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  struct ReadsCollection {
    unsigned n;
    unsigned begin;
    unsigned length;
  };
  const std::array replicates_reads_collections{
      std::vector{
          ReadsCollection{
              .n = 8,
              .begin = 0,
              .length = 8,
          },
          ReadsCollection{
              .n = 5,
              .begin = 4,
              .length = 4,
          },
          ReadsCollection{
              .n = 3,
              .begin = 5,
              .length = 15,
          },
      },
      std::vector{
          ReadsCollection{
              .n = 6,
              .begin = 5,
              .length = 11,
          },
          ReadsCollection{
              .n = 17,
              .begin = 2,
              .length = 9,
          },
      },
      std::vector{
          ReadsCollection{
              .n = 17,
              .begin = 0,
              .length = 13,
          },
      },
  };

  Args args;
  std::vector<RingmapData> ringmaps_data;
  std::vector<unsigned> windows_sizes;
  for (auto const &reads_collections : replicates_reads_collections) {
    RingmapMatrix data_matrix(n_bases);
    for (auto const &reads_collection : reads_collections) {
      for (unsigned index = 0; index < reads_collection.n; ++index) {
        windows_sizes.push_back(reads_collection.length);
        data_matrix.addRead(MutationMapTranscriptRead{
            .begin = reads_collection.begin,
            .end = reads_collection.begin + reads_collection.length,
            .indices = {}});
      }
    }
    ringmaps_data.emplace_back(sequence, std::move(data_matrix), 0,
                               std::size(sequence), args);
  }

  auto min_median_window_size = get_min_median_window_size(
      ringmaps_data | std::views::transform([](auto const &ringmap_data) {
        return &ringmap_data;
      }) |
      std::ranges::to<std::vector>());
  assert(min_median_window_size == 8);
}

static void test_get_min_median_window_size_empty() {
  auto min_median_window_size = get_min_median_window_size({});
  assert(min_median_window_size == 0);
}

static void test_get_windows_info_default_args() {
  constexpr std::string_view sequence =
      "ACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAACAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  RingmapMatrix data_matrix(n_bases);
  data_matrix.addRead(
      MutationMapTranscriptRead{.begin = 0, .end = 120, .indices = {}});

  test::Args args;
  RingmapData ringmap_data(sequence, std::move(data_matrix), 0,
                           std::size(sequence), args);

  std::array ringmaps_data{&ringmap_data};
  auto windows_info = get_windows_info(ringmaps_data, {}, args);
  assert(windows_info.transcript_size == std::size(sequence));
  assert(std::size(windows_info.window_sizes) == 1);
  assert(windows_info.window_sizes[0] == 100);
  assert(std::get<window_offset::Single>(windows_info.window_offset).value ==
         1);
}

static void test_get_windows_info_shorter_window_size() {
  constexpr std::string_view sequence =
      "ACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAACAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  RingmapMatrix data_matrix(n_bases);
  data_matrix.addRead(
      MutationMapTranscriptRead{.begin = 0, .end = 120, .indices = {}});

  test::Args args;
  args.window_size().assign(1, 20);
  RingmapData ringmap_data(sequence, std::move(data_matrix), 0,
                           std::size(sequence), args);

  std::array ringmaps_data{&ringmap_data};
  auto windows_info = get_windows_info(ringmaps_data, {}, args);
  assert(windows_info.transcript_size == std::size(sequence));
  assert(std::size(windows_info.window_sizes) == 1);
  assert(windows_info.window_sizes[0] == 20);
  assert(std::get<window_offset::Single>(windows_info.window_offset).value ==
         1);
}

static void test_get_windows_info_fractional_shift() {
  constexpr std::string_view sequence =
      "ACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAACAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  RingmapMatrix data_matrix(n_bases);
  data_matrix.addRead(
      MutationMapTranscriptRead{.begin = 0, .end = 120, .indices = {}});

  test::Args args;
  args.window_shift().assign(1, 0.5);
  RingmapData ringmap_data(sequence, std::move(data_matrix), 0,
                           std::size(sequence), args);

  std::array ringmaps_data{&ringmap_data};
  auto windows_info = get_windows_info(ringmaps_data, {}, args);
  assert(windows_info.transcript_size == std::size(sequence));
  assert(std::size(windows_info.window_sizes) == 1);
  assert(windows_info.window_sizes[0] == 100);
  assert(std::get<window_offset::Single>(windows_info.window_offset).value ==
         50);
}

static void test_get_windows_info_absolute_shift() {
  constexpr std::string_view sequence =
      "ACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAACAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  RingmapMatrix data_matrix(n_bases);
  data_matrix.addRead(
      MutationMapTranscriptRead{.begin = 0, .end = 120, .indices = {}});

  test::Args args;
  args.window_shift().assign(1, 10);
  RingmapData ringmap_data(sequence, std::move(data_matrix), 0,
                           std::size(sequence), args);

  std::array ringmaps_data{&ringmap_data};
  auto windows_info = get_windows_info(ringmaps_data, {}, args);
  assert(windows_info.transcript_size == std::size(sequence));
  assert(std::size(windows_info.window_sizes));
  assert(windows_info.window_sizes[0] == 100);
  assert(std::get<window_offset::Single>(windows_info.window_offset).value ==
         10);
}

static void test_get_windows_info_window_size_too_big() {
  constexpr std::string_view sequence =
      "ACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAACAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  RingmapMatrix data_matrix(n_bases);
  data_matrix.addRead(MutationMapTranscriptRead{
      .begin = 0, .end = std::size(sequence), .indices = {}});

  test::Args args;
  args.window_size().assign(1, 1000);
  RingmapData ringmap_data(sequence, std::move(data_matrix), 0,
                           std::size(sequence), args);

  std::array ringmaps_data{&ringmap_data};
  auto windows_info = get_windows_info(ringmaps_data, {}, args);
  assert(windows_info.transcript_size == std::size(sequence));
  assert(std::size(windows_info.window_sizes));
  assert(windows_info.window_sizes[0] == std::size(sequence));
  assert(std::get<window_offset::Single>(windows_info.window_offset).value ==
         std::size(sequence) / 100);
}

static void test_get_windows_info_window_size_fraction() {
  constexpr std::string_view sequence =
      "ACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAACAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  RingmapMatrix data_matrix(n_bases);
  data_matrix.addRead(
      MutationMapTranscriptRead{.begin = 0, .end = 80, .indices = {}});

  test::Args args;
  args.window_size().assign(1, 0.5);
  RingmapData ringmap_data(sequence, std::move(data_matrix), 0,
                           std::size(sequence), args);

  std::array ringmaps_data{&ringmap_data};
  auto windows_info = get_windows_info(ringmaps_data, {}, args);
  assert(windows_info.transcript_size == std::size(sequence));
  assert(std::size(windows_info.window_sizes));
  assert(windows_info.window_sizes[0] == 40);
  assert(std::get<window_offset::Single>(windows_info.window_offset).value ==
         1);
}

static void test_get_windows_info_trascript_fraction() {
  constexpr std::string_view sequence =
      "ACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAACAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  RingmapMatrix data_matrix(n_bases);
  data_matrix.addRead(
      MutationMapTranscriptRead{.begin = 0, .end = 120, .indices = {}});

  test::Args args;
  args.window_size_fraction_transcript_size().assign(1, 0.5);
  RingmapData ringmap_data(sequence, std::move(data_matrix), 0,
                           std::size(sequence), args);

  std::array ringmaps_data{&ringmap_data};
  auto windows_info = get_windows_info(ringmaps_data, {}, args);
  assert(windows_info.transcript_size == std::size(sequence));
  assert(std::size(windows_info.window_sizes) == 1);
  assert(windows_info.window_sizes[0] == std::size(sequence) / 2);
  assert(std::get<window_offset::Single>(windows_info.window_offset).value ==
         1);
}

static void test_get_windows_info_trascript_fraction_too_high() {
  constexpr std::string_view sequence =
      "ACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAACAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACCCAAACACAAACAAACCCACAAACACAACACACACACCCAAACACAAACAAACCCACAAACACAAC"
      "ACACACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  RingmapMatrix data_matrix(n_bases);
  data_matrix.addRead(MutationMapTranscriptRead{
      .begin = 0, .end = std::size(sequence), .indices = {}});

  test::Args args;
  args.window_size_fraction_transcript_size().assign(1, 2.);
  RingmapData ringmap_data(sequence, std::move(data_matrix), 0,
                           std::size(sequence), args);

  std::array ringmaps_data{&ringmap_data};
  auto windows_info = get_windows_info(ringmaps_data, {}, args);
  assert(windows_info.transcript_size == std::size(sequence));
  assert(std::size(windows_info.window_sizes) == 1);
  assert(windows_info.window_sizes[0] == std::size(sequence));
  assert(std::get<window_offset::Single>(windows_info.window_offset).value ==
         2);
}

static void test_get_min_max_read_size() {
  constexpr std::string_view sequence = "ACACCCAAACACAAACAAACCCACAAACACAACACAC";
  constexpr std::size_t n_bases = std::size(sequence);

  struct ReadsCollection {
    unsigned begin;
    unsigned length;
  };
  const std::array replicates_reads_collections{
      std::vector{
          ReadsCollection{
              .begin = 0,
              .length = 8,
          },
          ReadsCollection{
              .begin = 4,
              .length = 4,
          },
          ReadsCollection{
              .begin = 5,
              .length = 15,
          },
      },
      std::vector{
          ReadsCollection{
              .begin = 2,
              .length = 9,
          },
          ReadsCollection{
              .begin = 0,
              .length = 17,
          },
          ReadsCollection{
              .begin = 3,
              .length = 9,
          },
      },
      std::vector{
          ReadsCollection{
              .begin = 5,
              .length = 11,
          },
          ReadsCollection{
              .begin = 4,
              .length = 4,
          },
      },
  };

  Args args;
  std::vector<RingmapData> ringmaps_data;
  std::vector<unsigned> windows_sizes;
  for (auto const &reads_collections : replicates_reads_collections) {
    RingmapMatrix data_matrix(n_bases);
    for (auto const &reads_collection : reads_collections) {
      windows_sizes.push_back(reads_collection.length);
      data_matrix.addRead(MutationMapTranscriptRead{
          .begin = reads_collection.begin,
          .end = reads_collection.begin + reads_collection.length,
          .indices = {}});
    }
    ringmaps_data.emplace_back(sequence, std::move(data_matrix), 0,
                               std::size(sequence), args);
  }

  auto min_max_read_size = get_min_max_read_size(
      ringmaps_data | std::views::transform([](auto const &ringmap_data) {
        return &ringmap_data;
      }) |
      std::ranges::to<std::vector>());
  assert(min_max_read_size == 11);
}

static void test_get_min_max_read_size_empty() {
  auto max_read_size = get_min_max_read_size({});
  assert(max_read_size == 0);
}

static Window make_window(std::uint32_t start_base) {
  return Window{.start_base = start_base, .weights = {}, .coverages = {}};
}

static PtbaOnReplicate make_replicate(std::uint32_t start_base,
                                      unsigned window_size) {
  return PtbaOnReplicate{
      .pre_collapsing_clusters = {},
      .windows = {make_window(start_base)},
      .window_size = window_size,
      .window_offset = 1,
  };
}

static PtbaOnReplicate make_replicate(std::vector<std::uint32_t> start_bases,
                                      unsigned window_size) {

  return PtbaOnReplicate{
      .pre_collapsing_clusters = {},
      .windows = start_bases | std::views::transform([&](auto start_base) {
                   return make_window(start_base);
                 }) |
                 std::ranges::to<std::vector>(),
      .window_size = window_size,
      .window_offset = 1,
  };
}

static void test_get_pre_collapsing_clusters_mean_one_replicate_one_window() {
  constexpr std::size_t window_size = 3;
  constexpr std::uint16_t start_base = 0;
  constexpr unsigned n_clusters = 4;

  PtbaOnReplicate replicate{make_replicate(start_base, window_size)};
  std::array<PreCollapsingClusters, 1> pcc{{n_clusters, 0.f, 1.f}};

  std::vector<std::uint16_t> clusters_buf;
  std::vector<std::uint16_t> count_buf;
  double result =
      get_pre_collapsing_clusters_mean(replicate, pcc, clusters_buf, count_buf);

  assert(std::abs(result - 4.0) < 1e-6);
}

static void
test_get_pre_collapsing_clusters_mean_one_window_non_overlapping_windows() {
  constexpr std::size_t window_size = 2;
  constexpr unsigned n_clusters = 5;

  PtbaOnReplicate replicate{make_replicate({0u, 5u}, window_size)};
  std::array<PreCollapsingClusters, 2> pcc{
      PreCollapsingClusters{n_clusters, 0.f, 1.f}, {n_clusters, 0.f, 1.f}};

  std::vector<std::uint16_t> clusters_buf;
  std::vector<std::uint16_t> count_buf;
  double result =
      get_pre_collapsing_clusters_mean(replicate, pcc, clusters_buf, count_buf);

  auto expected_mean = static_cast<double>(n_clusters) * window_size * 2 /
                       static_cast<double>(5 + window_size);
  assert(std::abs(result - expected_mean) < 1e-6);
}

static void test_get_pre_collapsing_clusters_mean_buffer_size() {
  constexpr std::size_t window_size = 4;
  constexpr std::uint16_t start_base = 10;

  PtbaOnReplicate replicate{make_replicate(start_base, window_size)};
  std::array<PreCollapsingClusters, 1> pcc{{1u, 0.f, 1.f}};

  std::vector<std::uint16_t> clusters_buf;
  std::vector<std::uint16_t> count_buf;
  get_pre_collapsing_clusters_mean(replicate, pcc, clusters_buf, count_buf);

  assert(clusters_buf.size() == window_size);
  assert(count_buf.size() == window_size);
}

static void test_get_pre_collapsing_clusters_mean_non_zero_start_base() {
  constexpr std::size_t window_size = 3;
  constexpr std::uint16_t start_base = 10;
  constexpr unsigned n_clusters = 7;

  PtbaOnReplicate replicate{make_replicate(start_base, window_size)};
  std::array<PreCollapsingClusters, 1> pcc{{n_clusters, 0.f, 1.f}};

  std::vector<std::uint16_t> clusters_buf;
  std::vector<std::uint16_t> count_buf;
  double result =
      get_pre_collapsing_clusters_mean(replicate, pcc, clusters_buf, count_buf);

  assert(std::abs(result - 7.0) < 1e-6);
}

static void test_get_pre_collapsing_clusters_mean_zero_n_clusters() {
  constexpr std::size_t window_size = 3;
  constexpr std::uint16_t start_base = 0;

  PtbaOnReplicate replicate{make_replicate(start_base, window_size)};
  std::array<PreCollapsingClusters, 1> pcc{{0u, 0.f, 1.f}};

  std::vector<std::uint16_t> clusters_buf;
  std::vector<std::uint16_t> count_buf;
  double result =
      get_pre_collapsing_clusters_mean(replicate, pcc, clusters_buf, count_buf);

  assert(result == 0.);
}

static void
test_get_pre_collapsing_clusters_mean_one_replicate_different_clusters_per_window() {
  constexpr std::size_t window_size = 2;

  PtbaOnReplicate replicate{make_replicate({0u, 5u}, window_size)};
  std::array<PreCollapsingClusters, 2> pcc{PreCollapsingClusters{4u, 0.f, 1.f},
                                           {8u, 0.f, 1.f}};

  std::vector<std::uint16_t> clusters_buf;
  std::vector<std::uint16_t> count_buf;
  double result =
      get_pre_collapsing_clusters_mean(replicate, pcc, clusters_buf, count_buf);

  assert(
      std::abs(result - static_cast<double>(window_size * pcc[0].n_clusters +
                                            window_size * pcc[1].n_clusters) /
                            static_cast<double>(5u + window_size)) < 1e-6);
}

static void
test_get_pre_collapsing_clusters_mean_one_replicate_overlapping_windows() {
  constexpr std::size_t window_size = 3;

  PtbaOnReplicate replicate{make_replicate({0u, 2u}, window_size)};
  std::array<PreCollapsingClusters, 2> pcc{PreCollapsingClusters{4u, 0.f, 1.f},
                                           {6u, 0.f, 1.f}};

  std::vector<std::uint16_t> clusters_buf;
  std::vector<std::uint16_t> count_buf;
  double result =
      get_pre_collapsing_clusters_mean(replicate, pcc, clusters_buf, count_buf);

  assert(std::abs(result -
                  static_cast<double>(pcc[0].n_clusters * 2 +
                                      static_cast<double>(pcc[0].n_clusters +
                                                          pcc[1].n_clusters) /
                                          2. +
                                      pcc[1].n_clusters * 2) /
                      static_cast<double>(2u + window_size)) < 1e-6);
}

// Weights of a region from those of its windows: the windows in order, the
// clusters of each matched to the mean of the previous ones, the mean over
// the windows where a base has weights.
static void test_analysis_writes_every_transcript_in_order() {
  auto const path =
      std::filesystem::temp_directory_path() /
      ("draco_test_analysis_" + std::to_string(::getpid()) + ".json");
  constexpr unsigned n_transcripts = 12;
  for (unsigned round = 0; round < 100; ++round) {
    test::Args args;
    args.output_filename() = path.string();
    {
      results::Analysis analysis(args);
      for (unsigned index = 0; index < n_transcripts; ++index) {
        results::Transcript transcript(1);
        transcript.name = "transcript_" + std::to_string(index) + "_";
        transcript.sequence = "ACGU";
        transcript.reads = {index};
        analysis.addTranscript(std::move(transcript));
      }
    }
    std::ifstream stream(path);
    std::string const json{std::istreambuf_iterator<char>(stream),
                           std::istreambuf_iterator<char>()};
    std::size_t position = 0;
    for (unsigned index = 0; index < n_transcripts; ++index) {
      auto const found = json.find(
          "\"id\":\"transcript_" + std::to_string(index) + "_\"", position);
      assert(found != std::string::npos);
      position = found + 1;
    }
    assert(json.ends_with("]}"));
  }
  std::filesystem::remove(path);
}

// A transcript is written with the same text whatever was written to the
// stream before it (the precision set for the windows used to stay on the
// stream, and the `fixed` flag could not be cleared).
static void test_transcript_json_does_not_depend_on_the_stream_state() {
  results::Transcript transcript(1);
  transcript.name = "transcript";
  transcript.sequence = "ACGU";
  transcript.reads = {100u};
  results::Window window;
  window.begin_index = 0;
  window.end_index = 4;
  window.fractions = {0.25, 0.75};
  window.coverages = {10u, 10u, 10u, 10u};
  transcript.windows[0] = std::vector<results::Window>{window};
  transcript.detected_clusters_with_confidence = {
      WindowClustersWithConfidence{.n_clusters = 2,
                                   .confidence = 0.123456f,
                                   .heterogeneity = 0.654321f,
                                   .start_base = 0,
                                   .end_base = 4}};

  std::ostringstream stream;
  auto const flags = stream.flags();
  auto const precision = stream.precision();
  results::jsonify(stream, transcript);
  auto const first = stream.str();
  assert(stream.flags() == flags and stream.precision() == precision);
  stream.str({});
  results::jsonify(stream, transcript);
  assert(stream.str() == first);

  assert(first.contains("\"stoichiometries\":[0.250,0.750]"));
  assert(first.contains("\"confidence\":0.123,"));
  assert(first.contains("\"heterogeneity\":0.654,"));
}

static double windows_score(PtbaOnReplicate const &replicate,
                            std::vector<unsigned> const &n_clusters) {
  std::vector<std::uint16_t> clusters_buf;
  return get_windows_max_clusters_mean(replicate, n_clusters, clusters_buf);
}

static void test_get_windows_max_clusters_mean() {
  // one window
  assert(std::abs(windows_score(make_replicate(0u, 3), {4u}) - 4.) < 1e-6);
  // a start base other than zero does not add bases
  assert(std::abs(windows_score(make_replicate(10u, 3), {7u}) - 7.) < 1e-6);
  {
    std::vector<std::uint16_t> clusters_buf;
    get_windows_max_clusters_mean(make_replicate(10u, 4),
                                  std::vector<unsigned>{1u}, clusters_buf);
    assert(clusters_buf.size() == 4);
  }
  // no clusters anywhere
  assert(windows_score(make_replicate(0u, 3), {0u}) == 0.);
  // two windows with a gap: the bases between them count as zero
  assert(std::abs(windows_score(make_replicate({0u, 5u}, 2), {4u, 8u}) -
                  (2 * 4 + 2 * 8) / 7.) < 1e-6);
  // overlapping windows: the shared base takes the highest number
  assert(std::abs(windows_score(make_replicate({0u, 2u}, 3), {4u, 6u}) -
                  (2 * 4 + 3 * 6) / 5.) < 1e-6);
  // windows of 4 bases sliding by one with 2, 1, 3, 4 conformations: the
  // bases take 2, 2, 3, 4, 4, 4, 4
  assert(std::abs(windows_score(make_replicate({0u, 1u, 2u, 3u}, 4),
                                {2u, 1u, 3u, 4u}) -
                  (2 + 2 + 3 + 4 + 4 + 4 + 4) / 7.) < 1e-6);
  // a window without clusters does not lower the bases it shares
  assert(std::abs(windows_score(make_replicate({0u, 1u, 2u}, 4), {1u, 0u, 1u}) -
                  1.) < 1e-6);
  // ... and leaves at zero the bases that only it covers
  assert(std::abs(windows_score(make_replicate({0u, 4u, 8u}, 4), {1u, 0u, 1u}) -
                  8. / 12.) < 1e-6);
}

static std::vector<unsigned>
runs(std::initializer_list<std::pair<unsigned, unsigned>> counts_and_sizes) {
  std::vector<unsigned> out;
  for (auto [n_clusters, size] : counts_and_sizes) {
    out.insert(out.end(), size, n_clusters);
  }
  return out;
}

static void test_worse_window_length() {
  // the score first
  assert(worse_window_length({1.5, 2.0, 250, 2}, {1.6, 1.0, 90, 1}));
  // on a tie, the score of the single windows
  assert(worse_window_length({1.5, 1.2, 250, 2}, {1.5, 1.3, 90, 1}));
  // then the longest length
  assert(worse_window_length({1.5, 1.3, 90, 1}, {1.5, 1.3, 100, 1}));
  assert(not worse_window_length({1.5, 1.3, 100, 1}, {1.5, 1.3, 90, 1}));
  // then the largest offset
  assert(worse_window_length({1.5, 1.3, 100, 1}, {1.5, 1.3, 100, 2}));
  assert(not worse_window_length({1.5, 1.3, 100, 2}, {1.5, 1.3, 100, 2}));
}

static void test_get_supported_windows_n_clusters() {
  auto const supported = [](std::vector<unsigned> const &counts,
                            unsigned max_ignore_windows) {
    test::Args args;
    args.max_collapsing_windows() = max_ignore_windows;
    std::vector<PreCollapsingClusters> pre_collapsing;
    for (auto n_clusters : counts) {
      pre_collapsing.push_back(PreCollapsingClusters{n_clusters, 0.f, 1.f});
    }
    return get_supported_windows_n_clusters(pre_collapsing, args);
  };
  // --maxIgnoreWins 0: the numbers of the windows
  assert(supported(runs({{1, 5}, {2, 1}, {1, 5}}), 0) ==
         runs({{1, 5}, {2, 1}, {1, 5}}));
  // a number needs --maxIgnoreWins + 1 consecutive windows; a window without
  // enough of them keeps the highest number that has them
  assert(supported(runs({{1, 5}, {2, 1}, {1, 5}}), 1) == runs({{1, 11}}));
  assert(supported(runs({{1, 5}, {2, 2}, {1, 5}}), 1) ==
         runs({{1, 5}, {2, 2}, {1, 5}}));
  assert(supported(runs({{1, 5}, {2, 2}, {1, 5}}), 2) == runs({{1, 12}}));
  assert(supported(runs({{1, 3}, {3, 1}, {2, 2}, {1, 3}}), 2) ==
         runs({{1, 3}, {2, 3}, {1, 3}}));
  // also at the ends and with few windows around (unlike the regions, which
  // need --minExtWins windows around to ignore a run)
  assert(supported(runs({{2, 1}, {1, 3}}), 1) == runs({{1, 4}}));
  // windows that could not be analysed interrupt the runs
  assert(supported(runs({{0, 4}, {1, 1}, {0, 4}}), 1) == runs({{0, 9}}));
  assert(supported({1u, 0u, 2u, 0u, 1u, 1u, 0u}, 1) ==
         std::vector<unsigned>({0u, 0u, 0u, 0u, 1u, 1u, 0u}));
  assert(supported({}, 3).empty());
}

int main() {
  test_analysis_writes_every_transcript_in_order();
  test_transcript_json_does_not_depend_on_the_stream_state();
  test_get_windows_max_clusters_mean();
  test_get_supported_windows_n_clusters();
  test_worse_window_length();
  logger::instance.set_level(logger::Level::error);

  test_merge_windows_and_add_window_results_not_merging();
  test_make_windows_and_reads_indices_range_same_clusters();
  test_make_windows_and_reads_indices_range_separated_clusters();
  test_make_windows_and_reads_indices_range_overlapping_clusters();
  test_update_iters_and_region_same_clusters();
  test_update_iters_and_region_separated_clusters();
  test_update_iters_and_region_overlapping_clusters();
  test_window_info_get_n_windows_and_precise_offset();
  test_window_info_get_start_base();
  test_add_detected_clusters_with_confidence();
  test_handle_transcripts_clusters_confidences();
  test_handle_overlapping_regions_should_break();
  test_handle_overlapping_regions_advance_iters_and_region_end();
  test_get_min_median_window_size();
  test_get_min_median_window_size_empty();
  test_get_windows_info_default_args();
  test_get_windows_info_shorter_window_size();
  test_get_windows_info_fractional_shift();
  test_get_windows_info_absolute_shift();
  test_get_windows_info_window_size_too_big();
  test_get_windows_info_window_size_fraction();
  test_get_windows_info_trascript_fraction();
  test_get_windows_info_trascript_fraction_too_high();
  test_get_min_max_read_size();
  test_get_min_max_read_size_empty();
  test_get_pre_collapsing_clusters_mean_one_replicate_one_window();
  test_get_pre_collapsing_clusters_mean_one_window_non_overlapping_windows();
  test_get_pre_collapsing_clusters_mean_buffer_size();
  test_get_pre_collapsing_clusters_mean_non_zero_start_base();
  test_get_pre_collapsing_clusters_mean_zero_n_clusters();
  test_get_pre_collapsing_clusters_mean_one_replicate_different_clusters_per_window();
  test_get_pre_collapsing_clusters_mean_one_replicate_overlapping_windows();
}
