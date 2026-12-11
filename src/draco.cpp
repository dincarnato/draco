#include "draco.hpp"
#include "args.hpp"
#include "fmt/base.h"
#include "graph_cut.hpp"
#include "input_files.hpp"
#include "kmeans.hpp"
#include "logger.hpp"
#include "mutation_map_transcript.hpp"
#include "mutation_map_writer.hpp"
#include "ptba.hpp"
#include "results/analysis.hpp"
#include "results/transcript.hpp"
#include "results/window.hpp"
#include "ringmap_data.hpp"
#include "to_vector.hpp"
#include "windows_merger.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <iostream>
#include <iterator>
#include <limits>
#include <mutex>
#include <oneapi/tbb/info.h>
#include <oneapi/tbb/parallel_for.h>
#include <oneapi/tbb/parallel_pipeline.h>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <sstream>
#include <string_view>

#include <armadillo>
#include <tbb/global_control.h>

#include <omp.h>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace fs = std::filesystem;
namespace ranges = std::ranges;

struct WindowsSpan {
  std::size_t begin;
  std::size_t end;
  unsigned n_clusters;
  unsigned max_n_clusters;

  constexpr std::ptrdiff_t size() const noexcept {
    return static_cast<std::ptrdiff_t>(end) -
           static_cast<std::ptrdiff_t>(begin);
  }
};

constexpr static auto const invalid_n_clusters =
    std::numeric_limits<unsigned>::max();

static std::vector<WindowsSpan>
get_windows_spans(std::vector<unsigned> const &windows_n_clusters,
                  std::vector<std::optional<unsigned>> const
                      &windows_max_clusters_constraints) noexcept(false) {

  auto get_max_n_clusters = [&](WindowsSpan const &span) {
    if (span.end == span.begin) {
      return invalid_n_clusters - 1;
    } else {
      return ranges::min(windows_max_clusters_constraints |
                         std::views::drop(span.begin) |
                         std::views::take(span.end - span.begin) |
                         std::views::transform([](auto &&constraint) {
                           if (constraint)
                             return *constraint;
                           else {
                             return invalid_n_clusters - 1;
                           }
                         }));
    }
    unsigned max_n_clusters = [&] {
      if (auto &&constraint = windows_max_clusters_constraints[span.begin];
          constraint) {
        return *constraint;
      } else {
        return invalid_n_clusters - 1;
      }
    }();

    for (auto window_index = span.begin; window_index < span.end;
         ++window_index) {
      if (auto const &constraint =
              windows_max_clusters_constraints[window_index];
          constraint) {
        max_n_clusters = std::min(max_n_clusters, *constraint);
      }
    }

    return max_n_clusters;
  };

  auto const windows_size = windows_n_clusters.size();
  std::vector<WindowsSpan> windows_spans;
  {
    WindowsSpan span{std::size_t(0), std::size_t(0), invalid_n_clusters,
                     invalid_n_clusters - 1};
    for (std::size_t window_index = 0; window_index < windows_size;
         ++window_index) {
      auto const window_n_clusters = windows_n_clusters[window_index];
      if (window_n_clusters != span.n_clusters) {
        span.end = window_index;
        if (span.size() > 0) {
          span.max_n_clusters = get_max_n_clusters(span);
          windows_spans.emplace_back(span);
        }

        span.begin = window_index;
        span.n_clusters = window_n_clusters;
      }
    }

    span.end = windows_size;
    if (span.size() > 0) {
      span.max_n_clusters = get_max_n_clusters(span);
      windows_spans.emplace_back(span);
    }
  }

  return windows_spans;
}

bool merge_spans(std::vector<WindowsSpan> &windows_spans) noexcept {
  bool updated = false;

  ranges::sort(windows_spans, {},
               [](auto &&windows_span) { return windows_span.begin; });

  auto windows_spans_iter = std::begin(windows_spans);
  auto const windows_spans_end = std::end(windows_spans);

  for (; windows_spans_iter < windows_spans_end; ++windows_spans_iter) {
    auto &first_windows_span = *windows_spans_iter;

    auto const span_clusters = first_windows_span.n_clusters;
    auto span_max_clusters = first_windows_span.max_n_clusters;
    auto other_windows_spans_iter = std::next(windows_spans_iter);
    auto last_span_end = first_windows_span.end;
    for (; other_windows_spans_iter < windows_spans_end;
         ++other_windows_spans_iter) {
      auto &&other_windows_span = *other_windows_spans_iter;

      if (other_windows_span.n_clusters != span_clusters)
        break;
      else {
        last_span_end = other_windows_span.end;
        span_max_clusters =
            std::min(span_max_clusters, other_windows_span.max_n_clusters);
      }
    }

    if (first_windows_span.end != last_span_end) {
      first_windows_span.end = last_span_end;
      first_windows_span.max_n_clusters = span_max_clusters;
      std::for_each(std::next(windows_spans_iter), other_windows_spans_iter,
                    [&](auto &&windows_span) {
                      windows_span.n_clusters = invalid_n_clusters;
                    });
      updated = true;
    }
  }

  return updated;
}

enum class LoopAction {
  None,
  Continue,
  Break,
};

template <typename F1, typename F2, typename F3>
void windows_span_expander(std::vector<unsigned> &windows_n_clusters,
                           std::vector<std::optional<unsigned>> const
                               &windows_max_clusters_constraints,
                           F1 &&loop_start_check, F2 &&same_clusters_check,
                           F3 &&different_clusters_check) noexcept(false) {
  auto const windows_size = windows_n_clusters.size();
  auto windows_spans =
      get_windows_spans(windows_n_clusters, windows_max_clusters_constraints);

  for (;;) {
    ranges::sort(windows_spans, {},
                 [](auto &&window_span) { return window_span.size(); });

    assert(ranges::none_of(windows_spans, [](auto &&windows_span) {
      return windows_span.n_clusters == invalid_n_clusters;
    }));

    assert(ranges::all_of(windows_spans, [](auto &&windows_span) {
      return windows_span.n_clusters <= windows_span.max_n_clusters;
    }));

    assert(std::ranges::all_of(windows_spans, [&](auto &&windows_span) {
      return ranges::all_of(
          windows_max_clusters_constraints |
              std::views::drop(windows_span.begin) |
              std::views::take(windows_span.end - windows_span.begin) |
              ranges::views::filter(
                  [](auto &&constraint) { return constraint.has_value(); }),
          [&](auto &&constraint) {
            return windows_span.max_n_clusters <= *constraint;
          });
    }));

    bool updated = false;
    for (auto &&window_span : windows_spans) {
      if (auto const action = loop_start_check(window_span);
          action == LoopAction::Continue) {
        continue;
      } else if (action == LoopAction::Break) {
        break;
      }

      auto const span_max_clusters = window_span.max_n_clusters;
      assert(window_span.n_clusters <= span_max_clusters);

      auto left_windows_span_ptr = [&] {
        if (window_span.begin > 0) {
          auto const left_window_span_iter =
              ranges::find(windows_spans, window_span.begin,
                           [](auto &&window_span) { return window_span.end; });
          assert(left_window_span_iter != ranges::end(windows_spans));
          return &*left_window_span_iter;
        } else
          return static_cast<WindowsSpan *>(nullptr);
      }();

      auto right_windows_span_ptr = [&] {
        if (window_span.end < windows_size) {
          auto const right_window_span_iter = ranges::find(
              windows_spans, window_span.end,
              [](auto &&window_span) { return window_span.begin; });
          assert(right_window_span_iter != ranges::end(windows_spans));
          return &*right_window_span_iter;
        } else
          return static_cast<WindowsSpan *>(nullptr);
      }();

      if (left_windows_span_ptr) {
        auto &left_windows_span = *left_windows_span_ptr;

        if (right_windows_span_ptr) {
          auto &right_windows_span = *right_windows_span_ptr;

          if (left_windows_span.n_clusters == right_windows_span.n_clusters) {
            if (same_clusters_check(left_windows_span, right_windows_span)) {

              if (left_windows_span.n_clusters <= span_max_clusters and
                  right_windows_span.n_clusters <= span_max_clusters) {
                left_windows_span.end = right_windows_span.end;
                right_windows_span.n_clusters = invalid_n_clusters;
                window_span.n_clusters = invalid_n_clusters;
                left_windows_span.max_n_clusters =
                    std::min(std::min(left_windows_span.max_n_clusters,
                                      right_windows_span.max_n_clusters),
                             span_max_clusters);

                updated = true;
                break;
              } else if (window_span.n_clusters != span_max_clusters) {
                window_span.n_clusters = span_max_clusters;
                updated = true;
                // Keep looping
              }
            }
          } else if (left_windows_span.n_clusters == span_max_clusters and
                     different_clusters_check(left_windows_span)) {
            left_windows_span.end = window_span.end;
            window_span.n_clusters = invalid_n_clusters;
            left_windows_span.max_n_clusters =
                std::min(left_windows_span.max_n_clusters, span_max_clusters);

            updated = true;
            break;
          } else if (right_windows_span.n_clusters == span_max_clusters and
                     different_clusters_check(right_windows_span)) {
            right_windows_span.begin = window_span.begin;
            window_span.n_clusters = invalid_n_clusters;
            right_windows_span.max_n_clusters =
                std::min(right_windows_span.max_n_clusters, span_max_clusters);

            updated = true;
            break;
          } else {
            auto const left_windows_span_size = left_windows_span.size();
            auto const right_windows_span_size = right_windows_span.size();
            if (left_windows_span_size >= right_windows_span_size) {
              if (different_clusters_check(left_windows_span)) {
                if (left_windows_span.n_clusters <= span_max_clusters) {
                  left_windows_span.end = window_span.end;
                  window_span.n_clusters = invalid_n_clusters;
                  left_windows_span.max_n_clusters = std::min(
                      left_windows_span.max_n_clusters, span_max_clusters);

                  updated = true;
                  break;
                } else if (window_span.n_clusters != span_max_clusters) {
                  window_span.n_clusters = span_max_clusters;
                  updated = true;
                  // Keep looping
                }
              }
            } else {
              if (different_clusters_check(right_windows_span)) {
                if (right_windows_span.n_clusters <= span_max_clusters) {
                  right_windows_span.begin = window_span.begin;
                  window_span.n_clusters = invalid_n_clusters;
                  right_windows_span.max_n_clusters = std::min(
                      right_windows_span.max_n_clusters, span_max_clusters);

                  updated = true;
                  break;
                } else if (window_span.n_clusters != span_max_clusters) {
                  window_span.n_clusters = span_max_clusters;
                  updated = true;
                  // Keep looping
                }
              }
            }
          }
        } else {
          if (different_clusters_check(left_windows_span)) {
            if (left_windows_span.n_clusters <= span_max_clusters) {
              left_windows_span.end = window_span.end;
              window_span.n_clusters = invalid_n_clusters;
              left_windows_span.max_n_clusters =
                  std::min(left_windows_span.max_n_clusters, span_max_clusters);

              updated = true;
              break;
            } else if (window_span.n_clusters != span_max_clusters) {
              window_span.n_clusters = span_max_clusters;
              updated = true;
              // Keep looping
            }
          }
        }
      } else if (right_windows_span_ptr) {
        auto &right_windows_span = *right_windows_span_ptr;

        if (different_clusters_check(right_windows_span)) {
          if (right_windows_span.n_clusters <= span_max_clusters) {
            right_windows_span.begin = window_span.begin;
            window_span.n_clusters = invalid_n_clusters;
            right_windows_span.max_n_clusters =
                std::min(right_windows_span.max_n_clusters, span_max_clusters);

            updated = true;
            break;
          } else if (window_span.n_clusters != span_max_clusters) {
            window_span.n_clusters = span_max_clusters;
            updated = true;
            // Keep looping
          }
        }
      }
    }

    if (not updated)
      updated = merge_spans(windows_spans);

    if (not updated)
      break;

    windows_spans.erase(
        std::remove_if(std::begin(windows_spans), std::end(windows_spans),
                       [](auto &&windows_span) {
                         return windows_span.n_clusters == invalid_n_clusters;
                       }),
        std::end(windows_spans));
  }

  auto const windows_n_clusters_begin = std::begin(windows_n_clusters);
  for (auto &&windows_span : windows_spans) {
    std::fill(std::next(windows_n_clusters_begin,
                        static_cast<std::ptrdiff_t>(windows_span.begin)),
              std::next(windows_n_clusters_begin,
                        static_cast<std::ptrdiff_t>(windows_span.end)),
              windows_span.n_clusters);
  }

  assert(ranges::all_of(windows_spans, [](auto &&windows_span) {
    return windows_span.n_clusters <= windows_span.max_n_clusters;
  }));

  assert(ranges::all_of(windows_spans, [&](auto &&windows_span) {
    return ranges::all_of(
        windows_max_clusters_constraints |
            std::views::drop(windows_span.begin) |
            std::views::take(windows_span.end - windows_span.begin) |
            std::views::filter(
                [](auto &&constraint) { return constraint.has_value(); }),
        [&](auto &&constraint) {
          return windows_span.max_n_clusters <= *constraint;
        });
  }));
}

void collapse_outlayer_clusters(std::vector<unsigned> &windows_n_clusters,
                                std::vector<std::optional<unsigned>> const
                                    &windows_max_clusters_constraints,
                                Args const &args) noexcept(false) {
  auto const max_collapsing_windows = args.max_collapsing_windows();
  auto const min_surrounding_windows_size = args.min_surrounding_windows_size();
  windows_span_expander(
      windows_n_clusters, windows_max_clusters_constraints,
      [=](auto &&window_span) {
        if (window_span.size() > max_collapsing_windows) {
          return LoopAction::Break;
        } else {
          return LoopAction::None;
        }
      },
      [=](auto &&left_windows_span, auto &&right_windows_span) {
        return left_windows_span.size() + right_windows_span.size() >=
               min_surrounding_windows_size;
      },
      [=](auto &&windows_span) {
        return windows_span.size() >= min_surrounding_windows_size;
      });
}

void set_uninformative_clusters_to_surrounding(
    std::vector<unsigned> &windows_n_clusters,
    std::vector<std::optional<unsigned>> const
        &windows_max_clusters_constraints) noexcept(false) {
  windows_span_expander(
      windows_n_clusters, windows_max_clusters_constraints,
      [](auto &&window_span) {
        if (window_span.n_clusters != 0) {
          return LoopAction::Continue;
        } else {
          return LoopAction::None;
        }
      },
      [](auto &&, auto &&) { return true; }, [](auto &&) { return true; });
}

void assign_reads_to_clusters(
    results::Window &window,
    RingmapData::clusters_assignment_type &&clusters_assignment,
    RingmapData const &ringmap, RingmapData const &filteredRingmap) {
  if (not window.bases_coverages) {
    window.bases_coverages = std::vector<std::vector<unsigned>>{};
  }
  auto &bases_coverages = *window.bases_coverages;
  bases_coverages.resize(
      window.weighted_clusters.getClustersSize(),
      std::vector<unsigned>(window.end_index - window.begin_index, 0));

  auto &&original_data = ringmap.data();

  auto &&original_indices_map = filteredRingmap.getReadsMap();
  for (auto &&clusters_assignment_pair : clusters_assignment) {
    auto &&read_clusters_assignments = std::get<1>(clusters_assignment_pair);

    auto &&clusters_assignments = read_clusters_assignments.clusters();
    auto const clusters_size = clusters_assignments.size();
    assert(window.weighted_clusters.getClustersSize() == clusters_size);
    assert(clusters_size <= std::numeric_limits<std::int8_t>::max());

    for (std::uint8_t cluster_index = 0;
         cluster_index < static_cast<std::uint8_t>(clusters_size);
         ++cluster_index) {
      auto &&cluster_assignments = clusters_assignments[cluster_index];

      for (auto filtered_read_index : cluster_assignments) {
        auto original_read_index = original_indices_map[filtered_read_index];
        window.assignments[original_read_index] =
            static_cast<std::int8_t>(cluster_index);

        auto &&original_row = original_data.row(original_read_index);

        auto const begin_index =
            std::max(original_row.begin_index(),
                     static_cast<unsigned>(window.begin_index));
        auto const end_index = std::min(
            original_row.end_index(), static_cast<unsigned>(window.end_index));

        auto &&cluster_bases_coverages = bases_coverages[cluster_index];
        assert(cluster_bases_coverages.size() >= end_index - begin_index);
        ranges::for_each(
            cluster_bases_coverages |
                std::views::drop(begin_index - window.begin_index) |
                std::views::take(end_index - begin_index),
            [](auto &&coverage) { ++coverage; });
      }
    }
  }
}

void dump_assignments(results::Transcript const &transcript,
                      results::Window &window, RingmapData const &ringmap,
                      std::optional<std::size_t> replicate_index,
                      std::string_view assignments_dump_directory,
                      std::span<std::filesystem::path const> protected_files) {
  auto mm_basename = std::format("{}_{}-{}", transcript.name,
                                 window.begin_index, window.end_index - 1);
  auto mm_filename = ([&]() {
    if (replicate_index.has_value()) {
      return std::format("{}_r{}.mm", mm_basename, *replicate_index + 1);
    } else {
      return std::format("{}.mm", mm_basename);
    }
  })();
  auto mm_path =
      std::filesystem::path{assignments_dump_directory} / mm_filename;
  // (an MM file given with --mm can have the name of a dump: "t_0-299.mm"
  // for transcript t, with --assignmentsDumpDir its folder)
  for (auto const &file : protected_files) {
    if (input_files::same_file(mm_path, file)) {
      logger::error("The reads of transcript {}, region {}-{}, are not "
                    "written to '{}': it is a file named on the command "
                    "line, which would be overwritten",
                    transcript.name, window.begin_index, window.end_index - 1,
                    mm_path.string());
      return;
    }
  }
  MutationMapWriter mm_writer{mm_path};

  auto ringmap_data = ringmap.data();
  auto const n_reads = static_cast<std::uint32_t>(ringmap_data.rows_size());
  assert(n_reads == window.assignments.size());

  auto const n_clusters = static_cast<std::uint8_t>(window.fractions.size());
  for (std::uint8_t cluster_index = 0; cluster_index < n_clusters;
       ++cluster_index) {
    auto mm_transcript = mm_writer.transcript(
        std::format("{}_c{}", mm_basename, cluster_index), transcript.sequence);
    for (std::uint32_t read_index = 0; read_index < n_reads; ++read_index) {
      if (window.assignments[read_index] != cluster_index) {
        continue;
      }

      auto read = ringmap_data.row(read_index);
      assert(read.is_valid());

      std::stringstream indices;
      for (auto index : read.modifiedIndices()) {
        indices << index << ',';
      }

      mm_transcript.add_read(read);
    }
  }
}

void merge_windows_and_add_window_results(
    std::vector<Window> const &windows,
    std::span<std::vector<unsigned>> const &windows_reads_indices,
    RingmapData const &ringmap_data, results::Transcript &transcript_result,
    unsigned window_size, std::size_t replicate_index, Args const &args) {

  std::vector<std::optional<std::uint32_t>> previous_overlapping_region_ends;

  auto min_windows_overlap = static_cast<std::uint32_t>(
      static_cast<double>(window_size) *
      static_cast<double>(args.min_windows_overlap()));

  auto windows_iter = std::cbegin(windows);
  auto windows_reads_indices_iter = std::cbegin(windows_reads_indices);
  while (windows_iter != std::cend(windows)) {
    auto const &window = *windows_iter;
    assert(window.weights.getClustersSize() <=
           std::numeric_limits<unsigned>::max());
    auto const n_clusters =
        static_cast<unsigned>(window.weights.getClustersSize());
    if (std::size(previous_overlapping_region_ends) < n_clusters) {
      previous_overlapping_region_ends.resize(n_clusters);
    }
    if (n_clusters > 0) {
      auto &previous_overlapping_region_end =
          previous_overlapping_region_ends[n_clusters - 1];
      auto result = handle_overlapping_regions(
          previous_overlapping_region_end, windows_iter, std::cend(windows),
          windows_reads_indices_iter, n_clusters, min_windows_overlap);

      if (result == HandleOverlappingRegionsResult::Continue) {
        continue;
      }
    }

    auto windows_and_reads_indices_range = make_windows_and_reads_indices_range(
        std::ranges::cbegin(windows), windows_iter, std::ranges::cend(windows),
        windows_reads_indices_iter, std::ranges::cend(windows_reads_indices),
        min_windows_overlap);

    auto const get_window_coverages = [windows_and_reads_indices_range,
                                       n_clusters,
                                       &ringmap_data](std::size_t begin_index,
                                                      std::size_t end_index) {
      auto const window_size = end_index - begin_index;
      std::vector<unsigned> coverages(window_size, 0u);
      {
        // The union of the reads of the merged windows (a read spans several
        // of them), marked in a bitmap rather than collected in a set: the
        // windows of a deep dataset hold 10^5 reads each.
        auto &&data = ringmap_data.data();
        std::vector<std::uint8_t> read_used(data.rows_size(), 0);
        std::vector<std::uint32_t> reads_indices;
        std::ranges::for_each(
            windows_and_reads_indices_range |
                std::views::filter([&](auto const &tuple) {
                  return std::get<1>(tuple).weights.getClustersSize() ==
                         n_clusters;
                }) |
                std::views::transform(
                    [](auto const &tuple) { return std::get<2>(tuple); }),
            [&](auto const &indices) {
              for (auto const read_index : indices) {
                assert(read_index < read_used.size());
                if (not read_used[read_index]) {
                  read_used[read_index] = 1;
                  reads_indices.push_back(read_index);
                }
              }
            });

        for (auto &&read_index : reads_indices) {
          auto &&row = data.row(read_index);
          auto const row_begin =
              std::max(row.begin_index(), static_cast<unsigned>(begin_index));
          auto const row_end =
              std::min(row.end_index(), static_cast<unsigned>(end_index));
          auto const row_size = static_cast<unsigned>(std::max(
              static_cast<int>(row_end) - static_cast<int>(row_begin), 0));

          ranges::for_each(coverages |
                               std::views::drop(row_begin - begin_index) |
                               std::views::take(row_size),
                           [](auto &&coverage) { ++coverage; });
        }
      }
      return coverages;
    };

    auto const add_result_window =
        [&transcript_result, replicate_index](results::Window &&result_window,
                                              std::size_t window_index_begin,
                                              std::size_t window_index_end) {
          if (transcript_result.windows[replicate_index])
            transcript_result.windows[replicate_index]->emplace_back(
                std::move(result_window));
          else
            transcript_result.windows[replicate_index].emplace(
                {std::move(result_window)});

          if (replicate_index == 0) {
            auto windows_size = std::size(*transcript_result.windows[0]);
            transcript_result.window_ranges.resize(windows_size);
            transcript_result.window_ranges[windows_size - 1] =
                results::WindowRange{.window_index_begin = window_index_begin,
                                     .window_index_end = window_index_end};
          }
        };

    auto const update_iters_and_region_helper =
        [&, windows_and_reads_indices_range]() {
          update_iters_and_region(windows_iter, windows_reads_indices_iter,
                                  windows_and_reads_indices_range,
                                  previous_overlapping_region_ends,
                                  min_windows_overlap);
        };

    auto filtered_windows =
        windows_and_reads_indices_range |
        std::views::filter([&](auto const &pair) {
          return std::get<1>(pair).weights.getClustersSize() == n_clusters;
        });

    if (n_clusters == 0) {
      if (args.report_uninformative()) {
        std::ranges::for_each(filtered_windows, [&](auto &&pair) {
          std::size_t window_index = std::get<0>(pair);
          auto &&window = std::get<1>(pair);
          auto const coverages = get_window_coverages(
              window.start_base, window.start_base + window.coverages.size());
          auto result_window =
              results::Window(window.start_base, window.weights, coverages);

          add_result_window(std::move(result_window), window_index,
                            window_index + 1);
        });
      }

      update_iters_and_region_helper();
      continue;
    }

    assert(n_clusters <= std::numeric_limits<std::uint8_t>::max());
    windows_merger::WindowsMerger windows_merger(
        static_cast<std::uint8_t>(n_clusters));
    auto const window_range_begin = std::get<0>(filtered_windows.front());
    auto const window_range_end = std::get<0>(filtered_windows.back()) + 1;
    assert(static_cast<std::ptrdiff_t>(window_range_end) -
               static_cast<std::ptrdiff_t>(window_range_begin) >=
           std::ranges::distance(filtered_windows));
    std::ranges::for_each(filtered_windows, [&](auto &&pair) {
      auto &&window = std::get<1>(pair);
      windows_merger.add_window(window.start_base, window.weights,
                                window.coverages);
    });

    auto const merged_window = windows_merger.merge();
    auto const coverages = get_window_coverages(merged_window.begin_index(),
                                                merged_window.end_index());
    auto result_window = results::Window(merged_window, coverages);
    add_result_window(std::move(result_window), window_range_begin,
                      window_range_end);

    update_iters_and_region_helper();
  }
}

inline static PtbaOnReplicate
ptba_on_replicate(std::size_t replicate_index, RingmapData const &ringmap_data,
                  Args const &args, results::Transcript &transcript_result,
                  WindowsInfo const &windows_info) {
  auto const n_windows = windows_info.n_windows;
  auto const window_size = windows_info.window_size;
  auto const window_offset = windows_info.window_offset;

  assert(n_windows > 0);
  std::vector<Window> windows(n_windows);
  if (n_windows > 1) {
    for (std::size_t window_index = 0; window_index < n_windows;
         ++window_index) {
      auto start_base = windows_info.get_start_base(window_index);

      windows[window_index].start_base = static_cast<std::uint32_t>(start_base);
    }
  } else {
    windows[0].start_base = 0;
  }

  std::vector<unsigned> windows_n_clusters(windows.size());
  tbb::parallel_for(0uz, windows.size(), [&](auto window_index) {
    auto const &window = windows[window_index];
    auto &window_n_clusters = windows_n_clusters[window_index];

    auto window_ringmap_data = ringmap_data.get_new_range(
        window.start_base, window.start_base + window_size);
    Ptba ptba(window_ringmap_data, args);

    auto const result = ptba.run();
    logger::on_debug_level(print_log_data, result.log_data, args, window,
                           window_index, window_size, transcript_result,
                           replicate_index);

    assert(result.significantIndices.size() <=
           std::numeric_limits<
               std::remove_reference_t<decltype(window_n_clusters)>>::max());
    window_n_clusters =
        static_cast<std::remove_reference_t<decltype(window_n_clusters)>>(
            result.significantIndices.size());

    if (args.create_eigengaps_plots()) {
      auto const [eigengaps_filename, perturbed_eigengaps_filename] = [&] {
        std::array<std::string, 2> filenames;
        auto const start_base = window.start_base + 1;
        auto const end_base = window.start_base + window_size;
        std::stringstream buf;
        buf << "window_" << start_base << '-' << end_base << "_eigengaps.txt";
        filenames[0] = buf.str();

        buf.str("");
        buf << "window_" << start_base << '-' << end_base
            << "_perturbed_eigengaps.txt";
        filenames[1] = buf.str();

        return filenames;
      }();

      auto const result_dir =
          fs::path(args.eigengaps_plots_root_dir()) /
          std::format("{}_{}", transcript_result.name, replicate_index + 1);
      fs::create_directory(result_dir);
      Ptba::dumpEigenGaps(result.eigenGaps,
                          (result_dir / eigengaps_filename).c_str());
      Ptba::dumpPerturbedEigenGaps(
          result.perturbedEigenGaps,
          (result_dir / perturbed_eigengaps_filename).c_str());
    }
  });

  assert(std::size(windows_n_clusters) == std::size(windows));
  return PtbaOnReplicate{
      .pre_collapsing_clusters = std::move(windows_n_clusters),
      .windows = std::move(windows),
      .window_size = window_size,
      .window_offset = window_offset,
  };
}

std::vector<PreCollapsingClusters> get_best_pre_collapsing_clusters(
    std::span<PtbaOnReplicate> ptba_on_replicate_results,
    std::string_view transcript_name) {
  auto const windows_size = std::size(ptba_on_replicate_results[0].windows);
  std::vector<unsigned> window_pre_collapsing_clusters(
      std::size(ptba_on_replicate_results));
  auto sorted_window_pre_collapsing_clusters = window_pre_collapsing_clusters;
  // Take the median number of clusters, in case of even number of
  // replicates take the lowest value of the two median values.
  auto median_index = (std::size(ptba_on_replicate_results) - 1) / 2;

  return std::views::iota(0uz, windows_size) |
         std::views::transform([&](std::size_t window_index) {
           std::ranges::copy(
               ptba_on_replicate_results |
                   std::views::transform(
                       [&](const auto &ptba_on_replicate_result) {
                         assert(std::size(ptba_on_replicate_result
                                              .pre_collapsing_clusters) >
                                window_index);
                         return ptba_on_replicate_result
                             .pre_collapsing_clusters[window_index];
                       }),
               std::ranges::begin(window_pre_collapsing_clusters));

           std::ranges::copy(
               window_pre_collapsing_clusters,
               std::ranges::begin(sorted_window_pre_collapsing_clusters));
           std::ranges::sort(sorted_window_pre_collapsing_clusters);
           unsigned n_clusters =
               sorted_window_pre_collapsing_clusters[median_index];

           logger::on_warn_level([&] {
             if (std::ranges::any_of(window_pre_collapsing_clusters,
                                     [&](auto replicate_n_clusters) {
                                       return replicate_n_clusters !=
                                              n_clusters;
                                     })) {
               std::string all_n_clusters =
                   std::format("[{}", window_pre_collapsing_clusters[0]);
               for (auto n_clusters :
                    window_pre_collapsing_clusters | std::views::drop(1)) {
                 std::format_to(std::back_inserter(all_n_clusters), ", {}",
                                n_clusters);
               }
               std::format_to(std::back_inserter(all_n_clusters), "]");
               logger::warn(
                   "On transcript {} window {} the number of "
                   "detected clusters are not the same across replicates ({}). "
                   "The number of clusters that is going to be used is {}.",
                   transcript_name, window_index + 1, all_n_clusters,
                   n_clusters);
             }
           });

           auto n_replicates =
               static_cast<float>(std::size(ptba_on_replicate_results));
           float confidence = static_cast<float>(std::ranges::count(
                                  window_pre_collapsing_clusters, n_clusters)) /
                              n_replicates;
           float heterogeneity =
               static_cast<float>(std::ranges::count_if(
                   window_pre_collapsing_clusters,
                   [](auto n_clusters) { return n_clusters > 1; })) /
               n_replicates;
           return PreCollapsingClusters{
               .n_clusters = n_clusters,
               .confidence = confidence,
               .heterogeneity = heterogeneity,
           };
         }) |
         std::ranges::to<std::vector>();
}

void handle_transcripts(
    std::vector<MutationMapTranscript const *> const &transcripts,
    std::vector<RingmapData *> const &ringmaps_data,
    std::optional<std::uint16_t> forced_window_length,
    results::Analysis &analysis_result, Args const &args,
    std::optional<std::ofstream> &raw_n_clusters_stream,
    std::mutex &raw_n_clusters_stream_mutex) {
  HandleTranscripts{
      .transcripts = transcripts,
      .ringmaps_data = ringmaps_data,
      .forced_window_length = forced_window_length,
      .analysis_result = analysis_result,
      .args = args,
      .raw_n_clusters_stream = raw_n_clusters_stream,
      .raw_n_clusters_stream_mutex = raw_n_clusters_stream_mutex,
      .use_logger = true,
  }(
      [&](auto replicate_index, auto const &ringmap_data,
          auto &transcript_result, auto const &windows_info) {
        return ptba_on_replicate(replicate_index, ringmap_data, args,
                                 transcript_result, windows_info);
      },
      [&](std::uint8_t n_clusters,
          std::vector<arma::mat> const &replicates_covariance,
          results::Transcript const &transcript, unsigned window_index) {
        GraphCut graphCut(replicates_covariance);
        return graphCut.run(
            n_clusters, args.soft_clustering_kmeans_iterations(), transcript,
            window_index, args.distance_warning_threshold());
      });
}

void add_detected_clusters_with_confidence(
    std::vector<WindowClustersWithConfidence>
        &detected_clusters_with_confidence,
    results::WindowRange const &region_range,
    std::vector<PreCollapsingClusters> const &pre_collapsing_clusters,
    WindowsInfo const &windows_info) {

  assert(region_range.window_index_begin <= std::size(pre_collapsing_clusters));
  assert(region_range.window_index_end <= std::size(pre_collapsing_clusters));
  auto &&region_window_clusters = std::ranges::subrange(
      std::ranges::next(
          std::ranges::cbegin(pre_collapsing_clusters),
          static_cast<std::ptrdiff_t>(region_range.window_index_begin)),
      std::ranges::next(
          std::ranges::cbegin(pre_collapsing_clusters),
          static_cast<std::ptrdiff_t>(region_range.window_index_end)));
  if (not region_window_clusters.empty()) {
    auto region_window_clusters_with_start_base =
        std::views::zip(region_window_clusters,
                        std::views::iota(region_range.window_index_begin,
                                         region_range.window_index_end) |
                            std::views::transform([&](auto window_index) {
                              return windows_info.get_start_base(window_index);
                            }));

    auto region_end_base = ([&](std::size_t start_base) {
      if (region_range.window_index_end > 0 and
          region_range.window_index_end > region_range.window_index_begin) {
        return std::min(
            start_base + windows_info.window_size,
            windows_info.get_start_base(region_range.window_index_end - 1) +
                windows_info.window_size);
      } else {
        return std::max(start_base, windows_info.get_start_base(
                                        region_range.window_index_begin));
      }
    });
    auto last_window_clusters = ([&]() {
      auto [first_window_clusters, start_base] =
          region_window_clusters_with_start_base.front();

      return WindowClustersWithConfidence{
          .n_clusters = first_window_clusters.n_clusters,
          .confidence = first_window_clusters.confidence,
          .heterogeneity = first_window_clusters.heterogeneity,
          .start_base = std::max(
              start_base,
              windows_info.get_start_base(region_range.window_index_begin)),
          .end_base = region_end_base(start_base),
      };
    })();

    std::ranges::for_each(
        region_window_clusters_with_start_base | std::views::drop(1),
        [&](const auto &pair) {
          auto &&[window_clusters, start_base] = pair;
          if (last_window_clusters != window_clusters) {
            detected_clusters_with_confidence.push_back(last_window_clusters);
            last_window_clusters.n_clusters = window_clusters.n_clusters;
            last_window_clusters.confidence = window_clusters.confidence;
            last_window_clusters.heterogeneity = window_clusters.heterogeneity;
            last_window_clusters.start_base = start_base;
          }

          last_window_clusters.end_base = region_end_base(start_base);
        });
    detected_clusters_with_confidence.push_back(last_window_clusters);
  }
}

unsigned get_min_median_window_size(
    std::span<RingmapData const *const> ringmaps_data) noexcept {
  std::map<unsigned, std::size_t> read_sizes;
  std::optional<unsigned> min_median;

  for (auto ringmap_data_ptr : ringmaps_data) {
    auto const &ringmap_data = *ringmap_data_ptr;
    read_sizes.clear();

    for (auto &&rows = ringmap_data.data().rows(); auto const &row : rows) {
      assert(row.end_index() >= row.begin_index());
      auto read_size = row.end_index() - row.begin_index();

      if (auto read_size_iter = read_sizes.find(read_size);
          read_size_iter == std::ranges::end(read_sizes)) {
        read_sizes.insert({read_size, 1uz});
      } else {
        ++read_size_iter->second;
      }
    }

    auto ringmap_median = ([&] -> std::optional<unsigned> {
      auto half_reads_size = ringmap_data.data().rows_size() / 2;
      std::size_t acc_read_sizes = 0;
      for (auto const &[read_size, count] : read_sizes) {
        acc_read_sizes += count;
        if (half_reads_size <= acc_read_sizes) {
          return read_size;
        }
      }
      return std::nullopt;
    })();
    if (ringmap_median.has_value()) {
      if (min_median.has_value()) {
        min_median = std::min(*min_median, *ringmap_median);
      } else {
        min_median = *ringmap_median;
      }
    }
  }

  return min_median.value_or(0u);
}

WindowsInfoAllWindowSizes
get_windows_info(std::span<RingmapData const *const> ringmaps_data,
                 std::optional<std::uint16_t> forced_window_length,
                 Args const &args) noexcept {
  auto const &first_ringmap_data = *ringmaps_data[0];
  auto const transcript_size = first_ringmap_data.data().cols_size();

  auto reduce_window_size = [](auto &window_size, unsigned max_window_size) {
    if (window_size > max_window_size) {
      logger::warn("Window size reduced from {} to {}, which is the lowest of "
                   "the maximum read length across replicates",
                   window_size, max_window_size);
      window_size = max_window_size;
    }
  };

  std::vector<unsigned> window_sizes;
  if (forced_window_length.has_value()) {
    window_sizes.push_back(static_cast<unsigned>(*forced_window_length));
  } else if (auto const &window_size_fraction_transcript_sizes =
                 args.window_size_fraction_transcript_size();
             std::size(window_size_fraction_transcript_sizes) > 1 or
             (not std::empty(window_size_fraction_transcript_sizes) and
              window_size_fraction_transcript_sizes[0] > 0.)) {
    auto max_window_size = get_min_max_read_size(ringmaps_data);
    window_sizes.reserve(std::size(window_size_fraction_transcript_sizes));
    std::ranges::transform(
        window_size_fraction_transcript_sizes, std::back_inserter(window_sizes),
        [&](auto window_size_fraction_transcript_size) {
          auto window_size = static_cast<unsigned>(
              std::min(window_size_fraction_transcript_size, 1.) *
              static_cast<double>(transcript_size));

          reduce_window_size(window_size, max_window_size);
          return window_size;
        });
  } else {
    auto const &window_size_maybe_fractions = args.window_size();
    window_sizes.reserve(std::size(window_size_maybe_fractions));
    std::optional<double> min_median_read_size;
    std::optional<unsigned> max_window_size;

    std::ranges::transform(
        window_size_maybe_fractions, std::back_inserter(window_sizes),
        [&](auto window_size_maybe_fraction) {
          if (window_size_maybe_fraction <= 1.) {
            if (not min_median_read_size.has_value()) {
              min_median_read_size = static_cast<double>(
                  get_min_median_window_size(ringmaps_data));
            }
            auto window_size = static_cast<unsigned>(
                *min_median_read_size * window_size_maybe_fraction);
            reduce_window_size(window_size, transcript_size);
            return window_size;
          } else {
            if (not max_window_size.has_value()) {
              max_window_size = get_min_max_read_size(ringmaps_data);
            }
            auto window_size =
                static_cast<unsigned>(std::round(window_size_maybe_fraction));
            reduce_window_size(window_size, *max_window_size);
            return window_size;
          }
        });
  }

  auto window_offset = [&] -> WindowOffset {
    auto &&window_shift_maybe_fractions = args.window_shift();
    assert(not std::empty(window_shift_maybe_fractions));
    if (std::size(window_shift_maybe_fractions) == 1) {
      if (window_shift_maybe_fractions[0] < 1.) {
        auto get_integral_offset = [&](unsigned window_size) {
          return std::max(
              1u, static_cast<unsigned>(static_cast<double>(window_size) *
                                        window_shift_maybe_fractions[0]));
        };

        if (std::size(window_sizes) == 1) {
          return window_offset::Single(get_integral_offset(window_sizes[0]));
        } else {
          return window_offset::Multiple{
              .value = window_sizes |
                       std::views::transform(get_integral_offset) |
                       std::ranges::to<std::vector>(),
          };
        }
      } else {
        return window_offset::Single{.value = static_cast<unsigned>(std::round(
                                         window_shift_maybe_fractions[0]))};
      }
    } else {
      assert(std::size(window_shift_maybe_fractions) ==
             std::size(window_sizes));
      auto offsets =
          std::views::zip(window_sizes, window_shift_maybe_fractions) |
          std::views::transform([&](auto &&tuple) {
            auto [window_size, window_shift_maybe_fraction] = tuple;
            if (window_shift_maybe_fraction < 1.) {
              return std::max(
                  1u, static_cast<unsigned>(static_cast<double>(window_size) *
                                            window_shift_maybe_fraction));
            } else {
              return static_cast<unsigned>(
                  std::round(window_shift_maybe_fraction));
            }
          }) |
          std::ranges::to<std::vector>();

      return window_offset::Multiple{
          .value = std::move(offsets),
      };
    }
  }();

  std::visit(
      [&](auto &window_offset) {
        using window_offset_t = std::remove_cvref_t<decltype(window_offset)>;
        if constexpr (std::is_same_v<window_offset_t, window_offset::Single>) {
          std::ranges::sort(window_sizes);
          auto removed_range = std::ranges::unique(window_sizes);
          window_sizes.erase(removed_range.begin(), removed_range.end());
        } else if constexpr (std::is_same_v<window_offset_t,
                                            window_offset::Multiple>) {
          auto window_sizes_iter = std::ranges::begin(window_sizes);
          auto window_sizes_end = std::ranges::end(window_sizes);
          auto window_offsets_iter = std::ranges::begin(window_offset.value);
          auto window_offsets_end = std::ranges::end(window_offset.value);

          while (window_sizes_iter < window_sizes_end) {
            auto &window_size = *window_sizes_iter;
            auto &window_offset = *window_offsets_iter;

            auto range = std::views::zip(
                std::ranges::subrange(std::next(window_sizes_iter),
                                      window_sizes_end),
                std::ranges::subrange(std::next(window_offsets_iter),
                                      window_offsets_end));
            auto other_occurrence_iter =
                std::ranges::find_if(range, [&](auto &&tuple) {
                  auto [cur_window_size, cur_window_offset] = tuple;
                  return cur_window_size == window_size and
                         cur_window_offset == window_offset;
                });

            if (other_occurrence_iter != std::ranges::end(range)) {
              --window_sizes_end;
              --window_offsets_end;

              std::swap(window_size, *window_sizes_end);
              std::swap(window_offset, *window_offsets_end);
            } else {
              ++window_sizes_iter;
              ++window_offsets_iter;
            }
          }

          if (window_sizes_end != std::ranges::end(window_sizes)) {
            window_sizes.erase(window_sizes_end,
                               std::ranges::end(window_sizes));
            window_offset.value.erase(window_offsets_end,
                                      std::ranges::end(window_offset.value));
          }
        } else {
          static_assert(false);
        }
      },
      window_offset);

  return WindowsInfoAllWindowSizes::from_sizes_and_offset(
      transcript_size, std::move(window_sizes), std::move(window_offset));
}

NWindowsAndPreciseOffsets
get_n_windows_and_precise_offsets(std::size_t transcript_size,
                                  std::span<const unsigned> window_sizes,
                                  WindowOffset const &window_offset) {
  std::vector<std::size_t> all_n_windows;
  std::vector<double> window_precise_offsets;

  all_n_windows.reserve(std::size(window_sizes));
  window_precise_offsets.reserve(std::size(window_sizes));

  auto inner = [&](unsigned window_size, unsigned window_offset) {
    assert(window_size <= transcript_size);

    std::size_t n_windows = (transcript_size - window_size) / window_offset + 1;
    if (n_windows * window_offset + window_size < transcript_size)
      ++n_windows;

    double window_precise_offset;
    if (n_windows > 1) {
      window_precise_offset =
          static_cast<double>(transcript_size - window_size) /
          static_cast<double>(n_windows - 1);
    } else {
      window_precise_offset = 0.;
    }

    all_n_windows.push_back(n_windows);
    window_precise_offsets.push_back(window_precise_offset);
  };

  std::visit(
      [&](auto const &window_offset) {
        using window_offset_t = std::remove_cvref_t<decltype(window_offset)>;
        if constexpr (std::is_same_v<window_offset_t, window_offset::Single>) {
          for (auto window_size : window_sizes) {
            inner(window_size, window_offset.value);
          }
        } else if constexpr (std::is_same_v<window_offset_t,
                                            window_offset::Multiple>) {
          assert(std::size(window_sizes) == std::size(window_offset.value));
          for (auto [window_size, window_offset] :
               std::views::zip(window_sizes, window_offset.value)) {
            inner(window_size, window_offset);
          }
        } else {
          static_assert(false);
        }
      },
      window_offset);

  return NWindowsAndPreciseOffsets{
      .all_n_windows = std::move(all_n_windows),
      .window_precise_offsets = std::move(window_precise_offsets),
  };
}

unsigned get_min_max_read_size(
    std::span<RingmapData const *const> ringmaps_data) noexcept {
  return std::ranges::fold_left(
             ringmaps_data | std::views::transform([&](auto ringmap_data) {
               return std::ranges::fold_left(
                   ringmap_data->data().rows() |
                       std::views::transform([](auto &&row) {
                         return row.end_index() - row.begin_index();
                       }),
                   0u, [](unsigned a, unsigned b) { return std::max(a, b); });
             }),
             std::nullopt,
             [](std::optional<unsigned> acc,
                unsigned value) -> std::optional<unsigned> {
               if (acc.has_value()) {
                 return std::min(*acc, value);
               } else {
                 return value;
               }
             })
      .value_or(0);
}

double get_pre_collapsing_clusters_mean(
    PtbaOnReplicate const &ptba_on_replicate,
    std::span<const PreCollapsingClusters> pre_collapsing_clusters,
    std::vector<std::uint16_t> &bases_clusters_buffer,
    std::vector<std::uint16_t> &bases_count_buffer) noexcept {
  auto const window_size = ptba_on_replicate.window_size;

  auto begin_base_index = ptba_on_replicate.windows[0].start_base;
  auto end_base_index =
      ptba_on_replicate.windows[std::size(ptba_on_replicate.windows) - 1]
          .start_base +
      window_size;

  auto buffers_size =
      static_cast<std::size_t>(end_base_index - begin_base_index);
  bases_clusters_buffer.assign(buffers_size, static_cast<std::uint16_t>(0));
  bases_count_buffer.assign(buffers_size, static_cast<std::uint16_t>(0));

  auto const &windows = ptba_on_replicate.windows;
  assert(!std::empty(windows));
  assert(std::size(windows) == std::size(pre_collapsing_clusters));

  for (auto &&[window, window_pre_collapsing_clusters] :
       std::views::zip(windows, pre_collapsing_clusters)) {
    auto const n_clusters = window_pre_collapsing_clusters.n_clusters;

    auto window_view = std::views::drop(window.start_base - begin_base_index) |
                       std::views::take(window_size);
    for (auto &acc_n_clusters : bases_clusters_buffer | window_view) {
      acc_n_clusters += n_clusters;
    }
    for (auto &count : bases_count_buffer | window_view) {
      ++count;
    }
  }

  auto sum = std::ranges::fold_left(
      std::views::zip(bases_clusters_buffer, bases_count_buffer) |
          std::views::transform([](auto &&tuple) {
            auto &&[total_n_clusters, count] = tuple;
            if (count == 0) {
              return 0.;
            }

            return static_cast<double>(total_n_clusters) /
                   static_cast<double>(count);
          }),
      0., std::plus{});

  return sum / static_cast<double>(buffers_size);
}

std::vector<unsigned> get_supported_windows_n_clusters(
    std::span<const PreCollapsingClusters> pre_collapsing_clusters,
    Args const &args) {
  auto windows_n_clusters =
      pre_collapsing_clusters |
      std::views::transform([](auto const &window_pre_collapsing_clusters) {
        return window_pre_collapsing_clusters.n_clusters;
      }) |
      std::ranges::to<std::vector>();
  auto const min_run =
      static_cast<std::size_t>(args.max_collapsing_windows()) + 1;
  if (min_run <= 1 or std::empty(windows_n_clusters)) {
    return windows_n_clusters;
  }

  // A window keeps the highest number k such that it belongs to a run of at
  // least min_run consecutive windows with k clusters or more.
  auto const n_windows = std::size(windows_n_clusters);
  std::vector<unsigned> supported(n_windows, 0u);
  auto const highest = std::ranges::max(windows_n_clusters);
  for (unsigned level = 1; level <= highest; ++level) {
    for (std::size_t begin = 0; begin < n_windows;) {
      if (windows_n_clusters[begin] < level) {
        ++begin;
        continue;
      }
      auto end = begin;
      while (end < n_windows and windows_n_clusters[end] >= level) {
        ++end;
      }
      if (end - begin >= min_run) {
        std::fill(
            std::next(std::begin(supported),
                      static_cast<std::ptrdiff_t>(begin)),
            std::next(std::begin(supported), static_cast<std::ptrdiff_t>(end)),
            level);
      }
      begin = end;
    }
  }
  return supported;
}
