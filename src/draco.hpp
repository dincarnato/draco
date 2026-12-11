#pragma once

#include "concepts.hpp"
#include "fmt/ostream.h"
#include "logger.hpp"
#include "mutation_map_transcript.hpp"
#include "results/analysis.hpp"
#include "results/transcript.hpp"
#include "utils.hpp"
#include "weighted_clusters.hpp"
#include "window_clusters_with_confidence.hpp"

#include <algorithm>
#include <armadillo>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <iterator>
#include <mutex>
#include <oneapi/tbb/parallel_for.h>
#include <optional>
#include <ranges>
#include <span>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

struct Window {
  std::uint32_t start_base;
  WeightedClusters weights;
  std::vector<unsigned> coverages;
};

class RingmapData;

namespace results {
struct Transcript;
} // namespace results

struct Args;

void handle_transcripts(
    std::vector<MutationMapTranscript const *> const &transcripts,
    std::vector<RingmapData *> const &ringmapsData,
    std::optional<std::uint16_t> forced_window_length,
    results::Analysis &analysisResult, Args const &args,
    std::optional<std::ofstream> &raw_n_clusters_stream,
    std::mutex &raw_n_clusters_stream_mutex);

void merge_windows_and_add_window_results(
    std::vector<Window> const &windows,
    std::span<std::vector<unsigned>> const &windows_reads_indices,
    RingmapData const &ringmap_data, results::Transcript &transcript_result,
    unsigned window_size, std::size_t replicate_index, Args const &args);

template <typename WRII, std::sentinel_for<WRII> S>
  requires std::input_or_output_iterator<WRII> and
           std::same_as<typename WRII::value_type, std::vector<std::uint32_t>>
inline auto make_windows_and_reads_indices_range(
    std::vector<Window>::const_iterator windows_iter_begin,
    std::vector<Window>::const_iterator windows_iter,
    std::vector<Window>::const_iterator windows_iter_end,
    WRII windows_reads_indices_iter, S windows_reads_indices_iter_end,
    std::uint32_t min_windows_overlap) {
  auto const n_clusters = windows_iter->weights.getClustersSize();
  auto const window_size = windows_iter->weights.getElementsSize();

  auto zip = std::views::zip(
      std::views::iota(static_cast<std::size_t>(std::ranges::distance(
                           windows_iter_begin, windows_iter)),
                       static_cast<std::size_t>(std::ranges::distance(
                           windows_iter_begin, windows_iter_end))),
      std::ranges::subrange(windows_iter, windows_iter_end),
      std::ranges::subrange(windows_reads_indices_iter,
                            windows_reads_indices_iter_end));

  auto zip_maybe_end = std::ranges::end(zip);
  auto last_same_clusters_start_base = windows_iter->start_base;
  assert(std::ranges::begin(zip) != std::ranges::end(zip));
  for (auto zip_iter = std::ranges::next(std::ranges::begin(zip)),
            zip_end = std::ranges::end(zip);
       zip_iter != zip_end; ++zip_iter) {
    auto const &window = std::get<1>(*zip_iter);

    // Consecutive windows with the same number of clusters always belong
    // to the same region. A window with the same number of clusters that
    // comes after one or more windows with a different number is merged
    // only when it overlaps the last merged window by at least
    // min_windows_overlap bases (and by at least one base: windows that
    // merely touch, or with a gap between them, never form a region). A
    // window with a different number of clusters that overlaps the last
    // merged one by min_windows_overlap bases or fewer ends the search,
    // since no later window can overlap it enough.
    auto const last_end = last_same_clusters_start_base + window_size;
    bool const contiguous = zip_maybe_end == std::ranges::end(zip);
    bool const mergeable =
        contiguous or
        last_end >= window.start_base + std::max(min_windows_overlap, 1u);
    bool const too_far = last_end <= window.start_base + min_windows_overlap;

    auto last_window_clusters = window.weights.getClustersSize();
    if (last_window_clusters == n_clusters and mergeable) {
      last_same_clusters_start_base = window.start_base;
      zip_maybe_end = std::ranges::end(zip);
    } else {
      if (zip_maybe_end == std::ranges::end(zip)) {
        zip_maybe_end = std::next(zip_iter);
      }

      if (n_clusters == 0 or too_far or not mergeable) {
        break;
      }
    }
  }

  return std::ranges::subrange(std::ranges::begin(zip), zip_maybe_end);
}

template <typename WRII, typename R>
  requires std::input_or_output_iterator<WRII> and
           std::same_as<typename WRII::value_type,
                        std::vector<unsigned int>> and
           std::ranges::range<R> and
           std::same_as<
               std::ranges::range_value_t<R>,
               std::tuple<std::size_t, Window, std::vector<unsigned int>>>
void update_iters_and_region(
    typename std::vector<Window>::const_iterator &window_iter,
    WRII &window_reads_indices_iter, R windows_and_reads_indices_range,
    std::vector<std::optional<std::uint32_t>> &previous_overlapping_region_ends,
    unsigned min_windows_overlap) {
  auto const n_clusters = window_iter->weights.getClustersSize();
  auto const window_size = window_iter->weights.getElementsSize();

  auto const end_iter = std::ranges::end(windows_and_reads_indices_range);
  auto last_same_clusters_size_iter =
      std::ranges::begin(windows_and_reads_indices_range);
  assert(std::get<1>(*last_same_clusters_size_iter).weights.getClustersSize() ==
         n_clusters);

  std::ptrdiff_t region_size;
  decltype(last_same_clusters_size_iter) first_different_clusters_size_iter;
  if (last_same_clusters_size_iter == end_iter) {
    region_size = 0;
    first_different_clusters_size_iter = end_iter;
  } else {
    region_size = 1;
    first_different_clusters_size_iter =
        std::ranges::next(last_same_clusters_size_iter);
  }
  for (; first_different_clusters_size_iter != end_iter;
       ++last_same_clusters_size_iter, ++first_different_clusters_size_iter,
       ++region_size) {
    auto const &first_different_clusters_size =
        *first_different_clusters_size_iter;
    if (std::get<1>(first_different_clusters_size).weights.getClustersSize() !=
        n_clusters) {
      break;
    }
  }
  assert(std::get<1>(*last_same_clusters_size_iter).weights.getClustersSize() ==
         n_clusters);

  // Every window of the range with this number of clusters was merged into
  // the region just added, including those beyond the leading run of
  // consecutive windows (the ones the iterators are advanced past). Record
  // the start of the last one, so that the main loop skips the merged
  // windows it reaches later instead of starting a second region that ends
  // where this one ends.
  if (n_clusters > 0 and first_different_clusters_size_iter !=
                             std::end(windows_and_reads_indices_range)) {
    std::optional<std::uint32_t> last_merged_start_base;
    for (auto const &tuple : windows_and_reads_indices_range) {
      auto const &window = std::get<1>(tuple);
      if (window.weights.getClustersSize() == n_clusters) {
        last_merged_start_base = window.start_base;
      }
    }
    assert(last_merged_start_base.has_value());
    previous_overlapping_region_ends[n_clusters - 1] = last_merged_start_base;
  }
  (void)window_size;
  (void)min_windows_overlap;

  window_iter += region_size;
  window_reads_indices_iter += region_size;
};

struct PtbaOnReplicate {
  std::vector<unsigned> pre_collapsing_clusters;
  std::vector<Window> windows;
  unsigned int window_size;
  unsigned int window_offset;
};

struct PreCollapsingClusters {
  unsigned n_clusters;
  float confidence;
  float heterogeneity;

  bool operator==(const PreCollapsingClusters &other) const noexcept {
    return n_clusters == other.n_clusters && confidence == other.confidence &&
           heterogeneity == other.heterogeneity;
  }

  bool operator==(const WindowClustersWithConfidence
                      &window_clusters_with_confidence) const noexcept {
    return n_clusters == window_clusters_with_confidence.n_clusters &&
           confidence == window_clusters_with_confidence.confidence &&
           heterogeneity == window_clusters_with_confidence.heterogeneity;
  }
};

std::vector<PreCollapsingClusters> get_best_pre_collapsing_clusters(
    std::span<PtbaOnReplicate> ptba_on_replicate_results,
    std::string_view transcript_name);

void set_uninformative_clusters_to_surrounding(
    std::vector<unsigned> &windows_n_clusters,
    std::vector<std::optional<unsigned>> const
        &windows_max_clusters_constraints) noexcept(false);

void collapse_outlayer_clusters(std::vector<unsigned> &windows_n_clusters,
                                std::vector<std::optional<unsigned>> const
                                    &windows_max_clusters_constraints,
                                Args const &args) noexcept(false);

void assign_reads_to_clusters(
    results::Window &window,
    RingmapData::clusters_assignment_type &&clusters_assignment,
    RingmapData const &ringmap, RingmapData const &filteredRingmap);

/// Writes the reads of a region, by cluster, in an MM file of
/// `assignments_dump_directory`. A file of `protected_files` (the files named
/// on the command line) is never written over: the dump is then left out
/// with an error in the log.
void dump_assignments(results::Transcript const &transcript,
                      results::Window &window, RingmapData const &ringmap,
                      std::optional<std::size_t> replicate_index,
                      std::string_view assignments_dump_directory,
                      std::span<std::filesystem::path const> protected_files);

struct NWindowsAndPreciseOffsets {
  std::vector<std::size_t> all_n_windows;
  std::vector<double> window_precise_offsets;
};

namespace window_offset {
struct Single {
  unsigned value;
};

struct Multiple {
  std::vector<unsigned> value;
};
} // namespace window_offset

using WindowOffset =
    std::variant<window_offset::Single, window_offset::Multiple>;

NWindowsAndPreciseOffsets
get_n_windows_and_precise_offsets(std::size_t transcript_size,
                                  std::span<const unsigned> window_sizes,
                                  WindowOffset const &window_offset);

struct WindowsInfo {
  std::size_t transcript_size;
  unsigned window_size;
  unsigned window_offset;
  std::size_t n_windows;
  double window_precise_offset;

  constexpr std::size_t
  get_start_base(std::size_t window_index) const noexcept {
    if (n_windows == 0) {
      return 0;
    }

    auto start_base = static_cast<std::size_t>(
        std::round(static_cast<double>(window_index) * window_precise_offset));
    if (start_base + window_size > transcript_size)
      start_base = transcript_size - window_size;

    return start_base;
  }
};

struct WindowsInfoAllWindowSizes {
  std::size_t transcript_size;
  std::vector<unsigned> window_sizes;
  WindowOffset window_offset;
  std::vector<std::size_t> all_n_windows;
  std::vector<double> window_precise_offsets;

  static constexpr WindowsInfoAllWindowSizes
  from_sizes_and_offset(std::size_t transcript_size,
                        std::vector<unsigned> &&window_sizes,
                        WindowOffset &&window_offset) noexcept {
    auto n_windows_and_precise_offset = get_n_windows_and_precise_offsets(
        transcript_size, window_sizes, window_offset);

    return WindowsInfoAllWindowSizes{
        .transcript_size = transcript_size,
        .window_sizes = std::move(window_sizes),
        .window_offset = std::move(window_offset),
        .all_n_windows = std::move(n_windows_and_precise_offset.all_n_windows),
        .window_precise_offsets =
            std::move(n_windows_and_precise_offset.window_precise_offsets),
    };
  }

  constexpr WindowsInfo
  window_size_info(std::size_t window_size_index) const noexcept {
    auto window_size = window_sizes[window_size_index];
    auto window_offset = std::visit(
        [&](auto const &window_offset) {
          using window_offset_t = std::remove_cvref_t<decltype(window_offset)>;
          if constexpr (std::is_same_v<window_offset_t,
                                       window_offset::Single>) {
            return window_offset.value;
          } else if constexpr (std::is_same_v<window_offset_t,
                                              window_offset::Multiple>) {
            return window_offset.value[window_size_index];
          } else {
            static_assert(false);
          }
        },
        this->window_offset);
    auto n_windows = all_n_windows[window_size_index];
    auto window_precise_offset = window_precise_offsets[window_size_index];

    return WindowsInfo{
        .transcript_size = transcript_size,
        .window_size = window_size,
        .window_offset = window_offset,
        .n_windows = n_windows,
        .window_precise_offset = window_precise_offset,
    };
  }
};

void add_detected_clusters_with_confidence(
    std::vector<WindowClustersWithConfidence>
        &detected_clusters_with_confidence,
    results::WindowRange const &region_range,
    std::vector<PreCollapsingClusters> const &pre_collapsing_clusters,
    WindowsInfo const &window_info);

WindowsInfoAllWindowSizes
get_windows_info(std::span<RingmapData const *const> ringmaps_data,
                 std::optional<std::uint16_t> forced_window_length,
                 Args const &args) noexcept;

template <typename R>
  requires std::ranges::range<R> and std::same_as<std::ranges::range_value_t<R>,
                                                  std::span<const unsigned int>>
void output_raw_n_clusters(std::ofstream &raw_n_clusters_stream,
                           std::mutex &raw_n_clusters_stream_mutex,
                           unsigned int window_size,
                           std::vector<Window> const &windows,
                           R &&replicates_windows_n_clusters,
                           results::Transcript &transcript_result) {
  assert(std::ranges::all_of(
      replicates_windows_n_clusters, [&](auto replicate_windows_n_clusters) {
        return std::size(windows) == std::size(replicate_windows_n_clusters);
      }));

  std::lock_guard<std::mutex> lock(raw_n_clusters_stream_mutex);

  for (auto &&[window_index, window] :
       std::views::zip(std::views::iota(0uz), windows)) {
    fmt::print(raw_n_clusters_stream, "{}\t{}\t{}\t{}", transcript_result.name,
               window.start_base, window.start_base + window_size, window_size);
    for (auto replicate_windows_n_clusters : replicates_windows_n_clusters) {
      fmt::print(raw_n_clusters_stream, "\t{}",
                 replicate_windows_n_clusters[window_index]);
    }
    fmt::println(raw_n_clusters_stream, "");
  }
}

/// Number of clusters of every window as the selection of the window length
/// sees it: the highest number k such that the window belongs to a run of at
/// least --maxIgnoreWins + 1 consecutive windows with k clusters or more (0
/// when there is none). With --maxIgnoreWins 0 these are the numbers of the
/// windows.
std::vector<unsigned> get_supported_windows_n_clusters(
    std::span<const PreCollapsingClusters> pre_collapsing_clusters,
    Args const &args);

/// Score of a window length: every base takes the highest number of clusters
/// of the windows covering it (0 when none of them has clusters), and the
/// score is the mean over the bases spanned by the windows. (It used to be
/// the mean over the bases of the mean number of clusters of the windows
/// covering each base, the windows that could not be analysed, too few
/// reads, counting as zero: a length was penalised for its skipped windows
/// whatever the others found, and a base seen with two conformations by one
/// window and one by its neighbours counted for less than two.)
template <typename R>
  requires std::ranges::range<R> and
           std::same_as<std::ranges::range_value_t<R>, unsigned>
double get_windows_max_clusters_mean(
    PtbaOnReplicate const &ptba_on_replicate, R &&windows_n_clusters,
    std::vector<std::uint16_t> &bases_clusters_buffer) noexcept {
  auto const window_size = ptba_on_replicate.window_size;
  auto const &windows = ptba_on_replicate.windows;
  assert(!std::empty(windows));
  assert(std::size(windows) == std::size(windows_n_clusters));

  auto begin_base_index = windows[0].start_base;
  auto end_base_index =
      windows[std::size(windows) - 1].start_base + window_size;

  auto buffers_size =
      static_cast<std::size_t>(end_base_index - begin_base_index);
  bases_clusters_buffer.assign(buffers_size, static_cast<std::uint16_t>(0));

  for (auto &&[window, n_clusters] :
       std::views::zip(windows, windows_n_clusters)) {
    auto const clipped_n_clusters =
        static_cast<std::uint16_t>(std::min<unsigned>(
            n_clusters, std::numeric_limits<std::uint16_t>::max()));
    for (auto &base_n_clusters :
         bases_clusters_buffer |
             std::views::drop(window.start_base - begin_base_index) |
             std::views::take(window_size)) {
      base_n_clusters = std::max(base_n_clusters, clipped_n_clusters);
    }
  }

  auto sum = std::ranges::fold_left(
      bases_clusters_buffer, 0.,
      [](double acc, std::uint16_t n_clusters) { return acc + n_clusters; });
  return sum / static_cast<double>(buffers_size);
}

/// What decides between the window lengths of a transcript: the score
/// (get_windows_max_clusters_mean with the --maxIgnoreWins requirement),
/// then the same score on the numbers of the single windows, then the
/// longest length, then the largest offset. True when `a` is worse than `b`.
struct WindowLengthScore {
  double score;
  double single_windows_score;
  unsigned window_size;
  unsigned window_offset;
};

inline bool worse_window_length(WindowLengthScore const &a,
                                WindowLengthScore const &b) noexcept {
  return std::tuple(a.score, a.single_windows_score, a.window_size,
                    a.window_offset) <
         std::tuple(b.score, b.single_windows_score, b.window_size,
                    b.window_offset);
}

enum class RedundantPatterns {
  AllZeros,
  Redundant,
  NotRedundant,
};

struct HandleTranscripts {
  std::vector<MutationMapTranscript const *> const &transcripts;
  std::vector<RingmapData *> const &ringmaps_data;
  std::optional<std::uint16_t> forced_window_length;
  results::Analysis &analysis_result;
  Args const &args;
  std::optional<std::ofstream> &raw_n_clusters_stream;
  std::mutex &raw_n_clusters_stream_mutex;
  bool use_logger;

protected:
  /**
   * Returns the windows information related to the window size with the
   * highest score (see get_windows_max_clusters_mean), the longest one on a
   * tie.
   */
  std::optional<std::tuple<std::vector<PreCollapsingClusters>, WindowsInfo,
                           std::vector<PtbaOnReplicate>>>
  get_best_windows_info_data(
      InvocableR<PtbaOnReplicate, std::size_t, RingmapData const &,
                 results::Transcript &, WindowsInfo const &> auto
          &&ptba_on_replicate,
      results::Transcript &transcript_result) {
    auto const &first_transcript = *transcripts[0];
    auto windows_info_all_window_sizes =
        get_windows_info(ringmaps_data, forced_window_length, args);

    auto n_window_sizes = std::size(windows_info_all_window_sizes.window_sizes);
    std::vector<std::vector<PreCollapsingClusters>> all_pre_collapsing_clusters(
        n_window_sizes);
    std::vector<std::vector<PtbaOnReplicate>> all_ptba_on_replicate_results(
        n_window_sizes);
    tbb::parallel_for(0uz, n_window_sizes, [&](auto window_size_index) {
      auto windows_info =
          windows_info_all_window_sizes.window_size_info(window_size_index);

      auto ptba_on_replicate_results =
          std::vector<PtbaOnReplicate>(std::size(transcripts));
      tbb::parallel_for(
          0uz, std::size(transcripts), [&](std::size_t replicate_index) {
            auto const &ringmap_data = *ringmaps_data[replicate_index];
            ptba_on_replicate_results[replicate_index] = ptba_on_replicate(
                replicate_index, ringmap_data, transcript_result, windows_info);
          });

      if (raw_n_clusters_stream) {
        auto const &first_ptba_on_replicate_result =
            ptba_on_replicate_results[0];
        output_raw_n_clusters(
            *raw_n_clusters_stream, raw_n_clusters_stream_mutex,
            first_ptba_on_replicate_result.window_size,
            first_ptba_on_replicate_result.windows,
            ptba_on_replicate_results |
                std::views::transform(
                    [&](auto const &ptba_on_replicate_result) {
                      return std::span(
                          ptba_on_replicate_result.pre_collapsing_clusters);
                    }),
            transcript_result);
        return;
      }

      if (std::ranges::any_of(
              ptba_on_replicate_results | std::views::drop(1),
              [&](auto &ptba_on_replicate_result) {
                return std::size(ptba_on_replicate_result.windows) !=
                           std::size(ptba_on_replicate_results[0].windows) or
                       ptba_on_replicate_result.window_size !=
                           ptba_on_replicate_results[0].window_size;
              })) {
        bail("the number of windows for transcript {} is incoherent",
             first_transcript.getId());
      };

      auto const pre_collapsing_clusters = get_best_pre_collapsing_clusters(
          ptba_on_replicate_results, first_transcript.getId());

      all_pre_collapsing_clusters[window_size_index] =
          std::move(pre_collapsing_clusters);
      all_ptba_on_replicate_results[window_size_index] =
          std::move(ptba_on_replicate_results);
    });

    if (raw_n_clusters_stream) {
      return std::nullopt;
    }

    auto best_window_size_index = [&] {
      if (std::size(all_pre_collapsing_clusters) > 1) {
        std::vector<std::uint16_t> bases_clusters_buffer;

        return std::get<0>(std::ranges::max(
            std::views::zip(std::views::iota(0uz),
                            all_ptba_on_replicate_results,
                            all_pre_collapsing_clusters) |
                std::views::transform([&](auto &&tuple) {
                  auto &&[window_size_index, ptba_on_replicate_results,
                          pre_collapsing_clusters] = tuple;
                  assert(not std::empty(ptba_on_replicate_results));
                  auto const supported_windows_n_clusters =
                      get_supported_windows_n_clusters(pre_collapsing_clusters,
                                                       args);
                  auto mean = get_windows_max_clusters_mean(
                      ptba_on_replicate_results[0],
                      supported_windows_n_clusters, bases_clusters_buffer);
                  // Ties (also every length at zero, when no number of
                  // clusters has enough consecutive windows) are decided by
                  // the same score on the numbers of the single windows.
                  auto const all_windows_n_clusters =
                      pre_collapsing_clusters |
                      std::views::transform([](auto const &window_clusters) {
                        return window_clusters.n_clusters;
                      });
                  auto const all_windows_mean = get_windows_max_clusters_mean(
                      ptba_on_replicate_results[0], all_windows_n_clusters,
                      bases_clusters_buffer);
                  auto window_size = windows_info_all_window_sizes
                                         .window_sizes[window_size_index];
                  auto window_offset = std::visit(
                      [&](auto const &window_offset) {
                        using window_offset_t =
                            std::remove_cvref_t<decltype(window_offset)>;
                        if constexpr (std::is_same_v<window_offset_t,
                                                     window_offset::Single>) {
                          logger::debug(
                              "Transcript {}, window size {}, the average of "
                              "the highest number of clusters per base is {}",
                              transcript_result.name, window_size, mean);
                          return window_offset.value;
                        } else if constexpr (std::is_same_v<
                                                 window_offset_t,
                                                 window_offset::Multiple>) {
                          auto cur_window_offset =
                              window_offset.value[window_size_index];
                          logger::debug(
                              "Transcript {}, window size {}, window offset "
                              "{}, the average of the highest number of "
                              "clusters per base is {}",
                              transcript_result.name, window_size,
                              cur_window_offset, mean);
                          return cur_window_offset;
                        } else {
                          static_assert(false);
                        }
                      },
                      windows_info_all_window_sizes.window_offset);
                  return std::tuple(window_size_index, mean, all_windows_mean,
                                    window_size, window_offset);
                }),
            [](auto &&a, auto &&b) {
              return worse_window_length(
                  WindowLengthScore{std::get<1>(a), std::get<2>(a),
                                    std::get<3>(a), std::get<4>(a)},
                  WindowLengthScore{std::get<1>(b), std::get<2>(b),
                                    std::get<3>(b), std::get<4>(b)});
            }));
      } else {
        return 0uz;
      }
    }();

    if (std::size(all_pre_collapsing_clusters) > 1) {
      auto best_window_size =
          windows_info_all_window_sizes.window_sizes[best_window_size_index];
      transcript_result.window_size = best_window_size;
      std::visit(
          [&](auto const &window_offset) {
            using window_offset_t =
                std::remove_cvref_t<decltype(window_offset)>;
            if constexpr (std::is_same_v<window_offset_t,
                                         window_offset::Single>) {
              logger::debug(
                  "Transcript {} will be analyzed with a window size of {}",
                  transcript_result.name, best_window_size);
            } else if constexpr (std::is_same_v<window_offset_t,
                                                window_offset::Multiple>) {
              auto best_window_offset =
                  window_offset.value[best_window_size_index];
              transcript_result.window_offset = best_window_offset;
              logger::debug("Transcript {} will be analyzed with a window size "
                            "of {} and a window offset of {}",
                            transcript_result.name, best_window_size,
                            best_window_offset);
            } else {
              static_assert(false);
            }
          },
          windows_info_all_window_sizes.window_offset);
    }

    return std::tuple{
        std::move(all_pre_collapsing_clusters[best_window_size_index]),
        std::move(windows_info_all_window_sizes.window_size_info(
            best_window_size_index)),
        std::move(all_ptba_on_replicate_results[best_window_size_index])};
  }

public:
  void operator()(
      InvocableR<PtbaOnReplicate, std::size_t, RingmapData const &,
                 results::Transcript &, WindowsInfo const &> auto
          &&ptba_on_replicate,
      InvocableR<WeightedClusters, std::uint8_t, std::vector<arma::mat> const &,
                 results::Transcript const &, unsigned> auto
          &&get_weighted_clusters) {
    auto const &first_transcript = *transcripts[0];
    if (std::ranges::any_of(ringmaps_data, [](auto const &ringmap_data) {
          return ringmap_data->data().rows_size() == 0;
        })) {
      if (use_logger) {
        logger::info("Skipping transcript {} (no reads)",
                     first_transcript.getId());
      }
      return;
    }
    if (use_logger) {
      logger::info("Analyzing transcript {}", first_transcript.getId());
    }

    results::Transcript transcript_result(std::size(transcripts));
    transcript_result.name = first_transcript.getId();
    std::ranges::copy(transcripts |
                          std::views::transform([](auto const &transcript) {
                            return transcript->getReadsSize();
                          }),
                      std::ranges::begin(transcript_result.reads));
    transcript_result.sequence = first_transcript.getSequence();
    assert(not transcript_result.name.empty());

    auto windows_info_data =
        get_best_windows_info_data(ptba_on_replicate, transcript_result);
    if (not windows_info_data.has_value()) {
      return;
    }
    auto &&[pre_collapsing_clusters, windows_info, ptba_on_replicate_results] =
        *windows_info_data;

    auto const window_size = windows_info.window_size;
    auto const n_windows = windows_info.n_windows;

    std::vector<unsigned> windows_n_clusters;
    std::vector<std::optional<unsigned>> windows_max_clusters_constraints(
        n_windows, std::nullopt);

    // Per-window input of the graph cut: the co-mutation matrices of the
    // replicates (only the replicates with reads) and the window-relative
    // position of their bases. It does not depend on the number of clusters,
    // so it is computed the first time a pass cuts the window (more than one
    // cluster) and reused by the later passes (one more after every
    // reduction of the number of clusters of a region); it used to be
    // computed again in every pass. Only the windows that are cut keep it:
    // a matrix is (filtered bases)^2 doubles per replicate. The coverages
    // and the reads of every window, needed by every pass, are computed once
    // for all the windows.
    struct WindowGraphInput {
      bool computed = false;
      std::vector<arma::mat> covariances;
      std::vector<unsigned> positions;
    };
    std::vector<WindowGraphInput> windows_graph_inputs(n_windows);
    std::vector<std::vector<unsigned>> replicates_windows_reads_indices_vec(
        n_windows * std::size(ringmaps_data));
    auto replicates_windows_reads_indices =
        [&](std::size_t replicate_index,
            std::size_t window_index) -> std::vector<unsigned> & {
      return replicates_windows_reads_indices_vec[replicate_index * n_windows +
                                                  window_index];
    };
    auto replicates_windows_reads_indices_replicate =
        [&](std::size_t replicate_index) {
          return std::span(
              std::ranges::next(
                  std::ranges::begin(replicates_windows_reads_indices_vec),
                  static_cast<std::ptrdiff_t>(replicate_index * n_windows)),
              n_windows);
        };

    // The data of a window in every replicate (also sets its coverages and
    // its reads)
    auto const window_data = [&](std::size_t window_index) {
      return std::views::zip(ringmaps_data, ptba_on_replicate_results,
                             std::views::iota(0uz)) |
             std::views::transform([&](auto &&tuple) {
               auto &&[ringmap_data, ptba_on_replicate_result,
                       replicate_index] = std::move(tuple);
               auto &window = ptba_on_replicate_result.windows[window_index];
               std::vector<unsigned> window_reads_indices;
               auto window_ringmap_data = ringmap_data->get_new_range(
                   window.start_base, window.start_base + window_size,
                   &window_reads_indices);

               assert(window_reads_indices.size() ==
                      window_ringmap_data.data().rows_size());
               assert(std::is_sorted(std::begin(window_reads_indices),
                                     std::end(window_reads_indices)));
               assert(std::unique(std::begin(window_reads_indices),
                                  std::end(window_reads_indices)) ==
                      std::end(window_reads_indices));
               window.coverages = window_ringmap_data.getBaseCoverages();

               assert(window_reads_indices.size() ==
                      window_ringmap_data.data().rows_size());

               replicates_windows_reads_indices(replicate_index, window_index) =
                   std::move(window_reads_indices);

               return window_ringmap_data;
             }) |
             std::views::as_rvalue | std::ranges::to<std::vector>();
    };
    auto const compute_graph_input = [&](std::size_t window_index) {
      auto &graph_input = windows_graph_inputs[window_index];
      graph_input.computed = true;
      auto replicates_filtered_data = window_data(window_index);

      RingmapData::filter_bases_on_replicates(replicates_filtered_data);
      for (auto &filtered_data : replicates_filtered_data) {
        filtered_data.filterReads();
      }
      RingmapData::filter_bases_on_replicates(replicates_filtered_data);

      auto with_reads = replicates_filtered_data |
                        std::views::filter([](const auto &filtered_data) {
                          return filtered_data.data().rows_size() > 0;
                        });
      if (std::ranges::empty(with_reads)) {
        return;
      }
      graph_input.covariances =
          with_reads | std::views::transform([](const auto &filtered_data) {
            auto base_weights = filtered_data.getBaseWeights().lock();
            assert(base_weights);
            return filtered_data.data().covariance(*base_weights);
          }) |
          std::views::as_rvalue | std::ranges::to<std::vector>();

      // Window-relative position of every base of the covariance matrices
      // (the same for all the replicates, see filter_bases_on_replicates).
      auto const &filtered_data = *std::ranges::begin(with_reads);
      graph_input.positions.resize(filtered_data.data().cols_size());
      for (auto const &[filtered_index, unfiltered_index] :
           filtered_data.getFilteredToNonFilteredMap()) {
        assert(filtered_index < graph_input.positions.size());
        graph_input.positions[filtered_index] = unfiltered_index;
      }
    };

    tbb::parallel_for(0uz, n_windows,
                      [&](auto window_index) { window_data(window_index); });

    for (bool stop = false; not stop;) {
      stop = true;
      std::ranges::fill(transcript_result.windows, std::nullopt);
      transcript_result.window_ranges.clear();
      transcript_result.detected_clusters_with_confidence.clear();

      windows_n_clusters =
          pre_collapsing_clusters |
          std::views::transform([](auto const &pre_collapsing_clusters) {
            return pre_collapsing_clusters.n_clusters;
          }) |
          std::ranges::to<std::vector>();
      ([&]() {
        auto windows_n_clusters_iter = std::ranges::begin(windows_n_clusters);
        const auto windows_n_clusters_end =
            std::ranges::end(windows_n_clusters);

        auto windows_max_clusters_constraints_iter =
            std::ranges::begin(windows_max_clusters_constraints);
        const auto windows_max_clusters_constraints_end =
            std::ranges::end(windows_max_clusters_constraints);

        for (; windows_n_clusters_iter < windows_n_clusters_end and
               windows_max_clusters_constraints_iter <
                   windows_max_clusters_constraints_end;
             ++windows_n_clusters_iter,
             ++windows_max_clusters_constraints_iter) {
          auto &&window_n_clusters = *windows_n_clusters_iter;
          auto &&constraint = *windows_max_clusters_constraints_iter;

          if (constraint) {
            window_n_clusters = std::min(window_n_clusters, *constraint);
          }
        }
      })();

      if (args.set_uninformative_clusters_to_surrounding()) {
        set_uninformative_clusters_to_surrounding(
            windows_n_clusters, windows_max_clusters_constraints);

        [[maybe_unused]] constexpr auto const zero_clusters =
            [](auto n_clusters) { return n_clusters == 0; };
        assert(std::ranges::none_of(windows_n_clusters, zero_clusters) or
               std::ranges::all_of(windows_n_clusters, zero_clusters));
      }

      if (args.max_collapsing_windows() > 0)
        collapse_outlayer_clusters(windows_n_clusters,
                                   windows_max_clusters_constraints, args);

      if (args.set_all_uninformative_to_one()) {
        if (std::ranges::all_of(windows_n_clusters, [](auto n_clusters) {
              return n_clusters == 0;
            })) {
          std::ranges::fill(windows_n_clusters, 1u);
        }
      }

      auto const &first_result_windows = ptba_on_replicate_results[0].windows;
      if (not std::ranges::all_of(
              std::views::iota(0uz, n_windows), [&](auto window_index) {
                auto const &first_result_window =
                    first_result_windows[window_index];
                return std::ranges::all_of(
                    ptba_on_replicate_results | std::views::drop(1),
                    [&](auto const &ptba_on_replicate_result) {
                      auto const &window =
                          ptba_on_replicate_result.windows[window_index];
                      return window.start_base ==
                                 first_result_window.start_base &&
                             window.weights.getClustersSize() ==
                                 first_result_window.weights.getClustersSize();
                    });
              })) {
        bail("incoherent windows between replicates for transcript {}",
             first_transcript.getId());
      };

      tbb::parallel_for(0uz, n_windows, [&](auto window_index) {
        assert(windows_n_clusters[window_index] <=
               std::numeric_limits<std::uint8_t>::max());
        auto n_clusters =
            static_cast<std::uint8_t>(windows_n_clusters[window_index]);
        auto const &graph_input = windows_graph_inputs[window_index];
        if (n_clusters > 1 and not graph_input.computed) {
          compute_graph_input(window_index);
        }

        if (n_clusters > 1 and not graph_input.covariances.empty()) {
          auto graphCutResults =
              get_weighted_clusters(n_clusters, graph_input.covariances,
                                    transcript_result, window_index);
          assert(graphCutResults.getElementsSize() ==
                 graph_input.positions.size());

          // Back to the window coordinates (the bases filtered out get
          // zero weights), the same for every replicate.
          WeightedClusters clusters(window_size, n_clusters, false);
          for (auto const &[filtered_index, position] :
               std::views::zip(std::views::iota(0uz), graph_input.positions)) {
            assert(position < window_size);
            auto &&source = graphCutResults[filtered_index];
            auto &&target = clusters[position];
            std::ranges::copy(source, std::ranges::begin(target));
          }
          for (auto &ptba_on_replicate_result : ptba_on_replicate_results) {
            ptba_on_replicate_result.windows[window_index].weights = clusters;
          }
        } else {
          for (auto &ptba_on_replicate_result : ptba_on_replicate_results) {
            ptba_on_replicate_result.windows[window_index].weights =
                WeightedClusters(window_size, n_clusters);
          }
        }
      });

      std::ranges::for_each(
          std::views::zip(std::views::iota(0uz), ptba_on_replicate_results,
                          ringmaps_data),
          [&](auto &&tuple) {
            auto &&[replicate_index, ptba_on_replicate_result,
                    ringmap_data_ptr] = std::move(tuple);
            auto const &ringmap_data = *ringmap_data_ptr;
            auto const &windows = ptba_on_replicate_result.windows;
            auto const replicate_windows_reads_indices =
                replicates_windows_reads_indices_replicate(replicate_index);

            assert(std::size(windows) ==
                   std::size(replicate_windows_reads_indices));
            merge_windows_and_add_window_results(
                windows, replicate_windows_reads_indices, ringmap_data,
                transcript_result, window_size, replicate_index, args);
          });

      if (std::ranges::any_of(transcript_result.windows | std::views::drop(1),
                              [&](auto const &window) {
                                return (
                                    window.has_value() !=
                                    transcript_result.windows[0].has_value());
                              })) {
        bail("Inconsistency detected between merged windows, exiting.");
      }

      if (transcript_result.windows[0]) {
        auto const &first_replicate_result_windows =
            *transcript_result.windows[0];
        auto replicates_splitted_ringmaps =
            std::views::zip(ringmaps_data, transcript_result.windows) |
            std::views::transform([](auto &&pair) {
              auto &&[ringmap_data, result_windows] = std::move(pair);
              auto splitted_ringmaps = RingmapData(*ringmap_data)
                                           .split_into_windows(*result_windows);
              assert(std::size(splitted_ringmaps) ==
                     std::size(*result_windows));
              return splitted_ringmaps;
            }) |
            std::views::as_rvalue | std::ranges::to<std::vector>();

        std::vector<RingmapData> filtered_ringmaps(std::size(ringmaps_data));
        for (auto window_index :
             std::views::iota(0uz, std::size(first_replicate_result_windows))) {
          if (std::ranges::any_of(
                  transcript_result.windows | std::views::drop(1) |
                      std::views::transform(
                          [&](const auto &replicate_windows) -> decltype(auto) {
                            return (*replicate_windows)[window_index];
                          }),
                  [&](auto const &window) {
                    return window.weighted_clusters.getClustersSize() !=
                           first_replicate_result_windows[window_index]
                               .weighted_clusters.getClustersSize();
                  })) {
            bail("Inconsistency between weighted clusters sizes across "
                 "replicates, exiting.");
          }

          if (first_replicate_result_windows[window_index]
                  .weighted_clusters.getClustersSize() == 0) {
            continue;
          }

          for (auto &&[splitted_ringmaps, windows] : std::views::zip(
                   replicates_splitted_ringmaps, transcript_result.windows)) {
            auto &window = (*windows)[window_index];
            auto const &ringmap = splitted_ringmaps[window_index];
            window.assignments.resize(ringmap.data().rows_size());
            std::ranges::fill(window.assignments, std::int8_t(-1));
          }

          std::ranges::copy(
              replicates_splitted_ringmaps |
                  std::views::transform(
                      [&](auto const &replicate_splitted_ringmaps)
                          -> decltype(auto) {
                        return replicate_splitted_ringmaps[window_index];
                      }),
              std::ranges::begin(filtered_ringmaps));
          RingmapData::filter_bases_on_replicates_for_assignments(
              filtered_ringmaps);
          for (auto &filtered_ringmap : filtered_ringmaps) {
            filtered_ringmap.filterReads();
          }

          std::ranges::for_each(
              std::views::zip(
                  std::views::iota(0uz), filtered_ringmaps,
                  replicates_splitted_ringmaps,
                  transcript_result.windows |
                      std::views::transform(
                          [&](auto &replicate_windows) -> decltype(auto) {
                            return (*replicate_windows)[window_index];
                          })) |
                  std::views::take_while([&](auto const &) { return stop; }),
              [&](auto &&tuple) {
                auto replicate_index = std::get<0>(tuple);
                auto const &filtered_ringmap = std::get<1>(tuple);
                auto const &ringmap = std::get<2>(tuple)[window_index];
                auto &window = std::get<3>(tuple);

                auto &&fractions_result =
                    filtered_ringmap.fractionReadsByWeights(
                        window.weighted_clusters, window_size,
                        args.skip_ambiguous_assignments());
                std::tie(window.fractions, window.patterns, std::ignore) =
                    std::move(fractions_result);
                assert(window.fractions.size() > 1 or
                       window.fractions.empty() or window.fractions[0] >= 0.01);

                RedundantPatterns const redundant_patterns = [&] {
                  if (window.fractions.size() == 1) {
                    return RedundantPatterns::NotRedundant;
                  }
                  if (std::ranges::any_of(
                          *window.patterns, [](auto const &pattern) {
                            return std::ranges::all_of(
                                pattern, [](auto value) { return value == 0; });
                          })) {
                    return RedundantPatterns::AllZeros;
                  }

                  auto patterns_iter = std::cbegin(*window.patterns);
                  auto const patterns_end = std::cend(*window.patterns);

                  for (; patterns_iter < patterns_end; ++patterns_iter) {
                    auto &&cur_pattern = *patterns_iter;
                    auto const begin_cur_pattern = std::cbegin(cur_pattern);
                    auto const end_cur_pattern = std::cend(cur_pattern);

                    if (std::any_of(std::next(patterns_iter), patterns_end,
                                    [&](auto &&next_pattern) {
                                      return std::equal(
                                          begin_cur_pattern, end_cur_pattern,
                                          std::cbegin(next_pattern),
                                          std::cend(next_pattern));
                                    })) {

                      return RedundantPatterns::Redundant;
                    }
                  }

                  return RedundantPatterns::NotRedundant;
                }();

                if (redundant_patterns != RedundantPatterns::NotRedundant or
                    std::ranges::any_of(
                        window.fractions,
                        [min_cluster_fraction =
                             args.minimum_cluster_fraction()](auto &&fraction) {
                          return fraction < min_cluster_fraction;
                        })) {
                  stop = false;
                  auto const result_window_begin = window.begin_index;
                  auto const result_window_end = window.end_index;

                  auto cause = ([&] {
                    switch (redundant_patterns) {
                    case RedundantPatterns::AllZeros:
                      return "a weights pattern is all zeros";

                    case RedundantPatterns::Redundant:
                      return "a redundant weights pattern is found";

                    case RedundantPatterns::NotRedundant:
                      return "at least one fraction is below the minimum "
                             "threshold";

                    default:
                      std::unreachable();
                    }
                  })();
                  logger::debug(
                      "Transcript {}, replicate {}, window {} (bases {}-{}), "
                      "reducing number of clusters from {} to {} because {}",
                      transcript_result.name, replicate_index + 1,
                      window_index + 1, result_window_begin + 1,
                      result_window_end, window.fractions.size(),
                      window.fractions.size() - 1, cause);
                  assert(window.fractions.size() > 1);
                  auto const new_clusters_constraint =
                      static_cast<unsigned>(window.fractions.size() - 1);

                  for (auto &replicate_result : ptba_on_replicate_results) {
                    for (auto &&[window, window_constraint] :
                         std::views::zip(replicate_result.windows,
                                         windows_max_clusters_constraints)) {
                      if (window.start_base >= result_window_begin and
                          window.start_base + window_size <=
                              result_window_end) {

                        window_constraint = new_clusters_constraint;
                      }
                    }
                  }
                }

                if (not stop)
                  return;

                *window.patterns =
                    filtered_ringmap.remapPatterns(*window.patterns);

                assign_reads_to_clusters(
                    window, std::move(std::get<2>(fractions_result)), ringmap,
                    filtered_ringmap);

                if (not args.assignments_dump_directory().empty()) {
                  std::optional<std::size_t> usable_replicate_index;
                  if (std::size(ptba_on_replicate_results) > 1) {
                    usable_replicate_index.emplace(replicate_index);
                  }
                  std::vector<std::filesystem::path> protected_files(
                      std::begin(args.mm_filenames()),
                      std::end(args.mm_filenames()));
                  for (auto const &file :
                       {args.whitelist(), args.output_filename(),
                        args.output_raw_n_clusters()}) {
                    if (not file.empty()) {
                      protected_files.emplace_back(file);
                    }
                  }
                  dump_assignments(transcript_result, window, ringmap,
                                   usable_replicate_index,
                                   args.assignments_dump_directory(),
                                   protected_files);
                }

                if (std::all_of(std::cbegin(*window.patterns),
                                std::cend(*window.patterns),
                                [](auto &&pattern) {
                                  return std::all_of(
                                      std::cbegin(pattern), std::cend(pattern),
                                      [](auto &&value) { return value == 0; });
                                })) {
                  window.patterns = std::nullopt;
                  window.bases_coverages = std::nullopt;
                }
              });

          if (stop) {
            if (transcripts.size() > 1) {
              auto &&region_range =
                  transcript_result.window_ranges[window_index];
              add_detected_clusters_with_confidence(
                  transcript_result.detected_clusters_with_confidence,
                  region_range, pre_collapsing_clusters, windows_info);
            }
          }
        }
      }
    }

    analysis_result.addTranscript(std::move(transcript_result));
  }
};

enum class HandleOverlappingRegionsResult {
  Continue,
  Break,
};

/// Skips the windows with `n_clusters` clusters that were already merged
/// into the previous region with that number of clusters (those starting at
/// or before the last window merged into it, `last_merged_start_base`).
/// Returns Continue when the iterators were advanced, Break when the window
/// at `windows_iter` starts a new region.
inline HandleOverlappingRegionsResult handle_overlapping_regions(
    std::optional<std::uint32_t> &last_merged_start_base,
    std::vector<Window>::const_iterator &windows_iter,
    std::vector<Window>::const_iterator const &windows_iter_end,
    std::span<std::vector<unsigned>>::iterator &windows_reads_indices_iter,
    unsigned n_clusters, [[maybe_unused]] unsigned min_windows_overlap) {
  auto &&window = *windows_iter;
  if (last_merged_start_base.has_value() and
      window.start_base <= *last_merged_start_base) {

    auto next_useful_window = std::ranges::find_if(
        windows_iter, windows_iter_end, [&](auto const &window) {
          return window.weights.getClustersSize() != n_clusters or
                 window.start_base > *last_merged_start_base;
        });

    auto iter_offset = std::ranges::distance(windows_iter, next_useful_window);
    windows_reads_indices_iter += iter_offset;
    windows_iter = next_useful_window;

    logger::trace("handle_overlapping_regions skips {} window(s) with {} "
                  "clusters already merged (start base <= {})",
                  iter_offset, n_clusters, *last_merged_start_base);

    return HandleOverlappingRegionsResult::Continue;
  } else {
    logger::on_trace_level([&] {
      if (last_merged_start_base.has_value()) {
        logger::trace(
            "handle_overlapping_regions sees the window start base ({}) is "
            "after the last merged window ({}), returns break",
            window.start_base, *last_merged_start_base);
      } else {
        logger::trace("handle_overlapping_regions sees no previous region "
                      "with {} clusters, returns break",
                      n_clusters);
      }
    });

    return HandleOverlappingRegionsResult::Break;
  }
}

unsigned get_min_median_window_size(
    std::span<RingmapData const *const> ringmaps_data) noexcept;

unsigned get_min_max_read_size(
    std::span<RingmapData const *const> ringmaps_data) noexcept;
