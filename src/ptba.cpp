#include "ptba.hpp"
#include "args.hpp"
#include "draco.hpp"
#include "logger.hpp"
#include "results/transcript.hpp"
#include "weibull_fitter.hpp"

#include <algorithm>
#include <format>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <numeric>
#include <optional>
#include <ranges>
#include <tuple>
#include <type_traits>
#include <variant>

#if __has_include(<filesystem>)
#include <filesystem>
namespace fs = std::filesystem;
#elif __has_include(<experimental/filesystem>)
#include <experimental/filesystem>
namespace fs = std::experimental::filesystem;
#else
#error "Missing filesystem header"
#endif

Ptba::Ptba(const RingmapData &data, Args const &args)
    : ringmapData(&data), args(&args) {}

std::tuple<arma::mat, arma::vec, arma::vec, arma::mat>
Ptba::calculateEigenGaps(const RingmapData &data) {
  arma::mat normalizedLaplacian;
  auto base_weights = data.getBaseWeights().lock();
  assert(base_weights);
  arma::mat adjacency = data.data().covariance(*base_weights);
  {
    // data.fixBadNeighboursOnAdjacency(adjacency);
    RingmapData::removeHighValuesOnAdjacency(
        adjacency, data.args().maximum_modifications_per_base_fraction());

    adjacency.diag() = arma::zeros(adjacency.n_cols);
    arma::vec degree = arma::sum(adjacency, 1);
    arma::mat laplacian = arma::diagmat(degree) - adjacency;
    std::transform(std::begin(degree), std::end(degree), std::begin(degree),
                   [](double degree) {
                     if (std::abs(degree) < 1e-4)
                       return 1.;
                     else
                       return degree;
                   });
    arma::mat invSqrtDiagonal =
        arma::diagmat(arma::ones(degree.size()) / arma::sqrt(degree));
    normalizedLaplacian = invSqrtDiagonal * laplacian * invSqrtDiagonal;

    assert(not normalizedLaplacian.has_nan());
  }

  arma::mat eigVecs;
  arma::vec eigValues;
  arma::eig_sym(eigValues, eigVecs, normalizedLaplacian);
  return std::make_tuple(std::move(eigVecs), eigValues, arma::diff(eigValues),
                         std::move(adjacency));
}

void Ptba::dumpEigenVecs(const arma::mat &eigenVecs,
                         std::string_view eigenVecsFilename) {
  std::ofstream eigenVecsStream{fs::path{eigenVecsFilename}};
  eigenVecsStream << std::setprecision(10) << std::scientific;
  for (std::size_t col = 0; col < eigenVecs.n_cols; ++col) {
    for (std::size_t row = 0; row < eigenVecs.n_rows - 1; ++row)
      eigenVecsStream << eigenVecs(row, col) << ' ';

    eigenVecsStream << eigenVecs(eigenVecs.n_rows - 1, col) << '\n';
  }
}

void Ptba::dumpEigenGaps(const arma::vec &eigenGaps,
                         std::string_view eigenGapsFilename) {
  std::ofstream eigenGapsStream{fs::path{eigenGapsFilename}};
  eigenGapsStream << std::setprecision(10) << std::scientific;
  unsigned dataIndex = 1;
  for (double eigenGap : eigenGaps)
    eigenGapsStream << dataIndex++ << ' ' << eigenGap << '\n';
}

void Ptba::dumpPerturbedEigenGaps(PerturbedEigengaps const &perturbed_eigengaps,
                                  std::string_view perturbedEigenGapsFilename) {
  std::ofstream eigenGapsStream{fs::path{perturbedEigenGapsFilename}};
  eigenGapsStream << std::setprecision(10) << std::scientific;
  unsigned eigengap_index = 1;
  for (auto &&perturbed_eigengap : perturbed_eigengaps) {
    for (auto &&value : perturbed_eigengap)
      eigenGapsStream << eigengap_index << ' ' << value << '\n';

    ++eigengap_index;
  }
}

unsigned Ptba::getNumberOfClustersAndDumpData(
    std::string_view eigenVecsFilename, std::string_view eigenGapsFilename,
    std::string_view perturbedEigenGapsFilename) const {
  PtbaResult result = run();
  dumpEigenVecs(result.eigenVecs, std::move(eigenVecsFilename));
  dumpEigenGaps(result.eigenGaps, std::move(eigenGapsFilename));
  dumpPerturbedEigenGaps(result.perturbedEigenGaps,
                         std::move(perturbedEigenGapsFilename));

  return result.nClusters;
}

std::pair<unsigned, std::vector<unsigned>>
Ptba::getNumberOfClustersAndSignificantIndices() const {
  PtbaResult result = run();
  return {result.nClusters, std::move(result.significantIndices)};
}

std::pair<unsigned, std::vector<unsigned>>
Ptba::getNumberOfClustersAndSignificantIndicesAndDumpData(
    std::string_view eigenGapsFilename,
    std::string_view perturbedEigenGapsFilename) const {
  PtbaResult result = run();
  dumpEigenGaps(result.eigenGaps, std::move(eigenGapsFilename));
  dumpPerturbedEigenGaps(result.perturbedEigenGaps,
                         std::move(perturbedEigenGapsFilename));

  return {result.nClusters, std::move(result.significantIndices)};
}

std::vector<unsigned> Ptba::getAllSignificantEigenGapIndices() const {
  return run().significantIndices;
}

auto Ptba::run() const noexcept(false) -> PtbaResult {
  enum class PValueResult { significant, nonsignificant, inf, alternative };

  arma::mat dataEigenVecs;
  arma::vec dataEigenVals;
  arma::vec dataEigenGaps;
  arma::mat adjacency;
  auto initialData = *ringmapData;
  std::vector<unsigned> filteredToUnfilteredBases(
      initialData.getSequence().size());
  initialData.filterBases();

  {
    auto filteredData = initialData;
    filteredData.filterReads();
    for (auto [filteredIndex, unfilteredIndex] :
         filteredData.getFilteredToNonFilteredMap()) {
      assert(filteredIndex < filteredToUnfilteredBases.size());
      filteredToUnfilteredBases[filteredIndex] = unfilteredIndex;
    }

    if (filteredData.size() < args->min_filtered_reads()) {
      return {LogData{log_data::NotEnoughReads{.reads = filteredData.size()}}};
    } else if (filteredData.data().cols_size() < args->min_bases_size()) {
      return {LogData{log_data::NotEnoughBases{
          .bases = filteredData.data().cols_size(),
      }}};
    }

    std::tie(dataEigenVecs, dataEigenVals, dataEigenGaps, adjacency) =
        calculateEigenGaps(filteredData);
    assert(dataEigenGaps.size() > 1);

    if (arma::all(dataEigenGaps == 0))
      return {LogData{log_data::AllZeroEigenGaps{}}};
  }

  assert(dataEigenGaps.size() > 1);
  const auto useful_eigengaps = std::min(
      static_cast<unsigned>(dataEigenGaps.size() / 2), args->max_clusters());

  if (useful_eigengaps == 0)
    return {LogData{
        log_data::NoUsefulEigenGaps{.eigengaps = dataEigenGaps.size()}}};

#ifndef NDEBUG
  PerturbedEigengaps perturbed_eigengaps(useful_eigengaps);
  dataEigenGaps.resize(useful_eigengaps);
#else
  PerturbedEigengaps perturbed_eigengaps(dataEigenGaps.size());
#endif
  std::vector<WeibullFitter> weibull_fitters;
  weibull_fitters.reserve(dataEigenGaps.size());
  for (auto const &perturbed_eigengap : perturbed_eigengaps) {
    weibull_fitters.emplace_back(perturbed_eigengap);
  }
  std::vector<WeibullParams> weibull_params(dataEigenGaps.size(), {-1., -1.});
  std::vector<std::uint8_t> null_dist_is_valid(dataEigenGaps.size(), 0);

  log_data::Permuting permutation_log;
  // Unless --evalFirstEigengap, the first eigengap is taken as valid without
  // being tested (the window has at least one conformation) and the search
  // starts from the second one.
  auto &&[eigenGapIndex, valid_eigengap_index] = ([&] {
    if (not args->eval_first_eigengap()) {
      return std::make_tuple(1u, std::optional<unsigned>(0u));
    } else {
      return std::make_tuple(0u, std::optional<unsigned>());
    }
  })();
  assert(initialData.size() != 0);

  for (unsigned permutation = 0;
       permutation < args->max_permutations() and
       eigenGapIndex < useful_eigengaps and
       (not valid_eigengap_index.has_value() or
        eigenGapIndex <= valid_eigengap_index.value() +
                             args->extended_search_eigengaps() + 1);
       ++permutation) {
    RingmapData perturbedData = initialData;
    perturbedData.perturb();
    perturbedData.filterBases();
    perturbedData.filterReads();

    if (perturbedData.size() < args->min_filtered_reads()) {
      logger::on_debug_level([&]() {
        permutation_log.data.push_back(log_data::permuting::NotEnoughReads{
            .permutation = permutation,
            .filtered_reads = perturbedData.size(),
        });
      });
      return {LogData{log_data::Permuting{std::move(permutation_log)}}};
    }

    auto current_perturbed_eigengaps =
        std::get<2>(calculateEigenGaps(perturbedData));
    {
      auto perturbed_eigengaps_iter = std::begin(perturbed_eigengaps);
      auto const perturbed_eigengaps_end = std::end(perturbed_eigengaps);
      auto current_perturbed_eigengaps_iter =
          std::cbegin(current_perturbed_eigengaps);
      for (; perturbed_eigengaps_iter < perturbed_eigengaps_end;
           ++perturbed_eigengaps_iter, ++current_perturbed_eigengaps_iter) {
        perturbed_eigengaps_iter->emplace_back(
            std::max(*current_perturbed_eigengaps_iter, 1e-6));
      }
    }

    if (permutation < args->min_permutations())
      continue;

    assert(std::all_of(
        std::begin(perturbed_eigengaps), std::end(perturbed_eigengaps),
        [&](auto &&perturbed_eigengap) {
          return perturbed_eigengap.size() == perturbed_eigengaps[0].size();
        }));

    auto isPValueSignificative =
        [&, this](unsigned eigenGapIndex) -> std::pair<PValueResult, bool> {
      auto &&perturbed_eigengap =
          std::as_const(perturbed_eigengaps)[eigenGapIndex];

      if (not null_dist_is_valid[eigenGapIndex]) {
        double const eigengap_value = dataEigenGaps[eigenGapIndex];
        double const null_mean = std::accumulate(
            std::begin(perturbed_eigengap), std::end(perturbed_eigengap), 0.,
            [n = static_cast<double>(perturbed_eigengap.size())](
                double acc, double x) { return acc + x / n; });
        double const null_stddev = std::sqrt(std::accumulate(
            std::begin(perturbed_eigengap), std::end(perturbed_eigengap), 0.,
            [&, n = static_cast<double>(perturbed_eigengap.size() - 1)](
                double acc, double x) {
              return acc + std::pow(x - null_mean, 2.) / n;
            }));

        if (null_stddev < args->min_null_stddev()) {
          bool const away_from_null_model = [&] {
            if (eigengap_value < null_mean)
              return eigengap_value < null_mean - null_stddev * 3.;
            else
              return eigengap_value > null_mean + null_stddev * 3.;
          }();

          if (away_from_null_model)
            return std::pair(PValueResult::significant, false);
          else if (eigengap_value >= null_mean - null_stddev * 3. and
                   eigengap_value <= null_mean + null_stddev * 3.)
            return std::pair(PValueResult::alternative, false);
          else
            return std::pair(PValueResult::nonsignificant, false);
        } else if (permutation >= args->alternative_check_permutations())
          return std::pair(PValueResult::significant, false);
      }

      auto &params = weibull_params[eigenGapIndex];
      params = weibull_fitters[eigenGapIndex].fit();
      boost::math::weibull_distribution<double> distribution(params.shape,
                                                             params.scale);

      if (not null_dist_is_valid[eigenGapIndex]) {
        null_dist_is_valid[eigenGapIndex] =
            is_distribution(distribution, perturbed_eigengap);
        if (not null_dist_is_valid[eigenGapIndex])
          return std::pair(PValueResult::inf, true);
      }

      // We have modified this part of the code to calcualte a two-tailed
      // p-value, after seeing cases of switches with the null model and the
      // eigengap inverted if (eigenGapIndex == 0)
      double cdfValue =
          boost::math::cdf(distribution, dataEigenGaps[eigenGapIndex]);
      double pValue = 2 * std::min(cdfValue, 1 - cdfValue);

      if (pValue < args->alpha_value())
        return std::pair(PValueResult::significant, true);
      else if (pValue < args->beta_value())
        return std::pair(PValueResult::nonsignificant, true);
      else
        return std::pair(PValueResult::alternative, true);
    };

    auto const calc_eigengap_null_distance = [&](unsigned eigengap_index,
                                                 bool evaluated_distribution) {
      double mean, stddev;
      if (evaluated_distribution) {
        auto &params = weibull_params[eigengap_index];
        params = weibull_fitters[eigengap_index].fit();
        double const common = std::tgamma(1. + 1. / params.shape);
        mean = params.scale * common;
        stddev = params.scale * std::sqrt(std::tgamma(1. + 2. / params.shape) -
                                          std::pow(common, 2.));
      } else {
        auto const &perturbed_eigengap = perturbed_eigengaps[eigengap_index];
        mean = std::accumulate(
            std::begin(perturbed_eigengap), std::end(perturbed_eigengap), 0.,
            [n = static_cast<double>(perturbed_eigengap.size())](
                double acc, double x) { return acc + x / n; });
        stddev = std::sqrt(std::accumulate(
            std::begin(perturbed_eigengap), std::end(perturbed_eigengap), 0.,
            [&, n = static_cast<double>(perturbed_eigengap.size() - 1)](
                double acc, double x) {
              return acc + std::pow(x - mean, 2.) / n;
            }));
      }

      return std::max(std::abs(dataEigenGaps[eigengap_index] - mean) - stddev,
                      0.);
    };

    for (; eigenGapIndex < useful_eigengaps and
           (eigenGapIndex == 0 or
            (valid_eigengap_index.has_value() and
             eigenGapIndex <= valid_eigengap_index.value() +
                                  args->extended_search_eigengaps() + 1));
         ++eigenGapIndex) {
      auto result_and_evaluated_distribution =
          isPValueSignificative(eigenGapIndex);
      auto result = result_and_evaluated_distribution.first;
      auto evaluated_distribution = result_and_evaluated_distribution.second;

      if (result == PValueResult::inf or
          result == PValueResult::nonsignificant) {
        if (eigenGapIndex == 0 or
            (valid_eigengap_index.has_value() and
             eigenGapIndex > valid_eigengap_index.value() +
                                 args->extended_search_eigengaps() + 1) or
            permutation < args->max_permutations() - 1)
          break;
      }

      if (result == PValueResult::significant) {
        const double diff =
            calc_eigengap_null_distance(eigenGapIndex, evaluated_distribution);
        if (diff >= args->eigengap_diff_absolute_threshold()) {
          double cum_diff = 0.;
          for (unsigned eigengap_index = 0; eigengap_index < eigenGapIndex;
               ++eigengap_index) {

            // This is a rough evaluation, we can use the sample mean and stddev
            cum_diff += calc_eigengap_null_distance(eigengap_index, false);
          }

          if (diff >= cum_diff * args->min_eigengap_threshold()) {
            logger::on_debug_level([&]() {
              permutation_log.data.push_back(
                  log_data::permuting::NewValidEigengap{
                      .permutation = permutation,
                      .previous_eigengap_index = valid_eigengap_index,
                      .new_eigengap_index = eigenGapIndex,
                      .distribution_is_evaluated = evaluated_distribution,
                      .eigengap_difference = diff,
                      .cumulative_difference = cum_diff,
                  });
            });

            valid_eigengap_index = eigenGapIndex;
            continue;
          }
        } else {
          logger::on_debug_level([&]() {
            permutation_log.data.push_back(
                log_data::permuting::SignificantEigengapLowDifference{
                    .permutation = permutation,
                    .eigengap_difference = diff,
                    .distribution_is_evaluated = evaluated_distribution,
                    .valid_eigengap_index = valid_eigengap_index,
                    .current_eigengap_index = eigenGapIndex,
                });
          });

          if (eigenGapIndex == 0) {
            return {0,
                    std::move(dataEigenVecs),
                    std::move(dataEigenGaps),
                    std::move(perturbed_eigengaps),
                    std::vector<unsigned>(),
                    std::move(filteredToUnfilteredBases),
                    std::move(adjacency),
                    std::move(permutation_log)};
          }
        }
      } else {
        logger::on_debug_level([&]() {
          permutation_log.data.push_back(
              log_data::permuting::NotSignificantEigengap{
                  .permutation = permutation,
                  .valid_eigengap_index = valid_eigengap_index,
                  .current_eigengap_index = eigenGapIndex,
              });
        });
      }
    }

    if (eigenGapIndex == useful_eigengaps or
        (valid_eigengap_index.has_value() and
         eigenGapIndex > valid_eigengap_index.value() +
                             args->extended_search_eigengaps() + 1)) {

      // With --evalFirstEigengap the search can reach the last useful
      // eigengap without any valid one (an "alternative" result on the first
      // eigengap moves the index on): no conformation, as when no eigengap
      // is significant.
      if (not valid_eigengap_index.has_value()) {
        logger::on_debug_level([&]() {
          permutation_log.data.push_back(
              log_data::permuting::NotSignificantEigengap{
                  .permutation = permutation,
                  .valid_eigengap_index = valid_eigengap_index,
                  .current_eigengap_index = eigenGapIndex,
              });
        });
        return {0,
                std::move(dataEigenVecs),
                std::move(dataEigenGaps),
                std::move(perturbed_eigengaps),
                std::vector<unsigned>(),
                std::move(filteredToUnfilteredBases),
                std::move(adjacency),
                std::move(permutation_log)};
      }

      logger::on_debug_level([&]() {
        auto solution = ([&]() {
          if (eigenGapIndex == useful_eigengaps) {
            return log_data::permuting::solution_found::Solution{
                log_data::permuting::solution_found::UsefulEigengapIndex{}};
          } else {
            return log_data::permuting::solution_found::Solution{
                log_data::permuting::solution_found::OverExtendedSearch{
                    .valid_eigengap_index = valid_eigengap_index.value(),
                }};
          }
        })();

        permutation_log.data.push_back(log_data::permuting::SolutionFound{
            .permutation = permutation,
            .eigengap_index = eigenGapIndex,
            .useful_eigengaps = useful_eigengaps,
            .solution = solution,
        });
      });

      std::vector<unsigned> significantIndices(valid_eigengap_index.value() +
                                               1);
      std::iota(std::begin(significantIndices), std::end(significantIndices),
                0u);

      return {valid_eigengap_index.value() + 1,
              std::move(dataEigenVecs),
              std::move(dataEigenGaps),
              std::move(perturbed_eigengaps),
              std::move(significantIndices),
              std::move(filteredToUnfilteredBases),
              std::move(adjacency),
              std::move(permutation_log)};
    }
  }

  if (!valid_eigengap_index.has_value()) {
    logger::on_debug_level([&]() {
      permutation_log.data.push_back(
          log_data::permuting::NotSignificantEigengap{
              .permutation = args->max_permutations(),
              .valid_eigengap_index = valid_eigengap_index,
              .current_eigengap_index = eigenGapIndex,
          });
    });

    return {0,
            std::move(dataEigenVecs),
            std::move(dataEigenGaps),
            std::move(perturbed_eigengaps),
            std::vector<unsigned>(),
            std::move(filteredToUnfilteredBases),
            std::move(adjacency),
            std::move(permutation_log)};
  }

  // The permutations ended with a valid eigengap but without reaching the end
  // of the search. This happens when the first eigengap is not tested
  // (the default) and it is the only useful one (e.g. --maxClusters 1), so the
  // loop never runs, or when no permutation is evaluated (--maxPermutations
  // not above --minPermutations). The last valid eigengap is the solution (it
  // threw "cannot find the number of clusters", which aborted the program).
  std::vector<unsigned> significantIndices(valid_eigengap_index.value() + 1);
  std::ranges::iota(significantIndices, 0u);
  return {valid_eigengap_index.value() + 1,
          std::move(dataEigenVecs),
          std::move(dataEigenGaps),
          std::move(perturbed_eigengaps),
          std::move(significantIndices),
          std::move(filteredToUnfilteredBases),
          std::move(adjacency),
          std::move(permutation_log)};
}

void print_log_data(LogData const &log_data, Args const &args,
                    Window const &window, size_t window_index,
                    unsigned window_size, results::Transcript const &transcript,
                    std::size_t replicate_index) noexcept {
  std::visit(
      [&](auto const &log_data) {
        using variant = std::decay_t<decltype(log_data)>;
        if constexpr (std::is_same_v<variant, log_data::NotEnoughReads>) {
          logger::debug("Transcript {}, window size {}, replicate {}, window "
                        "{} (bases {}-{}) is skipped by initial filtering: "
                        "reads ({}) < min_filtered_reads ({}).",
                        transcript.name, window_size, replicate_index + 1,
                        window_index + 1, window.start_base + 1,
                        window.start_base + window_size, log_data.reads,
                        args.min_filtered_reads());
        } else if constexpr (std::is_same_v<variant,
                                            log_data::NotEnoughBases>) {
          logger::debug("Transcript {}, window size {}, replicate {}, window "
                        "{} (bases {}-{}) is skipped by initial filtering: "
                        "bases ({}) < min_bases ({}).",
                        transcript.name, window_size, replicate_index + 1,
                        window_index + 1, window.start_base + 1,
                        window.start_base + window_size, log_data.bases,
                        args.min_bases_size());
        } else if constexpr (std::is_same_v<variant,
                                            log_data::AllZeroEigenGaps>) {
          logger::debug(
              "Transcript {}, window size {}, replicate {}, window {} (bases "
              "{}-{}) is skipped because all eigengaps are zero.",
              transcript.name, window_size, replicate_index + 1,
              window_index + 1, window.start_base + 1,
              window.start_base + window_size);
        } else if constexpr (std::is_same_v<variant,
                                            log_data::NoUsefulEigenGaps>) {
          logger::debug(
              "Transcript {}, window size {}, replicate {}, window {} (bases "
              "{}-{}) is skipped because the number of eigengaps ({}) or the "
              "max number of clusters ({}) is less than 1",
              transcript.name, window_size, replicate_index + 1,
              window_index + 1, window.start_base + 1,
              window.start_base + window_size, log_data.eigengaps,
              args.max_clusters());
        } else if constexpr (std::is_same_v<variant, log_data::Permuting>) {
          std::string message =
              std::format("Transcript {}, window size {}, replicate {}, window "
                          "{} (bases {}-{}):",
                          transcript.name, window_size, replicate_index + 1,
                          window_index + 1, window.start_base + 1,
                          window.start_base + window_size);

          if (log_data.data.empty()) {
            logger::debug("{} finished PTBA without any information", message);
            return;
          }

          auto print_permutation_log_data = [&](auto const
                                                    &permutation_log_data) {
            std::visit(
                [&](auto const &permutation_log_data) {
                  using variant = std::decay_t<decltype(permutation_log_data)>;
                  if constexpr (std::is_same_v<
                                    variant,
                                    log_data::permuting::NotEnoughReads>) {
                    std::format_to(std::back_inserter(message),
                                   " does not have enough reads ({}, min = "
                                   "{}) on permutation {}",
                                   permutation_log_data.filtered_reads,
                                   args.min_filtered_reads(),
                                   permutation_log_data.permutation + 1);
                  } else if constexpr (std::is_same_v<variant,
                                                      log_data::permuting::
                                                          NewValidEigengap>) {
                    std::format_to(std::back_inserter(message),
                                   " new valid eigengap found (index = {}, ",
                                   permutation_log_data.new_eigengap_index);
                    if (permutation_log_data.previous_eigengap_index
                            .has_value()) {
                      std::format_to(
                          std::back_inserter(message), "previous index = {}",
                          permutation_log_data.previous_eigengap_index.value());
                    } else {
                      std::format_to(std::back_inserter(message),
                                     "no previous one");
                    }
                    std::format_to(std::back_inserter(message),
                                   ") on permutation {}, eigengap difference "
                                   "({}) >= cumulative difference ({}) * min "
                                   "eigengap threshold ({})",
                                   permutation_log_data.permutation + 1,
                                   permutation_log_data.eigengap_difference,
                                   permutation_log_data.cumulative_difference,
                                   args.min_eigengap_threshold());
                  } else if constexpr (
                      std::is_same_v<variant,
                                     log_data::permuting::
                                         SignificantEigengapLowDifference>) {
                    std::format_to(
                        std::back_inserter(message),
                        " eigengap with index {} is significant on permutation "
                        "{}, but the absolute eigengap difference ({}) is too "
                        "low (threshold = {}) -- ",
                        permutation_log_data.current_eigengap_index,
                        permutation_log_data.permutation + 1,
                        permutation_log_data.eigengap_difference,
                        args.eigengap_diff_absolute_threshold());
                    if (permutation_log_data.valid_eigengap_index.has_value()) {
                      std::format_to(
                          std::back_inserter(message),
                          "valid eigengap index = {}, ",
                          permutation_log_data.valid_eigengap_index.value());

                    } else if (permutation_log_data.current_eigengap_index !=
                               0) {
                      std::format_to(std::back_inserter(message),
                                     "no valid eigengaps before, ");
                    }
                    std::format_to(
                        std::back_inserter(message),
                        "distribution is {}evaluated",
                        permutation_log_data.distribution_is_evaluated
                            ? ""
                            : "not ");
                  } else if constexpr (std::is_same_v<
                                           variant,
                                           log_data::permuting::
                                               NotSignificantEigengap>) {
                    std::format_to(
                        std::back_inserter(message),
                        " eigengap with index {} is not significant on "
                        "permutation {}",
                        permutation_log_data.current_eigengap_index,
                        permutation_log_data.permutation + 1);
                    if (permutation_log_data.valid_eigengap_index.has_value()) {
                      std::format_to(
                          std::back_inserter(message),
                          " -- valid eigengap index = {}",
                          permutation_log_data.valid_eigengap_index.value());

                    } else if (permutation_log_data.current_eigengap_index !=
                               0) {
                      std::format_to(std::back_inserter(message),
                                     " -- no valid eigengaps before");
                    }
                  } else if constexpr (std::is_same_v<variant,
                                                      log_data::permuting::
                                                          SolutionFound>) {
                    std::visit(
                        [&](auto const &solution) {
                          using variant = std::decay_t<decltype(solution)>;
                          if constexpr (
                              std::is_same_v<
                                  variant, log_data::permuting::solution_found::
                                               UsefulEigengapIndex>) {
                            std::format_to(
                                std::back_inserter(message),
                                " found a solution in permutation {}, with "
                                "eigengap index ({}) == useful eigengaps ({}) ",
                                permutation_log_data.permutation + 1,
                                permutation_log_data.eigengap_index,
                                permutation_log_data.useful_eigengaps);

                          } else if constexpr (
                              std::is_same_v<
                                  variant, log_data::permuting::solution_found::
                                               OverExtendedSearch>) {
                            std::format_to(
                                std::back_inserter(message),
                                " found a solution in permutation {}, with "
                                "eigengap index {}, reached checking eigengap "
                                "index {} (> valid index + {}) without any "
                                "useful "
                                "information",
                                permutation_log_data.permutation + 1,
                                solution.valid_eigengap_index,
                                permutation_log_data.eigengap_index,
                                args.extended_search_eigengaps() + 1);

                          } else {
                            static_assert(false, "non-exhaustive visitor");
                          }
                        },
                        permutation_log_data.solution);
                  } else {
                    static_assert(false, "non-exhaustive visitor");
                  }
                },
                permutation_log_data);
          };

          print_permutation_log_data(log_data.data[0]);
          std::ranges::for_each(log_data.data | std::views::drop(1),
                                [&](auto const &permutation_log_data) {
                                  message.push_back(';');
                                  print_permutation_log_data(
                                      permutation_log_data);
                                });

          logger::debug("{}", message);
        } else {
          static_assert(false, "non-exhaustive visitor");
        }
      },
      log_data);
}
