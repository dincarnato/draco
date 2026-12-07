// Ptba::run and the first eigengap: unless --evalFirstEigengap, the first
// eigengap is taken as valid without being tested, so a window that is
// analysed has at least one conformation. With --maxClusters 1 only the first
// eigengap is useful: the window must get one conformation (it aborted with
// "cannot find the number of clusters" before). With --evalFirstEigengap and
// --maxClusters 1, an "alternative" result on the first eigengap ended the
// search without a valid eigengap (std::bad_optional_access): it happens on
// some permutations only (they are not seeded), so that case is run many
// times.
#include "args.hpp"
#include "mutation_map_transcript_read.hpp"
#include "ptba.hpp"
#include "ringmap_data.hpp"
#include "ringmap_matrix.hpp"
#include "test/args.hpp"

#include <algorithm>
#include <cassert>
#include <random>
#include <string>
#include <vector>

static RingmapData make_data(test::Args const &args) {
  constexpr unsigned n_bases = 120;
  constexpr unsigned n_reads = 600;
  std::string sequence;
  for (unsigned base = 0; base < n_bases; ++base) {
    sequence.push_back((base % 3 == 0) ? 'C' : 'A');
  }
  std::mt19937 generator(7);
  std::uniform_int_distribution<unsigned> position(0, n_bases - 1);
  std::uniform_int_distribution<unsigned> n_mutations(2, 5);
  RingmapMatrix matrix(n_bases);
  for (unsigned read = 0; read < n_reads; ++read) {
    std::vector<unsigned> indices;
    auto const mutations = n_mutations(generator);
    while (indices.size() < mutations) {
      auto const index = position(generator);
      if (std::ranges::find(indices, index) == std::end(indices)) {
        indices.push_back(index);
      }
    }
    std::ranges::sort(indices);
    matrix.addRead(MutationMapTranscriptRead{
        .begin = 0, .end = n_bases, .indices = std::move(indices)});
  }
  return RingmapData(sequence, std::move(matrix), 0, n_bases, args);
}

static void test_max_clusters_1_first_eigengap_not_evaluated() {
  test::Args args;
  args.max_clusters() = 1;
  assert(not args.eval_first_eigengap());
  auto const data = make_data(args);
  auto const result = Ptba(data, args).run();
  assert(result.significantIndices.size() == 1);
  assert(result.nClusters == 1);
}

static void test_max_clusters_1_first_eigengap_evaluated() {
  test::Args args;
  args.max_clusters() = 1;
  args.eval_first_eigengap() = true;
  auto const data = make_data(args);
  for (unsigned run = 0; run < 40; ++run) {
    auto const result = Ptba(data, args).run();
    assert(result.significantIndices.size() <= 1);
    assert(result.nClusters == result.significantIndices.size());
  }
}

// No permutation beyond --minPermutations: the first eigengap, not tested,
// is the solution (it aborted with "cannot find the number of clusters").
// main() now refuses these options, but Ptba must not abort on them.
static void test_no_permutation_tested() {
  test::Args args;
  args.min_permutations() = 10;
  args.max_permutations() = 10;
  auto const data = make_data(args);
  auto const result = Ptba(data, args).run();
  assert(result.significantIndices.size() == 1);
}

static void test_analysed_window_has_at_least_one_conformation() {
  test::Args args;
  auto const data = make_data(args);
  auto const result = Ptba(data, args).run();
  assert(result.significantIndices.size() >= 1);
}

int main() {
  test_max_clusters_1_first_eigengap_not_evaluated();
  test_max_clusters_1_first_eigengap_evaluated();
  test_analysed_window_has_at_least_one_conformation();
  test_no_permutation_tested();
}
