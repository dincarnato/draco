#pragma once

#include "../args.hpp"

namespace test {

struct Args : ::Args {
  auto output_filename() noexcept -> decltype(auto) {
    return (_output_filename);
  }
  auto shape() noexcept -> decltype(auto) { return (_shape); }
  auto window_size() noexcept -> decltype(auto) { return (_window_size); }
  auto window_shift() noexcept -> decltype(auto) { return (_window_shift); }
  auto window_size_fraction_transcript_size() noexcept -> decltype(auto) {
    return (_window_size_fraction_transcript_size);
  }
  auto max_collapsing_windows() noexcept -> decltype(auto) {
    return (_max_collapsing_windows);
  }
  auto min_windows_overlap() noexcept -> decltype(auto) {
    return (_min_windows_overlap);
  }
  auto max_clusters() noexcept -> decltype(auto) { return (_max_clusters); }
  auto min_permutations() noexcept -> decltype(auto) {
    return (_min_permutations);
  }
  auto max_permutations() noexcept -> decltype(auto) {
    return (_max_permutations);
  }
  auto eval_first_eigengap() noexcept -> decltype(auto) {
    return (_eval_first_eigengap);
  }
};

} // namespace test
