#include "mutation_map_writer.hpp"

#include "mutation_map.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <ranges>
#include <string>

// A transcript with an odd number of bases (two bases per byte in the file):
// the decoding wrote the unused last half byte one character past the end
// of the sequence, over its terminating null.
static void test_odd_number_of_bases(std::filesystem::path const &path) {
  std::string const sequence = "ACGTNACGTNA";
  {
    MutationMapWriter output_mm(path);
    auto output_transcript = output_mm.transcript("odd", sequence);
  }
  MutationMap mutation_map(path.string());
  unsigned transcripts = 0;
  for (auto &&transcript : mutation_map) {
    ++transcripts;
    assert(transcript.getSequence() == sequence);
    assert(std::string(transcript.getSequence().c_str()) == sequence);
  }
  assert(transcripts == 1);
  std::filesystem::remove(path);
}

int main(int argc, const char *argv[]) {
  assert(argc == 2);
  const char *const filename = argv[1];

  auto output_mm_path = std::filesystem::path(std::tmpnam(nullptr));

  {
    MutationMap mutation_map(filename);
    MutationMapWriter output_mm(output_mm_path);

    for (auto &&transcript : mutation_map) {
      auto output_transcript =
          output_mm.transcript(transcript.getId(), transcript.getSequence());

      for (auto &&read : transcript) {
        output_transcript.add_read(read);
      }
    }
  }

  std::ifstream filename_stream(filename);
  std::ifstream output_mm_stream(output_mm_path);
  assert(
      std::ranges::equal(std::views::istream<std::uint8_t>(filename_stream),
                         std::views::istream<std::uint8_t>(output_mm_stream)));

  test_odd_number_of_bases(std::filesystem::path(std::tmpnam(nullptr)));
}
