// The checks of the files named on the command line (input_files.hpp), on
// files made in a temporary directory, and the output file of an analysis
// that cannot be opened.
#include "input_files.hpp"

#include "args.hpp"
#include "results/analysis.hpp"
#include "test/args.hpp"

#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <sys/stat.h>
#include <unistd.h>

namespace fs = std::filesystem;

namespace {

unsigned failures = 0;

void expect(bool condition, std::string_view what) {
  if (not condition) {
    ++failures;
    std::printf("FAILED: %.*s\n", static_cast<int>(what.size()), what.data());
  }
}

// no problem
void expect_fine(std::optional<std::string> const &problem,
                 std::string_view what) {
  if (problem.has_value()) {
    ++failures;
    std::printf("FAILED: %.*s: unexpected \"%s\"\n",
                static_cast<int>(what.size()), what.data(), problem->c_str());
  }
}

// a problem whose message holds every one of `parts`
void expect_problem(std::optional<std::string> const &problem,
                    std::vector<std::string> const &parts,
                    std::string_view what) {
  if (not problem.has_value()) {
    ++failures;
    std::printf("FAILED: %.*s: no problem reported\n",
                static_cast<int>(what.size()), what.data());
    return;
  }
  for (auto const &part : parts) {
    if (problem->find(part) == std::string::npos) {
      ++failures;
      std::printf("FAILED: %.*s: \"%s\" lacks \"%s\"\n",
                  static_cast<int>(what.size()), what.data(), problem->c_str(),
                  part.c_str());
    }
  }
}

void write_file(fs::path const &path, std::string_view content) {
  std::ofstream stream(path, std::ios::out | std::ios::trunc);
  stream << content;
}

std::string read_file(fs::path const &path) {
  std::ifstream stream(path);
  return std::string(std::istreambuf_iterator<char>(stream),
                     std::istreambuf_iterator<char>());
}

// The permissions of a file do not stop the administrator, nor a process
// that was given the right to ignore them: whether they are enforced is
// found by trying.
bool permissions_are_enforced(fs::path const &directory) {
  auto const probe = directory / "probe";
  write_file(probe, "x");
  fs::permissions(probe, fs::perms::none);
  bool const enforced = not std::ifstream(probe).is_open();
  fs::permissions(probe, fs::perms::owner_all);
  fs::remove(probe);
  return enforced;
}

void test_readable(fs::path const &directory, bool enforced) {
  using input_files::check_readable_file;
  auto const file = directory / "reads.mm";
  write_file(file, "content");
  expect_fine(check_readable_file("MM file", "--mm", file, true),
              "a file that exists");

  auto const missing = directory / "missing.mm";
  expect_problem(
      check_readable_file("MM file", "--mm", missing, true),
      {"the MM file '" + missing.string() + "' (--mm)", "does not exist"},
      "a file that does not exist");
  expect_problem(
      check_readable_file("MM file", "--mm", file / "below.mm", true),
      {"does not exist"}, "a file below a file");
  expect_problem(check_readable_file("MM file", "--mm", directory, true),
                 {"is a directory, not a file"}, "a directory as a file");
  expect_problem(check_readable_file("MM file", "--mm", "", true),
                 {"no name was given for the MM file (--mm)"}, "no name");

  auto const empty = directory / "empty.mm";
  write_file(empty, "");
  expect_problem(check_readable_file("MM file", "--mm", empty, true),
                 {"is empty"}, "an empty MM file");
  // an empty whitelist is a file that can be read
  expect_fine(
      check_readable_file("whitelist file", "--whitelist", empty, false),
      "an empty whitelist");

  // a link is followed; one that leads nowhere does not exist
  auto const link = directory / "link.mm";
  fs::create_symlink(file, link);
  expect_fine(check_readable_file("MM file", "--mm", link, true),
              "a link to a file");
  auto const dangling = directory / "dangling.mm";
  fs::create_symlink(missing, dangling);
  expect_problem(check_readable_file("MM file", "--mm", dangling, true),
                 {"is a link to a file that does not exist"},
                 "a link to nothing");

  // a device is not a regular file: refused where the whole file is read
  if (fs::exists("/dev/null")) {
    expect_problem(check_readable_file("MM file", "--mm", "/dev/null", true),
                   {"is not a regular file"}, "a device as an MM file");
    expect_fine(check_readable_file("whitelist file", "--whitelist",
                                    "/dev/null", false),
                "a device as a whitelist");
  }

  if (enforced) {
    auto const locked = directory / "locked.mm";
    write_file(locked, "content");
    fs::permissions(locked, fs::perms::none);
    expect_problem(check_readable_file("MM file", "--mm", locked, true),
                   {"cannot be read", "ermission"}, "a file without rights");
    fs::permissions(locked, fs::perms::owner_all);
  }
}

void test_writable(fs::path const &directory, bool enforced) {
  using input_files::check_writable_file;
  // a file that does not exist: it can be written, and it is not left behind
  auto const fresh = directory / "fresh.json";
  expect_fine(check_writable_file("output file", "--output", fresh),
              "a new file");
  expect(not fs::exists(fresh), "a new file is not left behind");

  // a file that exists keeps its content
  auto const existing = directory / "existing.json";
  write_file(existing, "kept");
  expect_fine(check_writable_file("output file", "--output", existing),
              "an existing file");
  expect(read_file(existing) == "kept", "an existing file keeps its content");

  auto const below_missing = directory / "missing" / "out.json";
  expect_problem(check_writable_file("output file", "--output", below_missing),
                 {"the output file '" + below_missing.string() + "' (--output)",
                  "cannot be written", "the directory",
                  (directory / "missing").string(), "does not exist"},
                 "a file in a directory that does not exist");
  expect(not fs::exists(directory / "missing"),
         "the missing directory is not made");
  expect_problem(
      check_writable_file("output file", "--output", existing / "out.json"),
      {"cannot be written", "is not a directory"}, "a file below a file");
  expect_problem(check_writable_file("output file", "--output", directory),
                 {"cannot be written", "it is a directory"},
                 "a directory as the output");
  expect_problem(check_writable_file("output file", "--output", ""),
                 {"no name was given for the output file (--output)"},
                 "no name");

  if (enforced) {
    auto const locked_file = directory / "locked.json";
    write_file(locked_file, "kept");
    fs::permissions(locked_file, fs::perms::owner_read);
    expect_problem(check_writable_file("output file", "--output", locked_file),
                   {"cannot be written", "ermission"},
                   "a file that may only be read");
    expect(read_file(locked_file) == "kept", "the locked file is untouched");

    auto const locked_directory = directory / "locked";
    fs::create_directory(locked_directory);
    fs::permissions(locked_directory,
                    fs::perms::owner_read | fs::perms::owner_exec);
    expect_problem(check_writable_file("output file", "--output",
                                       locked_directory / "out.json"),
                   {"cannot be written", "ermission"},
                   "a file in a directory that may only be read");
    fs::permissions(locked_directory, fs::perms::owner_all);
  }
}

void test_directory(fs::path const &directory, bool enforced) {
  using input_files::check_creatable_directory;
  auto const what = "directory of the assignments";
  auto const option = "--assignmentsDumpDir";
  expect_fine(check_creatable_directory(what, option, directory),
              "a directory that exists");
  auto const deep = directory / "a" / "b" / "c";
  expect_fine(check_creatable_directory(what, option, deep),
              "a directory to be made with its parents");
  expect(not fs::exists(directory / "a"), "nothing is made by the check");

  auto const file = directory / "file";
  write_file(file, "content");
  expect_problem(check_creatable_directory(what, option, file),
                 {"cannot be created", "is not a directory"},
                 "a file as the directory");
  expect_problem(check_creatable_directory(what, option, file / "below"),
                 {"cannot be created", file.string(), "is not a directory"},
                 "a directory below a file");
  expect_problem(check_creatable_directory(what, option, ""),
                 {"no name was given"}, "no name");

  if (enforced) {
    auto const locked = directory / "locked_directory";
    fs::create_directory(locked);
    fs::permissions(locked, fs::perms::owner_read | fs::perms::owner_exec);
    expect_problem(check_creatable_directory(what, option, locked / "below"),
                   {"cannot be created", "cannot be written to"},
                   "a directory below one that may only be read");
    fs::permissions(locked, fs::perms::owner_all);
  }
}

void test_all(fs::path const &directory) {
  auto const first = directory / "rep1.mm";
  auto const second = directory / "rep2.mm";
  auto const whitelist = directory / "whitelist.txt";
  write_file(first, "content");
  write_file(second, "content");
  write_file(whitelist, "transcript\n");

  input_files::Files files;
  files.mm = {first, second};
  files.output = directory / "out.json";
  expect(input_files::check(files).empty(), "two MM files and an output");
  expect(not fs::exists(files.output), "the output is not made by the check");

  files.whitelist = whitelist;
  files.raw_n_clusters = directory / "raw.bed";
  files.assignments_directory = directory / "assignments";
  expect(input_files::check(files).empty(), "every file given and right");

  // every problem is reported, the files that are read first
  {
    auto wrong = files;
    wrong.mm = {directory / "no1.mm", second, directory / "no2.mm"};
    wrong.whitelist = directory / "no_whitelist.txt";
    wrong.output = directory / "nowhere" / "out.json";
    wrong.raw_n_clusters = directory;
    wrong.assignments_directory = first / "below";
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 6, "six problems, one for each wrong file");
    if (problems.size() == 6) {
      expect(problems[0].find("no1.mm") != std::string::npos and
                 problems[1].find("no2.mm") != std::string::npos and
                 problems[2].find("no_whitelist.txt") != std::string::npos and
                 problems[3].find("--output") != std::string::npos and
                 problems[4].find("--outputRawNClusters") !=
                     std::string::npos and
                 problems[5].find("--assignmentsDumpDir") != std::string::npos,
             "the problems are in the order of the files");
    }
  }

  // a file that is read is not written over
  {
    auto wrong = files;
    wrong.output = second;
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 1 and
               problems[0].find("is also the MM file (--mm)") !=
                   std::string::npos and
               problems[0].find("would be overwritten") != std::string::npos,
           "the output is one of the MM files");
    expect(read_file(second) == "content", "the MM file is untouched");
  }
  {
    // the same file under another name
    auto wrong = files;
    wrong.raw_n_clusters = directory / "." / "whitelist.txt";
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 1 and
               problems[0].find("is also the whitelist file (--whitelist)") !=
                   std::string::npos,
           "the raw numbers go to the whitelist under another name");
    fs::create_symlink(first, directory / "link.json");
    wrong = files;
    wrong.output = directory / "link.json";
    expect(input_files::check(wrong).size() == 1,
           "the output is a link to an MM file");
    fs::remove(directory / "link.json");
  }
  {
    // the two files that are written are the same, and do not exist yet
    auto wrong = files;
    wrong.raw_n_clusters = directory / "." / "out.json";
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 1 and
               problems[0].find("is also the output file (--output)") !=
                   std::string::npos,
           "the two files that are written are the same");
  }
}

// Names that are relative to the current directory, as they are usually
// given on the command line.
void test_relative_names(fs::path const &directory) {
  auto const before = fs::current_path();
  fs::current_path(directory);
  write_file("relative.mm", "content");
  write_file("plain", "content");

  input_files::Files files;
  files.mm = {"relative.mm"};
  files.output = "relative.json";
  expect(input_files::check(files).empty(), "relative names that are right");
  expect(not fs::exists("relative.json"), "the relative output is not made");

  // the same file that does not exist yet, written in two ways
  files.raw_n_clusters = "./relative.json";
  {
    auto const problems = input_files::check(files);
    expect(problems.size() == 1 and
               problems[0].find("is also the output file (--output)") !=
                   std::string::npos,
           "the two relative files that are written are the same");
  }
  files.raw_n_clusters = "subdirectory/../relative.json";
  expect(not input_files::check(files).empty(),
         "a file below a directory that does not exist");
  files.raw_n_clusters.clear();
  files.output = "./relative.mm";
  expect(input_files::check(files).size() == 1,
         "the relative output is the MM file");

  // a directory is named in the message as it was given
  using input_files::check_creatable_directory;
  auto const what = "directory of the assignments";
  auto const option = "--assignmentsDumpDir";
  expect_fine(check_creatable_directory(what, option, "new"),
              "a bare name of a directory to be made");
  expect_fine(check_creatable_directory(what, option, "new/deeper/"),
              "a relative directory to be made with its parent");
  expect(not fs::exists("new"), "nothing is made by the check");
  expect_problem(check_creatable_directory(what, option, "plain/below"),
                 {"cannot be created: 'plain' is not a directory"},
                 "a relative directory below a file");
  expect_problem(check_creatable_directory(what, option, "plain"),
                 {"cannot be created: 'plain' is not a directory"},
                 "a file as the relative directory");

  fs::current_path(before);
}

// Links, hard links and pipes: the checks follow a link as the program
// will, and open nothing (a check that opened a pipe would wait here for
// its other end, and this test would not finish).
void test_links_and_pipes(fs::path const &directory) {
  using input_files::check_readable_file;
  using input_files::check_writable_file;
  auto const base = directory / "links";
  fs::create_directory(base);
  auto const mm = base / "reads.mm";
  write_file(mm, "content");

  // an output that is a link to a file that does not exist yet: it can be
  // written, and neither the link nor its target is touched
  auto const target = base / "target.json";
  auto const link = base / "link.json";
  fs::create_symlink(target, link);
  expect_fine(check_writable_file("output file", "--output", link),
              "a link to a file to be made");
  expect(fs::is_symlink(fs::symlink_status(link)), "the link is still a link");
  expect(not fs::exists(target), "the target of the link is not made");

  // a link given relative to its own directory
  auto const relative_link = base / "relative_link.json";
  fs::create_symlink("relative_target.json", relative_link);
  expect_fine(check_writable_file("output file", "--output", relative_link),
              "a relative link to a file to be made");
  expect(fs::is_symlink(fs::symlink_status(relative_link)) and
             not fs::exists(base / "relative_target.json"),
         "the relative link and its target are untouched");

  // the target is in a directory that does not exist
  auto const lost = base / "lost.json";
  fs::create_symlink(base / "nowhere" / "target.json", lost);
  expect_problem(check_writable_file("output file", "--output", lost),
                 {"the output file '" + lost.string() + "' (--output)",
                  "cannot be written", (base / "nowhere").string(),
                  "does not exist"},
                 "a link into a directory that does not exist");
  expect(fs::is_symlink(fs::symlink_status(lost)),
         "the link into nowhere is kept");

  // two links that lead to each other
  auto const round_a = base / "round_a.json";
  auto const round_b = base / "round_b.json";
  fs::create_symlink(round_b, round_a);
  fs::create_symlink(round_a, round_b);
  expect_problem(check_writable_file("output file", "--output", round_a),
                 {"cannot be written", "leads back to itself"},
                 "links that lead to each other");
  {
    // as many links in a row as the system follows (40), and one more
    auto const chain = base / "chain";
    fs::create_directory(chain);
    auto const name = [&](unsigned number) {
      return chain / ("link" + std::to_string(number));
    };
    for (unsigned number = 1; number <= 41; ++number) {
      fs::create_symlink(number == 1 ? chain / "end.json" : name(number - 1),
                         name(number));
    }
    expect_fine(check_writable_file("output file", "--output", name(40)),
                "forty links to a file to be made");
    expect_problem(check_writable_file("output file", "--output", name(41)),
                   {"cannot be written", "more than 40 links"},
                   "forty-one links to a file to be made");
    expect(not fs::exists(chain / "end.json"),
           "the end of the links is not made");
  }
  expect(fs::is_symlink(fs::symlink_status(round_a)) and
             fs::is_symlink(fs::symlink_status(round_b)),
         "the two links are kept");
  expect_problem(check_readable_file("MM file", "--mm", round_a, true),
                 {"cannot be read"}, "an MM file that is such a link");

  // a link to a file that exists: the file keeps its content
  auto const existing = base / "existing.json";
  write_file(existing, "kept");
  auto const to_existing = base / "to_existing.json";
  fs::create_symlink(existing, to_existing);
  expect_fine(check_writable_file("output file", "--output", to_existing),
              "a link to an existing file");
  expect(read_file(existing) == "kept" and
             fs::is_symlink(fs::symlink_status(to_existing)),
         "the linked file and the link are untouched");

  // a pipe: accepted as a whitelist and as an output, without being opened;
  // refused as an MM file, which is read from its end
  auto const pipe = base / "pipe";
  if (::mkfifo(pipe.c_str(), 0600) == 0) {
    expect_fine(
        check_readable_file("whitelist file", "--whitelist", pipe, false),
        "a pipe as the whitelist");
    expect_fine(check_writable_file("output file", "--output", pipe),
                "a pipe as the output");
    expect_problem(check_readable_file("MM file", "--mm", pipe, true),
                   {"is not a regular file"}, "a pipe as an MM file");
  } else {
    std::printf("no pipe can be made here: its cases are skipped\n");
  }

  input_files::Files files;
  files.mm = {mm};
  files.output = base / "out.json";
  // an empty whitelist can be read (only an MM file must not be empty)
  auto const empty_whitelist = base / "empty.txt";
  write_file(empty_whitelist, "");
  files.whitelist = empty_whitelist;
  expect(input_files::check(files).empty(), "an empty whitelist in a run");
  files.whitelist.clear();

  // the output is another name (hard link) of the MM file
  auto const hard_link = base / "hard_link.json";
  fs::create_hard_link(mm, hard_link);
  {
    auto wrong = files;
    wrong.output = hard_link;
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 1 and
               problems[0].find("is also the MM file (--mm)") !=
                   std::string::npos,
           "the output is a hard link of the MM file");
  }
  {
    // the output is a link to the place where the other output will be made
    auto wrong = files;
    wrong.raw_n_clusters = target;
    wrong.output = link;
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 1 and
               problems[0].find("is also the output file (--output)") !=
                   std::string::npos,
           "one output is a link to the other, not made yet");
  }
  {
    // a link given relative to its own directory leads to the other output
    auto const deeper = base / "deeper";
    fs::create_directory(deeper);
    fs::create_symlink("joined.json", deeper / "link.json");
    auto wrong = files;
    wrong.output = deeper / "link.json";
    wrong.raw_n_clusters = deeper / "joined.json";
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 1 and
               problems[0].find("is also the output file (--output)") !=
                   std::string::npos,
           "one output is a relative link to the other, not made yet");
  }
  {
    // what is not a regular file is never "the same file": a directory given
    // for both outputs is two problems, not three
    auto wrong = files;
    wrong.output = base;
    wrong.raw_n_clusters = base;
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 2 and
               problems[0].find("it is a directory") != std::string::npos and
               problems[1].find("it is a directory") != std::string::npos,
           "a directory given for both outputs");
  }
  if (fs::exists("/dev/null")) {
    // a device can take both outputs
    auto fine = files;
    fine.output = "/dev/null";
    fine.raw_n_clusters = "/dev/null";
    expect(input_files::check(fine).empty(), "both outputs to /dev/null");
    fine.whitelist = "/dev/null";
    expect(input_files::check(fine).empty(),
           "the whitelist and the outputs are /dev/null");
  }
  {
    // a directory and a file under one name, neither made yet
    auto wrong = files;
    wrong.assignments_directory = base / "out.json" / "";
    auto const problems = input_files::check(wrong);
    expect(problems.size() == 1 and
               problems[0].find("--assignmentsDumpDir") != std::string::npos and
               problems[0].find("is also the output file (--output)") !=
                   std::string::npos,
           "the directory of the assignments has the name of the output");
    expect(not fs::exists(base / "out.json"), "neither of the two is made");
  }
  {
    // a directory that is a link to nothing cannot be made
    auto const lost_directory = base / "lost_directory";
    fs::create_symlink(base / "no_directory", lost_directory);
    expect_problem(input_files::check_creatable_directory(
                       "directory of the assignments", "--assignmentsDumpDir",
                       lost_directory / "below"),
                   {"cannot be created", lost_directory.string(),
                    "is a link to a directory that does not exist"},
                   "a directory below a link to nothing");
  }
}

// The directory of the assignments is made before the files are written: an
// output can be in it, or in a parent that is made with it.
void test_outputs_and_assignments(fs::path const &directory) {
  using input_files::check_writable_file;
  auto const base = directory / "made";
  fs::create_directory(base);
  auto const mm = base / "reads.mm";
  write_file(mm, "content");

  input_files::Files files;
  files.mm = {mm};

  // the output is in the directory of the assignments, not made yet
  files.output = base / "results" / "out.json";
  files.assignments_directory = base / "results";
  expect(input_files::check(files).empty(),
         "the output is in the directory of the assignments");
  files.assignments_directory = base / "results" / "";
  expect(input_files::check(files).empty(),
         "the same, the directory written with a slash at its end");
  // the output is in a parent that is made with it
  files.assignments_directory = base / "results" / "dump" / "deeper";
  expect(input_files::check(files).empty(),
         "the output is in a parent of the directory of the assignments");
  // both files that are written
  files.raw_n_clusters = base / "results" / "raw.bed";
  expect(input_files::check(files).empty(),
         "both outputs are in a parent of the directory of the assignments");
  expect(not fs::exists(base / "results"), "nothing is made by the check");
  files.raw_n_clusters.clear();

  // without that directory the output has nowhere to go
  files.assignments_directory.clear();
  {
    auto const problems = input_files::check(files);
    expect(problems.size() == 1 and
               problems[0].find("--output") != std::string::npos and
               problems[0].find("does not exist") != std::string::npos,
           "the directory of the output is made by nothing");
  }
  // nor does a directory made elsewhere help, or one made above
  files.assignments_directory = base / "elsewhere";
  expect(input_files::check(files).size() == 1,
         "the directory of the assignments is another one");
  files.assignments_directory = base / "results2";
  expect(input_files::check(files).size() == 1,
         "the directory of the assignments only starts with the same letters");
  files.output = base / "results" / "deeper" / "out.json";
  files.assignments_directory = base / "results";
  expect(input_files::check(files).size() == 1,
         "the output is below the directory of the assignments");

  // ".." after a name that does not exist: the system does not go through
  // such a name, whatever directory is made
  files.output = base / "nope" / ".." / "out.json";
  files.assignments_directory = base / "dump";
  {
    auto const problems = input_files::check(files);
    expect(problems.size() == 1 and
               problems[0].find("--output") != std::string::npos and
               problems[0].find("does not exist") != std::string::npos,
           "the output goes through a name that does not exist");
  }
  // (nor through a file)
  files.output = mm / ".." / "out.json";
  expect(input_files::check(files).size() == 1,
         "the output goes through the name of a file");
  // (the same in the name of the directory of the assignments)
  files.output = base / "above" / "name";
  files.assignments_directory = base / "above" / "name" / "..";
  expect(input_files::check(files).size() == 1,
         "the directory of the assignments goes back through the output");
  // (".." in the part that exists is the directory it leads to)
  files.output = base / ".." / "made" / "results" / "out.json";
  files.assignments_directory = base / ".." / "made" / "results";
  expect(input_files::check(files).empty(),
         "names with \"..\" in the part that exists");

  // a directory of the assignments that cannot be made helps no output
  files.output = mm / "below" / "out.json";
  files.assignments_directory = mm / "below";
  {
    auto const problems = input_files::check(files);
    expect(problems.size() == 2 and
               problems[0].find("--output") != std::string::npos and
               problems[1].find("--assignmentsDumpDir") != std::string::npos,
           "the directory of the assignments cannot be made");
  }

  // the function itself
  expect_fine(check_writable_file("output file", "--output",
                                  base / "new" / "out.json", base / "new"),
              "a file in the directory to be made");
  expect_problem(
      check_writable_file("output file", "--output", base / "new" / "out.json",
                          base / "other"),
      {"cannot be written", (base / "new").string(), "does not exist"},
      "a file in a directory that is not the one to be made");

  // the directory of the assignments is below the name of the output, which
  // is not made yet: one of the two cannot be made
  files.output = base / "name";
  files.assignments_directory = base / "name" / "below";
  {
    auto const problems = input_files::check(files);
    expect(problems.size() == 1 and
               problems[0].find("--assignmentsDumpDir") != std::string::npos and
               problems[0].find("cannot be created") != std::string::npos and
               problems[0].find("is the output file (--output)") !=
                   std::string::npos,
           "the directory of the assignments is below the output");
    expect(not fs::exists(base / "name"), "neither of the two is made");
  }
  // (below a directory with the name of nothing that is written: fine)
  files.output = base / "name.json";
  expect(input_files::check(files).empty(),
         "the directory of the assignments is below another name");
}

// An output file that cannot be opened is an exception that the caller can
// report, not the end of the program (the thread that writes the output
// used to be running when the constructor gave up).
void test_analysis_output(fs::path const &directory) {
  test::Args args;
  args.output_filename() = (directory / "nowhere" / "out.json").string();
  bool thrown = false;
  try {
    results::Analysis analysis(args);
  } catch (std::exception const &) {
    thrown = true;
  }
  expect(thrown, "an analysis whose output cannot be opened throws");
}

} // namespace

int main() {
  // a directory of its own, with a name that nothing else can have
  auto pattern =
      (fs::temp_directory_path() / "draco_test_input_files_XXXXXX").string();
  if (::mkdtemp(pattern.data()) == nullptr) {
    std::printf("FAILED: no temporary directory\n");
    return 1;
  }
  fs::path const directory = pattern;

  bool const enforced = permissions_are_enforced(directory);
  if (not enforced) {
    std::printf("permissions are not enforced for this user: the cases "
                "that need them are skipped\n");
  }
  test_readable(directory, enforced);
  test_writable(directory, enforced);
  test_directory(directory, enforced);
  test_all(directory);
  test_relative_names(directory);
  test_links_and_pipes(directory);
  test_outputs_and_assignments(directory);
  test_analysis_output(directory);

  fs::remove_all(directory);
  std::printf(failures == 0 ? "all passed\n" : "FAILURES\n");
  return failures == 0 ? 0 : 1;
}
