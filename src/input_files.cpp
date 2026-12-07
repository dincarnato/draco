#include "input_files.hpp"

#include <algorithm>
#include <cerrno>
#include <system_error>
#include <utility>

#include <fcntl.h>
#include <fmt/format.h>
#include <unistd.h>

namespace fs = std::filesystem;

namespace input_files {

namespace {

// "the MM file 'reads.mm' (--mm)"
std::string named(std::string_view what, std::string_view option,
                  fs::path const &path) {
  return fmt::format("the {} '{}' ({})", what, path.string(), option);
}

std::string system_reason(int error_number) {
  return std::error_code(error_number, std::generic_category()).message();
}

// Whether the user of this process may read (R_OK) or write (W_OK) `path`,
// or make files in the directory `path` (W_OK | X_OK): nothing when he may,
// the reason of the system when he may not. The file is asked about and not
// opened: opening a file to try it would create it, change it, or take the
// other end of a pipe.
std::optional<int> access_refused(fs::path const &path, int mode) {
  if (::faccessat(AT_FDCWD, path.c_str(), mode, AT_EACCESS) == 0) {
    return std::nullopt;
  }
  return errno;
}

// The name under which a file written as `path` is made: a link that leads
// to nothing yet is followed, as the open that creates the file follows it.
// Nothing when the links lead back to themselves, or are more than Linux
// follows (40).
std::optional<fs::path> written_name(fs::path path) {
  constexpr unsigned most_links = 40;
  std::error_code error;
  // (one turn more than links: the last turn finds the end of the last link)
  for (unsigned links = 0; links <= most_links; ++links) {
    if (not fs::is_symlink(fs::symlink_status(path, error)) or
        fs::exists(fs::status(path, error))) {
      return path;
    }
    auto const target = fs::read_symlink(path, error);
    if (error) {
      return std::nullopt;
    }
    path = target.is_absolute() ? target : path.parent_path() / target;
  }
  return std::nullopt;
}

// The whole name of `path`: made absolute, the part that exists resolved
// (links, "." and ".."), the rest tidied, and "name/" made "name". Nothing
// when the system cannot say.
// (made absolute first: a relative name of which no part exists would
// otherwise stay relative, and differ from the same name written "./name")
std::optional<fs::path> resolved_name(fs::path const &path) {
  std::error_code error;
  auto const absolute = fs::absolute(path, error);
  if (error) {
    return std::nullopt;
  }
  auto name = fs::weakly_canonical(absolute, error);
  if (error) {
    return std::nullopt;
  }
  return name.has_filename() ? name : name.parent_path();
}

// Whether `inner` is `outer` or is below it, by their whole names.
bool is_or_is_below(fs::path const &inner, fs::path const &outer) {
  auto const inner_name = resolved_name(inner);
  auto const outer_name = resolved_name(outer);
  if (not inner_name.has_value() or not outer_name.has_value()) {
    return false;
  }
  return std::mismatch(outer_name->begin(), outer_name->end(),
                       inner_name->begin(), inner_name->end())
             .first == outer_name->end();
}

// Whether the part of `path` that does not exist yet has no ".." in it. The
// system does not resolve "name/.." while "name" does not exist (or is not
// a directory), but the whole name above tidies it away: such a path must
// not be judged by its whole name.
bool new_part_is_plain(fs::path const &path) {
  std::error_code error;
  fs::path walked;
  bool is_new = false;
  for (auto const &part : path) {
    walked /= part;
    if (not is_new and not fs::exists(fs::status(walked, error))) {
      is_new = true;
    }
    if (is_new and part == "..") {
      return false;
    }
  }
  return true;
}

} // namespace

// The same file under two names. Two regular files that exist are compared
// by the file system (links included); when one does not exist yet the names
// are compared, after the part that exists has been resolved. A device or a
// pipe is never "the same file": /dev/null can take two outputs.
bool same_file(fs::path const &first, fs::path const &second) {
  std::error_code error;
  auto const first_status = fs::status(first, error);
  auto const second_status = fs::status(second, error);
  auto const special = [](fs::file_status const &status) {
    return fs::exists(status) and not fs::is_regular_file(status);
  };
  if (special(first_status) or special(second_status)) {
    return false;
  }
  if (fs::exists(first_status) and fs::exists(second_status)) {
    auto const equivalent = fs::equivalent(first, second, error);
    return not error and equivalent;
  }
  auto const first_name = resolved_name(first);
  auto const second_name = resolved_name(second);
  return first_name.has_value() and second_name.has_value() and
         *first_name == *second_name;
}

std::optional<std::string> check_readable_file(std::string_view what,
                                               std::string_view option,
                                               fs::path const &path,
                                               bool whole_file) {
  if (path.empty()) {
    return fmt::format("no name was given for the {} ({})", what, option);
  }

  std::error_code error;
  auto const status = fs::status(path, error);
  if (status.type() == fs::file_type::not_found) {
    std::error_code link_error;
    if (fs::is_symlink(fs::symlink_status(path, link_error))) {
      return fmt::format("{} is a link to a file that does not exist",
                         named(what, option, path));
    }
    return fmt::format("{} does not exist", named(what, option, path));
  }
  if (error) {
    return fmt::format("{} cannot be read: {}", named(what, option, path),
                       error.message());
  }
  if (fs::is_directory(status)) {
    return fmt::format("{} is a directory, not a file",
                       named(what, option, path));
  }
  if (whole_file and not fs::is_regular_file(status)) {
    return fmt::format("{} is not a regular file", named(what, option, path));
  }
  if (auto const refused = access_refused(path, R_OK); refused.has_value()) {
    return fmt::format("{} cannot be read: {}", named(what, option, path),
                       system_reason(*refused));
  }
  if (whole_file) {
    auto const size = fs::file_size(path, error);
    if (not error and size == 0) {
      return fmt::format("{} is empty", named(what, option, path));
    }
  }
  return std::nullopt;
}

std::optional<std::string>
check_writable_file(std::string_view what, std::string_view option,
                    fs::path const &path,
                    fs::path const &directory_to_be_made) {
  if (path.empty()) {
    return fmt::format("no name was given for the {} ({})", what, option);
  }

  auto const written = written_name(path);
  if (not written.has_value()) {
    return fmt::format("{} cannot be written: it is a link that leads back "
                       "to itself, or the first of more than 40 links",
                       named(what, option, path));
  }

  std::error_code error;
  auto const status = fs::status(*written, error);
  if (fs::is_directory(status)) {
    return fmt::format("{} cannot be written: it is a directory",
                       named(what, option, path));
  }
  if (fs::exists(status)) {
    if (auto const refused = access_refused(*written, W_OK);
        refused.has_value()) {
      return fmt::format("{} cannot be written: {}", named(what, option, path),
                         system_reason(*refused));
    }
    return std::nullopt;
  }
  if (status.type() != fs::file_type::not_found) {
    // the system could not say whether the file exists
    return fmt::format("{} cannot be written: {}", named(what, option, path),
                       error.message());
  }

  // A file that does not exist yet: its directory must exist and take a new
  // file.
  auto directory = written->parent_path();
  if (directory.empty()) {
    directory = ".";
  }
  auto const directory_status = fs::status(directory, error);
  if (directory_status.type() == fs::file_type::not_found and
      not directory_to_be_made.empty() and new_part_is_plain(directory) and
      new_part_is_plain(directory_to_be_made) and
      is_or_is_below(directory_to_be_made, directory)) {
    // the directory is made before the file is written, as the directory
    // that will be made or as one of its parents (two names without ".."
    // in the part that is new: their whole names say where they will be)
    return std::nullopt;
  }
  if (not fs::exists(directory_status)) {
    return fmt::format("{} cannot be written: the directory '{}' does not "
                       "exist",
                       named(what, option, path), directory.string());
  }
  if (not fs::is_directory(directory_status)) {
    return fmt::format("{} cannot be written: '{}' is not a directory",
                       named(what, option, path), directory.string());
  }
  if (auto const refused = access_refused(directory, W_OK | X_OK);
      refused.has_value()) {
    return fmt::format("{} cannot be written: the directory '{}' cannot be "
                       "written to ({})",
                       named(what, option, path), directory.string(),
                       system_reason(*refused));
  }
  return std::nullopt;
}

std::optional<std::string> check_creatable_directory(std::string_view what,
                                                     std::string_view option,
                                                     fs::path const &path) {
  if (path.empty()) {
    return fmt::format("no name was given for the {} ({})", what, option);
  }

  // The deepest part of the path that exists: it must be a directory in
  // which files and directories can be made.
  std::error_code error;
  auto existing = path;
  for (;;) {
    auto const status = fs::status(existing, error);
    if (fs::exists(status)) {
      if (not fs::is_directory(status)) {
        return fmt::format("{} cannot be created: '{}' is not a directory",
                           named(what, option, path), existing.string());
      }
      break;
    }
    if (fs::is_symlink(fs::symlink_status(existing, error))) {
      return fmt::format("{} cannot be created: '{}' is a link to a "
                         "directory that does not exist",
                         named(what, option, path), existing.string());
    }
    // (the parent of a bare name is the current directory)
    auto parent =
        existing.has_parent_path() ? existing.parent_path() : fs::path(".");
    if (parent == existing) {
      return fmt::format("{} cannot be created", named(what, option, path));
    }
    existing = std::move(parent);
  }
  if (auto const refused = access_refused(existing, W_OK | X_OK);
      refused.has_value()) {
    return fmt::format("{} cannot be created: '{}' cannot be written to ({})",
                       named(what, option, path), existing.string(),
                       system_reason(*refused));
  }
  return std::nullopt;
}

std::vector<std::string> check(Files const &files) {
  std::vector<std::string> problems;
  auto const add = [&](std::optional<std::string> problem) {
    if (problem.has_value()) {
      problems.push_back(std::move(*problem));
      return true;
    }
    return false;
  };

  struct Named {
    std::string_view what;
    std::string_view option;
    fs::path const *path;
    // the name under which the file is made (see written_name)
    fs::path made_as;
  };
  std::vector<Named> read;
  for (auto const &mm : files.mm) {
    add(check_readable_file("MM file", "--mm", mm, true));
    read.push_back({"MM file", "--mm", &mm, mm});
  }
  if (not files.whitelist.empty()) {
    add(check_readable_file("whitelist file", "--whitelist", files.whitelist,
                            false));
    read.push_back(
        {"whitelist file", "--whitelist", &files.whitelist, files.whitelist});
  }

  std::vector<Named> written;
  written.push_back({"output file", "--output", &files.output,
                     written_name(files.output).value_or(files.output)});
  if (not files.raw_n_clusters.empty()) {
    written.push_back(
        {"file of the raw numbers of clusters", "--outputRawNClusters",
         &files.raw_n_clusters,
         written_name(files.raw_n_clusters).value_or(files.raw_n_clusters)});
  }
  // The directory of the assignments is made before the files are written:
  // when it can be made, a file can be written in it, or in a parent that is
  // made with it.
  auto const assignments_what = "directory of the assignments";
  auto const assignments_option = "--assignmentsDumpDir";
  std::optional<std::string> assignments_problem;
  fs::path directory_to_be_made;
  if (not files.assignments_directory.empty()) {
    assignments_problem = check_creatable_directory(
        assignments_what, assignments_option, files.assignments_directory);
    if (not assignments_problem.has_value()) {
      directory_to_be_made = files.assignments_directory;
    }
  }

  for (auto const &output : written) {
    // a file that is read must not be written over: said once, and then
    // nothing else is said about that file
    bool overwrites = false;
    for (auto const &input : read) {
      if (not output.path->empty() and not input.path->empty() and
          same_file(output.made_as, *input.path)) {
        problems.push_back(
            fmt::format("{} is also the {} ({}): it would be overwritten",
                        named(output.what, output.option, *output.path),
                        input.what, input.option));
        overwrites = true;
        break;
      }
    }
    if (not overwrites) {
      add(check_writable_file(output.what, output.option, *output.path,
                              directory_to_be_made));
    }
  }
  if (written.size() == 2 and not written[0].path->empty() and
      same_file(written[0].made_as, written[1].made_as)) {
    problems.push_back(
        fmt::format("{} is also the {} ({})",
                    named(written[1].what, written[1].option, *written[1].path),
                    written[0].what, written[0].option));
  }

  if (not files.assignments_directory.empty() and
      not add(std::move(assignments_problem))) {
    std::error_code error;
    for (auto const &output : written) {
      if (output.path->empty()) {
        continue;
      }
      // a directory and a file cannot be made under one name
      if (same_file(output.made_as, files.assignments_directory)) {
        problems.push_back(
            fmt::format("{} is also the {} ({})",
                        named(assignments_what, assignments_option,
                              files.assignments_directory),
                        output.what, output.option));
        break;
      }
      // nor a directory below the name of a file that is not made yet
      if (fs::status(output.made_as, error).type() ==
              fs::file_type::not_found and
          is_or_is_below(files.assignments_directory, output.made_as)) {
        problems.push_back(
            fmt::format("{} cannot be created: '{}' is the {} ({})",
                        named(assignments_what, assignments_option,
                              files.assignments_directory),
                        output.path->string(), output.what, output.option));
        break;
      }
    }
  }
  return problems;
}

} // namespace input_files
