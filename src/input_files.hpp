#pragma once

#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

/// Checks of the files named on the command line, made before the analysis
/// starts, so that a file that does not exist or cannot be written is
/// reported by its name and not by the first operation that fails on it.
/// The checks ask the system about the files and open none of them: nothing
/// is created, changed or removed, and no pipe is taken.
namespace input_files {

/// What is wrong with a file that is going to be read, or nothing. The file
/// must exist, must not be a directory and must be readable by the user.
/// With `whole_file` (an MM file, which is read from its end) it must also be
/// a regular file and must not be empty. `what` names the file in the
/// message ("MM file") and `option` the option that gave it ("--mm").
std::optional<std::string>
check_readable_file(std::string_view what, std::string_view option,
                    std::filesystem::path const &path, bool whole_file);

/// What is wrong with a file that is going to be written, or nothing. A file
/// that exists must not be a directory and must be writable by the user; for
/// a file that does not exist yet, its directory must exist and take a new
/// file. A link that leads to a file that does not exist yet is followed to
/// the place where the file will be made. `directory_to_be_made`, when it is
/// given, is a directory that will be created (with its parents) before the
/// file is written and that can be created (see check_creatable_directory):
/// the file may then be in it, or in a parent that is created with it (when
/// neither name has ".." in the part that does not exist yet).
std::optional<std::string>
check_writable_file(std::string_view what, std::string_view option,
                    std::filesystem::path const &path,
                    std::filesystem::path const &directory_to_be_made = {});

/// What is wrong with a directory that is going to be created (with its
/// parents) and written to, or nothing: the deepest part of the path that
/// exists must be a directory in which the user can make files.
std::optional<std::string>
check_creatable_directory(std::string_view what, std::string_view option,
                          std::filesystem::path const &path);

/// The same file under two names. Two regular files that exist are compared
/// by the file system (links included); when one does not exist yet the names
/// are compared, after the part that exists has been resolved. A device or a
/// pipe is never "the same file": /dev/null can take two outputs.
bool same_file(std::filesystem::path const &first,
               std::filesystem::path const &second);

/// The files of a run. An empty path is an option that was not given.
struct Files {
  std::vector<std::filesystem::path> mm;
  std::filesystem::path whitelist;
  std::filesystem::path output;
  std::filesystem::path raw_n_clusters;
  std::filesystem::path assignments_directory;
};

/// Every problem of the files of a run, one message each, in the order of
/// `Files`: the files that are read first. A file that is written must also
/// be different from every file that is read and from the other file that is
/// written, and the directory of the assignments must not have the name of
/// a file that is written, nor be below it. The directory of the assignments
/// is created before the files are written, so a file can be written in it
/// or in a parent that is created with it. Empty when the run can start.
std::vector<std::string> check(Files const &files);

} // namespace input_files
