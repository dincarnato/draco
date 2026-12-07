#pragma once

#include <ios>

/// Restores the format flags and the precision of a stream when it goes out
/// of scope.
struct IosSaver {
  IosSaver(std::ios_base &stream) noexcept
      : stream(&stream), flags(stream.flags()) {}
  IosSaver(IosSaver const &) = delete;
  IosSaver &operator=(IosSaver const &) = delete;

  ~IosSaver() noexcept { stream->setf(flags); }

private:
  std::ios_base *stream;
  std::ios_base::fmtflags flags;
};
