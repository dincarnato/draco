#pragma once

#include <ios>

/// Restores the format flags and the precision of a stream when it goes out
/// of scope.
struct IosSaver {
  IosSaver(std::ios_base &stream) noexcept
      : stream(&stream), flags(stream.flags()), precision(stream.precision()) {}
  IosSaver(IosSaver const &) = delete;
  IosSaver &operator=(IosSaver const &) = delete;

  ~IosSaver() noexcept {
    // flags(), not setf(): setf() can only add flags, so `fixed` stayed set
    stream->flags(flags);
    stream->precision(precision);
  }

private:
  std::ios_base *stream;
  std::ios_base::fmtflags flags;
  std::streamsize precision;
};
