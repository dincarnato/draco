#include "analysis.hpp"
#include "transcript.hpp"
#include "window.hpp"

#include "jsonify.hpp"

#include <cassert>
#include <optional>

#if __has_include(<filesystem>)
#include <filesystem>
namespace fs = std::filesystem;
#elif __has_include(<experimental/filesystem>)
#include <experimental/filesystem>
namespace fs = std::experimental::filesystem;
#else
#error "Missing filesystem header"
#endif

namespace results {

Analysis::Analysis(Args const &args)
    : args(&args), jsonStream(fs::path(args.output_filename())) {
  // The thread that writes the transcripts is started only when the file is
  // open: an exception that leaves the constructor while the thread runs
  // ends the program without a message.
  if (jsonStream.fail())
    throw std::ofstream::failure("output json file cannot be opened");
  streamer = std::thread([this] { streamerLoop(); });
}

Analysis::~Analysis() noexcept {
  {
    std::lock_guard lock(queueMutex);
    stop = true;
  }
  queueCv.notify_one();
  if (streamer.joinable()) {
    streamer.join();
  }

  if (jsonStream.is_open()) {
    if (not started)
      initStream();

    jsonStream << "]}";
  }
}

void Analysis::initStream() {
  if (std::exchange(started, true))
    return;

  jsonStream << '{';
  if (args != nullptr) {
    jsonify(jsonStream, "params", *args) << ',';
  }
  jsonify(jsonStream, "transcripts") << ":[";
}

void Analysis::addTranscript(Transcript &&transcript) {
  assert(not stop.load(std::memory_order_acquire));

  std::lock_guard lock(queueMutex);
  transcripts_.push(std::move(transcript));
  queueCv.notify_one();
}

std::queue<Transcript> const &Analysis::transcripts() const noexcept {
  return transcripts_;
}

void Analysis::streamerLoop() noexcept {
  for (;;) {
    std::optional<Transcript> transcript;
    {
      std::unique_lock lock(queueMutex);
      queueCv.wait(lock, [&] {
        return stop.load(std::memory_order_acquire) or not transcripts_.empty();
      });
      // the end of the analysis is honoured only once the queue is empty:
      // the transcripts still queued at that moment are written too
      if (transcripts_.empty()) {
        return;
      }
      transcript = std::move(transcripts_.front());
      transcripts_.pop();
    }

    if (not started)
      initStream();

    if (std::exchange(writtenFirstTranscript, true))
      jsonStream << ',';
    jsonify(jsonStream, *transcript);
  }
}

} // namespace results
