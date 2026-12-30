#pragma once
// Job checkpoints on the host volume: <root>/<job-key>/e<epoch>/state.<n>.bin, written
// atomically (tmp + fsync + rename + fsync of the directory); the newest `keep` files of an epoch are
// kept. The epoch in the path keeps a stale worker (lease lost) from deleting a newer worker's state.
#include <cstdint>
#include <optional>
#include <string>

namespace voa::engine {

class CheckpointStore {
public:
    explicit CheckpointStore(std::string root, int keep = 2) : root_(std::move(root)), keep_(keep) {}

    // Writes `bytes` as the next state of (job_key, epoch); returns the path written.
    std::string write(const std::string& job_key, std::int64_t epoch, const std::string& bytes) const;
    // Reads a checkpoint by path (as stored in job.checkpoint).
    static std::optional<std::string> read(const std::string& path);
    // Free bytes on the filesystem of the root (workers pause below a threshold).
    std::uint64_t free_bytes() const;
    const std::string& root() const { return root_; }

private:
    std::string root_;
    int keep_;
};

}  // namespace voa::engine
