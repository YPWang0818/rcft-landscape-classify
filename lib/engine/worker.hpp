#pragma once
// The queue-mode worker runtime shared by the bootstrap modules (doc/architecture.md).
//
// One worker process per container. The loop: release own stale leases (a previous incarnation
// died), reclaim expired leases, claim the next job of the module, run it with a heartbeat thread and
// a soft budget, then finish / yield / fail it, all fenced. SIGTERM or SIGINT makes the running job
// yield at its next safe point (its place in the queue is kept) and the worker exit.
//
// A module implements one function JobReturn(JobContext&). It must call ctx.should_yield() at safe
// points and, when it returns Outcome::yield, have saved a checkpoint with ctx.save_checkpoint().
#include <atomic>
#include <chrono>
#include <cstdint>
#include <functional>
#include <optional>
#include <string>

#include "engine/checkpoint.hpp"
#include "engine/queue.hpp"
#include "nlohmann/json.hpp"

namespace voa::engine {

using nlohmann::json;

// Thrown by JobContext operations when the lease was lost (the job belongs to someone else now).
struct LeaseLost : std::runtime_error {
    LeaseLost() : std::runtime_error("lease lost") {}
};

enum class Outcome { done, yield, failed };
struct JobReturn {
    Outcome outcome = Outcome::done;
    std::string error;
};

struct WorkerOptions {
    std::string db_path;
    std::string module;
    std::string owner;            // worker (container) name; default $VOA_WORKER_NAME or host-pid
    std::string checkpoint_root;  // default <db dir>/checkpoints
    int poll_s = 10;
    int heartbeat_s = 30;
    bool once = false;            // exit when the queue is empty
    int max_jobs = 0;             // exit after this many jobs (0: no limit)
    std::uint64_t min_free_bytes = 2ULL << 30;
    QueuePolicy policy;
    json config;                  // resolved module configuration
    std::string config_hash;
};

class JobContext {
public:
    JobContext(Db& db, Queue& q, const CheckpointStore& ck, Lease lease, json params,
               std::chrono::steady_clock::time_point deadline, const std::atomic<bool>& stop,
               const std::atomic<bool>& lost);

    const Lease& lease() const { return lease_; }
    // The module configuration merged with the job's own overrides.
    const json& params() const { return params_; }
    Db& db() { return db_; }

    bool stop_requested() const { return stop_.load(); }
    bool lost() const { return lost_.load(); }
    // True when the job should stop at this safe point (budget spent, stop requested, lease lost).
    bool should_yield() const;
    double seconds_left() const;

    // The latest checkpoint of the job, if any (a resumed job starts from it).
    std::optional<std::string> load_checkpoint() const;
    // Writes a checkpoint and records it on the job (fenced). Throws LeaseLost.
    void save_checkpoint(const std::string& bytes);
    // Commits partial results in a fenced transaction. Throws LeaseLost.
    void commit(const std::function<void(Db&)>& write);
    // Results written in the same transaction that marks the job done.
    void set_final_results(std::function<void(Db&)> write) { final_ = std::move(write); }
    const std::function<void(Db&)>& final_results() const { return final_; }
    const std::optional<std::string>& last_checkpoint() const { return last_ck_; }

private:
    Db& db_;
    Queue& q_;
    const CheckpointStore& ck_;
    Lease lease_;
    json params_;
    std::chrono::steady_clock::time_point deadline_;
    const std::atomic<bool>& stop_;
    const std::atomic<bool>& lost_;
    std::function<void(Db&)> final_;
    std::optional<std::string> last_ck_;
};

using JobFn = std::function<JobReturn(JobContext&)>;

// Runs the worker loop until stopped; returns the process exit code.
int run_queue_worker(const WorkerOptions& opts, const JobFn& fn);

// Parses the common worker command line:
//   --db PATH --defaults defaults.yaml [--config extra.yaml]... [--set k=v]... [--owner NAME]
//   [--checkpoints DIR] [--poll S] [--heartbeat S] [--lease S] [--max-rounds N] [--max-attempts N]
//   [--once] [--max-jobs N] [--min-free-gb G]
// The module name is fixed by the binary. Throws std::invalid_argument on bad usage.
WorkerOptions parse_worker_cli(int argc, char** argv, const std::string& module);

// Shared with the scan worker (engine/scan.hpp): SIGTERM / SIGINT set the stop flag.
void install_worker_signals();
const std::atomic<bool>& worker_stop_flag();
void sleep_unless_stopped(int s);

// Unix time in seconds (the clock of the queue).
std::int64_t unix_now();
// A log line on stderr: "<iso time> <module> <owner> <message>".
void log_line(const WorkerOptions& o, const std::string& msg);

}  // namespace voa::engine
