#pragma once
// The job queue of the queue-mode modules on bootstrap_data.db (schema/bootstrap_data.sql; doc/architecture.md).
//
// Semantics:
//   claim        the queued job of lowest queue_pos; lease_epoch += 1 (fencing token), lease for
//                lease_s seconds, extended by heartbeats.
//   done         results committed (possibly in fenced chunks), then the state flips to done.
//   yield_budget the budget ran out: back to queued at queue_pos = max + 1 (end of the queue), rounds + 1;
//                incomplete after max_rounds.
//   yield_stop   SIGTERM (stop / deploy): back to queued at the same queue_pos, no round counted.
//   fail         attempts + 1; back to the end of the queue, or failed after max_attempts.
//   reclaim      running jobs whose lease expired (crash, OOM, a paused container): back to queued at
//                the same queue_pos (lost to an accident, not to its budget), attempts + 1 (failed after
//                max_attempts). release_owner does the same for a restarted worker's own leases.
// Every write of a running job is fenced on (id, lease_owner, lease_epoch, state = 'running'): a worker
// whose lease was reclaimed (and possibly re-claimed by another worker) can no longer change anything,
// and learns it from the false return value.
#include <cstdint>
#include <functional>
#include <optional>
#include <string>

#include "engine/sqlite.hpp"

namespace voa::engine {

struct Lease {
    std::int64_t job_id = 0;
    std::int64_t epoch = 0;
    std::string owner;
    std::string module;
    std::int64_t target_id = 0;
    std::string params;  // JSON overrides
    std::optional<std::string> checkpoint;
    int rounds = 0;
    int attempts = 0;
    int budget_s = 0;
};

struct QueuePolicy {
    int lease_s = 600;      // >= 10 x the heartbeat interval (30 s)
    int max_rounds = 20;
    int max_attempts = 3;
};

class Queue {
public:
    explicit Queue(Db& db, QueuePolicy p = {}) : db_(db), p_(p) {}

    // Adds a job (or returns the existing one of the same module and target).
    std::int64_t enqueue(const std::string& module, std::int64_t target_id, const std::string& params_json,
                         int budget_s, std::int64_t now);
    std::optional<Lease> claim(const std::string& module, const std::string& owner, std::int64_t now);
    bool heartbeat(const Lease& l, std::int64_t now);
    bool set_checkpoint(const Lease& l, const std::string& path, std::int64_t now);
    // Runs `write` inside a fenced transaction (partial results of a long job); false if the lease is lost.
    bool commit_chunk(const Lease& l, const std::function<void(Db&)>& write);
    // Runs `write` and flips the job to done in one fenced transaction.
    bool finish(const Lease& l, std::int64_t now, const std::function<void(Db&)>& write = {});
    bool yield_budget(const Lease& l, const std::optional<std::string>& checkpoint, std::int64_t now);
    bool yield_stop(const Lease& l, const std::optional<std::string>& checkpoint, std::int64_t now);
    bool fail(const Lease& l, const std::string& error, std::int64_t now);
    // Requeues running jobs whose lease expired; returns how many.
    int reclaim_expired(std::int64_t now);
    // At worker start: jobs still leased to `owner` (it died) are requeued as failed attempts.
    int release_owner(const std::string& owner, std::int64_t now);

    const QueuePolicy& policy() const { return p_; }

private:
    // Applies `set_sql` (an UPDATE ... SET clause body) to the leased job, fenced; returns success.
    bool fenced_update(const Lease& l, const std::string& set_sql, const std::function<void(Stmt&)>& bind_extra);
    Db& db_;
    QueuePolicy p_;
};

}  // namespace voa::engine
