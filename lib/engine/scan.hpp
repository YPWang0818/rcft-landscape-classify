#pragma once
// Scan mode (doc/architecture.md): the per-vector stages mlde-extensions, character-exclude, simple-voa-identification
// work on rows of `vector` instead of jobs. Each stage owns the columns <p>_status, <p>_output, <p>_version,
// <p>_input of vector (p = mlde | excl | ident).
//
// An item needs the stage when its status is pending, or it is done/failed with an input hash other than the
// current one (the upstream result or the stage's configuration changed: the stage re-runs, not only on an
// algo_version bump), and every required upstream stage is done. Deferred items (a per-item time limit hit)
// are retried with the limit doubled per deferral, only when no other item of the stage is waiting.
//
// Leases are per item with the vector's lease_owner / lease_epoch / lease_until (epoch += 1 on every lease: a
// fencing token). Every write is fenced on (id, lease_owner, lease_epoch); a worker whose lease expired and was
// re-leased writes nothing. Expired leases need no reclaim step: an item whose lease_until has passed is
// leasable again.
//
// Finding the items (schema 4). A lease must not walk the finished rows of a result: on a space of 2e5
// vectors that walk took 0.5 s and more, half of it inside the write transaction, and the workers of every stage
// queued on the write lock. The items are found through partial indexes, per stage p with upstream stage u:
//   vector_<p>_todo     (result_id[, <u>_status], id, lease_until) WHERE <p>_status = 'pending'
//   vector_<p>_deferred (result_id, id)                               WHERE <p>_status = 'deferred'
//   vector_<p>_input    (result_id, <p>_input)                        WHERE <p>_status IN ('done', 'failed')
// A lease takes pending items first (in id order), then items whose input hash differs from the current one
// (three range probes of vector_<p>_input: NULL, below, above). A database without these indexes (before
// `voa-admin db migrate`) is scanned the old way.
#include <atomic>
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <vector>

#include "engine/sqlite.hpp"
#include "engine/worker.hpp"

namespace voa::engine {

struct ScanStage {
    std::string prefix;                  // mlde | excl | ident
    std::vector<std::string> requires_;  // upstream prefixes that must be done
    long version = 1;                    // the stage's algo_version
};

struct ScanItem {
    std::int64_t id = 0, epoch = 0, result_id = 0;
    std::string a;      // JSON coordinate vector
    std::string flags;  // JSON list (current)
    int deferrals = 0;
    std::string status;  // the status when leased
};

struct ScanOutput {
    std::string status;  // done | deferred | failed
    std::string output;  // JSON (done / failed)
    std::vector<std::string> add_flags;
    std::string verdict;  // non-empty: sets vector.verdict (consistent | excluded); the exclusion stage
};

class Scanner {
public:
    Scanner(Db& db, ScanStage stage, int lease_s = 600);

    // Leases up to n items of one result that need the stage under input hash `input`; deferred = true leases only
    // deferred items, false only the others.
    std::vector<ScanItem> lease(const std::string& owner, std::int64_t result_id, const std::string& input, int n, bool deferred,
                                std::int64_t now);
    // Extends the leases of `items` (fenced); false if any was lost.
    bool heartbeat(const std::string& owner, const std::vector<ScanItem>& items, std::int64_t now);
    // Records the stage output of one item (fenced); false if the lease was lost.
    bool write(const std::string& owner, const ScanItem& item, const ScanOutput& out, const std::string& input);
    // Gives an unprocessed item back (fenced, no change of status).
    void release(const std::string& owner, const ScanItem& item);
    // At worker start: the pending and deferred items still leased to `owner` (it died) are released; a stale item
    // (done or failed, leased again for a new input hash) waits for its lease to run out. Found through the partial
    // indexes and read before the write lock is taken (no walk of the table).
    int release_owner(const std::string& owner);
    // Items of the stage that still need work (any result): pending/stale (deferred = false) or deferred.
    std::int64_t waiting(bool deferred, std::int64_t now);
    // Has the result more than n vectors? (at most n + 1 steps of the index vector_result)
    bool larger_than(std::int64_t result_id, std::int64_t n);
    // Parks the stage for every pending or deferred item of the result: status 'parked', which no stage leases (not
    // pending, deferred, done or failed). In short transactions; returns the number of items. To take a result back,
    // set the status columns to 'pending' again.
    std::int64_t park(std::int64_t result_id);
    // Is any item of the stage pending or deferred, with its upstream stages done and no live lease? (index lookup)
    bool any_waiting(std::int64_t now);

    const ScanStage& stage() const { return st_; }
    // Does the database have the schema-4 indexes of this stage (else: the walk of before)?
    bool indexed() const { return indexed_; }
    // The query plans of the lease of one result, one line per condition (tests, diagnosis).
    std::vector<std::string> explain_lease(std::int64_t result_id, bool deferred);

private:
    std::string needs_sql(bool deferred) const;  // the WHERE clause of an item needing the stage (?2 = input)
    // The conditions (on ?2 input, ?3 now, ?5 result) under which an item is leasable, tried in this order; each is
    // answered by one partial index.
    std::vector<std::string> lease_conditions(bool deferred) const;
    std::vector<ScanItem> lease_where(const std::string& cond, bool ordered, const std::string& owner, std::int64_t result_id,
                                      const std::string& input, int n, std::int64_t now);
    Db& db_;
    ScanStage st_;
    int lease_s_;
    bool indexed_ = false;
};

// The module side of a scan worker.
struct ScanFns {
    // The results to scan, in order (e.g. complete results with a character space).
    std::function<std::vector<std::int64_t>(Db&)> results;
    // The input hash of the stage for one result (upstream data + stage version + configuration); nullopt: skip.
    std::function<std::optional<std::string>(Db&, std::int64_t result_id)> input;
    // Processes one item within `limit_s` seconds (a Timeout-like overrun returns status deferred).
    std::function<ScanOutput(Db&, std::int64_t result_id, const ScanItem&, double limit_s, const std::atomic<bool>& stop)> process;
};

struct ScanOptions {
    int batch = 20;            // items per lease
    double item_limit_s = 60;  // per-item limit, doubled per deferral
    // Idle cost: a full pass computes every result's input hash and probes its vectors, so it runs only
    // when some item is pending or deferred (one indexed query), and every full_scan_s regardless (stale input
    // hashes: in practice a new version, which restarts the workers anyway). While idle the poll interval doubles
    // from poll_s up to idle_poll_max_s.
    int full_scan_s = 1800;
    int idle_poll_max_s = 60;
    // Fairness between results (production round 2): a worker leaves a result after result_slice_s seconds of
    // batches and comes back to it in the next pass, so one large result (B08-00106 at c = 20: 7,686,129 vectors)
    // does not hold every later result behind it. 0: one batch per result and pass; negative: no limit (a result is
    // drained before the next one, the behaviour until then). Deferred items get slices too, so they yield to new
    // pending items after each one.
    double result_slice_s = 120;
    // A result with more than max_result_vectors vectors is not processed (default 200,000; B08-00106
    // at c = 20 has 7,686,129): the stage parks its items (Scanner::park) the first time it would lease one. 0: no limit.
    std::int64_t max_result_vectors = 200000;
    // The write-ahead log is truncated when its file has reached wal_truncate_bytes (0: never), checked at most
    // every wal_check_s seconds (Db::truncate_wal).
    std::uintmax_t wal_truncate_bytes = 1ULL << 30;
    int wal_check_s = 300;
};

// The scan loop: passes over the results, a slice of batches per result (ScanOptions::result_slice_s), until nothing
// waits (--once) or a signal stops it.
int run_scan_worker(const WorkerOptions& o, const ScanStage& stage, const ScanOptions& so, const ScanFns& fns);

}  // namespace voa::engine
