#include "engine/scan.hpp"

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cmath>
#include <mutex>
#include <set>
#include <thread>
#include <tuple>

#include "engine/queue.hpp"

namespace voa::engine {

namespace {
bool valid_prefix(const std::string& p) { return p == "mlde" || p == "excl" || p == "ident"; }
bool has_index(Db& db, const std::string& name) {
    Stmt s(db, "SELECT 1 FROM sqlite_master WHERE type = 'index' AND name = ?1");
    s.bind(1, name);
    return s.step();
}
}  // namespace

Scanner::Scanner(Db& db, ScanStage stage, int lease_s) : db_(db), st_(std::move(stage)), lease_s_(lease_s) {
    const std::string& p = st_.prefix;
    indexed_ = valid_prefix(p) && has_index(db_, "vector_" + p + "_todo") && has_index(db_, "vector_" + p + "_deferred") &&
               has_index(db_, "vector_" + p + "_input");
}

std::vector<std::string> Scanner::lease_conditions(bool deferred) const {
    if (!valid_prefix(st_.prefix)) throw std::invalid_argument("scan: unknown stage " + st_.prefix);
    const std::string& p = st_.prefix;
    const std::string free = " AND (lease_until IS NULL OR lease_until < ?3)";
    std::string req, req_plus;  // the upstream stages are done; in `req` the first one is a key of vector_<p>_todo
    for (size_t k = 0; k < st_.requires_.size(); ++k) {
        const auto& r = st_.requires_[k];
        if (!valid_prefix(r)) throw std::invalid_argument("scan: unknown stage " + r);
        req += std::string(" AND ") + (k == 0 ? "" : "+") + r + "_status = 'done'";
        req_plus += " AND +" + r + "_status = 'done'";
    }
    // the status literals are part of the SQL text: a partial index is used only when the query implies its WHERE
    if (deferred) return {"result_id = ?5 AND " + p + "_status = 'deferred'" + req_plus + free};
    const std::string stale = "result_id = ?5 AND " + p + "_status IN ('done', 'failed') AND " + p + "_input ";
    return {"result_id = ?5 AND " + p + "_status = 'pending'" + req + free, stale + "IS NULL" + req_plus + free,
            stale + "< ?2" + req_plus + free, stale + "> ?2" + req_plus + free};
}

std::vector<std::string> Scanner::explain_lease(std::int64_t result_id, bool deferred) {
    std::vector<std::string> out;
    for (const auto& cond : lease_conditions(deferred)) {
        Stmt s(db_, "EXPLAIN QUERY PLAN SELECT id FROM vector WHERE " + cond + " LIMIT 1");
        s.bind(2, std::string("x")).bind(3, static_cast<std::int64_t>(0)).bind(5, result_id);
        std::string line;
        while (s.step()) line += (line.empty() ? "" : "; ") + s.col_text(3);
        out.push_back(line);
    }
    return out;
}

std::vector<ScanItem> Scanner::lease_where(const std::string& cond, bool ordered, const std::string& owner, std::int64_t result_id,
                                           const std::string& input, int n, std::int64_t now) {
    {  // read-only first: a result with nothing to lease must not take the write lock (every worker polls every result)
        Stmt chk(db_, "SELECT 1 FROM vector WHERE " + cond + " LIMIT 1");
        chk.bind(2, input).bind(3, now).bind(5, result_id);
        if (!chk.step()) return {};
    }
    Transaction tx(db_);
    Stmt u(db_, "UPDATE vector SET lease_owner = ?1, lease_epoch = lease_epoch + 1, lease_until = ?3 + ?4 WHERE id IN "
                "(SELECT id FROM vector WHERE " + cond + (ordered ? " ORDER BY id" : "") + " LIMIT ?6) "
                "RETURNING id, lease_epoch, result_id, a, COALESCE(flags, '[]'), deferrals, " + st_.prefix + "_status");
    u.bind(1, owner).bind(2, input).bind(3, now).bind(4, lease_s_).bind(5, result_id).bind(6, n);
    std::vector<ScanItem> out;
    while (u.step()) {
        ScanItem it;
        it.id = u.col_int(0);
        it.epoch = u.col_int(1);
        it.result_id = u.col_int(2);
        it.a = u.col_text(3);
        it.flags = u.col_text(4);
        it.deferrals = static_cast<int>(u.col_int(5));
        it.status = u.col_text(6);
        out.push_back(std::move(it));
    }
    tx.commit();
    std::sort(out.begin(), out.end(), [](const ScanItem& x, const ScanItem& y) { return x.id < y.id; });
    return out;
}

std::string Scanner::needs_sql(bool deferred) const {
    if (!valid_prefix(st_.prefix)) throw std::invalid_argument("scan: unknown stage " + st_.prefix);
    const std::string& p = st_.prefix;
    // The unary + keeps the status columns out of index selection: a lease is per result, and the status indexes
    // match nearly every row (all done), which made each lease scan the table under the write lock.
    std::string w = deferred ? "(+" + p + "_status = 'deferred')"
                             : "(+" + p + "_status = 'pending' OR (+" + p + "_status IN ('done', 'failed') AND (" + p + "_input IS NULL OR " + p +
                                   "_input != ?2)))";
    for (const auto& r : st_.requires_) {
        if (!valid_prefix(r)) throw std::invalid_argument("scan: unknown stage " + r);
        w += " AND +" + r + "_status = 'done'";
    }
    return w;
}

std::vector<ScanItem> Scanner::lease(const std::string& owner, std::int64_t result_id, const std::string& input, int n, bool deferred,
                                     std::int64_t now) {
    if (!indexed_)  // a database from before schema 4: one condition, answered by walking the rows of the result
        return lease_where("result_id = ?5 AND " + needs_sql(deferred) + " AND (lease_until IS NULL OR lease_until < ?3)", true, owner,
                           result_id, input, n, now);
    const auto conds = lease_conditions(deferred);
    for (size_t k = 0; k < conds.size(); ++k) {
        // pending and deferred items in id order (the order of their index); stale ones as the input index gives them
        auto out = lease_where(conds[k], k == 0, owner, result_id, input, n, now);
        if (!out.empty()) return out;
    }
    return {};
}

bool Scanner::heartbeat(const std::string& owner, const std::vector<ScanItem>& items, std::int64_t now) {
    Transaction tx(db_);
    Stmt u(db_, "UPDATE vector SET lease_until = ?1 + ?2 WHERE id = ?3 AND lease_owner = ?4 AND lease_epoch = ?5");
    bool all = true;
    for (const auto& it : items) {
        u.bind(1, now).bind(2, lease_s_).bind(3, it.id).bind(4, owner).bind(5, it.epoch).run();
        all = all && db_.changes() == 1;
        u.reset();
    }
    tx.commit();
    return all;
}

bool Scanner::write(const std::string& owner, const ScanItem& item, const ScanOutput& out, const std::string& input) {
    const std::string& p = st_.prefix;
    // flags: this stage's earlier flags are replaced (a re-run starts afresh), the other stages' kept
    json flags = json::parse(item.flags.empty() ? "[]" : item.flags);
    std::set<std::string> fs;
    for (const auto& f : flags) {
        const std::string s = f.get<std::string>();
        if (s.rfind(p + ":", 0) != 0) fs.insert(s);
    }
    for (const auto& f : out.add_flags) fs.insert(p + ":" + f);
    const std::string flags_json = fs.empty() ? std::string() : json(std::vector<std::string>(fs.begin(), fs.end())).dump();
    Transaction tx(db_);
    if (out.status == "deferred") {
        Stmt u(db_, "UPDATE vector SET " + p + "_status = 'deferred', deferrals = deferrals + 1, lease_owner = NULL, lease_until = NULL "
                    "WHERE id = ?1 AND lease_owner = ?2 AND lease_epoch = ?3");
        u.bind(1, item.id).bind(2, owner).bind(3, item.epoch).run();
    } else {
        if (out.status != "done" && out.status != "failed") throw std::invalid_argument("scan: status " + out.status);
        Stmt u(db_, "UPDATE vector SET " + p + "_status = ?1, " + p + "_output = ?2, " + p + "_version = ?3, " + p + "_input = ?4, "
                    "flags = ?5, verdict = COALESCE(?9, verdict), lease_owner = NULL, lease_until = NULL "
                    "WHERE id = ?6 AND lease_owner = ?7 AND lease_epoch = ?8");
        u.bind(1, out.status).bind(2, out.output).bind(3, static_cast<std::int64_t>(st_.version)).bind(4, input);
        if (flags_json.empty()) u.bind_null(5);
        else u.bind(5, flags_json);
        u.bind(6, item.id).bind(7, owner).bind(8, item.epoch);
        if (out.verdict.empty()) u.bind_null(9);
        else u.bind(9, out.verdict);
        u.run();
    }
    const bool ok = db_.changes() == 1;
    tx.commit();
    return ok;
}

void Scanner::release(const std::string& owner, const ScanItem& item) {
    Stmt u(db_, "UPDATE vector SET lease_owner = NULL, lease_until = NULL WHERE id = ?1 AND lease_owner = ?2 AND lease_epoch = ?3");
    u.bind(1, item.id).bind(2, owner).bind(3, item.epoch).run();
}

bool Scanner::larger_than(std::int64_t result_id, std::int64_t n) {
    Stmt s(db_, "SELECT 1 FROM vector WHERE result_id = ?1 LIMIT 1 OFFSET ?2");
    s.bind(1, result_id).bind(2, n);
    return s.step();
}

std::int64_t Scanner::park(std::int64_t result_id) {
    const std::string& p = st_.prefix;
    std::int64_t n = 0;
    for (const char* st : {"pending", "deferred"}) {  // each chunk is found by the partial index of its status
        Stmt u(db_, "UPDATE vector SET " + p + "_status = 'parked' WHERE id IN (SELECT id FROM vector WHERE result_id = ?1 AND " + p +
                        "_status = '" + st + "' LIMIT 20000)");
        for (;;) {
            u.reset();
            u.bind(1, result_id).run();
            if (db_.changes() == 0) break;
            n += db_.changes();
        }
    }
    return n;
}

int Scanner::release_owner(const std::string& owner) {
    // The ids are read first, without the write lock, and through the partial indexes one result at a time. The single
    // UPDATE ... WHERE lease_owner = ?1 of before walked the whole table inside its write transaction: minutes at
    // 3e8 rows, in which every other worker ran into its busy timeout, restarted and queued up for the same walk.
    // Not found this way: a done or failed item leased again for a new
    // input hash; it is free when its lease runs out.
    const std::string& p = st_.prefix;
    std::vector<std::int64_t> ids;
    const auto collect = [&](const std::string& sql) {
        Stmt s(db_, sql);
        s.bind(1, owner);
        while (s.step()) ids.push_back(s.col_int(0));
    };
    if (indexed_) {
        // as in lease_conditions: the first upstream stage is a key of vector_<p>_todo, so the pending items of a
        // parked result (upstream 'parked', hundreds of millions of them) are never visited
        const std::string key_req = st_.requires_.empty() ? "" : " AND " + st_.requires_[0] + "_status = 'done'";
        collect("SELECT id FROM vector INDEXED BY vector_" + p + "_todo WHERE result_id IN (SELECT id FROM result) AND " + p +
                "_status = 'pending'" + key_req + " AND lease_until IS NOT NULL AND lease_owner = ?1");
        collect("SELECT id FROM vector INDEXED BY vector_" + p + "_deferred WHERE " + p + "_status = 'deferred' AND lease_owner = ?1");
    } else {
        collect("SELECT id FROM vector WHERE lease_owner = ?1");
    }
    if (ids.empty()) return 0;
    int n = 0;
    Transaction tx(db_);
    Stmt u(db_, "UPDATE vector SET lease_owner = NULL, lease_until = NULL WHERE id = ?1 AND lease_owner = ?2");
    for (const std::int64_t id : ids) {
        u.reset();
        u.bind(1, id).bind(2, owner).run();
        n += static_cast<int>(db_.changes());
    }
    tx.commit();
    return n;
}

bool Scanner::any_waiting(std::int64_t now) {
    const std::string& p = st_.prefix;
    std::string req;
    for (const auto& r : st_.requires_) req += " AND +" + r + "_status = 'done'";
    if (indexed_) {  // the partial indexes hold exactly the pending / the deferred items (index-only for the pending ones)
        std::string key_req;  // as in lease_conditions: the first upstream stage is a key of vector_<p>_todo
        for (size_t k = 0; k < st_.requires_.size(); ++k) key_req += std::string(" AND ") + (k == 0 ? "" : "+") + st_.requires_[k] + "_status = 'done'";
        for (const auto& [st, index, r] : {std::tuple<const char*, const char*, std::string>{"pending", "_todo", key_req},
                                          std::tuple<const char*, const char*, std::string>{"deferred", "_deferred", req}}) {
            // one result at a time for the pending items: with the upstream status as the second key, the pending
            // items of the parked results are skipped. Without it an idle downstream stage walked all of them at
            // every poll (2.6e8 index entries on a large database: minutes of a read transaction each time).
            const std::string per_result = std::string(st) == "pending" ? "result_id IN (SELECT id FROM result) AND " : "";
            Stmt s(db_, "SELECT 1 FROM vector INDEXED BY vector_" + p + index + " WHERE " + per_result + p + "_status = '" + st + "'" + r +
                            " AND (lease_until IS NULL OR lease_until < ?2) LIMIT 1");
            s.bind(2, now);
            if (s.step()) return true;
        }
        return false;
    }
    for (const char* st : {"pending", "deferred"}) {  // each an equality on the status index
        Stmt s(db_, "SELECT 1 FROM vector WHERE " + p + "_status = ?1" + req + " AND (lease_until IS NULL OR lease_until < ?2) LIMIT 1");
        s.bind(1, std::string(st)).bind(2, now);
        if (s.step()) return true;
    }
    return false;
}

std::int64_t Scanner::waiting(bool deferred, std::int64_t now) {
    // stale items (input hash) are per result and not counted here: pending or deferred only
    const std::string& p = st_.prefix;
    std::string w = deferred ? p + "_status = 'deferred'" : p + "_status = 'pending'";
    for (const auto& r : st_.requires_) w += " AND " + r + "_status = 'done'";
    Stmt s(db_, "SELECT count(*) FROM vector WHERE " + w + " AND (lease_until IS NULL OR lease_until < ?1)");
    s.bind(1, now);
    s.step();
    return s.col_int(0);
}

int run_scan_worker(const WorkerOptions& o, const ScanStage& stage, const ScanOptions& so, const ScanFns& fns) {
    install_worker_signals();
    const auto& stop = worker_stop_flag();
    Db db(o.db_path);
    Scanner sc(db, stage, o.policy.lease_s);
    if (const int n = sc.release_owner(o.owner); n > 0) log_line(o, "released " + std::to_string(n) + " item(s) still leased to this worker");
    log_line(o, "started (scan " + stage.prefix + ", db " + o.db_path + ", config " + o.config_hash.substr(0, 12) + ")");
    long processed = 0;
    std::int64_t last_full = 0;  // the last full pass (0: none yet, so the first pass is full)
    int idle_s = o.poll_s;
    std::int64_t last_wal = unix_now();
    std::set<std::int64_t> parked;  // results over max_result_vectors, parked by this worker
    while (!stop.load()) {
        bool any = false;
        const std::int64_t now0 = unix_now();
        if (so.wal_truncate_bytes > 0 && now0 - last_wal >= so.wal_check_s) {
            last_wal = now0;
            if (db.truncate_wal(so.wal_truncate_bytes)) log_line(o, "write-ahead log truncated");
        }
        // the cheap check first: a full pass only when something waits, or every full_scan_s (ScanOptions)
        const bool full = last_full == 0 || now0 - last_full >= so.full_scan_s || sc.any_waiting(now0);
        if (full) last_full = now0;
        for (const bool deferred : {false, true}) {
            if (!full) break;
            if (deferred && any) break;  // deferred items wait until nothing else does
            for (const std::int64_t rid : fns.results(db)) {
                if (stop.load()) break;
                if (parked.count(rid)) {  // an RH job stores its vectors in chunks: park what has come since (two index probes)
                    sc.park(rid);
                    continue;
                }
                const auto inp = fns.input(db, rid);
                if (!inp) continue;
                const auto slice_start = std::chrono::steady_clock::now();
                int slice_batches = 0;
                for (;;) {
                    if (stop.load()) break;
                    // the result's slice is used up: on to the next result, back here in the next pass
                    if (slice_batches > 0 && so.result_slice_s >= 0 &&
                        std::chrono::duration<double>(std::chrono::steady_clock::now() - slice_start).count() >= so.result_slice_s)
                        break;
                    auto items = sc.lease(o.owner, rid, *inp, so.batch, deferred, unix_now());
                    if (items.empty()) break;
                    if (slice_batches == 0 && so.max_result_vectors > 0 && sc.larger_than(rid, so.max_result_vectors)) {
                        for (const auto& it : items) sc.release(o.owner, it);
                        const auto n = sc.park(rid);
                        parked.insert(rid);
                        log_line(o, "result " + std::to_string(rid) + ": more than " + std::to_string(so.max_result_vectors) +
                                        " vectors, not processed (" + std::to_string(n) + " item(s) parked)");
                        break;
                    }
                    any = true;
                    ++slice_batches;
                    // heartbeats on their own connection while the batch is processed
                    std::atomic<bool> done{false}, lost{false};
                    std::mutex mu;
                    std::condition_variable cv;
                    std::thread hb([&] {
                        Db hdb(o.db_path);
                        Scanner hs(hdb, stage, o.policy.lease_s);
                        std::unique_lock<std::mutex> lk(mu);
                        while (!cv.wait_for(lk, std::chrono::seconds(o.heartbeat_s), [&] { return done.load(); })) {
                            try {
                                if (!hs.heartbeat(o.owner, items, unix_now())) lost.store(true);
                            } catch (const std::exception& e) {
                                log_line(o, std::string("heartbeat error: ") + e.what());
                            }
                        }
                    });
                    for (size_t k = 0; k < items.size(); ++k) {
                        const auto& it = items[k];
                        if (stop.load()) {
                            for (size_t j = k; j < items.size(); ++j) sc.release(o.owner, items[j]);
                            break;
                        }
                        const double limit = so.item_limit_s * std::pow(2.0, it.deferrals);
                        ScanOutput out;
                        try {
                            out = fns.process(db, rid, it, limit, stop);
                        } catch (const std::exception& e) {
                            out = {"failed", json{{"error", e.what()}}.dump(), {"error"}, ""};
                        }
                        if (stop.load() && out.status == "deferred") {  // interrupted, not timed out: give it back
                            sc.release(o.owner, it);
                            continue;
                        }
                        if (!sc.write(o.owner, it, out, *inp)) log_line(o, "vector " + std::to_string(it.id) + ": lease lost, output dropped");
                        else if (out.status != "done") log_line(o, "vector " + std::to_string(it.id) + " " + out.status + ": " + out.output.substr(0, 300));
                        ++processed;
                    }
                    {
                        std::lock_guard<std::mutex> lk(mu);
                        done.store(true);
                    }
                    cv.notify_all();
                    hb.join();
                }
            }
        }
        if (!any) {
            if (o.once) break;
            sleep_unless_stopped(idle_s);
            idle_s = std::min(std::max(1, idle_s) * 2, std::max(o.poll_s, so.idle_poll_max_s));  // back off while idle
        } else {
            idle_s = o.poll_s;
        }
    }
    log_line(o, std::string(stop.load() ? "stopped by signal" : "exiting") + " after " + std::to_string(processed) + " item(s)");
    return 0;
}

}  // namespace voa::engine
