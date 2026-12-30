#include "engine/queue.hpp"

#include <stdexcept>

namespace voa::engine {

namespace {
// The fence on a running job; parameters ?1 id, ?2 owner, ?3 epoch.
constexpr const char* kFence = " WHERE id = ?1 AND lease_owner = ?2 AND lease_epoch = ?3 AND state = 'running'";
}  // namespace

std::int64_t Queue::enqueue(const std::string& module, std::int64_t target_id, const std::string& params_json,
                            int budget_s, std::int64_t now) {
    Transaction tx(db_);
    {
        Stmt q(db_, "SELECT id FROM job WHERE module = ?1 AND target_id = ?2");
        q.bind(1, module).bind(2, target_id);
        if (q.step()) {
            const auto id = q.col_int(0);
            tx.commit();
            return id;
        }
    }
    Stmt ins(db_,
             "INSERT INTO job (module, target_id, params, state, queue_pos, budget_s, created_at, updated_at) "
             "VALUES (?1, ?2, ?3, 'queued', (SELECT COALESCE(MAX(queue_pos), 0) + 1 FROM job), ?4, ?5, ?5)");
    ins.bind(1, module).bind(2, target_id).bind(3, params_json).bind(4, budget_s).bind(5, now);
    ins.run();
    const auto id = db_.last_insert_rowid();
    tx.commit();
    return id;
}

std::optional<Lease> Queue::claim(const std::string& module, const std::string& owner, std::int64_t now) {
    Transaction tx(db_);
    Stmt u(db_,
           "UPDATE job SET state = 'running', lease_owner = ?2, lease_epoch = lease_epoch + 1, "
           "lease_until = ?3 + ?4, started_at = COALESCE(started_at, ?3), updated_at = ?3 "
           "WHERE id = (SELECT id FROM job WHERE module = ?1 AND state = 'queued' ORDER BY queue_pos LIMIT 1) "
           "RETURNING id, lease_epoch, target_id, params, checkpoint, rounds, attempts, budget_s");
    u.bind(1, module).bind(2, owner).bind(3, now).bind(4, p_.lease_s);
    if (!u.step()) {
        tx.commit();
        return std::nullopt;
    }
    Lease l;
    l.job_id = u.col_int(0);
    l.epoch = u.col_int(1);
    l.target_id = u.col_int(2);
    l.params = u.col_text(3);
    l.checkpoint = u.col_opt_text(4);
    l.rounds = static_cast<int>(u.col_int(5));
    l.attempts = static_cast<int>(u.col_int(6));
    l.budget_s = static_cast<int>(u.col_int(7));
    l.owner = owner;
    l.module = module;
    while (u.step()) {
    }
    tx.commit();
    return l;
}

bool Queue::fenced_update(const Lease& l, const std::string& set_sql, const std::function<void(Stmt&)>& bind_extra) {
    Transaction tx(db_);
    Stmt u(db_, "UPDATE job SET " + set_sql + kFence);
    u.bind(1, l.job_id).bind(2, l.owner).bind(3, l.epoch);
    if (bind_extra) bind_extra(u);
    u.run();
    if (db_.changes() != 1) return false;  // rolled back by ~Transaction
    tx.commit();
    return true;
}

bool Queue::heartbeat(const Lease& l, std::int64_t now) {
    return fenced_update(l, "lease_until = ?4 + ?5, updated_at = ?4", [&](Stmt& s) { s.bind(4, now).bind(5, p_.lease_s); });
}

bool Queue::set_checkpoint(const Lease& l, const std::string& path, std::int64_t now) {
    return fenced_update(l, "checkpoint = ?4, updated_at = ?5", [&](Stmt& s) { s.bind(4, path).bind(5, now); });
}

bool Queue::commit_chunk(const Lease& l, const std::function<void(Db&)>& write) {
    Transaction tx(db_);
    Stmt q(db_, std::string("SELECT 1 FROM job") + kFence);
    q.bind(1, l.job_id).bind(2, l.owner).bind(3, l.epoch);
    if (!q.step()) return false;
    write(db_);
    tx.commit();
    return true;
}

bool Queue::finish(const Lease& l, std::int64_t now, const std::function<void(Db&)>& write) {
    Transaction tx(db_);
    Stmt u(db_, std::string("UPDATE job SET state = 'done', finished_at = ?4, updated_at = ?4, lease_owner = NULL, "
                            "lease_until = NULL, error = NULL") + kFence);
    u.bind(1, l.job_id).bind(2, l.owner).bind(3, l.epoch).bind(4, now);
    u.run();
    if (db_.changes() != 1) return false;
    if (write) write(db_);
    tx.commit();
    return true;
}

bool Queue::yield_budget(const Lease& l, const std::optional<std::string>& checkpoint, std::int64_t now) {
    // rounds + 1; at max_rounds the job stops for good as incomplete.
    return fenced_update(l,
                         "state = CASE WHEN rounds + 1 >= ?4 THEN 'incomplete' ELSE 'queued' END, rounds = rounds + 1, "
                         "queue_pos = (SELECT COALESCE(MAX(queue_pos), 0) + 1 FROM job), checkpoint = COALESCE(?5, checkpoint), "
                         "lease_owner = NULL, lease_until = NULL, updated_at = ?6",
                         [&](Stmt& s) { s.bind(4, p_.max_rounds).bind(5, checkpoint).bind(6, now); });
}

bool Queue::yield_stop(const Lease& l, const std::optional<std::string>& checkpoint, std::int64_t now) {
    return fenced_update(l,
                         "state = 'queued', checkpoint = COALESCE(?4, checkpoint), lease_owner = NULL, lease_until = NULL, "
                         "updated_at = ?5",
                         [&](Stmt& s) { s.bind(4, checkpoint).bind(5, now); });
}

bool Queue::fail(const Lease& l, const std::string& error, std::int64_t now) {
    return fenced_update(l,
                         "state = CASE WHEN attempts + 1 >= ?4 THEN 'failed' ELSE 'queued' END, attempts = attempts + 1, "
                         "queue_pos = (SELECT COALESCE(MAX(queue_pos), 0) + 1 FROM job), error = ?5, "
                         "lease_owner = NULL, lease_until = NULL, updated_at = ?6",
                         [&](Stmt& s) { s.bind(4, p_.max_attempts).bind(5, error).bind(6, now); });
}

int Queue::reclaim_expired(std::int64_t now) {
    Transaction tx(db_);
    Stmt u(db_,
           "UPDATE job SET state = CASE WHEN attempts + 1 >= ?2 THEN 'failed' ELSE 'queued' END, attempts = attempts + 1, "
           "error = 'lease expired (owner ' || COALESCE(lease_owner, '?') || ')', lease_owner = NULL, lease_until = NULL, "
           "updated_at = ?1 WHERE state = 'running' AND lease_until < ?1");
    u.bind(1, now).bind(2, p_.max_attempts);
    u.run();
    const int n = static_cast<int>(db_.changes());
    tx.commit();
    return n;
}

int Queue::release_owner(const std::string& owner, std::int64_t now) {
    Transaction tx(db_);
    Stmt u(db_,
           "UPDATE job SET state = CASE WHEN attempts + 1 >= ?3 THEN 'failed' ELSE 'queued' END, attempts = attempts + 1, "
           "error = 'worker restarted (' || ?1 || ')', lease_owner = NULL, lease_until = NULL, updated_at = ?2 "
           "WHERE state = 'running' AND lease_owner = ?1");
    u.bind(1, owner).bind(2, now).bind(3, p_.max_attempts);
    u.run();
    const int n = static_cast<int>(db_.changes());
    tx.commit();
    return n;
}

}  // namespace voa::engine
