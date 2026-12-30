#include "engine/sqlite.hpp"

#include <sys/vfs.h>
#include <unistd.h>

#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <thread>

#include "sqlite3/sqlite3.h"

namespace voa::engine {

namespace {
[[noreturn]] void fail(sqlite3* db, int rc, const std::string& what) {
    throw SqliteError(rc, what + ": " + (db ? sqlite3_errmsg(db) : sqlite3_errstr(rc)));
}
}  // namespace

bool SqliteError::busy() const {
    const int primary = code_ & 0xff;
    return primary == SQLITE_BUSY || primary == SQLITE_LOCKED;
}

// ---------------------------------------------------------------- Stmt
Stmt::Stmt(Db& db, std::string_view sql) : db_(&db) {
    const int rc = sqlite3_prepare_v2(db.raw(), sql.data(), static_cast<int>(sql.size()), &st_, nullptr);
    if (rc != SQLITE_OK) fail(db.raw(), rc, "prepare '" + std::string(sql.substr(0, 120)) + "'");
}

Stmt::~Stmt() { sqlite3_finalize(st_); }

Stmt::Stmt(Stmt&& o) noexcept : db_(o.db_), st_(o.st_) { o.st_ = nullptr; }

Stmt& Stmt::bind(int i, std::int64_t v) {
    const int rc = sqlite3_bind_int64(st_, i, v);
    if (rc != SQLITE_OK) fail(db_->raw(), rc, "bind");
    return *this;
}

Stmt& Stmt::bind(int i, const std::string& v) {
    const int rc = sqlite3_bind_text(st_, i, v.data(), static_cast<int>(v.size()), SQLITE_TRANSIENT);
    if (rc != SQLITE_OK) fail(db_->raw(), rc, "bind");
    return *this;
}

Stmt& Stmt::bind_blob(int i, const std::string& bytes) {
    const int rc = sqlite3_bind_blob(st_, i, bytes.data(), static_cast<int>(bytes.size()), SQLITE_TRANSIENT);
    if (rc != SQLITE_OK) fail(db_->raw(), rc, "bind");
    return *this;
}

Stmt& Stmt::bind_null(int i) {
    const int rc = sqlite3_bind_null(st_, i);
    if (rc != SQLITE_OK) fail(db_->raw(), rc, "bind");
    return *this;
}

bool Stmt::step() {
    const int rc = sqlite3_step(st_);
    if (rc == SQLITE_ROW) return true;
    if (rc == SQLITE_DONE) return false;
    fail(db_->raw(), rc, "step");
}

void Stmt::run() {
    while (step()) {
    }
}

void Stmt::reset() {
    sqlite3_reset(st_);
    sqlite3_clear_bindings(st_);
}

std::int64_t Stmt::col_int(int i) const { return sqlite3_column_int64(st_, i); }

std::string Stmt::col_text(int i) const {
    const auto* p = sqlite3_column_text(st_, i);
    return p ? std::string(reinterpret_cast<const char*>(p), static_cast<size_t>(sqlite3_column_bytes(st_, i))) : std::string();
}

std::string Stmt::col_blob(int i) const {
    const auto* p = sqlite3_column_blob(st_, i);
    return p ? std::string(static_cast<const char*>(p), static_cast<size_t>(sqlite3_column_bytes(st_, i))) : std::string();
}

bool Stmt::col_null(int i) const { return sqlite3_column_type(st_, i) == SQLITE_NULL; }

std::optional<std::string> Stmt::col_opt_text(int i) const {
    if (col_null(i)) return std::nullopt;
    return col_text(i);
}

// ---------------------------------------------------------------- Db
void require_local_filesystem(const std::string& path) {
    namespace fs = std::filesystem;
    fs::path p = fs::absolute(path);
    while (!p.empty() && !fs::exists(p)) p = p.parent_path();
    struct statfs st {};
    if (statfs(p.c_str(), &st) != 0) return;  // cannot tell: allow
    // NFS, SMB/CIFS (old and new magic), SMB2, FUSE (sshfs etc.), 9p.
    const long magic = static_cast<long>(st.f_type);
    if (magic == 0x6969 || magic == 0xFF534D42 || magic == 0x517B || magic == static_cast<long>(0xFE534D42) ||
        magic == 0x65735546 || magic == 0x01021997)
        throw std::runtime_error("refusing to open a database on a network filesystem: " + path);
}

Db::Db(const std::string& path, Mode mode, int busy_timeout_ms) : path_(path) {
    int flags = 0;
    std::string uri = path;
    switch (mode) {
        case Mode::read_write:
            require_local_filesystem(path);
            flags = SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE;
            break;
        case Mode::read_only:
            flags = SQLITE_OPEN_READONLY;
            break;
        case Mode::read_only_immutable:
            flags = SQLITE_OPEN_READONLY | SQLITE_OPEN_URI;
            uri = "file:" + path + "?mode=ro&immutable=1";
            break;
    }
    const int rc = sqlite3_open_v2(uri.c_str(), &db_, flags | SQLITE_OPEN_NOMUTEX, nullptr);
    if (rc != SQLITE_OK) {
        const std::string msg = db_ ? sqlite3_errmsg(db_) : sqlite3_errstr(rc);
        sqlite3_close(db_);
        db_ = nullptr;
        throw SqliteError(rc, "open " + path + ": " + msg);
    }
    busy_timeout_ms_ = busy_timeout_ms;
    sqlite3_busy_timeout(db_, busy_timeout_ms);
    sqlite3_extended_result_codes(db_, 1);
    if (mode == Mode::read_write) {
        exec("PRAGMA journal_mode = WAL; PRAGMA synchronous = NORMAL; PRAGMA foreign_keys = ON;"
             "PRAGMA journal_size_limit = 67108864; PRAGMA wal_autocheckpoint = 1000;");
    } else {
        exec("PRAGMA foreign_keys = ON;");
    }
}

Db::~Db() { sqlite3_close_v2(db_); }

bool Db::truncate_wal(std::uintmax_t min_bytes, int busy_ms) {
    std::error_code ec;
    const auto size = std::filesystem::file_size(path_ + "-wal", ec);
    if (ec || size < min_bytes) return false;
    sqlite3_busy_timeout(db_, busy_ms);  // short: the checkpoint holds the write lock while it waits for readers
    const int rc = sqlite3_wal_checkpoint_v2(db_, nullptr, SQLITE_CHECKPOINT_TRUNCATE, nullptr, nullptr);
    sqlite3_busy_timeout(db_, busy_timeout_ms_);
    return rc == SQLITE_OK;  // busy: another try at the next call
}

void Db::exec(std::string_view sql) {
    char* err = nullptr;
    const std::string s(sql);
    const int rc = sqlite3_exec(db_, s.c_str(), nullptr, nullptr, &err);
    if (rc != SQLITE_OK) {
        const std::string msg = err ? err : sqlite3_errstr(rc);
        sqlite3_free(err);
        throw SqliteError(rc, "exec: " + msg);
    }
}

std::int64_t Db::changes() const { return sqlite3_changes64(db_); }
std::int64_t Db::last_insert_rowid() const { return sqlite3_last_insert_rowid(db_); }

std::optional<std::string> Db::meta(const std::string& key) {
    Stmt q(*this, "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'meta'");
    if (!q.step()) return std::nullopt;
    Stmt s(*this, "SELECT value FROM meta WHERE key = ?1");
    s.bind(1, key);
    if (!s.step()) return std::nullopt;
    return s.col_text(0);
}

void Db::snapshot_to(const std::string& path) {
    namespace fs = std::filesystem;
    if (fs::exists(path)) throw std::runtime_error("snapshot target exists: " + path);
    Stmt s(*this, "VACUUM INTO ?1");
    s.bind(1, path);
    s.run();
}

// ---------------------------------------------------------------- Transaction
Transaction::Transaction(Db& db, int max_wait_ms) : db_(db) {
    const auto t0 = std::chrono::steady_clock::now();
    int backoff = 10;
    for (;;) {
        try {
            db_.exec("BEGIN IMMEDIATE");
            return;
        } catch (const SqliteError& e) {
            if (!e.busy()) throw;
            const auto waited = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
            if (waited > max_wait_ms) throw;
            std::this_thread::sleep_for(std::chrono::milliseconds(backoff));
            backoff = std::min(backoff * 2, 1000);
        }
    }
}

Transaction::~Transaction() {
    if (!done_) {
        try {
            db_.exec("ROLLBACK");
        } catch (...) {
        }
    }
}

void Transaction::commit() {
    db_.exec("COMMIT");
    done_ = true;
}

}  // namespace voa::engine
