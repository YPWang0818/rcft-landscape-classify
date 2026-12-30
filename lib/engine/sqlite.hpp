#pragma once
// Thin RAII layer over SQLite for the engine: WAL, busy timeout, BEGIN IMMEDIATE
// transactions, prepared statements with typed binding. Every database the engine touches lives on a
// local filesystem (never NFS/CIFS: locking is unreliable there); open() refuses network filesystems.
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

struct sqlite3;
struct sqlite3_stmt;

namespace voa::engine {

class SqliteError : public std::exception {
public:
    SqliteError(int code, std::string msg) : code_(code), msg_(std::move(msg)) {}
    const char* what() const noexcept override { return msg_.c_str(); }
    int code() const { return code_; }
    bool busy() const;  // SQLITE_BUSY / SQLITE_LOCKED

private:
    int code_;
    std::string msg_;
};

class Db;

class Stmt {
public:
    Stmt(Db& db, std::string_view sql);
    ~Stmt();
    Stmt(const Stmt&) = delete;
    Stmt& operator=(const Stmt&) = delete;
    Stmt(Stmt&& o) noexcept;

    // Binding by 1-based index.
    Stmt& bind(int i, std::int64_t v);
    Stmt& bind(int i, int v) { return bind(i, static_cast<std::int64_t>(v)); }
    Stmt& bind(int i, const std::string& v);
    Stmt& bind(int i, const char* v) { return bind(i, std::string(v)); }
    Stmt& bind_null(int i);
    Stmt& bind_blob(int i, const std::string& bytes);  // a BLOB (candidate blocks, doc/candidate-blocks.md)
    Stmt& bind(int i, const std::optional<std::string>& v) { return v ? bind(i, *v) : bind_null(i); }

    // Advances; true while a row is available.
    bool step();
    // Runs to completion (for statements without result rows).
    void run();
    void reset();

    std::int64_t col_int(int i) const;
    std::string col_text(int i) const;
    bool col_null(int i) const;
    std::optional<std::string> col_opt_text(int i) const;
    std::string col_blob(int i) const;

private:
    Db* db_;
    sqlite3_stmt* st_ = nullptr;
};

class Db {
public:
    enum class Mode { read_write, read_only, read_only_immutable };
    // Opens (creating unless read-only) the file; WAL mode and a busy timeout for read-write.
    explicit Db(const std::string& path, Mode mode = Mode::read_write, int busy_timeout_ms = 30000);
    ~Db();
    Db(const Db&) = delete;
    Db& operator=(const Db&) = delete;

    void exec(std::string_view sql);  // several statements allowed
    std::int64_t changes() const;     // rows changed by the last statement
    std::int64_t last_insert_rowid() const;
    sqlite3* raw() { return db_; }
    const std::string& path() const { return path_; }

    // The value of meta(key), if the table and row exist.
    std::optional<std::string> meta(const std::string& key);

    // Resets and truncates the write-ahead log if its file has reached min_bytes (wal_checkpoint(TRUNCATE), waiting
    // at most busy_ms for the other connections); true if it was truncated. The automatic checkpoints copy the frames
    // into the database but only restart the log at a moment without readers, which a dozen busy workers never
    // leave: on a large database the log can grow to tens of GB.
    // busy_ms: 5 s was too short while an RH job stored a million vectors (a log of several GB took 13 s by
    // hand). 15 s is still half the workers' busy timeout.
    bool truncate_wal(std::uintmax_t min_bytes, int busy_ms = 15000);

    // A consistent copy of the database (VACUUM INTO: no livelock with concurrent writers).
    void snapshot_to(const std::string& path);

private:
    sqlite3* db_ = nullptr;
    std::string path_;
    int busy_timeout_ms_ = 30000;
};

// BEGIN IMMEDIATE ... COMMIT, rolled back unless commit() is called. The constructor retries on
// SQLITE_BUSY beyond the busy timeout (with backoff) for up to `max_wait_ms`.
class Transaction {
public:
    explicit Transaction(Db& db, int max_wait_ms = 120000);
    ~Transaction();
    void commit();

private:
    Db& db_;
    bool done_ = false;
};

// Throws std::runtime_error when `path` (or its directory) is on a network filesystem.
void require_local_filesystem(const std::string& path);

}  // namespace voa::engine
