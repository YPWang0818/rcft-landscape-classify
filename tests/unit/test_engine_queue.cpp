#include <unistd.h>

#include <filesystem>
#include <string>

#include "doctest/doctest.h"
#include "engine/checkpoint.hpp"
#include "engine/queue.hpp"
#include "engine/schema.hpp"

using namespace voa::engine;
namespace fs = std::filesystem;

namespace {
struct TempDb {
    fs::path dir;
    std::unique_ptr<Db> db;
    TempDb() {
        dir = fs::temp_directory_path() / ("voa-test-" + std::to_string(::getpid()) + "-" + std::to_string(rand()));
        fs::create_directories(dir);
        db = std::make_unique<Db>((dir / "bootstrap_data.db").string());
        init_database(*db, "bootstrap_data");
        db->exec("INSERT INTO mtc (content_key, atlas_id, rank, conductor, c_mod8, h, s_hat, dual, fusion) "
                 "VALUES ('k', 'B01-00000', 1, 1, '0', '[\"0\"]', '[]', '[0]', '[]')");
        for (int t = 1; t <= 5; ++t)
            db->exec("INSERT INTO target (content_key, mtc_id, c) VALUES ('t" + std::to_string(t) + "', 1, '" + std::to_string(t) + "')");
    }
    ~TempDb() {
        db.reset();
        fs::remove_all(dir);
    }
};
}  // namespace

TEST_CASE("queue: FIFO claim, budget yield goes to the end, stop yield keeps its place") {
    TempDb t;
    Queue q(*t.db);
    for (int i = 1; i <= 3; ++i) q.enqueue("sleep", i, "{}", 60, 1000);
    CHECK(q.enqueue("sleep", 1, "{}", 60, 1000) == 1);  // idempotent
    auto a = q.claim("sleep", "w1", 1001);
    REQUIRE(a);
    CHECK(a->job_id == 1);
    CHECK(a->epoch == 1);
    CHECK(q.yield_budget(*a, std::string("/ck/1"), 1002));  // job 1 -> end of the queue
    auto b = q.claim("sleep", "w1", 1003);
    REQUIRE(b);
    CHECK(b->job_id == 2);
    CHECK(q.yield_stop(*b, std::nullopt, 1004));  // job 2 keeps its place: next again
    auto c = q.claim("sleep", "w2", 1005);
    REQUIRE(c);
    CHECK(c->job_id == 2);
    CHECK(c->epoch == 2);
    auto d = q.claim("sleep", "w3", 1006);
    REQUIRE(d);
    CHECK(d->job_id == 3);
    auto e = q.claim("sleep", "w4", 1007);
    REQUIRE(e);
    CHECK(e->job_id == 1);  // reran once the queue was done
    CHECK(e->rounds == 1);
    CHECK(e->checkpoint == std::optional<std::string>("/ck/1"));
    CHECK_FALSE(q.claim("sleep", "w5", 1008));
}

TEST_CASE("queue: a reclaimed lease is fenced off; the stale worker cannot finish") {
    TempDb t;
    Queue q(*t.db, QueuePolicy{10, 20, 3});
    q.enqueue("sleep", 1, "{}", 60, 0);
    auto stale = q.claim("sleep", "paused", 0);
    REQUIRE(stale);
    CHECK(q.heartbeat(*stale, 5));
    CHECK(q.reclaim_expired(100) == 1);                 // lease ran out (paused container)
    CHECK_FALSE(q.heartbeat(*stale, 101));              // the stale worker learns it lost the lease
    auto fresh = q.claim("sleep", "w2", 102);
    REQUIRE(fresh);
    CHECK(fresh->epoch == stale->epoch + 1);
    CHECK(fresh->attempts == 1);
    bool wrote = false;
    CHECK_FALSE(q.finish(*stale, 103, [&](Db&) { wrote = true; }));  // fenced: nothing happens
    CHECK_FALSE(wrote);
    CHECK_FALSE(q.commit_chunk(*stale, [&](Db&) { wrote = true; }));
    CHECK_FALSE(wrote);
    CHECK(q.finish(*fresh, 104, [&](Db&) { wrote = true; }));
    CHECK(wrote);
    Stmt s(*t.db, "SELECT state, attempts FROM job WHERE id = 1");
    REQUIRE(s.step());
    CHECK(s.col_text(0) == "done");
    CHECK(s.col_int(1) == 1);
}

TEST_CASE("queue: attempts and rounds limits; a restart releases own leases in place") {
    TempDb t;
    Queue q(*t.db, QueuePolicy{600, 2, 2});
    q.enqueue("sleep", 1, "{}", 60, 0);
    q.enqueue("sleep", 2, "{}", 60, 0);
    auto a = q.claim("sleep", "w", 1);
    CHECK(a->job_id == 1);
    CHECK(q.fail(*a, "boom", 2));                       // attempt 1 -> requeued at the end
    auto b = q.claim("sleep", "w", 3);
    CHECK(b->job_id == 2);
    CHECK(q.release_owner("w", 4) == 1);                // the worker restarted while holding job 2:
    auto c = q.claim("sleep", "w", 5);                  // a crash keeps the queue position
    CHECK(c->job_id == 2);
    CHECK(c->attempts == 1);
    CHECK(q.fail(*c, "boom again", 6));                 // attempt 2 = max -> failed
    auto d = q.claim("sleep", "w", 7);
    CHECK(d->job_id == 1);
    CHECK(q.yield_budget(*d, std::nullopt, 8));         // round 1
    auto e = q.claim("sleep", "w", 9);
    CHECK(e->job_id == 1);
    CHECK(q.yield_budget(*e, std::nullopt, 10));        // round 2 = max -> incomplete
    CHECK_FALSE(q.claim("sleep", "w", 11));
    Stmt s(*t.db, "SELECT id, state FROM job ORDER BY id");
    REQUIRE(s.step());
    CHECK(s.col_text(1) == "incomplete");
    REQUIRE(s.step());
    CHECK(s.col_text(1) == "failed");
}

TEST_CASE("checkpoints: atomic, per epoch, newest two kept") {
    const fs::path root = fs::temp_directory_path() / ("voa-ck-" + std::to_string(::getpid()));
    CheckpointStore ck(root.string());
    std::string last;
    for (int i = 0; i < 4; ++i) last = ck.write("sleep-1", 3, "state " + std::to_string(i));
    CHECK(CheckpointStore::read(last) == std::optional<std::string>("state 3"));
    int n = 0;
    for (const auto& e : fs::directory_iterator(root / "sleep-1" / "e3")) n += e.path().extension() == ".bin";
    CHECK(n == 2);
    const std::string other = ck.write("sleep-1", 4, "epoch 4");
    CHECK(CheckpointStore::read(last).has_value());  // a newer epoch never deletes an older one's files
    CHECK(ck.free_bytes() > 0);
    fs::remove_all(root);
}
