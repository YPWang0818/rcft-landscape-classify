#include <unistd.h>

#include <filesystem>
#include <string>

#include "doctest/doctest.h"
#include "engine/scan.hpp"
#include "engine/schema.hpp"
#include "engine/worker.hpp"

using namespace voa::engine;
namespace fs = std::filesystem;

namespace {
struct ScanDb {
    fs::path dir;
    std::unique_ptr<Db> db;
    explicit ScanDb(int n_vectors) {
        dir = fs::temp_directory_path() / ("voa-scan-" + std::to_string(::getpid()) + "-" + std::to_string(rand()));
        fs::create_directories(dir);
        db = std::make_unique<Db>((dir / "bootstrap_data.db").string());
        init_database(*db, "bootstrap_data");
        db->exec("INSERT INTO mtc (content_key, atlas_id, rank, conductor, c_mod8, h, s_hat, dual, fusion) "
                 "VALUES ('k', 'B01-00000', 1, 1, '0', '[\"0\"]', '[]', '[0]', '[]')");
        db->exec("INSERT INTO target (content_key, mtc_id, c) VALUES ('t', 1, '8')");
        db->exec("INSERT INTO result (target_id, method, algo_version, complete, params_hash, finished_at) VALUES (1, 'rh', 1, 1, 'x', 0)");
        for (int i = 0; i < n_vectors; ++i)
            db->exec("INSERT INTO vector (result_id, content_key, a) VALUES (1, 'v" + std::to_string(i) + "', '[" + std::to_string(i) + "]')");
    }
    ~ScanDb() {
        db.reset();
        fs::remove_all(dir);
    }
    std::string status(int id) {
        Stmt s(*db, "SELECT mlde_status FROM vector WHERE id = ?");
        s.bind(1, id);
        s.step();
        return s.col_text(0);
    }
};
ScanOutput done_out(const std::vector<std::string>& flags = {}) { return {"done", "{}", flags, ""}; }
}  // namespace

TEST_CASE("scan: leases are exclusive until they expire, writes are fenced on the epoch") {
    ScanDb t(5);
    Scanner sc(*t.db, {"mlde", {}, 1}, 60);
    auto a = sc.lease("w1", 1, "h1", 3, false, 1000);
    REQUIRE(a.size() == 3);
    auto b = sc.lease("w2", 1, "h1", 10, false, 1001);
    CHECK(b.size() == 2);  // only the unleased ones
    CHECK(sc.lease("w3", 1, "h1", 10, false, 1002).empty());
    // w1's lease expires; w3 takes the items over (epoch + 1) and w1's late write is refused
    auto c = sc.lease("w3", 1, "h1", 10, false, 1061);
    REQUIRE(c.size() == 3);
    CHECK_FALSE(sc.write("w1", a[0], done_out(), "h1"));
    CHECK(sc.write("w3", c[0], done_out(), "h1"));
    CHECK(t.status(static_cast<int>(c[0].id)) == "done");
    CHECK(sc.write("w2", b[0], done_out(), "h1"));
}

TEST_CASE("scan: a changed input hash re-runs done items; deferred items wait for the deferred pass") {
    ScanDb t(3);
    Scanner sc(*t.db, {"mlde", {}, 1}, 60);
    auto a = sc.lease("w1", 1, "h1", 10, false, 1000);
    REQUIRE(a.size() == 3);
    CHECK(sc.write("w1", a[0], done_out({"s_check_failed"}), "h1"));
    CHECK(sc.write("w1", a[1], done_out(), "h1"));
    CHECK(sc.write("w1", a[2], {"deferred", "", {}, ""}, "h1"));
    CHECK(sc.lease("w1", 1, "h1", 10, false, 1001).empty());  // done under h1, the third deferred
    auto d = sc.lease("w1", 1, "h1", 10, true, 1001);
    REQUIRE(d.size() == 1);
    CHECK(d[0].deferrals == 1);
    sc.release("w1", d[0]);
    auto e = sc.lease("w1", 1, "h2", 10, false, 1002);  // the space changed: both done items again
    REQUIRE(e.size() == 2);
    CHECK(e[0].flags == "[\"mlde:s_check_failed\"]");
    CHECK(sc.write("w1", e[0], done_out(), "h2"));  // the stage's old flag is dropped on the re-run
    Stmt s(*t.db, "SELECT flags FROM vector WHERE id = ?");
    s.bind(1, e[0].id);
    s.step();
    CHECK(s.col_null(0));
}

TEST_CASE("scan: a stage waits for its upstream stage; release_owner frees a dead worker's items") {
    ScanDb t(2);
    Scanner mlde(*t.db, {"mlde", {}, 1}, 60), excl(*t.db, {"excl", {"mlde"}, 1}, 60);
    CHECK(excl.lease("w1", 1, "x", 10, false, 1000).empty());
    auto a = mlde.lease("w1", 1, "h", 10, false, 1000);
    REQUIRE(a.size() == 2);
    CHECK(mlde.write("w1", a[0], done_out(), "h"));
    CHECK(mlde.release_owner("w1") == 1);
    auto b = excl.lease("w2", 1, "x", 10, false, 1001);
    REQUIRE(b.size() == 1);
    CHECK(b[0].id == a[0].id);
}

TEST_CASE("scan: release_owner frees the pending and deferred items of one owner and stage, through the indexes") {
    ScanDb t(6);
    Scanner ml(*t.db, {"mlde", {}, 1}, 60), ex(*t.db, {"excl", {"mlde"}, 1}, 60);
    REQUIRE(ml.indexed());
    auto a = ml.lease("w1", 1, "h", 6, false, 1000);
    REQUIRE(a.size() == 6);
    for (int k = 0; k < 4; ++k) CHECK(ml.write("w1", a[static_cast<size_t>(k)], done_out(), "h"));
    CHECK(ml.write("w1", a[4], {"deferred", "{}", {}, ""}, "h"));
    CHECK(ml.release_owner("w1") == 1);                    // a[5]: still pending and leased
    auto d = ml.lease("w1", 1, "h", 10, true, 1001);       // the deferred item, leased in the deferred pass
    REQUIRE(d.size() == 1);
    auto e1 = ex.lease("w1", 1, "x", 2, false, 1001);      // the same owner name in another stage
    auto e2 = ex.lease("w2", 1, "x", 2, false, 1001);
    REQUIRE(e1.size() == 2);
    REQUIRE(e2.size() == 2);
    CHECK(ex.release_owner("w1") == 2);                    // not w2's items
    CHECK(ex.lease("w3", 1, "x", 10, false, 1002).size() == 2);
    CHECK(ml.release_owner("w1") == 1);                    // the deferred one
    CHECK(ml.release_owner("w1") == 0);
    CHECK(ml.lease("w3", 1, "h", 10, true, 1002).size() == 1);
}

TEST_CASE("scan: a stale item leased by a dead worker is free when its lease runs out") {
    ScanDb t(2);
    Scanner ml(*t.db, {"mlde", {}, 1}, 60);
    auto a = ml.lease("w1", 1, "h", 2, false, 1000);
    REQUIRE(a.size() == 2);
    for (const auto& it : a) CHECK(ml.write("w1", it, done_out(), "h"));
    auto st = ml.lease("w1", 1, "h2", 1, false, 1001);  // done under another input hash: leased again
    REQUIRE(st.size() == 1);
    CHECK(ml.release_owner("w1") == 0);
    CHECK(ml.lease("w3", 1, "h2", 10, false, 1002).size() == 1);  // the other one
    CHECK(ml.lease("w3", 1, "h2", 10, false, 1062).size() == 1);  // w1's, expired at 1061
}

TEST_CASE("scan: the idle check passes over a result whose upstream stage is parked") {
    ScanDb t(4);
    Scanner ml(*t.db, {"mlde", {}, 1}, 60), ex(*t.db, {"excl", {"mlde"}, 1}, 60), id(*t.db, {"ident", {"excl"}, 1}, 60);
    CHECK(ml.any_waiting(1000));
    CHECK(ml.park(1) == 4);
    CHECK_FALSE(ml.any_waiting(1000));
    CHECK_FALSE(ex.any_waiting(1000));  // excl_status is still 'pending' on all four
    CHECK_FALSE(id.any_waiting(1000));
    CHECK(ex.release_owner("w") == 0);
    CHECK(id.release_owner("w") == 0);
}

TEST_CASE("scan: the idle check sees pending and deferred items, not leased or done ones, and waits upstream") {
    ScanDb t(2);
    Scanner ml(*t.db, {"mlde", {}, 1}, 60), ex(*t.db, {"excl", {"mlde"}, 1}, 60);
    CHECK(ml.any_waiting(1000));
    CHECK_FALSE(ex.any_waiting(1000));  // excl waits for mlde
    auto a = ml.lease("w1", 1, "h1", 10, false, 1000);
    REQUIRE(a.size() == 2);
    CHECK_FALSE(ml.any_waiting(1001));  // both leased
    CHECK(ml.any_waiting(1061));        // the leases expired
    CHECK(ml.write("w1", a[0], done_out(), "h1"));
    CHECK(ml.write("w1", a[1], {"deferred", "", {}, ""}, "h1"));
    CHECK(ml.any_waiting(1001));        // the deferred one
    CHECK(ex.any_waiting(1001));        // one vector's mlde is done
    auto d = ml.lease("w1", 1, "h1", 10, true, 1002);
    REQUIRE(d.size() == 1);
    CHECK(ml.write("w1", d[0], done_out(), "h1"));
    CHECK_FALSE(ml.any_waiting(1003));  // everything done: an idle worker skips the full pass
}

// Schema 4: the lease finds its items through the partial indexes, never by walking the finished rows.
TEST_CASE("scan: the lease conditions are answered by the partial indexes of the stage") {
    ScanDb t(4);
    Scanner ml(*t.db, {"mlde", {}, 1}, 60), ex(*t.db, {"excl", {"mlde"}, 1}, 60), id(*t.db, {"ident", {"excl"}, 1}, 60);
    REQUIRE(ml.indexed());
    REQUIRE(ex.indexed());
    for (auto* sc : {&ml, &ex, &id}) {
        const std::string p = sc->stage().prefix;
        const auto plans = sc->explain_lease(1, false);
        REQUIRE(plans.size() == 4);
        CHECK(plans[0].find("vector_" + p + "_todo") != std::string::npos);  // pending items
        for (int k = 1; k < 4; ++k) CHECK(plans[static_cast<size_t>(k)].find("vector_" + p + "_input") != std::string::npos);  // stale ones
        const auto dplans = sc->explain_lease(1, true);
        REQUIRE(dplans.size() == 1);
        CHECK(dplans[0].find("vector_" + p + "_deferred") != std::string::npos);
    }
    CHECK(ex.explain_lease(1, false)[0].find("COVERING INDEX") != std::string::npos);  // no table row is read to find them
}

TEST_CASE("scan: pending items first, then stale ones on either side of the input hash; upstream-pending items are skipped") {
    ScanDb t(6);
    Scanner ml(*t.db, {"mlde", {}, 1}, 60), ex(*t.db, {"excl", {"mlde"}, 1}, 60);
    // mlde: items 1-4 done (1, 2 under "h1"; 3 under "h5"; 4 with no input hash, as an imported row), 5-6 pending
    auto a = ml.lease("w", 1, "h3", 4, false, 1000);
    REQUIRE(a.size() == 4);
    CHECK(a[0].id == 1);
    CHECK(ml.write("w", a[0], done_out(), "h1"));
    CHECK(ml.write("w", a[1], done_out(), "h1"));
    CHECK(ml.write("w", a[2], done_out(), "h5"));
    CHECK(ml.write("w", a[3], done_out(), "h3"));
    t.db->exec("UPDATE vector SET mlde_input = NULL WHERE id = 4");
    // excl sees the four mlde-done items only, although 5 and 6 are pending for it too
    CHECK(ex.any_waiting(1001));
    auto e = ex.lease("x", 1, "e1", 10, false, 1001);
    REQUIRE(e.size() == 4);
    CHECK(e[3].id == 4);
    for (const auto& it : e) ex.release("x", it);
    // mlde under "h3": the pending items first ...
    auto b = ml.lease("w", 1, "h3", 10, false, 1002);
    REQUIRE(b.size() == 2);
    CHECK(b[0].id == 5);
    CHECK(b[0].status == "pending");
    // ... then the item without a hash, then the ones below ("h1") and above ("h5") the current hash
    auto c = ml.lease("w", 1, "h3", 10, false, 1003);
    REQUIRE(c.size() == 1);
    CHECK(c[0].id == 4);
    auto d = ml.lease("w", 1, "h3", 1, false, 1004);
    REQUIRE(d.size() == 1);
    CHECK(d[0].id == 1);
    auto d2 = ml.lease("w", 1, "h3", 10, false, 1005);
    REQUIRE(d2.size() == 1);
    CHECK(d2[0].id == 2);
    auto f = ml.lease("w", 1, "h3", 10, false, 1006);
    REQUIRE(f.size() == 1);
    CHECK(f[0].id == 3);
    CHECK(ml.lease("w", 1, "h3", 10, false, 1007).empty());  // everything is leased
    CHECK_FALSE(ml.any_waiting(1007));
    // a re-run item is current afterwards
    CHECK(ml.write("w", d[0], done_out(), "h3"));
    // the other leases expired; item 1 is done under h3. Again the pending items, then one kind of stale item per lease
    CHECK(ml.lease("w2", 1, "h3", 10, false, 1100).size() == 2);  // 5, 6
    CHECK(ml.lease("w2", 1, "h3", 10, false, 1100).size() == 1);  // 4 (no hash)
    auto g = ml.lease("w2", 1, "h3", 10, false, 1100);            // 2 (below); 1 is current now
    REQUIRE(g.size() == 1);
    CHECK(g[0].id == 2);
    CHECK(ml.lease("w2", 1, "h3", 10, false, 1100).size() == 1);  // 3 (above)
    CHECK(ml.lease("w2", 1, "h3", 10, false, 1100).empty());
}

TEST_CASE("scan: a database without the schema-4 indexes is scanned by the walk, with the same leases") {
    ScanDb t(3);
    for (const char* p : {"mlde", "excl", "ident"})
        for (const char* s : {"_todo", "_deferred", "_input"}) t.db->exec(std::string("DROP INDEX vector_") + p + s);
    Scanner ml(*t.db, {"mlde", {}, 1}, 60), ex(*t.db, {"excl", {"mlde"}, 1}, 60);
    CHECK_FALSE(ml.indexed());
    CHECK(ml.any_waiting(1000));
    CHECK_FALSE(ex.any_waiting(1000));
    auto a = ml.lease("w", 1, "h1", 10, false, 1000);
    REQUIRE(a.size() == 3);
    CHECK(ml.write("w", a[0], done_out(), "h1"));
    CHECK(ml.write("w", a[1], {"deferred", "", {}, ""}, "h1"));
    ml.release("w", a[2]);
    CHECK(ex.lease("x", 1, "e", 10, false, 1001).size() == 1);     // the mlde-done item
    auto b = ml.lease("w", 1, "h2", 10, false, 1002);               // item 3 pending, item 1 stale; item 2 is deferred
    REQUIRE(b.size() == 1);                                         // item 1 is leased to x until 1061
    CHECK(b[0].id == 3);
    CHECK(ml.lease("w", 1, "h2", 10, true, 1002).size() == 1);      // the deferred pass
    CHECK(ml.lease("w", 1, "h2", 10, false, 1100).size() == 2);     // every lease expired: item 1 (stale) and item 3 (pending)
}

namespace {
// Runs a scan worker (--once) over a ScanDb with a second result of n2 vectors; returns the result of each processed item.
std::vector<std::int64_t> scan_order(ScanDb& t, int n2, double slice_s, std::int64_t max_vectors = 0) {
    t.db->exec("INSERT INTO target (content_key, mtc_id, c) VALUES ('t2', 1, '16')");
    t.db->exec("INSERT INTO result (target_id, method, algo_version, complete, params_hash, finished_at) VALUES (2, 'rh', 1, 1, 'y', 0)");
    for (int i = 0; i < n2; ++i)
        t.db->exec("INSERT INTO vector (result_id, content_key, a) VALUES (2, 'w" + std::to_string(i) + "', '[" + std::to_string(i) + "]')");
    WorkerOptions o;
    o.db_path = (t.dir / "bootstrap_data.db").string();
    o.module = "mlde-extensions";
    o.owner = "w1";
    o.once = true;
    ScanOptions so;
    so.batch = 2;
    so.result_slice_s = slice_s;
    so.max_result_vectors = max_vectors;
    std::vector<std::int64_t> order;
    ScanFns fns;
    fns.results = [](Db&) { return std::vector<std::int64_t>{1, 2}; };
    fns.input = [](Db&, std::int64_t) -> std::optional<std::string> { return "in"; };
    fns.process = [&](Db&, std::int64_t rid, const ScanItem&, double, const std::atomic<bool>&) {
        order.push_back(rid);
        return done_out();
    };
    CHECK(run_scan_worker(o, {"mlde", {}, 1}, so, fns) == 0);
    return order;
}
}  // namespace

TEST_CASE("scan: a result gets a slice per pass, so a large result does not hold the later ones") {
    {
        ScanDb t(6);  // result 1: 6 vectors, result 2: 2; one batch of 2 per result and pass
        CHECK(scan_order(t, 2, 0) == std::vector<std::int64_t>{1, 1, 2, 2, 1, 1, 1, 1});
        for (int id = 1; id <= 8; ++id) CHECK(t.status(id) == "done");
    }
    {
        ScanDb t(6);  // no limit: result 1 is drained first
        CHECK(scan_order(t, 2, -1) == std::vector<std::int64_t>{1, 1, 1, 1, 1, 1, 2, 2});
    }
    {
        ScanDb t(6);  // deferred items are sliced too, after the pending ones of every result
        t.db->exec("UPDATE vector SET mlde_status = 'deferred' WHERE result_id = 1");
        CHECK(scan_order(t, 2, 0) == std::vector<std::int64_t>{2, 2, 1, 1, 1, 1, 1, 1});
    }
}

TEST_CASE("sqlite: the write-ahead log is truncated on request, above a size only") {
    ScanDb t(50);
    const auto wal = t.dir / "bootstrap_data.db-wal";
    REQUIRE(fs::file_size(wal) > 0);
    CHECK_FALSE(t.db->truncate_wal(1ULL << 30));  // smaller than the threshold: left alone
    CHECK(fs::file_size(wal) > 0);
    CHECK(t.db->truncate_wal(1));
    CHECK(fs::file_size(wal) == 0);
    CHECK(t.status(50) == "pending");  // the data are in the database file
}

TEST_CASE("scan: a result over the size limit is parked, not processed; the others are") {
    ScanDb t(6);  // result 1: 6 vectors (over a limit of 4), result 2: 2
    t.db->exec("UPDATE vector SET mlde_status = 'deferred' WHERE id = 6");
    t.db->exec("UPDATE vector SET mlde_status = 'done', mlde_input = 'in' WHERE id = 1");
    CHECK(scan_order(t, 2, 0, 4) == std::vector<std::int64_t>{2, 2});
    CHECK(t.status(1) == "done");  // what was done stays
    for (int id = 2; id <= 6; ++id) CHECK(t.status(id) == "parked");
    CHECK(t.status(7) == "done");
    Scanner sc(*t.db, {"mlde", {}, 1}, 60);
    CHECK_FALSE(sc.any_waiting(1000));  // parked items are no backlog
    CHECK(sc.lease("w2", 1, "in", 10, false, 1000).empty());
    CHECK(sc.lease("w2", 1, "in", 10, true, 1000).empty());
    CHECK(sc.larger_than(1, 5));
    CHECK_FALSE(sc.larger_than(1, 6));
    Stmt s(*t.db, "SELECT count(*) FROM vector WHERE lease_until IS NOT NULL AND lease_until > 0 AND mlde_status = 'parked'");
    s.step();
    CHECK(s.col_int(0) == 0);  // the batch leased before the size check was given back
}

TEST_CASE("scan: vectors stored after a result was parked are parked in the following passes") {
    ScanDb t(6);
    WorkerOptions o;
    o.db_path = (t.dir / "bootstrap_data.db").string();
    o.module = "mlde-extensions";
    o.owner = "w1";
    o.once = true;
    ScanOptions so;
    so.batch = 2;
    so.max_result_vectors = 4;
    int calls = 0;
    ScanFns fns;
    // the result list is read once per pass: the first pass parks result 1, then two more vectors arrive
    fns.results = [&](Db& db) {
        if (++calls == 2)
            for (int i = 0; i < 2; ++i) db.exec("INSERT INTO vector (result_id, content_key, a) VALUES (1, 'late" + std::to_string(i) + "', '[9]')");
        return std::vector<std::int64_t>{1};
    };
    fns.input = [](Db&, std::int64_t) -> std::optional<std::string> { return "in"; };
    fns.process = [&](Db&, std::int64_t, const ScanItem&, double, const std::atomic<bool>&) { return done_out(); };
    CHECK(run_scan_worker(o, {"mlde", {}, 1}, so, fns) == 0);
    for (int id = 1; id <= 8; ++id) CHECK(t.status(id) == "parked");  // 7 and 8 came in the second pass
    // a worker that starts later (no memory of the result) parks what has come since
    t.db->exec("INSERT INTO vector (result_id, content_key, a) VALUES (1, 'later', '[9]')");
    CHECK(t.status(9) == "pending");
    CHECK(run_scan_worker(o, {"mlde", {}, 1}, so, fns) == 0);
    Stmt s(*t.db, "SELECT count(*) FROM vector WHERE mlde_status != 'parked'");
    s.step();
    CHECK(s.col_int(0) == 0);
}
