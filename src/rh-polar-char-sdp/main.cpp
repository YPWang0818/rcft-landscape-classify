// rh-polar-char-sdp: the queue module of the RH bootstrap (lib/rh; Part I, Sec. 2.5).
//
// A job is one target (MTC, c) of bootstrap_data.db. Steps: the reduced datum from the exact S of the mtc row,
// the fundamental matrix (no bijective exponent: a result with lambda NULL, the target is merge-blocked), the
// character space, the gluing partners (catalogue.db), the certified box (checkpointed after every round of
// windows), and the exact selection (checkpointed at its enumeration prefix). Vectors are committed in fenced
// chunks as they are found (INSERT OR IGNORE: a resumed job may find them again); the result row is written
// with complete = 0 and set complete = 1 in the transaction that finishes the job. A yield (budget, SIGTERM)
// leaves a checkpoint; an SDPB child death fails the attempt (requeued with attempts + 1), never a verdict.
#include <chrono>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include "catalogue/partners.hpp"
#include "vvmf/orbits.hpp"
#include "core/modular_data.hpp"
#include "core/sha256.hpp"
#include "core/version.hpp"
#include "engine/worker.hpp"
#include "rh/rh.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

using namespace voa;
using engine::Db;
using engine::JobContext;
using engine::JobReturn;
using engine::Outcome;
using engine::Stmt;
using nlohmann::json;

namespace {

void log(const std::string& m) { std::fprintf(stderr, "[rh] %s\n", m.c_str()); }

json qvec(const vvmf::QVec& v) {
    json a = json::array();
    for (const auto& x : v) a.push_back(x.str());
    return a;
}

struct Target {
    std::string content_key, c, mtc_key;
    json record;  // normalised-record form of the mtc row
};

Target load_target(Db& db, std::int64_t target_id) {
    Stmt s(db, "SELECT t.content_key, t.c, m.content_key, m.atlas_id, m.rank, m.conductor, m.c_mod8, m.h, m.s_hat, m.dual, "
               "m.automorphisms FROM target t JOIN mtc m ON m.id = t.mtc_id WHERE t.id = ?");
    s.bind(1, target_id);
    if (!s.step()) throw std::runtime_error("no target " + std::to_string(target_id));
    Target t;
    t.content_key = s.col_text(0);
    t.c = s.col_text(1);
    t.mtc_key = s.col_text(2);
    const json dual = json::parse(s.col_text(9));
    int nsd = 0;
    for (size_t a = 1; a < dual.size(); ++a) nsd += dual[a].get<size_t>() == a;
    const int rank = static_cast<int>(s.col_int(4));
    t.record = {{"content_key", t.mtc_key}, {"atlas_id", s.col_text(3)}, {"rank", rank}, {"N", s.col_int(5)}, {"c_mod8", s.col_text(6)},
                {"h", json::parse(s.col_text(7))}, {"S", json::parse(s.col_text(8))}, {"dual", dual},
                {"n_selfdual", nsd}, {"n_pairs", (rank - 1 - nsd) / 2}};
    if (!s.col_null(10)) t.record["automorphisms"] = json::parse(s.col_text(10));
    return t;
}

std::int64_t ensure_result(JobContext& ctx, const vvmf::FundamentalMatrix& fm, const vvmf::CharacterSpace* cs, const json& p) {
    std::int64_t id = 0;
    const std::int64_t target = ctx.lease().target_id;
    const long algo = p.value("algo_version", 1L);
    ctx.commit([&](Db& db) {
        Stmt ins(db, "INSERT OR IGNORE INTO result (target_id, method, algo_version, complete, lambda, chi, resonant, a_to_p, "
                     "principal, constraints, params_hash, job_id, finished_at) VALUES (?, 'rh', ?, 0, ?, ?, ?, ?, ?, ?, ?, ?, ?)");
        ins.bind(1, target).bind(2, static_cast<std::int64_t>(algo));
        if (fm.ok() && cs) {
            json chi = json::array(), res = json::array(), principal = json::array();
            for (const auto& row : fm.chi) chi.push_back(qvec(row));
            for (const auto& [k, v] : fm.resonant) res.push_back({std::get<0>(k), std::get<1>(k), std::get<2>(k), v.str()});
            for (const auto& [j, tt] : cs->coords) principal.push_back({j, tt});
            json cons = json::array();
            for (const auto& row : cs->C) cons.push_back(qvec(row));
            ins.bind(3, qvec(fm.Lam).dump()).bind(4, chi.dump()).bind(5, res.dump()).bind(6, cs->a_to_p_json().dump())
                .bind(7, principal.dump()).bind(8, json{{"C", cons}, {"c0", qvec(cs->c0)}}.dump());
        } else {
            ins.bind_null(3).bind_null(4).bind_null(5).bind_null(6).bind_null(7).bind_null(8);
        }
        ins.bind(9, p.value("params_hash", std::string("-"))).bind(10, ctx.lease().job_id).bind(11, engine::unix_now());
        ins.run();
        Stmt q(db, "SELECT id FROM result WHERE target_id = ? AND method = 'rh' AND algo_version = ?");
        q.bind(1, target).bind(2, static_cast<std::int64_t>(algo));
        if (!q.step()) throw std::runtime_error("result row missing");
        id = q.col_int(0);
    });
    return id;
}

JobReturn rh_job(JobContext& ctx) {
    const json& p = ctx.params();
    const Target t = load_target(ctx.db(), ctx.lease().target_id);
    log("target " + t.record.value("atlas_id", std::string()) + " at c = " + t.c);
    const auto md = core::modular_data_from_normalised(t.record);
    const core::Fmpq c(t.c);
    const slong prec = p.value("precision", 768L);
    const auto R = vvmf::reduced_from_modular(md, t.record.at("n_selfdual").get<int>(), t.record.at("n_pairs").get<int>(), c, prec);
    const auto fm = vvmf::fundamental_matrix(R);
    if (!fm.ok()) {  // merge-blocked: no bijective exponent
        log("no fundamental matrix: " + fm.failure);
        ensure_result(ctx, fm, nullptr, p);
        return {Outcome::done, ""};
    }
    const int depth = p.value("depth", 30);
    const auto cs = vvmf::character_space(fm, R.Delta(), depth);
    std::vector<catalogue::Partner> partners;
    if (p.value("gluing", true)) {
        Db cat(p.value("catalogue", std::string()), Db::Mode::read_only);
        partners = catalogue::find_partners(cat, md, c);
        for (const auto& q : partners) log("partner " + q.names.at(0) + (q.names.size() > 1 ? " x ..." : "") + " at c~ = " + q.c.str());
    }
    // the checkpoint
    json ck = {{"phase", "box"}};
    if (const auto s = ctx.load_checkpoint()) ck = json::parse(*s);
    rh::BoxState bs;
    if (ck.contains("box_state")) bs = rh::BoxState::from_json(ck.at("box_state"));
    if (ck.at("phase") == "box") {  // the coordinates the exact constraints fix need no window
        const auto pre = rh::presolve(cs);
        if (pre.status == "empty" || !rh::apply_presolve(pre, bs)) {
            log("empty space: " + (pre.status == "empty" ? pre.reason : std::string("a fixed coordinate lies outside the box")));
            ck = {{"phase", "empty"}};
        } else
            for (const auto& [k, v] : pre.fixed) log("fixed by the constraints: a(" + std::to_string(k.first) + "," + std::to_string(k.second) + ") = " + std::to_string(v.first));
    }
    if (ck.at("phase") == "box") {
        rh::BoxOptions bo;
        bo.jobs = p.value("jobs", 3);
        bo.sdpb = p.value("sdpb", std::string("voa-sdpb"));
        bo.window_timeout_s = p.value("window_timeout_s", 3600.0);
        bo.log = log;
        const auto res = rh::certified_box(R, cs.coords, bs, bo, [&](const rh::BoxState& s) {
            ctx.save_checkpoint(json{{"phase", "box"}, {"box_state", s.to_json()}}.dump());
            return !ctx.should_yield();
        });
        if (res.status == "stopped") return {Outcome::yield, ""};
        if (res.status == "resource")
            return {Outcome::failed, std::string("resource: SDPB child ") + sdp::to_string(res.death.death) + " (signal " +
                                         std::to_string(res.death.signal) + ")"};
        bool empty = res.status == "empty";
        if (!empty) {  // coordinates the windows left unbounded: the exact LP fallback (rh::lp_box)
            const auto lb = rh::lp_box(cs, bs.box, depth);
            for (const auto& m : lb.notes) log(m);
            if (lb.status == "empty") empty = true;
            else bs.box = lb.box;
        }
        if (empty) {  // a certified empty box: no vector
            ck = {{"phase", "empty"}};
        } else {
            ck = {{"phase", "select"}, {"box_state", bs.to_json()}, {"resume", json::array()}};
            ctx.save_checkpoint(ck.dump());
        }
    }
    if (ck.at("phase") == "select") {  // a checkpoint from before the presolve / LP fallback may hold an open box
        bool open = false;
        for (const auto& k : cs.coords) open = open || !bs.box.count(k) || !bs.box.at(k).second;
        if (open) {
            const auto pre = rh::presolve(cs);
            bool empty = pre.status == "empty" || !rh::apply_presolve(pre, bs);
            if (!empty) {
                const auto lb = rh::lp_box(cs, bs.box, depth);
                for (const auto& m : lb.notes) log(m);
                empty = lb.status == "empty";
                if (!empty) bs.box = lb.box;
            }
            if (empty) {
                log("empty space (an open box from an older checkpoint, closed exactly)");
                ck = {{"phase", "empty"}};
            }
        }
    }
    const std::int64_t rid = ensure_result(ctx, fm, &cs, p);
    if (ck.at("phase") == "select") {
        catalogue::GlueTarget shape;
        shape.h = R.h;
        shape.n_selfdual = t.record.at("n_selfdual").get<int>();
        shape.n_pairs = t.record.at("n_pairs").get<int>();
        if (t.record.contains("automorphisms"))
            for (const auto& s : t.record.at("automorphisms")) shape.automorphisms.push_back(s.get<std::vector<int>>());
        // One vector per Aut(datum) orbit (Part I, Sec. 2.6): only the smallest a of each orbit is
        // stored, with the orbit size. The selection does not enter a coordinate prefix that cannot start a
        // smallest vector ("Pruning by prefix"); the order of the enumeration and the resume points are unchanged,
        // so a checkpoint written without the pruning resumes with it.
        const vvmf::OrbitMaps orbits = vvmf::orbit_maps(shape.automorphisms, shape.n_selfdual, shape.n_pairs, cs.coords);
        const vvmf::PrefixTest prefix_test(orbits);
        if (!orbits.trivial()) log("Aut acts on the coordinates through " + std::to_string(orbits.maps.size()) + " permutations: one vector per orbit is kept");
        std::vector<std::pair<std::vector<long>, long>> buffer;  // (a, orbit size)
        auto flush = [&] {
            if (buffer.empty()) return;
            ctx.commit([&](Db& db) {
                Stmt v(db, "INSERT OR IGNORE INTO vector (result_id, content_key, a, orbit_size) VALUES (?, ?, ?, ?)");
                for (const auto& [a, size] : buffer) {
                    const std::string aj = json(a).dump();
                    v.bind(1, rid).bind(2, core::sha256_hex(t.content_key + "|" + aj)).bind(3, aj).bind(4, static_cast<std::int64_t>(size)).run();
                    v.reset();
                }
            });
            buffer.clear();
        };
        const long every = p.value("commit_every", 2000L);
        const double ck_every = p.value("checkpoint_every_s", 60.0);
        std::vector<long> resume = ck.at("resume").get<std::vector<long>>();
        long nodes = 0, leaves = 0, kept = 0, rounds_since_log = 0;
        for (;;) {
            auto last = std::chrono::steady_clock::now();
            bool periodic = false;
            rh::SelectOptions so;
            so.depth = depth;
            so.glue_depth = p.value("glue_depth", 6);
            so.log = log;
            so.resume = resume;
            so.keep_points = false;
            so.cap = 1L << 62;  // points are committed as they come: no cap needed
            if (!prefix_test.trivial() && p.value("orbit_prefix_pruning", true))
                so.skip_prefix = [&](const std::vector<long>& f) { return prefix_test.has_no_representative(f); };
            so.on_point = [&](const std::vector<long>& a) {
                if (!vvmf::is_orbit_representative(orbits, a)) return;  // counted in its representative's orbit_size
                buffer.emplace_back(a, orbits.trivial() ? 1 : vvmf::orbit_of(orbits, a).size);
                if (static_cast<long>(buffer.size()) >= every) flush();
            };
            so.should_stop = [&] {
                if (ctx.should_yield()) return true;
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - last).count() > ck_every) {
                    periodic = true;
                    return true;
                }
                return false;
            };
            const auto sel = rh::select(cs, bs.box, partners, shape, so);
            flush();
            nodes += sel.lp_nodes, leaves += sel.exact_calls, kept += sel.n_points;
            if (sel.complete || ++rounds_since_log >= 10) {  // progress every ~10 checkpoints (select restarts at each)
                rounds_since_log = 0;
                std::string at;
                for (long x : sel.next) at += (at.empty() ? "" : ",") + std::to_string(x);
                log("select: " + std::to_string(nodes) + " nodes, " + std::to_string(leaves) + " leaves, " + std::to_string(kept) +
                    " kept since start" + (sel.complete ? std::string(", complete") : ", at (" + at + ")"));
            }
            if (sel.complete) break;
            resume = sel.next;
            ctx.save_checkpoint(json{{"phase", "select"}, {"box_state", bs.to_json()}, {"resume", resume}}.dump());
            if (!periodic) return {Outcome::yield, ""};
        }
    }
    const std::int64_t job = ctx.lease().job_id;
    ctx.set_final_results([rid, job](Db& db) {
        Stmt u(db, "UPDATE result SET complete = 1, job_id = ?, finished_at = ? WHERE id = ?");
        u.bind(1, job).bind(2, engine::unix_now()).bind(3, rid);
        u.run();
    });
    log("done");
    return {Outcome::done, ""};
}

}  // namespace

int main(int argc, char** argv) {
    try {
        engine::WorkerOptions o = engine::parse_worker_cli(argc, argv, "rh-polar-char-sdp");
        o.config["params_hash"] = o.config_hash;
        return engine::run_queue_worker(o, rh_job);
    } catch (const std::exception& e) {
        std::cerr << "rh-polar-char-sdp: " << e.what() << "\n";
        return 2;
    }
}
