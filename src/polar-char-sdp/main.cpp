// polar-char-sdp: the queue module of the polar-SDP search (lib/polar, lib/rh; Part I, Sec. 2.5).
//
// A job is one target (MTC, c) of bootstrap_data.db: the reduced datum from the exact S of the mtc row, the
// fundamental matrix (none: a result with lambda NULL, merge-blocked), the character space, the gluing partners
// (catalogue.db), and the polar-SDP search (lib/polar; its DFS stack is the checkpoint, written periodically and
// at yields). Leaves are the coordinate vectors a in the character space, finished exactly (Xi P(a)); they are
// committed in fenced chunks (INSERT OR IGNORE) and the result is set complete = 1 when the search completes.
// A search with unresolved nodes finishes with complete = 0. An SDPB child death fails the attempt (requeue).
#include <chrono>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include "catalogue/partners.hpp"
#include "core/modular_data.hpp"
#include "core/sha256.hpp"
#include "core/version.hpp"
#include "engine/worker.hpp"
#include "polar/search.hpp"
#include "rh/rh.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/orbits.hpp"
#include "vvmf/fundamental.hpp"

using namespace voa;
using engine::Db;
using engine::JobContext;
using engine::JobReturn;
using engine::Outcome;
using engine::Stmt;
using nlohmann::json;

namespace {

void log(const std::string& m) { std::fprintf(stderr, "[polar] %s\n", m.c_str()); }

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
                     "principal, constraints, params_hash, job_id, finished_at) VALUES (?, 'polar-sdp', ?, 0, ?, ?, ?, ?, ?, ?, ?, ?, ?)");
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
        Stmt q(db, "SELECT id FROM result WHERE target_id = ? AND method = 'polar-sdp' AND algo_version = ?");
        q.bind(1, target).bind(2, static_cast<std::int64_t>(algo));
        if (!q.step()) throw std::runtime_error("result row missing");
        id = q.col_int(0);
    });
    return id;
}

JobReturn polar_job(JobContext& ctx) {
    const json& p = ctx.params();
    const Target t = load_target(ctx.db(), ctx.lease().target_id);
    log("target " + t.record.value("atlas_id", std::string()) + " at c = " + t.c);
    const auto md = core::modular_data_from_normalised(t.record);
    const core::Fmpq c(t.c);
    const slong prec = p.value("precision", 1024L);
    const auto R = vvmf::reduced_from_modular(md, t.record.at("n_selfdual").get<int>(), t.record.at("n_pairs").get<int>(), c, prec);
    const auto fm = vvmf::fundamental_matrix(R);
    if (!fm.ok()) {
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
        for (const auto& q : partners) log("partner " + q.names.at(0) + " at c~ = " + q.c.str());
    }
    catalogue::GlueTarget shape;
    shape.h = R.h;
    shape.n_selfdual = t.record.at("n_selfdual").get<int>();
    shape.n_pairs = t.record.at("n_pairs").get<int>();
    if (t.record.contains("automorphisms"))
        for (const auto& s : t.record.at("automorphisms")) shape.automorphisms.push_back(s.get<std::vector<int>>());
    const rh::ExactCheck exact(cs, partners, shape, depth, p.value("glue_depth", 6));
    const std::int64_t rid = ensure_result(ctx, fm, &cs, p);
    polar::SearchState st;
    if (const auto s = ctx.load_checkpoint()) st = polar::SearchState::from_json(json::parse(*s));
    // one vector per Aut(datum) orbit, as in rh-polar-char-sdp (Part I, Sec. 2.6)
    const vvmf::OrbitMaps orbits = vvmf::orbit_maps(shape.automorphisms, shape.n_selfdual, shape.n_pairs, cs.coords);
    std::vector<std::vector<long>> buffer;
    auto flush = [&] {
        if (buffer.empty()) return;
        ctx.commit([&](Db& db) {
            Stmt v(db, "INSERT OR IGNORE INTO vector (result_id, content_key, a, orbit_size) VALUES (?, ?, ?, ?)");
            for (const auto& a : buffer) {
                if (!vvmf::is_orbit_representative(orbits, a)) continue;
                const std::string aj = json(a).dump();
                v.bind(1, rid).bind(2, core::sha256_hex(t.content_key + "|" + aj)).bind(3, aj)
                    .bind(4, static_cast<std::int64_t>(orbits.trivial() ? 1 : vvmf::orbit_of(orbits, a).size)).run();
                v.reset();
            }
        });
        buffer.clear();
    };
    polar::SearchOptions so;
    so.M_start = p.value("M_start", 9);
    so.M_step = p.value("M_step", 2);
    so.M_limit = p.value("M_limit", 25);
    so.K = p.value("K", 8);
    so.hybrid_T = p.value("hybrid_T", 3);
    so.precision = static_cast<size_t>(prec);
    {  // an exact rational: "p/q" or an integer (`--set delta_max=3` and YAML give a number)
        const json d = p.value("delta_max", json("1"));
        if (d.is_string()) so.delta_max = d.get<std::string>();
        else if (d.is_number_integer()) so.delta_max = std::to_string(d.get<long>());
        else throw std::invalid_argument("delta_max must be an integer or a rational \"p/q\" (exact values only)");
    }
    so.exclusion_at_root = p.value("exclusion_at_root", true);
    so.last_block_at_M_limit = p.value("last_block_at_M_limit", true);
    so.max_nodes = p.value("max_nodes", 100000L);
    so.jobs = p.value("jobs", 3);
    so.sdpb = p.value("sdpb", std::string("voa-sdpb"));
    so.timeout_s = p.value("timeout_s", 3600.0);
    so.log = log;
    const long every = p.value("commit_every", 500L);
    so.on_leaf = [&](const std::vector<long>& a) {
        buffer.push_back(a);
        if (static_cast<long>(buffer.size()) >= every) flush();
    };
    const double ck_every = p.value("checkpoint_every_s", 60.0);
    for (;;) {
        auto last = std::chrono::steady_clock::now();
        bool periodic = false;
        const long nodes0 = st.nodes;  // a periodic checkpoint needs a node of progress, or a small interval livelocks
        so.should_stop = [&](bool boundary) {
            if (ctx.should_yield()) return true;
            if (boundary && st.nodes > nodes0 &&
                std::chrono::duration<double>(std::chrono::steady_clock::now() - last).count() > ck_every) {
                periodic = true;
                return true;
            }
            return false;
        };
        const auto r = polar::search(R, cs, exact, st, so);
        flush();
        if (r.status == "stopped") {
            ctx.save_checkpoint(st.to_json().dump());
            if (periodic) continue;
            return {Outcome::yield, ""};
        }
        if (r.status == "resource") {
            ctx.save_checkpoint(st.to_json().dump());
            return {Outcome::failed, std::string("resource: SDPB child ") + sdp::to_string(r.death.death)};
        }
        log("search " + r.status + ": " + std::to_string(st.nodes) + " nodes, " + std::to_string(st.leaves) + " leaves, " +
            std::to_string(st.solves) + " solves");
        const bool complete = r.status == "complete";
        const std::int64_t job = ctx.lease().job_id;
        ctx.set_final_results([rid, job, complete](Db& db) {
            Stmt u(db, "UPDATE result SET complete = ?, job_id = ?, finished_at = ? WHERE id = ?");
            u.bind(1, complete ? 1 : 0).bind(2, job).bind(3, engine::unix_now()).bind(4, rid);
            u.run();
        });
        return {Outcome::done, ""};
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        engine::WorkerOptions o = engine::parse_worker_cli(argc, argv, "polar-char-sdp");
        o.config["params_hash"] = o.config_hash;
        return engine::run_queue_worker(o, polar_job);
    } catch (const std::exception& e) {
        std::cerr << "polar-char-sdp: " << e.what() << "\n";
        return 2;
    }
}
