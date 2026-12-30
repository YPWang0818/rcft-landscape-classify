// character-exclude: the scan module of the exclusion stage (lib/exclude; Part I, Sec. 2.7).
//
// For every vector whose mlde stage is done: the tests 0 (modularity), 1 (gluing), 2 (current algebra, cheap),
// 4 (Lagrangian algebra), 3 (second moment), on the state counts mlde-extensions wrote (depth 30, table grid).
// The vector's verdict becomes excluded (test, reason and certificate in excl_output) or consistent (the
// second-moment algebra list kept as data). The per-result context (space, partners, weight-2 basis, Lagrangian
// algebras) is built from the result's stored (lambda, chi, resonant) and the mtc row. The input hash covers the
// result, the target, the stage version, the options and the catalogue file's identity.
#include <sys/stat.h>

#include <cstdio>
#include <memory>

#include "core/sha256.hpp"
#include "engine/scan.hpp"
#include "exclude/context.hpp"

using namespace voa;
using engine::Db;
using engine::Stmt;
using nlohmann::json;

namespace {

struct ResultRow {
    std::string lambda, chi, resonant, c, mtc_key;
    json record;
};

std::optional<ResultRow> load_result(Db& db, std::int64_t rid) {
    Stmt s(db, "SELECT r.lambda, r.chi, COALESCE(r.resonant, '[]'), t.c, m.content_key, m.atlas_id, m.rank, m.conductor, m.c_mod8, m.h, "
               "m.s_hat, m.dual, m.automorphisms, m.lagrangian FROM result r JOIN target t ON t.id = r.target_id JOIN mtc m ON m.id = t.mtc_id "
               "WHERE r.id = ?");
    s.bind(1, rid);
    if (!s.step() || s.col_null(0)) return std::nullopt;
    ResultRow r;
    r.lambda = s.col_text(0);
    r.chi = s.col_text(1);
    r.resonant = s.col_text(2);
    r.c = s.col_text(3);
    r.mtc_key = s.col_text(4);
    const json dual = json::parse(s.col_text(11));
    int nsd = 0;
    for (size_t a = 1; a < dual.size(); ++a) nsd += dual[a].get<size_t>() == a;
    const int rank = static_cast<int>(s.col_int(6));
    r.record = {{"content_key", r.mtc_key}, {"atlas_id", s.col_text(5)}, {"rank", rank}, {"N", s.col_int(7)}, {"c_mod8", s.col_text(8)},
                {"h", json::parse(s.col_text(9))}, {"S", json::parse(s.col_text(10))}, {"dual", dual},
                {"n_selfdual", nsd}, {"n_pairs", (rank - 1 - nsd) / 2}};
    if (!s.col_null(12)) r.record["automorphisms"] = json::parse(s.col_text(12));
    r.record["lagrangian"] = s.col_null(13) ? json::array() : json::parse(s.col_text(13));
    return r;
}

vvmf::FundamentalMatrix stored_fm(const ResultRow& rr, const vvmf::QVec& Delta) {
    vvmf::FundamentalMatrix fm;
    for (const auto& x : json::parse(rr.lambda)) fm.Lam.emplace_back(x.get<std::string>());
    for (const auto& row : json::parse(rr.chi)) {
        vvmf::QVec v;
        for (const auto& x : row) v.emplace_back(x.get<std::string>());
        fm.chi.push_back(std::move(v));
    }
    for (const auto& e : json::parse(rr.resonant))
        fm.resonant[{e[0].get<int>(), e[1].get<int>(), e[2].get<int>()}] = core::Fmpq(e[3].get<std::string>());
    for (size_t j = 0; j < Delta.size(); ++j) {
        const core::Fmpq sj = Delta[j] - fm.Lam[j];
        if (!fmpz_is_one(fmpq_denref(sj.get()))) throw std::runtime_error("stored lambda is not a lift of the datum's exponents");
        fm.s.push_back(fmpz_get_si(fmpq_numref(sj.get())));
    }
    fm.rule = "stored";
    return fm;
}

std::string file_identity(const std::string& path) {
    struct stat st {};
    if (path.empty() || stat(path.c_str(), &st) != 0) return "none";
    return std::to_string(st.st_size) + ":" + std::to_string(st.st_mtime);
}

core::Fmpq jq(const json& x) { return x.is_string() ? core::Fmpq(x.get<std::string>()) : core::Fmpq(x.get<long>()); }

}  // namespace

int main(int argc, char** argv) {
    engine::WorkerOptions o;
    try {
        o = engine::parse_worker_cli(argc, argv, "character-exclude");
    } catch (const std::exception& e) {
        std::fprintf(stderr, "character-exclude: %s\n", e.what());
        return 2;
    }
    const json& p = o.config;
    exclude::ContextOptions co;
    co.levels = p.value("levels", 10);
    co.catalogue = p.value("catalogue", std::string());
    co.precision = p.value("precision", 768L);
    engine::ScanStage stage{"excl", {"mlde"}, p.value("algo_version", 1L)};
    engine::ScanOptions so;
    so.batch = p.value("batch", 50);
    so.item_limit_s = p.value("item_limit_s", 300.0);
    so.max_result_vectors = p.value("max_result_vectors", 200000L);
    const std::string opts_key = json{{"precision", co.precision}, {"levels", co.levels}, {"catalogue", file_identity(co.catalogue)}}.dump();

    std::int64_t cached_rid = -1;
    std::unique_ptr<exclude::Context> ctx;
    engine::ScanFns fns;
    fns.results = [](Db& db) {
        std::vector<std::int64_t> ids;
        Stmt s(db, "SELECT id FROM result WHERE lambda IS NOT NULL ORDER BY id");
        while (s.step()) ids.push_back(s.col_int(0));
        return ids;
    };
    fns.input = [&](Db& db, std::int64_t rid) -> std::optional<std::string> {
        const auto rr = load_result(db, rid);
        if (!rr) return std::nullopt;
        return core::sha256_hex(rr->lambda + "|" + rr->chi + "|" + rr->resonant + "|" + rr->mtc_key + "|" + rr->c + "|v" +
                                std::to_string(stage.version) + "|" + opts_key);
    };
    fns.process = [&](Db& db, std::int64_t rid, const engine::ScanItem& it, double, const std::atomic<bool>&) -> engine::ScanOutput {
        if (rid != cached_rid) {
            const auto rr = load_result(db, rid);
            if (!rr) throw std::runtime_error("result " + std::to_string(rid) + " has no character space");
            const core::Fmpq c(rr->c);
            const auto md = core::modular_data_from_normalised(rr->record);
            const auto R = vvmf::reduced_from_modular(md, rr->record.at("n_selfdual").get<int>(), rr->record.at("n_pairs").get<int>(), c, co.precision);
            ctx = exclude::make_context(rr->record, c, stored_fm(*rr, R.Delta()), co);
            cached_rid = rid;
        }
        Stmt s(db, "SELECT mlde_output FROM vector WHERE id = ?");
        s.bind(1, it.id);
        if (!s.step() || s.col_null(0)) throw std::runtime_error("vector " + std::to_string(it.id) + " has no mlde output");
        const json mo = json::parse(s.col_text(0));
        exclude::Rows states;
        for (const auto& row : mo.at("states")) {
            exclude::QVec r;
            for (const auto& x : row) r.push_back(jq(x));
            states.push_back(std::move(r));
        }
        vvmf::QVec a;
        for (const auto& x : json::parse(it.a)) a.push_back(jq(x));
        const exclude::Verdict v = exclude::test_vector(*ctx, a, states);
        // stored compact (lib/exclude/exclude.hpp): the lists of ruled-out candidates as their size and sha256
        json out = exclude::compact(v.to_json());
        out["version"] = stage.version;
        engine::ScanOutput r;
        r.status = "done";
        r.output = out.dump();
        r.verdict = v.verdict;
        if (v.verdict == "excluded") r.add_flags.push_back("excluded:" + v.test);
        return r;
    };
    try {
        return engine::run_scan_worker(o, stage, so, fns);
    } catch (const std::exception& e) {
        engine::log_line(o, std::string("fatal: ") + e.what());
        return 1;
    }
}
