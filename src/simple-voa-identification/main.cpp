// simple-voa-identification: the scan module of the identification stage (lib/ident). After character-exclude: an excluded vector is skipped; a consistent one is matched
// against the candidate constructions of its datum (built once per result, indexed by their characters). The output
// lists the matches, best first; the flag ident:identified marks a match with the datum's modular data.
#include <sys/stat.h>

#include <cstdio>
#include <memory>

#include "core/modular_data.hpp"
#include "core/sha256.hpp"
#include "engine/scan.hpp"
#include "engine/sqlite.hpp"
#include "ident/search.hpp"

using namespace voa;
using engine::Db;
using engine::Stmt;
using nlohmann::json;

namespace {

struct ResultRow {
    std::string c, mtc_key;
    json record;
};

std::optional<ResultRow> load_result(Db& db, std::int64_t rid) {
    Stmt s(db, "SELECT r.lambda, t.c, m.content_key, m.atlas_id, m.rank, m.conductor, m.c_mod8, m.h, m.s_hat, m.dual "
               "FROM result r JOIN target t ON t.id = r.target_id JOIN mtc m ON m.id = t.mtc_id WHERE r.id = ?");
    s.bind(1, rid);
    if (!s.step() || s.col_null(0)) return std::nullopt;
    ResultRow r;
    r.c = s.col_text(1);
    r.mtc_key = s.col_text(2);
    const json dual = json::parse(s.col_text(9));
    int nsd = 0;
    for (size_t a = 1; a < dual.size(); ++a) nsd += dual[a].get<size_t>() == a;
    const int rank = static_cast<int>(s.col_int(4));
    r.record = {{"content_key", r.mtc_key}, {"atlas_id", s.col_text(3)}, {"rank", rank}, {"N", s.col_int(5)}, {"c_mod8", s.col_text(6)},
                {"h", json::parse(s.col_text(7))}, {"S", json::parse(s.col_text(8))}, {"dual", dual},
                {"n_selfdual", nsd}, {"n_pairs", (rank - 1 - nsd) / 2}};
    return r;
}

std::string file_identity(const std::string& path) {
    struct stat st {};
    if (path.empty() || stat(path.c_str(), &st) != 0) return "none";
    return std::to_string(st.st_size) + ":" + std::to_string(st.st_mtime);
}

core::Fmpz jz(const json& x) { return x.is_string() ? core::Fmpz(x.get<std::string>()) : core::Fmpz(x.get<long>()); }

}  // namespace

int main(int argc, char** argv) {
    engine::WorkerOptions o;
    try {
        o = engine::parse_worker_cli(argc, argv, "simple-voa-identification");
    } catch (const std::exception& e) {
        std::fprintf(stderr, "simple-voa-identification: %s\n", e.what());
        return 2;
    }
    const json& p = o.config;
    const std::string catalogue = p.value("catalogue", std::string());
    ident::SearchOptions so_search;
    so_search.depth = p.value("depth", 31);
    engine::ScanStage stage{"ident", {"excl"}, p.value("algo_version", 1L)};
    engine::ScanOptions so;
    so.batch = p.value("batch", 50);
    so.item_limit_s = p.value("item_limit_s", 120.0);
    so.max_result_vectors = p.value("max_result_vectors", 200000L);
    const std::string opts_key = json{{"depth", so_search.depth}, {"catalogue", file_identity(catalogue)}}.dump();

    std::int64_t cached_rid = -1;
    std::unique_ptr<ident::Index> ix;
    ResultRow cached;
    std::vector<core::Fmpq> h_true;
    std::vector<int> w2;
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
        return core::sha256_hex(rr->mtc_key + "|" + rr->c + "|v" + std::to_string(stage.version) + "|" + opts_key);
    };
    fns.process = [&](Db& db, std::int64_t rid, const engine::ScanItem& it, double, const std::atomic<bool>&) -> engine::ScanOutput {
        Stmt s(db, "SELECT verdict, mlde_output FROM vector WHERE id = ?");
        s.bind(1, it.id);
        if (!s.step()) throw std::runtime_error("vector " + std::to_string(it.id) + " vanished");
        engine::ScanOutput r;
        r.status = "done";
        if (s.col_text(0) != "consistent") {
            r.output = json{{"skipped", s.col_text(0)}, {"version", stage.version}}.dump();
            return r;
        }
        if (rid != cached_rid) {
            const auto rr = load_result(db, rid);
            if (!rr) throw std::runtime_error("result " + std::to_string(rid) + " has no character space");
            cached = *rr;
            const auto md = core::modular_data_from_normalised(rr->record);
            std::unique_ptr<Db> cat;
            if (!catalogue.empty()) cat = std::make_unique<Db>(catalogue, Db::Mode::read_only);
            ix = std::make_unique<ident::Index>(ident::make_index(ident::candidates(cat.get(), md, rr->record, core::Fmpq(rr->c), so_search), 30));
            h_true.clear();
            w2.clear();
            const int nsd = rr->record.at("n_selfdual").get<int>(), npairs = rr->record.at("n_pairs").get<int>();
            for (int j = 0; j < 1 + nsd + npairs; ++j) {
                core::Fmpq hj = md.h[static_cast<size_t>(j)];
                if (j > 0 && hj.is_zero()) hj = core::Fmpq(1);
                h_true.push_back(hj);
                w2.push_back(j <= nsd ? 1 : 2);
            }
            cached_rid = rid;
        }
        const json mo = json::parse(s.col_text(1));
        ident::Target t;
        t.h = h_true;
        t.w2 = w2;
        const auto& st = mo.at("states");
        for (size_t j = 0; j < st.size(); ++j) {
            const long shift = fmpz_get_si(fmpq_numref(h_true[j].get())) / fmpz_get_si(fmpq_denref(h_true[j].get()));  // 1 for a twist-0 row
            std::vector<core::Fmpz> row;
            for (size_t n = static_cast<size_t>(shift); n < st[j].size(); ++n) row.push_back(jz(st[j][n]));
            t.rows.push_back(std::move(row));
        }
        json out = ident::identify(*ix, t, cached.record, core::Fmpq(cached.c));
        out["version"] = stage.version;
        r.output = out.dump();
        if (out.value("identified", false)) r.add_flags.push_back("identified");
        else if (out.value("n_matches", 0) > 0) r.add_flags.push_back("characters_only");
        return r;
    };
    try {
        return engine::run_scan_worker(o, stage, so, fns);
    } catch (const std::exception& e) {
        engine::log_line(o, std::string("fatal: ") + e.what());
        return 1;
    }
}
