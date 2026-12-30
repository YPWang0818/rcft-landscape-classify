// mlde-extensions: the scan module of the MLDE stage (lib/mlde; Part I, MLDE extension).
//
// For every vector of a result with a character space: the rows Z = Xi P(a) to `depth` (the deep coefficients
// used downstream) and their Virasoro multiplicities, checked by the MLDE (the first unique MLDE of Z cut at a
// known depth K of the ladder must extend to Z exactly) and by the S check. Xi is rebuilt from the result's stored
// (lambda, chi, resonant), so the vector is checked in the space RH found.
//   ok         mlde_status done
//   unchecked  done, flag mlde:mlde_unchecked (a family at every K)
//   mismatch   failed, flag mlde:mlde_mismatch: a bug (of Xi or the code), never an exclusion; it blocks the merge
//   S check    fail -> flag mlde:s_check_failed, inconclusive -> flag mlde:s_check_inconclusive (never an exclusion)
//   sampling   the MLDE and S checks run on the first sample_first vectors of a result and then one in
//              sample_every; the others get their rows from Xi P, status not_sampled
// The input hash is sha256 of the result's (lambda, chi, resonant), the target, the stage version and the
// options above: a changed space or configuration re-runs the stage.
#include <cstdio>
#include <map>
#include <memory>

#include "core/modular_data.hpp"
#include "core/sha256.hpp"
#include "engine/scan.hpp"
#include "mlde/mlde.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

using namespace voa;
using engine::Db;
using engine::Stmt;
using nlohmann::json;

namespace {

struct Space {
    vvmf::ReducedData R;
    vvmf::CharacterSpace cs;
};

struct ResultRow {
    std::string lambda, chi, resonant, c, mtc_key;
    json record;
};

std::optional<ResultRow> load_result(Db& db, std::int64_t rid) {
    Stmt s(db, "SELECT r.lambda, r.chi, COALESCE(r.resonant, '[]'), t.c, m.content_key, m.atlas_id, m.rank, m.conductor, m.c_mod8, m.h, "
               "m.s_hat, m.dual FROM result r JOIN target t ON t.id = r.target_id JOIN mtc m ON m.id = t.mtc_id WHERE r.id = ?");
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
    return r;
}

std::unique_ptr<Space> build_space(const ResultRow& rr, const json& p, const mlde::VectorOptions& vo) {
    const auto md = core::modular_data_from_normalised(rr.record);
    const core::Fmpq c(rr.c);
    auto sp = std::make_unique<Space>();
    sp->R = vvmf::reduced_from_modular(md, rr.record.at("n_selfdual").get<int>(), rr.record.at("n_pairs").get<int>(), c,
                                       p.value("precision", 768L));
    vvmf::FundamentalMatrix fm;
    for (const auto& x : json::parse(rr.lambda)) fm.Lam.emplace_back(x.get<std::string>());
    for (const auto& row : json::parse(rr.chi)) {
        vvmf::QVec v;
        for (const auto& x : row) v.emplace_back(x.get<std::string>());
        fm.chi.push_back(std::move(v));
    }
    for (const auto& e : json::parse(rr.resonant))
        fm.resonant[{e[0].get<int>(), e[1].get<int>(), e[2].get<int>()}] = core::Fmpq(e[3].get<std::string>());
    const auto Delta = sp->R.Delta();
    for (size_t j = 0; j < Delta.size(); ++j) {
        const core::Fmpq sj = Delta[j] - fm.Lam[j];
        if (!fmpz_is_one(fmpq_denref(sj.get()))) throw std::runtime_error("stored lambda is not a lift of the datum's exponents");
        fm.s.push_back(fmpz_get_si(fmpq_numref(sj.get())));
    }
    fm.rule = "stored";
    sp->cs = vvmf::character_space(fm, Delta, mlde::required_space_depth(vo));
    return sp;
}

}  // namespace

int main(int argc, char** argv) {
    engine::WorkerOptions o;
    try {
        o = engine::parse_worker_cli(argc, argv, "mlde-extensions");
    } catch (const std::exception& e) {
        std::fprintf(stderr, "mlde-extensions: %s\n", e.what());
        return 2;
    }
    const json& p = o.config;
    mlde::VectorOptions vo;
    vo.depth = p.value("depth", 30);
    vo.margin = p.value("margin", 10);
    if (p.contains("ladder")) vo.ladder = p.at("ladder").get<std::vector<int>>();
    engine::ScanStage stage{"mlde", {}, p.value("algo_version", 1L)};
    engine::ScanOptions so;
    so.batch = p.value("batch", 50);
    so.item_limit_s = p.value("item_limit_s", 120.0);
    so.max_result_vectors = p.value("max_result_vectors", 200000L);
    const std::string opts_key = json{{"precision", p.value("precision", 768L)}, {"depth", vo.depth}, {"ladder", vo.ladder}, {"margin", vo.margin}}.dump();

    std::int64_t cached_rid = -1;
    std::unique_ptr<Space> space;
    int first_K = 0;
    bool sampled = true;
    // The MLDE and S checks check Xi, which the space shares: they run on a sample. Not part
    // of the input hash: the rows of every vector are Xi P either way.
    const long sample_first = p.value("sample_first", 20L), sample_every = p.value("sample_every", 100L);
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
    fns.process = [&](Db& db, std::int64_t rid, const engine::ScanItem& it, double limit_s, const std::atomic<bool>&) -> engine::ScanOutput {
        if (rid != cached_rid) {
            const auto rr = load_result(db, rid);
            if (!rr) throw std::runtime_error("result " + std::to_string(rid) + " has no character space");
            space = build_space(*rr, p, vo);
            cached_rid = rid;
            first_K = 0;
        }
        vvmf::QVec a;
        for (const auto& x : json::parse(it.a)) a.push_back(x.is_string() ? core::Fmpq(x.get<std::string>()) : core::Fmpq(x.get<long>()));
        mlde::VectorCheck vc;
        try {
            mlde::VectorOptions vk = vo;
            vk.first_K = first_K;  // the K that last worked in this space (VectorOptions::first_K)
            sampled = sample_every <= 0;
            if (!sampled) {  // the first sample_first vectors of the result by id, then one in sample_every
                Stmt r(db, "SELECT COUNT(*) FROM vector WHERE result_id = ? AND id < ?");
                r.bind(1, rid).bind(2, it.id);
                r.step();
                const long rank = r.col_int(0);
                sampled = rank < sample_first || rank % sample_every == 0;
            }
            if (!sampled) {
                vk.ladder.clear();
                vk.s_check = false;
            }
            vc = mlde::check_vector(space->cs, space->R, a, vk, mlde::Deadline::in(limit_s));
            if (vc.status == "ok") first_K = vc.K;
        } catch (const mlde::Timeout&) {
            return {"deferred", "", {}, ""};
        }
        json out = vc.to_json();
        if (!sampled) {
            out["status"] = "not_sampled";
            out["detail"] = "the MLDE and S checks run on a sample of the space";
        }
        out["version"] = stage.version;
        engine::ScanOutput so_;
        so_.output = out.dump();
        if (vc.status == "mismatch") {
            so_.status = "failed";
            so_.add_flags.push_back("mlde_mismatch");
        } else {
            so_.status = "done";
            if (vc.status == "unchecked" && sampled) so_.add_flags.push_back("mlde_unchecked");
        }
        if (vc.scheck && vc.scheck->decision == "fail") so_.add_flags.push_back("s_check_failed");
        if (vc.scheck && vc.scheck->decision == "inconclusive") so_.add_flags.push_back("s_check_inconclusive");
        return so_;
    };
    try {
        return engine::run_scan_worker(o, stage, so, fns);
    } catch (const std::exception& e) {
        engine::log_line(o, std::string("fatal: ") + e.what());
        return 1;
    }
}
