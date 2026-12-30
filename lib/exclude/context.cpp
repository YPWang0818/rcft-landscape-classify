#include "exclude/context.hpp"

#include <algorithm>

#include "catalogue/partners.hpp"
#include "engine/sqlite.hpp"
#include "vvmf/weight_two.hpp"

namespace voa::exclude {

std::vector<std::vector<long>> lagrangian_candidates(const nlohmann::json& record) {
    std::vector<std::vector<long>> out;
    if (record.contains("lagrangian") && record.at("lagrangian").is_array()) {
        for (const auto& n : record.at("lagrangian")) out.push_back(n.get<std::vector<long>>());
        return out;
    }
    if (!record.contains("atlas")) return out;
    const auto& cond = record.at("atlas").value("condensations", nlohmann::json::object()).value("condensation", nlohmann::json::object());
    const auto pos = record.at("atlas_to_canonical").get<std::vector<int>>();
    for (const auto& alg : cond.value("algebras", nlohmann::json::array())) {
        if (!alg.value("flags", nlohmann::json::object()).value("guaranteed", false) || alg.value("state", std::string()) != "matched") continue;
        bool rank1 = false;
        for (const auto& c : alg.value("condensates", nlohmann::json::array())) rank1 = rank1 || c.value("rank", 0) == 1;
        if (!rank1) continue;
        std::vector<long> n(pos.size(), 0);
        const auto m = alg.at("multiplicities").get<std::vector<long>>();
        for (size_t i = 0; i < m.size(); ++i) n[static_cast<size_t>(pos[i])] = m[i];
        if (std::find(out.begin(), out.end(), n) == out.end()) out.push_back(n);
    }
    return out;
}

std::unique_ptr<Context> make_context(const nlohmann::json& record, const core::Fmpq& c, const std::optional<vvmf::FundamentalMatrix>& fm,
                                      const ContextOptions& opt) {
    auto ctx = std::make_unique<Context>();
    ctx->opt = opt;
    ctx->record = record;
    ctx->md = core::modular_data_from_normalised(record);
    const int nsd = record.at("n_selfdual").get<int>(), npairs = record.at("n_pairs").get<int>();
    ctx->R = vvmf::reduced_from_modular(ctx->md, nsd, npairs, c, opt.precision);
    ctx->dual = record.at("dual").get<std::vector<int>>();
    const vvmf::FundamentalMatrix F = fm ? *fm : vvmf::fundamental_matrix(ctx->R);
    if (!F.ok()) throw std::runtime_error("no fundamental matrix: " + F.failure);
    ctx->cs = vvmf::character_space(F, ctx->R.Delta(), 2);  // test 0 needs the constraints only
    const auto W = vvmf::weight_two_space(ctx->R, opt.levels);
    if (W.ok()) {
        for (const auto& b : W.basis) {
            Rows rs;
            for (const auto& r : b) rs.emplace_back(r.begin(), r.begin() + std::min<long>(opt.levels, static_cast<long>(r.size())));
            ctx->w2.push_back(rs);
        }
    } else {
        ctx->w2_error = W.error;
    }
    ctx->shape.h = ctx->R.h;
    ctx->shape.n_selfdual = nsd;
    ctx->shape.n_pairs = npairs;
    if (record.contains("automorphisms") && record.at("automorphisms").is_array())
        for (const auto& s : record.at("automorphisms")) ctx->shape.automorphisms.push_back(s.get<std::vector<int>>());
    for (int a = 0; a < ctx->md.rank; ++a) ctx->label_row.push_back(catalogue::reduced_row(ctx->shape, a));
    if (!opt.catalogue.empty()) {
        engine::Db cat(opt.catalogue, engine::Db::Mode::read_only);
        ctx->partners = catalogue::find_partners(cat, ctx->md, c);
    }
    for (const auto& n : lagrangian_candidates(record)) {
        const std::string why = validate_lagrangian(ctx->md, ctx->dual, n);
        if (why.empty()) ctx->lagrangian.push_back(n);
        else ctx->lagrangian_rejected.push_back(why);
    }
    return ctx;
}

Verdict test_vector(const Context& ctx, const vvmf::QVec& a, const Rows& states, const TestOptions& opt) {
    TestInput in;
    in.c = ctx.R.c;
    for (const auto& h : ctx.R.h) in.h_grid.push_back(h.mod(Fmpq(1)));
    in.states = states;
    in.shape = ctx.shape;
    in.shape.rows.clear();
    for (size_t r = 0; r < states.size(); ++r) {
        Fmpz s;  // h_true - h_grid: 1 for a non-vacuum twist-0 row
        fmpz_fdiv_q(s.get(), fmpq_numref(ctx.R.h[r].get()), fmpq_denref(ctx.R.h[r].get()));
        const size_t skip = static_cast<size_t>(fmpz_get_si(s.get()));
        std::vector<Fmpz> row;
        for (size_t n = skip; n < states[r].size(); ++n) {
            if (!fmpz_is_one(fmpq_denref(states[r][n].get()))) throw std::invalid_argument("non-integer state count");
            row.emplace_back(fmpq_numref(states[r][n].get()));
        }
        in.shape.rows.push_back(std::move(row));
    }
    in.label_row = ctx.label_row;
    in.in_space = ctx.cs.unknowns(a).has_value();
    if (!*in.in_space) in.space_relation = "C a + c0 != 0";
    in.partners = &ctx.partners;
    in.self = self_partner(ctx.md, in.shape, ctx.R.c);
    in.lagrangian = ctx.lagrangian;
    in.w2 = ctx.w2_error.empty() ? &ctx.w2 : nullptr;
    TestOptions o = opt;
    o.levels = ctx.opt.levels;
    Verdict v = run_tests(in, o);
    if (!ctx.w2_error.empty()) v.data["second_moment_skipped"] = ctx.w2_error;
    if (!ctx.lagrangian_rejected.empty()) v.data["lagrangian_rejected"] = ctx.lagrangian_rejected;
    return v;
}

}  // namespace voa::exclude
