// The verdict of character-exclude (Part I, Sec. 2.7).
#include "exclude/exclude.hpp"

#include <chrono>
#include <set>

#include "charlib/holomorphic.hpp"
#include "core/md_ops.hpp"
#include "core/sha256.hpp"

namespace voa::exclude {

using core::Cyclo;

std::string validate_lagrangian(const core::ModularData& md, const std::vector<int>& dual, const std::vector<long>& n) {
    if (static_cast<int>(n.size()) != md.rank) return "length " + std::to_string(n.size()) + " != rank";
    if (n[0] != 1) return "n_0 != 1";
    Cyclo sum(md.K);
    for (int a = 0; a < md.rank; ++a) {
        const long na = n[static_cast<size_t>(a)];
        if (na < 0) return "negative multiplicity";
        if (na && !md.h[static_cast<size_t>(a)].is_zero()) return "a non-zero twist on the support (label " + std::to_string(a) + ")";
        if (n[static_cast<size_t>(dual[static_cast<size_t>(a)])] != na) return "not invariant under conjugation";
        if (na) sum += Cyclo(md.K, na) * md.d(a);
    }
    if (sum * sum != md.D2()) return "(sum n_a d_a)^2 != D^2: not Lagrangian";
    return "";
}

std::optional<catalogue::Partner> self_partner(const core::ModularData& md, const catalogue::GlueTarget& shape, const core::Fmpq& c) {
    if (c != core::Fmpq(12)) return std::nullopt;
    const core::CanonicalForm cf_self = core::canonical_after_descent(md);
    const core::CanonicalForm cf_conj = core::canonical_after_descent(core::conjugate(md));
    if (cf_self.key != cf_conj.key) return std::nullopt;
    catalogue::Partner p;
    p.names = {"itself"};
    p.c = c;
    p.total = 24;
    for (int m = 0; m < md.rank; ++m) {
        const int j = catalogue::reduced_row(shape, m);
        p.rows.push_back(shape.rows[static_cast<size_t>(j)]);
        p.h.push_back(shape.h[static_cast<size_t>(j)]);
        p.row_map.push_back(cf_conj.order[static_cast<size_t>(cf_self.position[static_cast<size_t>(m)])]);
    }
    return p;
}

nlohmann::json Verdict::to_json() const {
    nlohmann::json j = {{"verdict", verdict}, {"data", data}};
    if (verdict == "excluded") {
        j["test"] = test;
        j["reason"] = reason;
        j["certificate"] = certificate;
    }
    return j;
}

nlohmann::json compact(const nlohmann::json& x, size_t limit) {
    if (x.is_object()) {
        nlohmann::json out = nlohmann::json::object();
        for (auto it = x.begin(); it != x.end(); ++it) out[it.key()] = compact(*it, limit);
        return out;
    }
    if (x.is_primitive() && !x.is_string()) return x;
    const std::string text = x.dump();
    if (text.size() <= limit) return x;
    nlohmann::json o = {{"omitted", true}, {"bytes", text.size()}, {"sha256", core::sha256_hex(text)}};
    if (x.is_array()) o["items"] = x.size();
    return o;
}

namespace {

// The Lagrangian test of one algebra: nullopt if it passes (or cannot be checked), else the certificate.
std::optional<nlohmann::json> lagrangian_fails(const TestInput& in, const std::vector<long>& n) {
    Fmpz ci;
    if (!fmpz_is_one(fmpq_denref(in.c.get()))) return std::nullopt;
    const long c = fmpz_get_si(fmpq_numref(in.c.get()));
    if (c != 8 && c != 16 && c != 24) return std::nullopt;
    long n_max = 1L << 30;
    std::vector<long> k(n.size());
    for (size_t a = 0; a < n.size(); ++a) {
        if (!n[a]) continue;
        const int j = in.label_row[a];
        const core::Fmpq& h = in.shape.h[static_cast<size_t>(j)];
        if (!fmpz_is_one(fmpq_denref(h.get()))) return std::nullopt;  // validated: cannot happen
        k[a] = fmpz_get_si(fmpq_numref(h.get()));
        n_max = std::min<long>(n_max, k[a] + static_cast<long>(in.shape.rows[static_cast<size_t>(j)].size()) - 1);
    }
    std::vector<Fmpz> g(static_cast<size_t>(n_max) + 1);
    for (size_t a = 0; a < n.size(); ++a) {
        if (!n[a]) continue;
        const auto& row = in.shape.rows[static_cast<size_t>(in.label_row[a])];
        for (size_t t = 0; t < row.size() && static_cast<long>(t) + k[a] <= n_max; ++t)
            fmpz_addmul_ui(g[t + static_cast<size_t>(k[a])].get(), row[t].get(), static_cast<ulong>(n[a]));
    }
    const charlib::Series H = charlib::holomorphic_series(c, 0, static_cast<int>(g.size()));
    const size_t first = c == 24 ? 2 : 1;
    auto bad = [&](size_t i, const std::string& want) {
        return nlohmann::json{{"algebra", n}, {"coefficient", i}, {"value", g[i].str()}, {"expected", want}};
    };
    if (!fmpz_is_one(g[0].get())) return bad(0, "1");
    for (size_t i = first; i < g.size(); ++i)
        if (g[i] != H[i]) return bad(i, H[i].str());
    if (c == 24 && g.size() > 1) {
        const long N = fmpz_get_si(g[1].get());
        bool listed = false;
        for (const auto& a : charlib::schellekens_list()) listed = listed || charlib::algebra_data(a).dim == N;
        if (!listed) return bad(1, "dim V_1 on Schellekens' list");
    }
    return std::nullopt;
}

}  // namespace

Verdict run_tests(const TestInput& in, const TestOptions& opt) {
    Verdict v;
    v.verdict = "consistent";
    using clk = std::chrono::steady_clock;
    auto t = clk::now();
    auto lap = [&](const char* name) {
        const auto now = clk::now();
        v.data["wall_s"][name] = std::chrono::duration<double>(now - t).count();
        t = now;
    };
    auto exclude = [&](const std::string& test, const std::string& reason, nlohmann::json cert) {
        v.verdict = "excluded";
        v.test = test;
        v.reason = reason;
        v.certificate = std::move(cert);
        return v;
    };
    // 0 modularity
    if (in.in_space && !*in.in_space)
        return exclude("modularity", "the coordinates violate a constraint of the character space", {{"relation", in.space_relation}});
    // 0b Lemma G: for every non-vacuum row with lowest
    // nonzero count r at level s and next count a, a >= r max(0, d - r^2 + 1), d = dim V_1 = states[0][1].
    // A row with no nonzero count in the computed levels is skipped (undecided); any violating row excludes.
    if (!in.states.empty() && in.states[0].size() > 1 && core::Fmpq(1) < in.c) {
        const core::Fmpq& d = in.states[0][1];
        nlohmann::json undecided = nlohmann::json::array();
        for (size_t r = 1; r < in.states.size(); ++r) {
            const auto& row = in.states[r];
            size_t s = 0;
            while (s + 1 < row.size() && row[s].is_zero()) ++s;
            if (s + 1 >= row.size()) {
                undecided.push_back(r);
                continue;
            }
            const core::Fmpq& rr = row[s];
            core::Fmpq m = d - rr * rr + core::Fmpq(1);
            if (m < core::Fmpq(0)) m = core::Fmpq(0);
            const core::Fmpq need = rr * m;
            if (row[s + 1] < need)
                return exclude("lemma-g", "first-descendant bound: row " + std::to_string(r) + " has " + row[s + 1].str() +
                                              " states at its second level, Lemma G needs " + need.str(),
                               {{"row", r}, {"level", s}, {"r", rr.str()}, {"a", row[s + 1].str()}, {"dim_V1", d.str()}, {"need", need.str()}});
        }
        v.data["lemma_g"] = {{"undecided_rows", undecided}};
    }
    lap("lemma_g");
    if (opt.only_lemma_g) {
        v.data["tests_run"] = {"modularity", "lemma-g"};
        return v;
    }
    // 1 gluing
    nlohmann::json glue = nlohmann::json::array();
    std::vector<const catalogue::Partner*> tests;
    if (in.partners)
        for (const auto& p : *in.partners) tests.push_back(&p);
    if (in.self) tests.push_back(&*in.self);
    for (const auto* p : tests) {
        const auto st = catalogue::glue(in.shape, *p);
        std::string name;
        for (const auto& s : p->names) name += (name.empty() ? "" : " x ") + s;
        const char* sts = st == catalogue::GlueStatus::glue ? "glue" : st == catalogue::GlueStatus::not_modular ? "not-modular" : "untested";
        glue.push_back({{"partner", name}, {"c", p->c.str()}, {"sum", p->total}, {"status", sts}});
        if (st == catalogue::GlueStatus::not_modular)
            return exclude("gluing", "gluing with " + name + " at c + c~ = " + std::to_string(p->total) + ": the glued series is not modular under any row map",
                           {{"partner", name}, {"sum", p->total}, {"row_map", p->row_map}, {"automorphisms", in.shape.automorphisms.size()}});
    }
    v.data["gluing"] = glue;
    lap("gluing");
    // 2 current algebra (cheap)
    CheapOptions co = opt.cheap;
    co.levels = opt.levels;
    const CheapResult cheap = cheap_current_tests(in.c, in.h_grid, in.states, co);
    v.data["current_algebra"] = {{"n1", cheap.n1}, {"n_candidates", cheap.n_candidates}, {"complete", cheap.complete}};
    lap("current_algebra");
    if (cheap.excluded()) return exclude("current-algebra", cheap.reasons[0], cheap.to_json());
    // 4 Lagrangian
    for (const auto& n : in.lagrangian)
        if (auto cert = lagrangian_fails(in, n))
            return exclude("lagrangian", "n_A Z is not the character of a holomorphic VOA of c = " + in.c.str(), *cert);
    v.data["lagrangian_tested"] = in.lagrangian.size();
    lap("lagrangian");
    // 3 second moment
    if (in.w2) {
        Rows rows;
        for (const auto& r : in.states) rows.emplace_back(r.begin(), r.begin() + std::min<long>(opt.levels, static_cast<long>(r.size())));
        const CurrentAlgebras ca = current_algebras(*in.w2, rows, in.h_grid, in.c, opt.levels, opt.second_moment_list, 200, opt.lazy_sl2);
        v.data["second_moment"] = ca.to_json();
        lap("second_moment");
        if (ca.excluded) return exclude("second-moment", "the second-moment test leaves no reductive Lie algebra for V_1", ca.to_json());
    }
    return v;
}

}  // namespace voa::exclude
