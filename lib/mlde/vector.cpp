// The vectors of a character space: the rows Z = Xi P(a) checked by the MLDE (Part I, MLDE extension).
#include <chrono>
#include <algorithm>

#include "mlde/mlde.hpp"
#include "vvmf/characters.hpp"

namespace voa::mlde {

namespace {

nlohmann::json integer_json(const Fmpq& x) {
    if (!fmpz_is_one(fmpq_denref(x.get()))) return x.str();
    const fmpz* n = fmpq_numref(x.get());
    if (fmpz_bits(n) <= 53) return fmpz_get_si(n);
    return x.str();
}

// The space's rows (weights h_r + t, t = 0..) in the table grid h_r mod 1, cut to `depth`.
std::vector<QVec> grid_rows(const std::vector<QVec>& z, const QVec& h, QVec& hs, int depth) {
    std::vector<QVec> out;
    hs.clear();
    for (size_t r = 0; r < z.size(); ++r) {
        const Fmpq g = h[r].mod(Fmpq(1));
        Fmpz shift;  // h_r - g, an integer >= 0 (1 for a non-vacuum twist-0 row)
        fmpz_fdiv_q(shift.get(), fmpq_numref(h[r].get()), fmpq_denref(h[r].get()));
        const long s = fmpz_get_si(shift.get());
        QVec row(static_cast<size_t>(s), Fmpq(0));
        row.insert(row.end(), z[r].begin(), z[r].end());
        row.resize(static_cast<size_t>(row_length(g, depth)), Fmpq(0));
        if (static_cast<long>(z[r].size()) + s < row_length(g, depth)) throw std::logic_error("check_vector: space depth too small");
        out.push_back(std::move(row));
        hs.push_back(g);
    }
    return out;
}

}  // namespace

int required_space_depth(const VectorOptions& opt) {
    return std::max(opt.depth, (opt.ladder.empty() ? 0 : opt.ladder.back()) + opt.margin) + 1;
}

nlohmann::json VectorCheck::to_json() const {
    nlohmann::json j = {{"status", status}, {"K", K}, {"n", n}, {"ell", ell}, {"n_unknowns", n_unknowns},
                        {"compared_depth", compared_depth}, {"dependent", dependent}};
    if (!detail.empty()) j["detail"] = detail;
    auto rows_json = [](const std::vector<QVec>& rs) {
        nlohmann::json out = nlohmann::json::array();
        for (const auto& r : rs) {
            nlohmann::json a = nlohmann::json::array();
            for (const auto& x : r) a.push_back(integer_json(x));
            out.push_back(a);
        }
        return out;
    };
    j["states"] = rows_json(states);
    j["multiplicities"] = rows_json(multiplicities);
    if (scheck) j["s_check"] = {{"lower", scheck->lower}, {"upper", scheck->upper}, {"floor", scheck->floor}, {"decision", scheck->decision}};
    return j;
}

namespace {
VectorCheck check_vector_timed(const vvmf::CharacterSpace& cs, const vvmf::ReducedData& R, const QVec& a, const VectorOptions& opt,
                               const Deadline& dl);
}

VectorCheck check_vector(const vvmf::CharacterSpace& cs, const vvmf::ReducedData& R, const QVec& a, const VectorOptions& opt,
                         const Deadline& dl) {
    const auto t0 = std::chrono::steady_clock::now();
    VectorCheck out = check_vector_timed(cs, R, a, opt, dl);
    out.mlde_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() - out.s_check_seconds;
    return out;
}

namespace {
VectorCheck check_vector_timed(const vvmf::CharacterSpace& cs, const vvmf::ReducedData& R, const QVec& a, const VectorOptions& opt,
                               const Deadline& dl) {
    VectorCheck out;
    const auto z = cs.rows(a);
    QVec hs;
    const int Dmax = required_space_depth(opt) - 1;
    const std::vector<QVec> Z = grid_rows(z, R.h, hs, Dmax);
    auto cut = [&](int depth) {
        std::vector<QVec> rs;
        for (size_t r = 0; r < Z.size(); ++r) rs.emplace_back(Z[r].begin(), Z[r].begin() + row_length(hs[r], depth));
        return rs;
    };
    out.states = cut(opt.depth);
    for (size_t r = 0; r < out.states.size(); ++r) out.multiplicities.push_back(multiplicities(out.states[r], r == 0 && hs[r].is_zero()));
    const auto ts = std::chrono::steady_clock::now();
    if (opt.s_check) out.scheck = s_check(out.states, hs, R.c, R.Sp, R.w2);
    out.s_check_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
    std::string last = "no K tried";
    std::vector<int> order;
    for (const int K : opt.ladder)
        if (K >= opt.first_K) order.push_back(K);
    for (const int K : opt.ladder)
        if (K < opt.first_K) order.push_back(K);
    for (const int K : order) {
        dl.check();
        const auto known = cut(K);
        const Basis B = row_reduce(known, hs, R.c);
        if (!B.vanishing.empty()) {
            last = "vanishing row at K = " + std::to_string(K);
            continue;
        }
        std::vector<Fmpq> al;
        for (const auto& cp : B.components) al.push_back(cp.alpha);
        const Fmpq ell = valence_ell(al);
        auto bug = [&](const std::string& why) {
            out.status = "mismatch";
            out.detail = why + " at K = " + std::to_string(K);
            out.K = K;
            out.n = B.n();
            out.dependent = B.dependent;
            return out;
        };
        if (!ell_valid(ell)) {
            if (B.dependent) {
                last = "invalid l with dependent rows at K = " + std::to_string(K);
                continue;
            }
            return bug("invalid l = " + ell.str());
        }
        const int l = static_cast<int>(fmpz_get_si(fmpq_numref(ell.get())));
        const Solution sol = solve_mlde(B.components, l, dl);
        if (sol.status == "family") {
            last = "MLDE family of dimension " + std::to_string(sol.family_dim) + " at K = " + std::to_string(K);
            continue;
        }
        if (sol.status == "none") {
            if (B.dependent) {
                last = "no MLDE with dependent rows at K = " + std::to_string(K);
                continue;
            }
            return bug("no MLDE fits");
        }
        const int D = std::max(opt.depth, K + opt.margin);
        std::vector<QVec> ext;
        try {
            ext = extend_rows(B, sol, hs, D, dl);
        } catch (const LogTerm& e) {
            if (B.dependent) {
                last = std::string("log term with dependent rows at K = ") + std::to_string(K);
                continue;
            }
            return bug(std::string("log term (") + e.what() + ")");
        }
        const auto want = cut(D);
        if (ext != want) {
            if (B.dependent) {
                last = "dependent rows at K = " + std::to_string(K) + " do not extend";
                continue;
            }
            for (size_t r = 0; r < want.size(); ++r)
                for (size_t m = 0; m < want[r].size(); ++m)
                    if (ext[r][m] != want[r][m])
                        return bug("Xi P != MLDE at row " + std::to_string(r) + ", level " + std::to_string(m) + " (" +
                                   want[r][m].str() + " vs " + ext[r][m].str() + ")");
        }
        out.status = "ok";
        out.K = K;
        out.n = B.n();
        out.ell = l;
        out.n_unknowns = sol.n_unknowns;
        out.compared_depth = D;
        out.dependent = B.dependent;
        return out;
    }
    out.status = "unchecked";
    out.detail = last;
    return out;
}
}  // namespace

}  // namespace voa::mlde
