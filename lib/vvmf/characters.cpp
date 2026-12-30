#include "vvmf/characters.hpp"

#include <algorithm>
#include <stdexcept>

namespace voa::vvmf {

using nlohmann::json;

QVec CharacterSpace::coef_form(int j, int n) const {
    const int d = this->d();
    QVec u(static_cast<size_t>(d) + jrows.size());
    if (n >= 0 && n < static_cast<int>(Xi.size()))
        for (int k = 0; k < d; ++k) u[static_cast<size_t>(k)] = Xi[static_cast<size_t>(n)][static_cast<size_t>(j)][static_cast<size_t>(k)];
    for (size_t r = 0; r < jrows.size(); ++r) {
        const int k = jrows[r];
        Fmpq acc;
        for (int m = -1; m <= n; ++m) {  // J = Σ_m J[m+1] q^m
            const int idx = n - m;
            if (idx < 0 || idx >= static_cast<int>(Xi.size()) || m + 1 >= static_cast<int>(J.size())) continue;
            const Fmpq& Jm = J[static_cast<size_t>(m + 1)];
            if (Jm.is_zero()) continue;
            acc = acc + Jm * Xi[static_cast<size_t>(idx)][static_cast<size_t>(j)][static_cast<size_t>(k)];
        }
        u[static_cast<size_t>(d) + r] = acc;
    }
    return u;
}

CharacterSpace character_space(const FundamentalMatrix& fm, const QVec& Delta, int depth, bool normalized) {
    if (!fm.ok()) throw std::invalid_argument("character_space: no fundamental matrix (" + fm.failure + ")");
    CharacterSpace cs;
    cs.Lam = fm.Lam;
    cs.s = fm.s;
    cs.depth = depth;
    const int d = cs.d();
    long smax = 0;
    for (int j = 0; j < d; ++j) {
        if (cs.s[static_cast<size_t>(j)] < -1) throw std::invalid_argument("character_space: a row starts more than one step below its exponent");
        if (cs.s[static_cast<size_t>(j)] < 0) cs.jrows.push_back(j);
        smax = std::max(smax, cs.s[static_cast<size_t>(j)]);
    }
    const int N = depth + static_cast<int>(smax) + 1;
    const XiSeries xs = xi_series(fm.Lam, fm.chi, N, fm.resonant);
    if (!xs.ok) throw std::runtime_error("character_space: " + xs.error);
    cs.Xi = xs.Xi;
    cs.J = j_function_minus_744(N + 1);
    // Coordinates: principal coefficients a_{j,t} with Δ_j + t <= 0, except (0, 0).
    for (int j = 0; j < d; ++j)
        for (int t = 0;; ++t) {
            const Fmpq e = Delta[static_cast<size_t>(j)] + Fmpq(t);
            if (fmpq_sgn(e.get()) > 0) break;
            if (normalized && j == 0 && t == 0) continue;
            cs.coords.emplace_back(j, t);
        }
    const size_t nu = static_cast<size_t>(d) + cs.jrows.size(), na = cs.coords.size();
    // Equations [E | F | g]: E u = F a + g.
    std::vector<QVec> rows;
    auto add = [&](const QVec& Eu, int coord, const Fmpq& g) {
        QVec r(nu + na + 1);
        for (size_t k = 0; k < nu; ++k) r[k] = Eu[k];
        if (coord >= 0) r[nu + static_cast<size_t>(coord)] = Fmpq(1);
        r[nu + na] = g;
        rows.push_back(std::move(r));
    };
    for (int j = 0; j < d; ++j)
        for (long n = std::min<long>(-1, cs.s[static_cast<size_t>(j)]); n < cs.s[static_cast<size_t>(j)]; ++n)
            if (n >= -1) add(cs.coef_form(j, static_cast<int>(n)), -1, Fmpq(0));
    if (normalized) add(cs.coef_form(0, static_cast<int>(cs.s[0])), -1, Fmpq(1));
    for (size_t i = 0; i < na; ++i) {
        const auto [j, t] = cs.coords[i];
        add(cs.coef_form(j, static_cast<int>(cs.s[static_cast<size_t>(j)]) + t), static_cast<int>(i), Fmpq(0));
    }
    // Exact Gauss-Jordan on the u-columns.
    std::vector<int> pivot_of_row;
    size_t r = 0;
    for (size_t c = 0; c < nu && r < rows.size(); ++c) {
        size_t p = r;
        while (p < rows.size() && rows[p][c].is_zero()) ++p;
        if (p == rows.size()) continue;
        std::swap(rows[p], rows[r]);
        const Fmpq inv = Fmpq(1) / rows[r][c];
        for (auto& x : rows[r]) x = x * inv;
        for (size_t q = 0; q < rows.size(); ++q) {
            if (q == r || rows[q][c].is_zero()) continue;
            const Fmpq f = rows[q][c];
            for (size_t k = 0; k < rows[q].size(); ++k)
                if (!rows[r][k].is_zero()) rows[q][k] = rows[q][k] - f * rows[r][k];
        }
        pivot_of_row.push_back(static_cast<int>(c));
        ++r;
    }
    if (pivot_of_row.size() != nu)
        throw std::runtime_error("character_space: the principal part does not determine P (exponent not bijective?)");
    cs.M = qmat(nu, na);
    cs.p0.assign(nu, Fmpq(0));
    for (size_t k = 0; k < nu; ++k) {
        const size_t c = static_cast<size_t>(pivot_of_row[k]);
        for (size_t i = 0; i < na; ++i) cs.M[c][i] = rows[k][nu + i];
        cs.p0[c] = rows[k][nu + na];
    }
    for (size_t k = nu; k < rows.size(); ++k) {  // 0 = F a + g  ->  C a + c0 = 0
        bool any = !rows[k][nu + na].is_zero();
        for (size_t i = 0; i < na && !any; ++i) any = !rows[k][nu + i].is_zero();
        if (!any) continue;
        QVec Cr(na);
        for (size_t i = 0; i < na; ++i) Cr[i] = rows[k][nu + i];
        cs.C.push_back(Cr);
        cs.c0.push_back(rows[k][nu + na]);
    }
    return cs;
}

std::optional<QVec> CharacterSpace::unknowns(const QVec& a) const {
    if (a.size() != coords.size()) throw std::invalid_argument("coordinate vector of the wrong length");
    for (size_t k = 0; k < C.size(); ++k) {
        Fmpq v = c0[k];
        for (size_t i = 0; i < a.size(); ++i) v = v + C[k][i] * a[i];
        if (!v.is_zero()) return std::nullopt;
    }
    QVec u = p0;
    for (size_t k = 0; k < u.size(); ++k)
        for (size_t i = 0; i < a.size(); ++i)
            if (!M[k][i].is_zero()) u[k] = u[k] + M[k][i] * a[i];
    return u;
}

std::vector<QVec> CharacterSpace::rows(const QVec& a) const {
    const auto u = unknowns(a);
    if (!u) throw std::invalid_argument("the coordinates violate the constraints of the character space");
    std::vector<QVec> out(static_cast<size_t>(d()));
    for (int j = 0; j < d(); ++j)
        for (int t = 0; t <= depth; ++t) {
            const QVec f = coef_form(j, static_cast<int>(s[static_cast<size_t>(j)]) + t);
            Fmpq v;
            for (size_t k = 0; k < f.size(); ++k)
                if (!f[k].is_zero()) v = v + f[k] * (*u)[k];
            out[static_cast<size_t>(j)].push_back(v);
        }
    return out;
}

json CharacterSpace::a_to_p_json() const {
    auto vec = [](const QVec& v) { json a = json::array(); for (const auto& x : v) a.push_back(x.str()); return a; };
    json M_j = json::array(), C_j = json::array(), coords_j = json::array();
    for (const auto& r : M) M_j.push_back(vec(r));
    for (const auto& r : C) C_j.push_back(vec(r));
    for (const auto& [j, t] : coords) coords_j.push_back({j, t});
    return {{"coords", coords_j}, {"jrows", jrows}, {"M", M_j}, {"p0", vec(p0)}, {"C", C_j}, {"c0", vec(c0)}};
}

QVec virasoro_multiplicities(const QVec& states, bool vacuum) {
    const int N = static_cast<int>(states.size()) - 1;
    QVec euler(static_cast<size_t>(N + 1));  // Π (1 - q^n)
    euler[0] = Fmpq(1);
    for (int n = 1; n <= N; ++n) {
        QVec next = euler;
        for (int k = n; k <= N; ++k) next[static_cast<size_t>(k)] = next[static_cast<size_t>(k)] - euler[static_cast<size_t>(k - n)];
        euler = std::move(next);
    }
    QVec m = series_mul(states, euler, N);
    if (vacuum && N >= 1) m[1] = m[1] + m[0];
    return m;
}

}  // namespace voa::vvmf
