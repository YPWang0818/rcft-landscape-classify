#include "catalogue/glue_forms.hpp"

#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>

#include "charlib/holomorphic.hpp"
#include "vvmf/characters.hpp"

namespace voa::catalogue {

using core::Fmpq;
using core::Fmpz;

namespace {

__extension__ using i128 = __int128;

Fmpq of_int(const Fmpz& z) {
    Fmpq q;
    fmpz_set(fmpq_numref(q.get()), z.get());
    fmpz_one(fmpq_denref(q.get()));
    return q;
}

bool fits(const Fmpz& x) {  // |x| < 2^62
    return fmpz_bits(x.get()) <= 62;
}

IntForm make_form(ZForm v, const Fmpz& den) {
    IntForm f;
    f.v = std::move(v);
    f.den = den;
    // divide by the gcd of the numbers and the denominator
    Fmpz g(den);
    for (const auto& x : f.v) fmpz_gcd(g.get(), g.get(), x.get());
    if (!fmpz_is_zero(g.get()) && !fmpz_is_one(g.get())) {
        for (auto& x : f.v) fmpz_divexact(x.get(), x.get(), g.get());
        fmpz_divexact(f.den.get(), f.den.get(), g.get());
    }
    f.small = fits(f.den);
    for (const auto& x : f.v) f.small = f.small && fits(x);
    if (f.small) {
        for (const auto& x : f.v) f.sv.push_back(fmpz_get_si(x.get()));
        f.sden = fmpz_get_si(f.den.get());
    }
    return f;
}

// the numerator n0 + Σ n_i a_i, exact when every |a_i| < 2^40 and the form is small (|terms| < 2^102)
i128 eval_small(const IntForm& f, const std::int64_t* a) {
    i128 s = f.sv[0];
    for (size_t i = 1; i < f.sv.size(); ++i) s += static_cast<i128>(f.sv[i]) * a[i - 1];
    return s;
}

Fmpz eval_big(const IntForm& f, const std::int64_t* a) {
    Fmpz s(f.v[0]);
    for (size_t i = 1; i < f.v.size(); ++i) fmpz_addmul_si(s.get(), f.v[i].get(), a[i - 1]);
    return s;
}

std::string key_of(const GlueAlternative& alt) {
    std::string k;
    for (const auto& e : alt.zero) {
        for (const auto& x : e.v) k += x.str() + ",";
        k += ";";
    }
    if (alt.has_g1) {
        k += "g1:";
        for (const auto& x : alt.g1.v) k += x.str() + ",";
        k += "/" + alt.g1.den.str();
    }
    return k;
}

}  // namespace

StateForms state_forms(const vvmf::CharacterSpace& cs, int L) {
    const size_t na = cs.coords.size();
    const int d = cs.d();
    std::vector<std::vector<std::vector<Fmpq>>> q(static_cast<size_t>(d));
    Fmpz den(1);
    for (int j = 0; j < d; ++j)
        for (int t = 0; t <= L; ++t) {
            const auto f = cs.coef_form(j, static_cast<int>(cs.s[static_cast<size_t>(j)]) + t);
            std::vector<Fmpq> v(na + 1);
            for (size_t k = 0; k < f.size(); ++k) {
                if (f[k].is_zero()) continue;
                v[0] = v[0] + f[k] * cs.p0[k];
                for (size_t i = 0; i < na; ++i)
                    if (!cs.M[k][i].is_zero()) v[1 + i] = v[1 + i] + f[k] * cs.M[k][i];
            }
            for (const auto& x : v) fmpz_lcm(den.get(), den.get(), fmpq_denref(x.get()));
            q[static_cast<size_t>(j)].push_back(std::move(v));
        }
    StateForms out;
    out.den = den;
    out.na = static_cast<int>(na);
    out.rows.resize(static_cast<size_t>(d));
    for (int j = 0; j < d; ++j)
        for (const auto& v : q[static_cast<size_t>(j)]) {
            ZForm z(na + 1);
            for (size_t i = 0; i <= na; ++i) {
                fmpz_divexact(z[i].get(), den.get(), fmpq_denref(v[i].get()));
                fmpz_mul(z[i].get(), z[i].get(), fmpq_numref(v[i].get()));
            }
            out.rows[static_cast<size_t>(j)].push_back(std::move(z));
        }
    return out;
}

GlueForms glue_forms(const StateForms& S, const GlueTarget& shape, const Partner& p, int min_checked) {
    GlueForms out;
    for (const auto& s : p.names) out.name += (out.name.empty() ? "" : " x ") + s;
    out.total = p.total;
    out.na = S.na;
    const int total = p.total;
    if (total == 24) {
        for (const auto& a : charlib::schellekens_list()) out.dims.push_back(charlib::algebra_data(a).dim);
        std::sort(out.dims.begin(), out.dims.end());
        out.dims.erase(std::unique(out.dims.begin(), out.dims.end()), out.dims.end());
    }
    const int r = static_cast<int>(p.row_map.size());
    const size_t W = static_cast<size_t>(S.na) + 1;
    std::vector<std::vector<int>> autos = shape.automorphisms;
    if (autos.empty()) {
        autos.emplace_back(r);
        for (int i = 0; i < r; ++i) autos.back()[static_cast<size_t>(i)] = i;
    }
    std::map<std::pair<int, int>, std::vector<ZForm>> conv;  // (target row, partner module) -> x * y
    auto conv_of = [&](int j, int m) -> const std::vector<ZForm>& {
        auto it = conv.find({j, m});
        if (it != conv.end()) return it->second;
        const auto& x = S.rows[static_cast<size_t>(j)];
        const auto& y = p.rows[static_cast<size_t>(m)];
        const size_t len = std::min(x.size(), y.size());
        std::vector<ZForm> c(len, ZForm(W));
        for (size_t n = 0; n < len; ++n)
            for (size_t i = 0; i <= n; ++i) {
                const Fmpz& yy = y[n - i];
                if (fmpz_is_zero(yy.get())) continue;
                for (size_t w = 0; w < W; ++w) fmpz_addmul(c[n][w].get(), x[i][w].get(), yy.get());
            }
        return conv.emplace(std::make_pair(j, m), std::move(c)).first->second;
    };
    std::set<std::string> seen;
    for (const auto& sigma : autos) {
        std::vector<int> pi(static_cast<size_t>(r), -1);
        for (int m = 0; m < r; ++m) pi[static_cast<size_t>(sigma[static_cast<size_t>(p.row_map[static_cast<size_t>(m)])])] = m;
        std::vector<long> k(static_cast<size_t>(r));
        long n_max = 1L << 30;
        bool integral = true;
        for (int a = 0; a < r && integral; ++a) {
            const int j = reduced_row(shape, a), m = pi[static_cast<size_t>(a)];
            const Fmpq sh = shape.h[static_cast<size_t>(j)] + p.h[static_cast<size_t>(m)];
            if (!fmpz_is_one(fmpq_denref(sh.get()))) {
                integral = false;
                break;
            }
            k[static_cast<size_t>(a)] = fmpz_get_si(fmpq_numref(sh.get()));
            n_max = std::min<long>(n_max, k[static_cast<size_t>(a)] +
                                              static_cast<long>(std::min(S.rows[static_cast<size_t>(j)].size(), p.rows[static_cast<size_t>(m)].size())) - 1);
        }
        if (!integral || n_max < 0) continue;
        const size_t G = static_cast<size_t>(n_max) + 1;
        const size_t first = total == 24 ? 2 : 1;
        if (G < first + static_cast<size_t>(min_checked)) continue;
        out.tested = true;
        std::vector<ZForm> g(G, ZForm(W));
        for (int a = 0; a < r; ++a) {
            const long ka = k[static_cast<size_t>(a)];
            if (ka > n_max) continue;
            const auto& cv = conv_of(reduced_row(shape, a), pi[static_cast<size_t>(a)]);
            for (long n = 0; n + ka <= n_max; ++n)
                for (size_t w = 0; w < W; ++w) fmpz_add(g[static_cast<size_t>(n + ka)][w].get(), g[static_cast<size_t>(n + ka)][w].get(), cv[static_cast<size_t>(n)][w].get());
        }
        const charlib::Series H = charlib::holomorphic_series(total, 0, static_cast<int>(G));
        // the equations e[0] + Σ e[1 + i] a_i = 0 (times den): g_0 = 1, g_n = H_n for n >= first
        std::vector<std::vector<Fmpq>> E;
        auto add_eq = [&](size_t n, const Fmpz& target) {
            std::vector<Fmpq> e(W);
            Fmpz c0;
            fmpz_submul(c0.get(), target.get(), S.den.get());
            fmpz_add(c0.get(), c0.get(), g[n][0].get());
            e[0] = of_int(c0);
            for (size_t w = 1; w < W; ++w) e[w] = of_int(g[n][w]);
            E.push_back(std::move(e));
        };
        add_eq(0, Fmpz(1));
        for (size_t n = first; n < G; ++n) add_eq(n, H[n]);
        // Gauss-Jordan on the coefficient columns 1..na
        size_t row = 0;
        for (size_t col = 1; col < W && row < E.size(); ++col) {
            size_t piv = row;
            while (piv < E.size() && E[piv][col].is_zero()) ++piv;
            if (piv == E.size()) continue;
            std::swap(E[row], E[piv]);
            const Fmpq inv = Fmpq(1) / E[row][col];
            for (auto& x : E[row]) x = x * inv;
            for (size_t r2 = 0; r2 < E.size(); ++r2) {
                if (r2 == row || E[r2][col].is_zero()) continue;
                const Fmpq f = E[r2][col];
                for (size_t w = 0; w < W; ++w)
                    if (!E[row][w].is_zero()) E[r2][w] = E[r2][w] - f * E[row][w];
            }
            ++row;
        }
        bool consistent = true;
        for (size_t r2 = row; r2 < E.size(); ++r2) consistent = consistent && E[r2][0].is_zero();
        if (!consistent) continue;  // tested, never glues
        GlueAlternative alt;
        for (size_t r2 = 0; r2 < row; ++r2) {
            Fmpz l(1);
            for (const auto& x : E[r2]) fmpz_lcm(l.get(), l.get(), fmpq_denref(x.get()));
            ZForm z(W);
            for (size_t w = 0; w < W; ++w) {
                fmpz_divexact(z[w].get(), l.get(), fmpq_denref(E[r2][w].get()));
                fmpz_mul(z[w].get(), z[w].get(), fmpq_numref(E[r2][w].get()));
            }
            alt.zero.push_back(make_form(std::move(z), Fmpz(1)));
        }
        if (total == 24) {
            alt.has_g1 = true;
            alt.g1 = make_form(g[1], S.den);
        }
        if (alt.zero.empty() && !alt.has_g1) out.always = true;
        if (seen.insert(key_of(alt)).second) out.alts.push_back(std::move(alt));
    }
    return out;
}

bool glues(const GlueForms& f, const std::int64_t* a) {
    if (!f.tested || f.always) return true;
    if (f.alts.empty()) return false;
    const size_t na = static_cast<size_t>(f.na);
    bool fast = true;
    for (size_t i = 0; i < na; ++i) fast = fast && a[i] < (std::int64_t{1} << 40) && a[i] > -(std::int64_t{1} << 40);
    for (const auto& alt : f.alts) {
        bool ok = true;
        for (const auto& e : alt.zero) {
            if (fast && e.small) {
                ok = eval_small(e, a) == 0;
            } else {
                ok = fmpz_is_zero(eval_big(e, a).get());
            }
            if (!ok) break;
        }
        if (!ok) continue;
        if (alt.has_g1) {
            long N = 0;
            if (fast && alt.g1.small) {
                const i128 s = eval_small(alt.g1, a);
                if (s % alt.g1.sden != 0) continue;
                const i128 q = s / alt.g1.sden;
                if (q < 0 || q > (i128{1} << 40)) continue;
                N = static_cast<long>(q);
            } else {
                Fmpz s = eval_big(alt.g1, a);
                if (!fmpz_divisible(s.get(), alt.g1.den.get())) continue;
                fmpz_divexact(s.get(), s.get(), alt.g1.den.get());
                if (!fmpz_fits_si(s.get())) continue;
                N = fmpz_get_si(s.get());
            }
            if (!std::binary_search(f.dims.begin(), f.dims.end(), N)) continue;
        }
        return true;
    }
    return false;
}

}  // namespace voa::catalogue
