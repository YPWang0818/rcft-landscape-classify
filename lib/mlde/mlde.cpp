// The exact MLDE steps (Part I, MLDE extension; after an earlier Python implementation, mlde.py).
#include "mlde/mlde.hpp"

#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>

#include <algorithm>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>

#include "vvmf/characters.hpp"

namespace voa::mlde {

Deadline Deadline::in(double seconds) {
    Deadline d;
    d.until = std::chrono::steady_clock::now() + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                                                     std::chrono::duration<double>(seconds));
    return d;
}

namespace {

// A polynomial in beta over Q (RAII).
struct Poly {
    fmpq_poly_t p;
    Poly() { fmpq_poly_init(p); }
    Poly(const Poly& o) { fmpq_poly_init(p); fmpq_poly_set(p, o.p); }
    Poly(Poly&& o) noexcept { fmpq_poly_init(p); fmpq_poly_swap(p, o.p); }
    Poly& operator=(const Poly& o) { fmpq_poly_set(p, o.p); return *this; }
    Poly& operator=(Poly&& o) noexcept { fmpq_poly_swap(p, o.p); return *this; }
    ~Poly() { fmpq_poly_clear(p); }
    bool zero() const { return fmpq_poly_is_zero(p) != 0; }
    Fmpq eval(const Fmpq& x) const {
        Fmpq r;
        fmpq_poly_evaluate_fmpq(r.get(), p, x.get());
        return r;
    }
};
using PolySeries = std::vector<Poly>;  // index s = power of q

Fmpz sigma(long n, int k) {
    Fmpz s(0), t;
    for (long d = 1; d <= n; ++d)
        if (n % d == 0) {
            fmpz_ui_pow_ui(t.get(), static_cast<ulong>(d), static_cast<ulong>(k));
            fmpz_add(s.get(), s.get(), t.get());
        }
    return s;
}

QVec eisenstein_E2(int N) {
    QVec e(static_cast<size_t>(N) + 1);
    e[0] = Fmpq(1);
    for (int m = 1; m <= N; ++m) {
        Fmpz s = sigma(m, 1);
        fmpz_mul_si(s.get(), s.get(), -24);
        fmpq_set_fmpz_frac(e[static_cast<size_t>(m)].get(), s.get(), Fmpz(1).get());
    }
    return e;
}

// E4^a E6^b with 4a + 6b = w, b ascending (the modular_basis order of the Python original).
std::vector<QVec> modular_basis(int w, int N) {
    std::vector<QVec> out;
    if (w < 0 || w % 2) return out;
    const QVec E4 = vvmf::eisenstein_E4(N), E6 = vvmf::eisenstein_E6(N);
    for (int b = 0; b <= w / 6; ++b) {
        if (w - 6 * b < 0 || (w - 6 * b) % 4) continue;
        const int a = (w - 6 * b) / 4;
        QVec s(static_cast<size_t>(N) + 1);
        s[0] = Fmpq(1);
        for (int i = 0; i < a; ++i) s = vvmf::series_mul(s, E4, N);
        for (int i = 0; i < b; ++i) s = vvmf::series_mul(s, E6, N);
        out.push_back(std::move(s));
    }
    return out;
}

// D_(r) of a series with offset 0: m s_m - (r/12) (E2 s)_m.
QVec serre0(const QVec& s, int r, int N) {
    const QVec corr = vvmf::series_mul(eisenstein_E2(N), s, N);
    QVec out(static_cast<size_t>(N) + 1);
    const Fmpq k(r, 12);
    for (int m = 0; m <= N; ++m) out[static_cast<size_t>(m)] = Fmpq(m) * s[static_cast<size_t>(m)] - k * corr[static_cast<size_t>(m)];
    return out;
}

// D^j[q^beta] = q^beta sum_s P_{j,s}(beta) q^s, j = 0..n, s = 0..N.
std::vector<PolySeries> monomial_derivatives(int n, int N) {
    const QVec E2 = eisenstein_E2(N);
    PolySeries h(static_cast<size_t>(N) + 1);
    fmpq_poly_set_si(h[0].p, 1);
    std::vector<PolySeries> out{h};
    Poly t;
    for (int j = 0; j < n; ++j) {
        const Fmpq k(2 * j, 12);
        PolySeries nw(static_cast<size_t>(N) + 1);
        for (int s = 0; s <= N; ++s) {
            Poly& p = nw[static_cast<size_t>(s)];
            // (beta + s) h_s
            fmpq_poly_shift_left(p.p, h[static_cast<size_t>(s)].p, 1);
            fmpq_poly_scalar_mul_si(t.p, h[static_cast<size_t>(s)].p, s);
            fmpq_poly_add(p.p, p.p, t.p);
            // - (2j/12) sum_t E2[t] h_{s-t}
            Poly corr;
            for (int u = 0; u <= s; ++u) {
                if (E2[static_cast<size_t>(u)].is_zero() || h[static_cast<size_t>(s - u)].zero()) continue;
                fmpq_poly_scalar_mul_fmpq(t.p, h[static_cast<size_t>(s - u)].p, E2[static_cast<size_t>(u)].get());
                fmpq_poly_add(corr.p, corr.p, t.p);
            }
            fmpq_poly_scalar_mul_fmpq(corr.p, corr.p, k.get());
            fmpq_poly_sub(p.p, p.p, corr.p);
        }
        h = std::move(nw);
        out.push_back(h);
    }
    return out;
}

// (sum_t b_t q^t) (sum_s P_s q^s) through q^N.
PolySeries times(const QVec& b, const PolySeries& P, int N) {
    PolySeries out(static_cast<size_t>(N) + 1);
    Poly t;
    for (int i = 0; i <= N && i < static_cast<int>(b.size()); ++i) {
        if (b[static_cast<size_t>(i)].is_zero()) continue;
        for (int s = 0; s + i <= N; ++s) {
            if (P[static_cast<size_t>(s)].zero()) continue;
            fmpq_poly_scalar_mul_fmpq(t.p, P[static_cast<size_t>(s)].p, b[static_cast<size_t>(i)].get());
            fmpq_poly_add(out[static_cast<size_t>(i + s)].p, out[static_cast<size_t>(i + s)].p, t.p);
        }
    }
    return out;
}

struct Unknowns {
    int N = -1;
    int nf = 0;
    std::vector<PolySeries> U;  // per unknown, s = 0..N
};

// U_{u,s}(beta) for (n, l) through q^N, cached (shared by every table and vector of a worker).
std::shared_ptr<const Unknowns> unknown_polys(int n, int ell, int N) {
    static std::mutex mu;
    static std::map<std::pair<int, int>, std::shared_ptr<const Unknowns>> cache;
    {
        std::lock_guard<std::mutex> g(mu);
        auto it = cache.find({n, ell});
        if (it != cache.end() && it->second->N >= N) return it->second;
    }
    N = std::max(N, 34);
    auto u = std::make_shared<Unknowns>();
    u->N = N;
    const auto D = monomial_derivatives(n, N);
    const auto fB = modular_basis(2 * ell, N);
    u->nf = static_cast<int>(fB.size());
    for (const auto& b : fB) {
        const QVec bD = serre0(b, 2 * ell, N);
        PolySeries A = times(b, D[static_cast<size_t>(n)], N);
        const PolySeries Bp = times(bD, D[static_cast<size_t>(n - 1)], N);
        for (int s = 0; s <= N; ++s) fmpq_poly_sub(A[static_cast<size_t>(s)].p, A[static_cast<size_t>(s)].p, Bp[static_cast<size_t>(s)].p);
        u->U.push_back(std::move(A));
    }
    for (int k = 2; k <= n; ++k)
        for (const auto& b : modular_basis(2 * ell + 2 * k, N)) u->U.push_back(times(b, D[static_cast<size_t>(n - k)], N));
    std::lock_guard<std::mutex> g(mu);
    cache[{n, ell}] = u;
    return u;
}

// RREF of rows over Q: (nonzero rows, pivot columns).
std::pair<std::vector<QVec>, std::vector<int>> rref(const std::vector<QVec>& rows) {
    if (rows.empty()) return {{}, {}};
    const slong r = static_cast<slong>(rows.size()), c = static_cast<slong>(rows[0].size());
    fmpq_mat_t A;
    fmpq_mat_init(A, r, c);
    for (slong i = 0; i < r; ++i)
        for (slong j = 0; j < c; ++j) fmpq_set(fmpq_mat_entry(A, i, j), rows[static_cast<size_t>(i)][static_cast<size_t>(j)].get());
    const slong rank = fmpq_mat_rref(A, A);
    std::vector<QVec> R;
    std::vector<int> piv;
    for (slong i = 0; i < rank; ++i) {
        QVec row(static_cast<size_t>(c));
        int p = -1;
        for (slong j = 0; j < c; ++j) {
            fmpq_set(row[static_cast<size_t>(j)].get(), fmpq_mat_entry(A, i, j));
            if (p < 0 && !fmpq_is_zero(fmpq_mat_entry(A, i, j))) p = static_cast<int>(j);
        }
        R.push_back(std::move(row));
        piv.push_back(p);
    }
    fmpq_mat_clear(A);
    return {R, piv};
}

}  // namespace

int dim_M(int w) {
    if (w < 0 || w % 2) return 0;
    return w / 12 + (w % 12 == 2 ? 0 : 1);
}

int n_unknowns(int n, int ell) {
    int u = dim_M(2 * ell);
    for (int k = 2; k <= n; ++k) u += dim_M(2 * ell + 2 * k);
    return u;
}

int row_length(const Fmpq& h, int depth) {
    const Fmpq x = Fmpq(depth) - h;
    Fmpz f;
    fmpz_fdiv_q(f.get(), fmpq_numref(x.get()), fmpq_denref(x.get()));
    return static_cast<int>(fmpz_get_si(f.get())) + 1;
}

Fmpq valence_ell(const std::vector<Fmpq>& alphas) {
    const long n = static_cast<long>(alphas.size());
    Fmpq s(0);
    for (const auto& a : alphas) s = s + a;
    return Fmpq(n * (n - 1), 2) - Fmpq(6) * s;
}

bool ell_valid(const Fmpq& ell) {
    return fmpz_is_one(fmpq_denref(ell.get())) && fmpq_sgn(ell.get()) >= 0 && ell != Fmpq(1);
}

std::vector<QVec> equalize_groups(const std::vector<QVec>& rows, const QVec& hs) {
    std::map<std::string, size_t> shortest;
    for (size_t r = 0; r < rows.size(); ++r) {
        auto [it, fresh] = shortest.emplace(hs[r].str(), rows[r].size());
        if (!fresh) it->second = std::min(it->second, rows[r].size());
    }
    std::vector<QVec> out;
    for (size_t r = 0; r < rows.size(); ++r) out.emplace_back(rows[r].begin(), rows[r].begin() + static_cast<long>(shortest[hs[r].str()]));
    return out;
}

Basis row_reduce(const std::vector<QVec>& states, const QVec& hs, const Fmpq& c) {
    Basis B;
    B.recon.resize(states.size());
    std::vector<std::pair<Fmpq, std::vector<int>>> groups;  // first-appearance order (the dict order of the Python original)
    for (size_t r = 0; r < hs.size(); ++r) {
        auto it = std::find_if(groups.begin(), groups.end(), [&](const auto& g) { return g.first == hs[r]; });
        if (it == groups.end()) groups.push_back({hs[r], {static_cast<int>(r)}});
        else it->second.push_back(static_cast<int>(r));
    }
    const Fmpq c24 = c / Fmpq(24);
    for (const auto& [h, rs] : groups) {
        std::vector<QVec> rows;
        for (int r : rs) rows.push_back(states[static_cast<size_t>(r)]);
        for (const auto& x : rows)
            if (x.size() != rows[0].size()) throw std::invalid_argument("rows of weight " + h.str() + " have different lengths");
        for (size_t k = 0; k < rs.size(); ++k)
            if (std::all_of(rows[k].begin(), rows[k].end(), [](const Fmpq& x) { return x.is_zero(); })) B.vanishing.push_back(rs[k]);
        auto [R, piv] = rref(rows);
        if (R.size() < rows.size()) B.dependent = true;
        const int base = B.n();
        for (size_t j = 0; j < R.size(); ++j) {
            Component cp;
            cp.pivot = piv[j];
            cp.h = h;
            cp.alpha = h + Fmpq(piv[j]) - c24;
            cp.series.assign(R[j].begin() + piv[j], R[j].end());
            B.components.push_back(std::move(cp));
        }
        for (size_t k = 0; k < rs.size(); ++k)
            for (size_t j = 0; j < piv.size(); ++j) {
                const Fmpq& x = rows[k][static_cast<size_t>(piv[j])];
                if (!x.is_zero()) B.recon[static_cast<size_t>(rs[k])].push_back({base + static_cast<int>(j), x});
            }
    }
    return B;
}

Solution solve_mlde(const std::vector<Component>& comps, int ell, const Deadline& dl) {
    Solution sol;
    sol.n = static_cast<int>(comps.size());
    sol.ell = ell;
    int M = 0;
    for (const auto& cp : comps) M = std::max(M, static_cast<int>(cp.series.size()) - 1);
    const auto U = unknown_polys(sol.n, ell, M);
    const int nunk = static_cast<int>(U->U.size());
    sol.n_unknowns = nunk;
    std::vector<QVec> eqs;
    QVec norm(static_cast<size_t>(nunk) + 1);
    for (int u = 0; u < U->nf; ++u) norm[static_cast<size_t>(u)] = Fmpq(1);  // f(i infinity) = 1
    norm[static_cast<size_t>(nunk)] = Fmpq(1);
    eqs.push_back(norm);
    for (const auto& cp : comps) {
        dl.check();
        const auto& a = cp.series;
        // values U_{u,s}(alpha + j) are reused across m: precompute per (j, s)
        for (int m = 0; m < static_cast<int>(a.size()); ++m) {
            QVec row(static_cast<size_t>(nunk) + 1);
            bool any = false;
            for (int u = 0; u < nunk; ++u) {
                Fmpq v(0);
                for (int j = 0; j <= m; ++j) {
                    if (a[static_cast<size_t>(j)].is_zero()) continue;
                    const Poly& P = U->U[static_cast<size_t>(u)][static_cast<size_t>(m - j)];
                    if (P.zero()) continue;
                    v = v + a[static_cast<size_t>(j)] * P.eval(cp.alpha + Fmpq(j));
                }
                if (!v.is_zero()) any = true;
                row[static_cast<size_t>(u)] = std::move(v);
            }
            if (any) eqs.push_back(std::move(row));
        }
    }
    sol.n_equations = static_cast<int>(eqs.size());
    dl.check();
    auto [R, piv] = rref(eqs);
    if (std::find(piv.begin(), piv.end(), nunk) != piv.end()) {
        sol.status = "none";
        return sol;
    }
    if (static_cast<int>(piv.size()) < nunk) {
        sol.status = "family";
        sol.family_dim = nunk - static_cast<int>(piv.size());
        return sol;
    }
    sol.status = "unique";
    sol.x.assign(static_cast<size_t>(nunk), Fmpq(0));
    for (size_t i = 0; i < R.size(); ++i) sol.x[static_cast<size_t>(piv[i])] = R[i][static_cast<size_t>(nunk)];
    return sol;
}

std::vector<QVec> extend_rows(const Basis& B, const Solution& sol, const QVec& hs, int depth, const Deadline& dl) {
    int Nmax = 0;
    for (const auto& cp : B.components) Nmax = std::max(Nmax, row_length(cp.h, depth) - 1 - cp.pivot);
    const auto U = unknown_polys(sol.n, sol.ell, Nmax);
    // L_s = sum_u x_u U_{u,s}
    std::vector<Poly> L(static_cast<size_t>(Nmax) + 1);
    Poly t;
    for (int s = 0; s <= Nmax; ++s)
        for (size_t u = 0; u < sol.x.size(); ++u) {
            if (sol.x[u].is_zero() || U->U[u][static_cast<size_t>(s)].zero()) continue;
            fmpq_poly_scalar_mul_fmpq(t.p, U->U[u][static_cast<size_t>(s)].p, sol.x[u].get());
            fmpq_poly_add(L[static_cast<size_t>(s)].p, L[static_cast<size_t>(s)].p, t.p);
        }
    std::vector<QVec> ext;
    for (const auto& cp : B.components) {
        const int len = row_length(cp.h, depth);
        QVec a = cp.series;
        for (int m = static_cast<int>(a.size()); m <= len - 1 - cp.pivot; ++m) {
            dl.check();
            const Fmpq P = L[0].eval(cp.alpha + Fmpq(m));
            Fmpq rhs(0);
            for (int s = 1; s <= m; ++s) {
                if (a[static_cast<size_t>(m - s)].is_zero() || L[static_cast<size_t>(s)].zero()) continue;
                rhs = rhs + L[static_cast<size_t>(s)].eval(cp.alpha + Fmpq(m - s)) * a[static_cast<size_t>(m - s)];
            }
            if (P.is_zero()) {
                const std::string where = "alpha = " + cp.alpha.str() + ", order " + std::to_string(m);
                if (!rhs.is_zero()) throw LogTerm(where);
                throw Resonance(where);
            }
            a.push_back(Fmpq(0) - rhs / P);
        }
        QVec row(static_cast<size_t>(cp.pivot), Fmpq(0));
        row.insert(row.end(), a.begin(), a.end());
        ext.push_back(std::move(row));
    }
    std::vector<QVec> rows;
    for (size_t r = 0; r < hs.size(); ++r) {
        const int len = row_length(hs[r], depth);
        QVec row(static_cast<size_t>(len), Fmpq(0));
        for (const auto& [j, coef] : B.recon[r])
            for (int m = 0; m < len; ++m) row[static_cast<size_t>(m)] = row[static_cast<size_t>(m)] + coef * ext[static_cast<size_t>(j)][static_cast<size_t>(m)];
        rows.push_back(std::move(row));
    }
    return rows;
}

QVec multiplicities(const QVec& states, bool vacuum) { return vvmf::virasoro_multiplicities(states, vacuum); }

}  // namespace voa::mlde
