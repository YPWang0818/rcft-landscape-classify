#include "vvmf/series.hpp"

#include <flint/fmpq.h>
#include <flint/fmpz.h>

#include <stdexcept>

namespace voa::vvmf {

QMat qmat(size_t rows, size_t cols) { return QMat(rows, QVec(cols)); }

QMat identity(size_t d) {
    QMat I = qmat(d, d);
    for (size_t i = 0; i < d; ++i) I[i][i] = Fmpq(1);
    return I;
}

QMat mul(const QMat& A, const QMat& B) {
    const size_t r = A.size(), m = B.size(), c = B.empty() ? 0 : B[0].size();
    QMat C = qmat(r, c);
    Fmpq t;
    for (size_t i = 0; i < r; ++i)
        for (size_t k = 0; k < m; ++k) {
            if (A[i][k].is_zero()) continue;
            for (size_t j = 0; j < c; ++j)
                if (!B[k][j].is_zero()) {
                    fmpq_mul(t.get(), A[i][k].get(), B[k][j].get());
                    fmpq_add(C[i][j].get(), C[i][j].get(), t.get());
                }
        }
    return C;
}

namespace {
// σ_k(n) = Σ_{d | n} d^k as an fmpz.
Fmpz sigma(long n, ulong k) {
    Fmpz s, t;
    for (long d = 1; d <= n; ++d)
        if (n % d == 0) {
            fmpz_set_si(t.get(), d);
            fmpz_pow_ui(t.get(), t.get(), k);
            fmpz_add(s.get(), s.get(), t.get());
        }
    return s;
}
Fmpq from_fmpz(const Fmpz& z) {
    Fmpq q;
    fmpq_set_fmpz_frac(q.get(), z.get(), Fmpz(1).get());
    return q;
}
}  // namespace

QVec eisenstein_E4(int N) {
    QVec e(static_cast<size_t>(N + 1));
    e[0] = Fmpq(1);
    for (int n = 1; n <= N; ++n) {
        Fmpz s = sigma(n, 3);
        fmpz_mul_ui(s.get(), s.get(), 240);
        e[static_cast<size_t>(n)] = from_fmpz(s);
    }
    return e;
}

QVec eisenstein_E6(int N) {
    QVec e(static_cast<size_t>(N + 1));
    e[0] = Fmpq(1);
    for (int n = 1; n <= N; ++n) {
        Fmpz s = sigma(n, 5);
        fmpz_mul_si(s.get(), s.get(), -504);
        e[static_cast<size_t>(n)] = from_fmpz(s);
    }
    return e;
}

QVec series_mul(const QVec& a, const QVec& b, int N) {
    QVec out(static_cast<size_t>(N + 1));
    Fmpq t;
    for (size_t i = 0; i < a.size() && static_cast<int>(i) <= N; ++i) {
        if (a[i].is_zero()) continue;
        for (size_t j = 0; j < b.size() && static_cast<int>(i + j) <= N; ++j)
            if (!b[j].is_zero()) {
                fmpq_mul(t.get(), a[i].get(), b[j].get());
                fmpq_add(out[i + j].get(), out[i + j].get(), t.get());
            }
    }
    return out;
}

QVec series_inv(const QVec& a, int N) {
    if (a.empty() || a[0].is_zero()) throw std::domain_error("series_inv: zero constant term");
    QVec out(static_cast<size_t>(N + 1));
    out[0] = Fmpq(1) / a[0];
    Fmpq t, s;
    for (int n = 1; n <= N; ++n) {
        fmpq_zero(s.get());
        for (int k = 1; k <= n && k < static_cast<int>(a.size()); ++k) {
            fmpq_mul(t.get(), a[static_cast<size_t>(k)].get(), out[static_cast<size_t>(n - k)].get());
            fmpq_add(s.get(), s.get(), t.get());
        }
        fmpq_div(t.get(), s.get(), a[0].get());
        fmpq_neg(out[static_cast<size_t>(n)].get(), t.get());
    }
    return out;
}

QVec discriminant(int N) {
    const QVec E4 = eisenstein_E4(N), E6 = eisenstein_E6(N);
    const QVec E4c = series_mul(series_mul(E4, E4, N), E4, N), E62 = series_mul(E6, E6, N);
    QVec D(static_cast<size_t>(N + 1));
    for (int n = 0; n <= N; ++n) D[static_cast<size_t>(n)] = (E4c[static_cast<size_t>(n)] - E62[static_cast<size_t>(n)]) / Fmpq(1728);
    return D;
}

QVec j_function_minus_744(int N) {
    // j = E4³/Δ; Δ = q (1 − 24 q + …) so j = q^{-1} · E4³ / (Δ/q). Coefficients from q^{-1} through q^N.
    const QVec E4 = eisenstein_E4(N + 1);
    const QVec E4c = series_mul(series_mul(E4, E4, N + 1), E4, N + 1);
    const QVec D = discriminant(N + 2);
    QVec Dq(D.begin() + 1, D.end());  // Δ/q
    QVec j = series_mul(E4c, series_inv(Dq, N + 1), N + 1);  // index 0 = q^{-1}
    j[1] = j[1] - Fmpq(744);
    return j;
}

FG fg_series(int N) {
    const QVec E4 = eisenstein_E4(N), E6 = eisenstein_E6(N);
    const QVec E4c = series_mul(series_mul(E4, E4, N), E4, N);
    const QVec D = discriminant(N);
    const QVec iE10 = series_inv(series_mul(E4, E6, N), N);
    QVec num(static_cast<size_t>(N + 1));
    for (int n = 0; n <= N; ++n) num[static_cast<size_t>(n)] = E4c[static_cast<size_t>(n)] - Fmpq(984) * D[static_cast<size_t>(n)];
    FG out{series_mul(num, iE10, N), series_mul(D, iE10, N)};
    if (!(out.f[0] == Fmpq(1)) || !out.g[0].is_zero() || !(out.g[1] == Fmpq(1)))
        throw std::logic_error("fg_series: normalisation check failed");
    return out;
}

XiSeries xi_series(const QVec& Lam, const QMat& chi, int N, const std::map<std::tuple<int, int, int>, Fmpq>& resonant) {
    const size_t d = Lam.size();
    XiSeries out;
    const FG fg = fg_series(N + 2);
    QMat K = qmat(d, d);
    for (size_t i = 0; i < d; ++i)
        for (size_t j = 0; j < d; ++j) K[i][j] = chi[i][j] * (Fmpq(1) + Lam[i] - Lam[j]);
    out.Xi.push_back(identity(d));
    out.Xi.push_back(chi);
    Fmpq t, acc;
    for (int n = 2; n <= N; ++n) {
        QMat nw = qmat(d, d);
        for (int m = 0; m < n; ++m) {
            const Fmpq& fm = fg.f[static_cast<size_t>(n - m)];
            const Fmpq& gm = fg.g[static_cast<size_t>(n - m)];
            const QMat& X = out.Xi[static_cast<size_t>(m)];
            for (size_t j = 0; j < d; ++j) {
                // column j of (f_{n-m} Λ + g_{n-m} K)
                QVec v(d);
                for (size_t k = 0; k < d; ++k) {
                    v[k] = gm * K[k][j];
                    if (k == j) v[k] = v[k] + fm * Lam[j];
                }
                for (size_t i = 0; i < d; ++i) {
                    fmpq_zero(acc.get());
                    for (size_t k = 0; k < d; ++k)
                        if (!X[i][k].is_zero() && !v[k].is_zero()) {
                            fmpq_mul(t.get(), X[i][k].get(), v[k].get());
                            fmpq_add(acc.get(), acc.get(), t.get());
                        }
                    fmpq_add(nw[i][j].get(), nw[i][j].get(), acc.get());
                }
            }
        }
        for (size_t i = 0; i < d; ++i)
            for (size_t j = 0; j < d; ++j) {
                const Fmpq fac = Fmpq(n) + Lam[i] - Lam[j];
                if (fac.is_zero()) {
                    out.resonances.emplace_back(n, static_cast<int>(i), static_cast<int>(j));
                    if (!nw[i][j].is_zero()) {
                        out.ok = false;
                        out.error = "resonance at (n=" + std::to_string(n) + ", " + std::to_string(i) + ", " + std::to_string(j) +
                                    ") with a nonzero right-hand side: this exponent admits no fundamental matrix";
                        return out;
                    }
                    auto it = resonant.find({n, static_cast<int>(i), static_cast<int>(j)});
                    if (it == resonant.end()) {
                        out.ok = false;
                        out.error = "missing the free resonant entry (n=" + std::to_string(n) + ", " + std::to_string(i) +
                                    ", " + std::to_string(j) + ")";
                        return out;
                    }
                    nw[i][j] = it->second;
                } else if (!nw[i][j].is_zero()) {
                    nw[i][j] = nw[i][j] / fac;
                }
            }
        out.Xi.push_back(std::move(nw));
    }
    return out;
}

RHChecks rh_checks(const QVec& Lam, const QMat& chi, const Fmpq& trB2, const Fmpq& trB3sq) {
    const size_t d = Lam.size();
    QMat B2 = qmat(d, d), B3 = qmat(d, d);
    for (size_t i = 0; i < d; ++i)
        for (size_t j = 0; j < d; ++j) {
            const Fmpq K = chi[i][j] * (Fmpq(1) + Lam[i] - Lam[j]);
            B2[i][j] = Fmpq(0) - K / Fmpq(1728);
            B3[i][j] = K / Fmpq(1728);
            if (i == j) {
                B2[i][j] = B2[i][j] - Fmpq(744, 1728) * Lam[i];
                B3[i][j] = B3[i][j] - Fmpq(984, 1728) * Lam[i];
            }
        }
    auto shift = [&](QMat X, const Fmpq& c) {
        for (size_t i = 0; i < d; ++i) X[i][i] = X[i][i] - c;
        return X;
    };
    auto zero = [](const QMat& X) {
        for (const auto& r : X)
            for (const auto& x : r)
                if (!x.is_zero()) return false;
        return true;
    };
    RHChecks r;
    r.local2 = zero(mul(B2, shift(B2, Fmpq(1, 2))));
    r.local3 = zero(mul(mul(B3, shift(B3, Fmpq(1, 3))), shift(B3, Fmpq(2, 3))));
    Fmpq t2, t3;
    const QMat B3sq = mul(B3, B3);
    for (size_t i = 0; i < d; ++i) {
        t2 = t2 + B2[i][i];
        t3 = t3 + B3sq[i][i];
    }
    r.trB2 = t2 == trB2;
    r.trB3sq = t3 == trB3sq;
    return r;
}

}  // namespace voa::vvmf
