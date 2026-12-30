#pragma once
// Exact q-series and the Bantay–Gannon recursion (Part I, Sec. 2.6).
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include "core/flint.hpp"

namespace voa::vvmf {

using core::Fmpq;
using core::Fmpz;
using QVec = std::vector<Fmpq>;
using QMat = std::vector<QVec>;

QMat qmat(size_t rows, size_t cols);
QMat identity(size_t d);
QMat mul(const QMat& A, const QMat& B);

// q-expansions through q^N (N + 1 coefficients).
QVec eisenstein_E4(int N);
QVec eisenstein_E6(int N);
QVec discriminant(int N);          // Δ = (E4³ − E6²)/1728
QVec j_function_minus_744(int N);  // J = j − 744 as q·(series): returned with an offset of −1 (index 0 = q^{-1})
QVec series_mul(const QVec& a, const QVec& b, int N);
QVec series_inv(const QVec& a, int N);  // a[0] != 0

// f = (j − 984) Δ / E10 and g = Δ / E10 through q^N.
struct FG {
    QVec f, g;
};
FG fg_series(int N);

// The fundamental matrix Ξ[0..N] from (Λ, χ): Ξ[0] = 1, Ξ[1] = χ, and for n >= 2
//   (n + Λ_i − Λ_j) Ξ[n]_ij = Σ_{m<n} [Ξ[m] (f_{n−m} Λ + g_{n−m} K)]_ij,   K_ij = (1 + Λ_i − Λ_j) χ_ij.
// At a resonance (n + Λ_i − Λ_j = 0) the right-hand side must vanish; the entry is then free and taken
// from `resonant` (key (n, i, j)), or reported missing. `error` explains a failure (non-vanishing
// right-hand side: Λ admits no such Ξ; a missing resonant value).
struct XiSeries {
    std::vector<QMat> Xi;
    bool ok = true;
    std::string error;
    std::vector<std::tuple<int, int, int>> resonances;  // (n, i, j)
};
XiSeries xi_series(const QVec& Lam, const QMat& chi, int N,
                   const std::map<std::tuple<int, int, int>, Fmpq>& resonant = {});

// The exact local Riemann–Hilbert checks and trace conditions (§2).
struct RHChecks {
    bool local2 = false, local3 = false, trB2 = false, trB3sq = false;
    bool all() const { return local2 && local3 && trB2 && trB3sq; }
};
RHChecks rh_checks(const QVec& Lam, const QMat& chi, const Fmpq& trB2, const Fmpq& trB3sq);

}  // namespace voa::vvmf
