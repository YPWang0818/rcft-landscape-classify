#pragma once
// Character vectors Z = Ξ P(J) of a character space (Part I, Sec. 2.6).
//
// Unknowns u = (P_0..P_{d-1}, P^J_j for rows with s_j < 0). Equations, each linear in u:
//   vanishing      coef(j, n) = 0          for n < s_j            (row j starts at q^{Λ_j + s_j})
//   normalisation  coef(0, s_0) = 1        (a_{0,0} = 1)
//   coordinate     coef(j, s_j + t) = a_i  for every principal coefficient a_{j,t} (Δ_j + t <= 0), (j,t) != (0,0)
// where coef(j, n) is the coefficient of q^{Λ_j + n} in Z_j. An exact row reduction gives
//   u = M a + p0     and the residual constraints   C a + c0 = 0
// (the vanishing conditions the earlier Python implementation dropped for s_j >= 2, and the cokernel relations of
// non-standard lifts). Rows with s_j < -1 do not occur for c <= 24 and are rejected.
#include <vector>

#include "nlohmann/json.hpp"
#include "vvmf/fundamental.hpp"
#include "vvmf/series.hpp"

namespace voa::vvmf {

struct CharacterSpace {
    QVec Lam;
    std::vector<long> s;
    std::vector<std::pair<int, int>> coords;  // (row, t) of each coordinate a_i
    std::vector<int> jrows;                   // rows with a J-term (s_j < 0)
    QMat M;                                   // u = M a + p0   (u has d + jrows.size() entries)
    QVec p0;
    QMat C;                                   // constraints C a + c0 = 0
    QVec c0;
    std::vector<QMat> Xi;                     // Ξ[0..depth+max(s)+1]
    QVec J;                                   // J coefficients, index 0 = q^{-1}
    int depth = 0;

    int d() const { return static_cast<int>(Lam.size()); }
    // Unknowns u for a given (exact) coordinate vector; empty if a violates the constraints.
    std::optional<QVec> unknowns(const QVec& a) const;
    // State counts a_{j,t}, t = 0..depth, of Z for coordinate vector a (requires the constraints to hold).
    std::vector<QVec> rows(const QVec& a) const;
    // The coefficient row of coef(j, n) as a linear form in u.
    QVec coef_form(int j, int n) const;
    nlohmann::json a_to_p_json() const;
};

// Builds the space of (Λ, χ) at the central charge implied by Δ, with Ξ to `depth` levels per row.
// normalized = false: the linear space of all forms with these exponents (no a_{0,0} = 1 row; (0, 0) is a
// coordinate and p0 = 0), as used for the weight-2 space (vvmf/weight_two.hpp).
CharacterSpace character_space(const FundamentalMatrix& fm, const QVec& Delta, int depth, bool normalized = true);

// Virasoro multiplicities of one row of state counts (c > 1: generic Virasoro characters; the vacuum
// row carries the (1 - q) null-vector correction).
QVec virasoro_multiplicities(const QVec& states, bool vacuum);

}  // namespace voa::vvmf
