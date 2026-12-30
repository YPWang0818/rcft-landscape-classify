#pragma once
// Linear programming for the engine: HiGHS in double precision for pruning, and exact
// feasibility verdicts with certificates for the exclusion tests. No float verdict is ever trusted:
// a feasible answer is re-derived exactly from HiGHS's basis, an infeasible one is accepted only with
// an exactly verified Farkas certificate, and when either check fails an exact rational simplex decides.
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "core/flint.hpp"

namespace voa::lp {

using core::Fmpq;
using QVec = std::vector<Fmpq>;
using QMat = std::vector<QVec>;

// ---------------------------------------------------------------- float LP (pruning)
struct FloatLpResult {
    enum class Status { optimal, infeasible, unbounded, error } status = Status::error;
    double value = 0;
    std::vector<double> x;
};

// min or max c·x subject to row_lo <= A x <= row_hi and col_lo <= x <= col_hi (±inf allowed).
FloatLpResult solve_float(const std::vector<std::vector<double>>& A, const std::vector<double>& row_lo,
                          const std::vector<double>& row_hi, const std::vector<double>& col_lo,
                          const std::vector<double>& col_hi, const std::vector<double>& c, bool maximize);

// The same LP for a fixed constraint matrix, solved repeatedly with new column bounds and costs: one HiGHS model
// kept between solves (no presolve), so each solve starts from the previous basis (warm starts).
class FloatLp {
public:
    FloatLp(const std::vector<std::vector<double>>& A, const std::vector<double>& row_lo, const std::vector<double>& row_hi,
            size_t ncols);
    ~FloatLp();
    FloatLp(const FloatLp&) = delete;
    FloatLp& operator=(const FloatLp&) = delete;
    FloatLpResult solve(const std::vector<double>& col_lo, const std::vector<double>& col_hi, const std::vector<double>& c,
                        bool maximize);

private:
    struct Impl;
    Impl* impl_;
};

// ---------------------------------------------------------------- exact feasibility
struct Feasibility {
    enum class Status { feasible, infeasible } status = Status::infeasible;
    QVec point;         // feasible: an exact point
    QVec certificate;   // infeasible: y with max_{lo<=x<=hi} (yᵀG)x < yᵀg (or min > yᵀg), when available
    std::string method; // "highs-basis", "highs-farkas", "exact-simplex"
};

// Decides {x : G x = g, lo <= x <= hi} exactly (finite bounds). Every verdict is checked exactly.
Feasibility exact_feasibility(const QMat& G, const QVec& g, const QVec& lo, const QVec& hi);

// The exact fallback used by exact_feasibility (exposed for tests): Phase-I simplex with Bland's rule.
Feasibility exact_simplex_feasibility(const QMat& G, const QVec& g, const QVec& lo, const QVec& hi);

// Checks a Farkas certificate exactly.
bool verify_farkas(const QMat& G, const QVec& g, const QVec& lo, const QVec& hi, const QVec& y);
// Checks a point exactly.
bool verify_point(const QMat& G, const QVec& g, const QVec& lo, const QVec& hi, const QVec& x);

// ---------------------------------------------------------------- exact LP bounds (port of current_trace.exact_lp)
// minimise cost·x subject to A x <= b, Aeq x = beq, x free; all data exact. HiGHS proposes and every conclusion that
// can exclude is proved from an exact dual vector found on the support of HiGHS's duals:
//   infeasible  y >= 0, yᵀA + zᵀAeq = 0, yᵀb + zᵀbeq < 0 (or the equations alone are inconsistent, exactly)
//   bounded     lower (when a dual was made exact): y >= 0, yᵀA + zᵀAeq = -cost, lower = -(yᵀb + zᵀbeq)
//   unbounded / unknown  the float solver's word only: never used to exclude.
struct ExactLp {
    enum class Status { infeasible, bounded, unbounded, unknown } status = Status::unknown;
    std::optional<Fmpq> lower;
    double value = 0;
    std::vector<double> x;
    std::map<size_t, Fmpq> y, z;  // the certificate (inequality / equality multipliers), when exact
    bool certified = false;
    std::string why;
};
ExactLp exact_lp(const QVec& cost, const QMat& A, const QVec& b, const QMat& Aeq = {}, const QVec& beq = {});

// Solves an exact linear system [coefficients | rhs] in `dim` unknowns: (particular solution with the free
// unknowns 0, null-space basis), or nullopt when inconsistent (as current_trace._solve_affine of the Python original).
std::optional<std::pair<QVec, QMat>> solve_affine(const QMat& rows_with_rhs, size_t dim);

// Best rational approximation with denominator <= max_den (Fraction.limit_denominator).
Fmpq rationalize(double v, long max_den);

}  // namespace voa::lp
