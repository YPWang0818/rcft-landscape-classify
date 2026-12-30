#pragma once
// The fundamental matrix of a modular datum at a central charge, from S (Part I, Sec. 2.6;
// after an earlier Python implementation, rh_fundamental.py, with a lift search).
#include <flint/arb.h>

#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include "nlohmann/json.hpp"
#include "vvmf/series.hpp"

namespace voa::core {
struct ModularData;
}

namespace voa::vvmf {

// A square real matrix of Arb balls (RAII).
class ArbMatrix {
public:
    ArbMatrix(slong rows, slong cols);
    ~ArbMatrix();
    ArbMatrix(const ArbMatrix& o);
    ArbMatrix(ArbMatrix&& o) noexcept : r_(o.r_), c_(o.c_), v_(o.v_) { o.r_ = o.c_ = 0; o.v_ = nullptr; }
    ArbMatrix& operator=(ArbMatrix&& o) noexcept;
    ArbMatrix& operator=(const ArbMatrix&) = delete;
    slong rows() const { return r_; }
    slong cols() const { return c_; }
    arb_ptr at(slong i, slong j) { return v_ + i * c_ + j; }
    arb_srcptr at(slong i, slong j) const { return v_ + i * c_ + j; }

private:
    slong r_, c_;
    arb_ptr v_;
};

// The reduced datum: rows [vacuum | self-dual | one per pair] (canonical positions 0..d-1), the lowest
// weight h_j of each row (twist representative; 1 for a non-vacuum twist-0 primary), the central charge,
// the row weights w_j^2 (1, or 2 for a pair) and S' (real, as balls at `prec` bits).
struct ReducedData {
    std::string name;
    Fmpq c;
    QVec h;
    std::vector<int> w2;
    slong prec = 768;
    ArbMatrix Sp{0, 0};
    int d() const { return static_cast<int>(h.size()); }
    QVec Delta() const;  // h_j - c/24
};

// From canonical modular data (core::canonical order) at central charge c.
ReducedData reduced_from_modular(const core::ModularData& canonical, int n_selfdual, int n_pairs, const Fmpq& c,
                                 slong prec = 768);
// From a reduced spec exported from the earlier Python implementation ({name, c, h, w2, prec, Sp: [[mid, rad], ...]}).
ReducedData reduced_from_spec(const nlohmann::json& spec);

// The canonical row of each row of a stored table (replay): rows of equal h mod 1 told apart by S'
// (Sp_tab: the table's reduced S' as floats, its own row order; |difference| < 1e-6). Throws if no map exists.
std::vector<int> table_row_map(const ReducedData& R, const QVec& h_tab, const std::vector<std::vector<double>>& Sp_tab);

// Eigenvalue multiplicities: a = (#(+1), #(-1)) of S', b = (#1, #ω, #ω²) of S' T'^{-1} (rigorous).
struct Multiplicities {
    int a_plus = 0, a_minus = 0;
    int b[3] = {0, 0, 0};
    Fmpq trace_target() const;  // Tr Λ of a bijective exponent: -(a_-/2 + (b_1 + 2 b_2)/3)
    Fmpq trB2() const { return Fmpq(a_minus, 2); }
    Fmpq trB3sq() const { return Fmpq(b[1] + 4 * b[2], 9); }
};
Multiplicities multiplicities(const ReducedData& R);

// Candidate exponents Λ_j = Δ_j − s_j with Tr Λ = target, best first: the standard lift (Λ ∈ (−1, 0]) if
// its trace matches, otherwise lowerings of the standard lift by one on `gap` rows, rows of larger Δ first.
struct LiftCandidate {
    QVec Lam;
    std::vector<long> s;
    std::string rule;
};
std::vector<LiftCandidate> lift_candidates(const QVec& Delta, const Fmpq& target, size_t max_candidates = 64);

struct FundamentalMatrix {
    QVec Lam;
    std::vector<long> s;
    QMat chi;
    std::map<std::tuple<int, int, int>, Fmpq> resonant;  // free entries at resonances (from the solve)
    std::string rule;
    Multiplicities mult;
    RHChecks checks;
    double recognition_error = 0;
    int attempts = 0;      // lift candidates tried
    std::string failure;   // non-empty: no candidate passed (the datum is merge-blocked)
    bool ok() const { return failure.empty(); }
    std::vector<int> principal() const;  // rows with s_j = 0
    nlohmann::json to_json() const;
};

struct SolveOptions {
    int N_cut = 24;
    double oversample = 2.0;
    double y_scale = 0.9;
    long max_den = 100000000;  // denominators of the recognised χ
    size_t max_candidates = 64;
};

FundamentalMatrix fundamental_matrix(const ReducedData& R, const SolveOptions& opts = {});

}  // namespace voa::vvmf
