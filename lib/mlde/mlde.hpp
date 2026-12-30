#pragma once
// MLDE extensions of character tables (Part I, MLDE extension; after an earlier Python
// implementation, mlde.py and hejhal.py).
//
// A table is one row of state counts per reduced row r (vacuum, self-dual, one per pair), on the grid h_r + m,
// h_r in [0, 1): a_{r,m}, m = 0..K_r - 1. Exact steps (§2-4, 7): row reduction per h group, the valence l,
// the holomorphic MLDE solved over Q, the recursion. Ball-arithmetic steps (§5-6): the S check against the
// Cardy floor, and the S step (Hejhal) that supplies forced integer seeds. The S matrix is the reduced S' of
// vvmf::ReducedData (X_red(-1/tau) = S' X_red(tau)), with the row weights w_r^2 (2 for a pair).
#include <chrono>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "nlohmann/json.hpp"
#include "vvmf/fundamental.hpp"
#include "vvmf/series.hpp"

namespace voa::mlde {

using core::Fmpq;
using core::Fmpz;
using vvmf::QVec;

// A cooperative deadline: long steps call check() and throw Timeout past it.
struct Timeout : std::runtime_error {
    Timeout() : std::runtime_error("mlde: time limit") {}
};
struct Deadline {
    std::optional<std::chrono::steady_clock::time_point> until;
    void check() const {
        if (until && std::chrono::steady_clock::now() > *until) throw Timeout();
    }
    static Deadline in(double seconds);
};

int dim_M(int w);                              // dim M_w for SL(2, Z), even w >= 0
int n_unknowns(int n, int ell);                // U(n, l)
int row_length(const Fmpq& h, int depth);      // floor(depth - h) + 1
Fmpq valence_ell(const std::vector<Fmpq>& alphas);
bool ell_valid(const Fmpq& ell);               // an integer >= 0, != 1

struct Component {
    Fmpq alpha;   // h + pivot - c/24
    QVec series;  // coefficients from the pivot on
    Fmpq h;
    int pivot = 0;
};

struct Basis {
    std::vector<Component> components;
    std::vector<std::vector<std::pair<int, Fmpq>>> recon;  // row -> [(component, coefficient)]
    std::vector<int> vanishing;                            // rows zero on every known term
    bool dependent = false;                                // a group of rank < its number of rows
    int n() const { return static_cast<int>(components.size()); }
};

// Rows of one h must have equal lengths (std::invalid_argument otherwise).
Basis row_reduce(const std::vector<QVec>& rows, const QVec& hs, const Fmpq& c);
// Cuts every h group to its shortest row (seeded rows).
std::vector<QVec> equalize_groups(const std::vector<QVec>& rows, const QVec& hs);

struct Solution {
    std::string status;  // unique | family | none
    int n = 0, ell = 0, n_unknowns = 0, n_equations = 0, family_dim = 0;
    QVec x;              // unique: the coefficients (f basis, then g_2..g_n bases)
};
Solution solve_mlde(const std::vector<Component>& comps, int ell, const Deadline& dl = {});

struct LogTerm : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct Resonance : std::runtime_error {
    using std::runtime_error::runtime_error;
};
// The original rows extended to `depth` (row lengths row_length(h_r, depth)); throws LogTerm / Resonance.
std::vector<QVec> extend_rows(const Basis& B, const Solution& sol, const QVec& hs, int depth, const Deadline& dl = {});

// Virasoro multiplicities of a row of state counts (c > 1; the vacuum carries (1 - q)).
QVec multiplicities(const QVec& states, bool vacuum);

// ---- the S check (§5) ----------------------------------------------------------------------------------
struct SCheck {
    double lower = 0, upper = 0;  // rigorous bounds of the residual at the worst point
    double floor = 0;             // the Cardy-predicted residual of a genuine vector
    std::string decision;         // pass | fail | inconclusive
};
SCheck s_check(const std::vector<QVec>& rows, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp,
               const std::vector<int>& w2, slong prec = 256);

// ---- the S step (§6) -----------------------------------------------------------------------------------
struct SeedUnknown {
    int row = 0, m = 0;
    std::string ball;
    std::optional<Fmpz> forced;  // the unique integer in the ball, or none
};
struct SStep {
    std::vector<SeedUnknown> unknowns;
    int n_unknowns = 0, n_points = 0;
    slong prec = 1024;
    double e_cut = 15;
    // rows extended by their contiguous forced seeds
    std::vector<QVec> forced_rows(const std::vector<QVec>& rows) const;
};
// Throws std::domain_error when the normal matrix is not certified nonsingular. Sp must carry >= prec bits.
SStep s_step(const std::vector<QVec>& rows, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp,
             const std::vector<int>& w2, slong prec = 1024, double e_cut = 15, double safety = 10,
             double oversample = 1.5, double y_scale = 0.9, const Deadline& dl = {});

// ---- one table (§7) ------------------------------------------------------------------------------------
struct Extension {
    std::string outcome;    // certified | inconclusive | excluded
    std::string reason;
    std::string criterion;  // exclusions: invalid_ell | no_mlde | log_term
    std::vector<QVec> rows;  // the rows to the target depth (certified, and some inconclusive)
    int n = 0;
    std::string ell;
    int n_unknowns = 0, n_equations = 0, family_dim = 0;
    bool dependent = false;
    std::vector<int> vanishing;
    std::optional<SCheck> scheck;
    std::optional<std::vector<long>> negative_multiplicity;  // [row, level] of the first negative one
    std::vector<int> seeds;                                   // seeds used per row
    std::optional<nlohmann::json> s_step;                     // n_unknowns, n_points, prec, e_cut of the last S step
    nlohmann::json to_json() const;
};

struct TableOptions {
    int depth = 10, check_depth = 30;
    bool seeded = false;
    slong scheck_prec = 256;
};
// As mlde.extend_table of the Python original: Sp is the reduced S' (>= 256 bits), w2 the row weights.
Extension extend_table(const std::vector<QVec>& states, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp,
                       const std::vector<int>& w2, const TableOptions& opt = {}, const Deadline& dl = {});
// As hejhal.extend_with_seeds of the Python original: the MLDE, then the S step up the cutoff ladder (Sp at >= 1024 bits).
Extension extend_with_seeds(const std::vector<QVec>& states, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp,
                            const std::vector<int>& w2, const TableOptions& opt = {},
                            const std::vector<double>& ladder = {15, 22, 30}, const Deadline& dl = {});

}  // namespace voa::mlde

// ---- vectors of a character space (§8) -------------------------------------------------------------------
namespace voa::vvmf {
struct CharacterSpace;
}
namespace voa::mlde {

struct VectorOptions {
    std::vector<int> ladder = {1, 2, 3, 5, 8, 12, 18, 25};  // known depths K tried for the MLDE
    int depth = 30;                                          // output and S-check depth
    int margin = 10;                                         // the MLDE extension is compared to depth max(depth, K + margin)
    // The ladder is tried from this K up, then the smaller K (0: from the bottom). The module passes the K that
    // last worked in the same space: at rank 12 the steps below it give families and cost ~90% of the time. Any
    // K with a unique MLDE that extends exactly verifies the vector, so the order changes only the cost and the
    // K recorded.
    int first_K = 0;
    bool s_check = true;  // false: no S check (an unsampled vector)
};

struct VectorCheck {
    std::string status;      // ok | mismatch | unchecked
    std::string detail;
    int K = 0, n = 0, ell = 0, n_unknowns = 0, compared_depth = 0;
    bool dependent = false;
    std::vector<QVec> states;          // Z = Xi P(a) in the table grid (h_r mod 1), to `depth`
    std::vector<QVec> multiplicities;  // Virasoro multiplicities of the states
    double s_check_seconds = 0, mlde_seconds = 0;  // where the time goes (archive data)
    std::optional<SCheck> scheck;
    nlohmann::json to_json() const;    // vector.mlde_output
};

// The space must carry Xi to at least max(depth, ladder.back() + margin) levels (vvmf::character_space depth).
int required_space_depth(const VectorOptions& opt);
VectorCheck check_vector(const vvmf::CharacterSpace& cs, const vvmf::ReducedData& R, const QVec& a, const VectorOptions& opt = {},
                         const Deadline& dl = {});

}  // namespace voa::mlde
