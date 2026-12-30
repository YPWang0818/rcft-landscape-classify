#pragma once
// The second-moment test of the weight-one currents (Part I, Sec. 2.7; after an earlier Python
// implementation, current_trace.py). Inputs: the weight-2 basis of the
// datum (vvmf::weight_two_space: basis[a][row][level] at q^{(h_r mod 1) - c/24 + level}), the vector's state
// counts in the same grid, h_r mod 1 and c. Every bound that can exclude is an exact dual certificate (lp::exact_lp);
// where none can be made exact the trivial alternative is taken, so a numerical failure only weakens the test.
#include <optional>
#include <string>
#include <vector>

#include "core/flint.hpp"
#include "lp/lp.hpp"
#include "nlohmann/json.hpp"

namespace voa::exclude {

using core::Fmpq;
using core::Fmpz;
using QVec = std::vector<Fmpq>;
using Rows = std::vector<QVec>;           // [row][level]
using Basis = std::vector<Rows>;          // [a][row][level]

struct SimpleAlgebra {
    std::string name;  // A1, B2, ..., G2, F4, E6, E7, E8 (current_trace naming)
    long dim = 0, rank = 0, h_dual = 0;
};
std::vector<SimpleAlgebra> simple_algebras(long max_dim, long max_rank);

bool sl2_moment_ok(const Fmpq& t, long d);

struct Feasible {
    std::optional<bool> feasible;               // false is proved; nullopt: the solver claims infeasible unproved
    std::optional<std::pair<Fmpq, Fmpq>> t1;    // proved outer bounds of T_{0,1}
    std::map<size_t, Fmpq> certificate;         // the Farkas vector (infeasible)
    std::string note;
};
Feasible feasible(const Basis& B, const Rows& rows, const QVec& h, int n_levels);

struct Sl2 {
    std::optional<bool> ok;  // nullopt: undecided (too many cases or large free levels)
    std::string why;
};
Sl2 sl2_test(const Basis& B, const Rows& rows, const QVec& h, long h_dual, long k, int n_levels, long max_enum = 3000);
// The direct port of sl2_test of the Python original (one exact solve per enumerated case), kept for the tests.
Sl2 sl2_test_reference(const Basis& B, const Rows& rows, const QVec& h, long h_dual, long k, int n_levels, long max_enum = 3000);

// nullopt: no bound proved; 0: no level at all (proved); else the bound.
std::optional<long> max_level(const Basis& B, const Rows& rows, const QVec& h, long h_dual, int n_levels);

bool abelian_allowed(const Basis& B, const Rows& rows, const QVec& h, int n_levels);

struct Factor {
    std::string name;
    long dim = 0, level = 0;
    std::optional<bool> ok;  // nullopt: an untested level range (above the cap), or an undecided sl2 test
    bool tested = true;      // false: the algebra search never needed this candidate (lazy sl2 test)
};

struct CurrentAlgebras {
    long n1 = 0;
    int levels = 0;
    std::optional<bool> feasible;
    std::optional<std::pair<Fmpq, Fmpq>> t1;
    std::vector<Factor> factors;
    bool abelian = false;
    std::vector<std::vector<std::string>> algebras;  // e.g. ["A1,1", "u(1)^2"]
    bool truncated = false;
    bool excluded = false;  // n1 > 0, no algebra left, the list not truncated
    std::map<size_t, Fmpq> certificate;
    nlohmann::json wall;  // seconds per phase (profiling)
    nlohmann::json to_json() const;
};
// lazy: the sl2 test of a candidate factor runs only when the algebra search tries it (same algebras, same
// verdict; the untried candidates are listed as untested). false: every candidate is tested first (the original order).
CurrentAlgebras current_algebras(const Basis& B, const Rows& rows, const QVec& h, const Fmpq& c, int n_levels = 10,
                                 size_t max_list = 50, long level_cap = 200, bool lazy = true);

}  // namespace voa::exclude
