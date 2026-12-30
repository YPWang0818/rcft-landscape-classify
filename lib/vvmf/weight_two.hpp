#pragma once
// The weight-2 vector-valued modular forms of a modular datum at central charge c,
// the input of the second-moment test: G with G_j = q^{e_j}(g_{j,0} + g_{j,1} q + ...), e_j = (h_j mod 1) - c/24
// (the convention of the Python original, weight2_datum: twist-0 rows start at q^{-c/24}), G(-1/τ) = τ² S G(τ).
//
// Bantay-Gannon route: H = G / η⁴ is a weight-0 form for S → -S with exponents e_j - 1/6 = (h_j mod 1) - (c+4)/24,
// i.e. a form of the weight-0 machinery at central charge c + 4 with S' negated. The space is the kernel of the
// exact constraints of that (homogeneous) character space; G = η⁴ H. Valid for every c <= 24 (J-terms where
// e_j - 1/6 <= -1, i.e. h mod 1 <= (c - 20)/24).
#include <string>
#include <vector>

#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

namespace voa::vvmf {

struct WeightTwoSpace {
    QVec exps;                              // e_j = (h_j mod 1) - c/24
    int dim = 0;
    std::vector<std::vector<QVec>> basis;   // basis[k][row][level], levels 0..depth, reduced row echelon form
                                            // in the flattened (row, level) order
    std::vector<std::pair<int, int>> pivots;  // (row, level) of each basis vector's pivot
    FundamentalMatrix fm;                   // of the weight-0 problem (c + 4, -S')
    std::string error;
    bool ok() const { return error.empty(); }
};

WeightTwoSpace weight_two_space(const ReducedData& R, int depth, const SolveOptions& opts = {});

// Is the vector (rows of coefficients at q^{exps_j + level}) in the span (exact, on the stored levels)?
bool in_weight_two(const WeightTwoSpace& W, const std::vector<QVec>& v);

}  // namespace voa::vvmf
