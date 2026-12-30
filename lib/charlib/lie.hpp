#pragma once
// Root and weight data of the simple Lie algebras (exact; after wzw_characters.root_data of an earlier Python implementation,
// Bourbaki numbering, long roots of norm 2, coordinates in the simple-root basis).
#include <string>
#include <vector>

#include "core/flint.hpp"

namespace voa::charlib {

struct RootData {
    std::string name;                         // "A3", "E8", ...
    int rank = 0;
    std::vector<std::vector<core::Fmpq>> gram;    // (α_i, α_j)
    std::vector<std::vector<long>> pos_roots;     // coefficient vectors
    std::vector<std::vector<core::Fmpq>> fund;    // ω_i in the root basis
    std::vector<core::Fmpq> rho;
    std::vector<long> comarks;                // a_i^∨ = (ω_i, θ)
    long dim = 0;
    long h_dual = 0;

    core::Fmpq inner(const std::vector<core::Fmpq>& x, const std::vector<core::Fmpq>& y) const;
    std::vector<core::Fmpq> weight(const std::vector<long>& dynkin) const;
};

// "A<n>", "B<n>", "C<n>", "D<n>", "G2", "F4", "E6", "E7", "E8".
const RootData& root_data(const std::string& g);
std::vector<std::vector<long>> level_weights(const RootData& rd, long k);  // original order
core::Fmpq central_charge(const RootData& rd, long k);
core::Fmpq conformal_weight(const RootData& rd, const std::vector<long>& dynkin, long k);
core::Fmpz weyl_dimension(const RootData& rd, const std::vector<long>& dynkin);

}  // namespace voa::charlib
