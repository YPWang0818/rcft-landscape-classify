#pragma once
// The gluing test (after table_gluing.glue_tables of an earlier Python implementation, criterion "holomorphic"):
// for a target table (rows per reduced row, exact) and a partner (characters per module), the glued function
//     g = Σ_a q^{k_a} χ_a χ~_{π(a)}    over the target's primaries a  (k_a = h_a + h~_{π(a)} ∈ Z)
// must be the holomorphic character of c + c~ (j^{1/3}, j^{2/3}; at 24: J + N with N on Schellekens' list),
// coefficient by coefficient through the stored depth, for SOME row map π (the partner's base map composed with
// an automorphism of the target).
#include <vector>

#include "catalogue/partners.hpp"
#include "core/flint.hpp"

namespace voa::catalogue {

enum class GlueStatus { glue, not_modular, untested };

struct GlueTarget {
    std::vector<core::Fmpq> h;                   // true lowest weight of each reduced row
    std::vector<std::vector<core::Fmpz>> rows;   // state counts per reduced row (q^{h_j - c/24 + t})
    int n_selfdual = 0, n_pairs = 0;             // reduced rows: [vacuum | self-dual | pairs]
    std::vector<std::vector<int>> automorphisms; // Aut(target) as permutations of canonical labels (identity incl.)
};

// The reduced row of canonical label a.
int reduced_row(const GlueTarget& t, int a);

GlueStatus glue(const GlueTarget& t, const Partner& p, int min_checked = 2);

}  // namespace voa::catalogue
