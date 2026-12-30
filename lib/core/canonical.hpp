#pragma once
// Canonical primary order, automorphisms and content keys of modular data.
//
// The canonical order is the project order
//     [vacuum | self-dual primaries | one representative per conjugate pair | the conjugates, aligned]
// with ascending twist h (then dimension) inside each block, and remaining ties broken by the
// lexicographically least encoding (h, then Ŝ row by row) over all orders an
// individualization-refinement search produces. The search is invariant under relabelling, so the
// encoding, and hence the content key sha256(canonical JSON), depends only on the modular data.
//
// The leaves that attain the least encoding correspond one-to-one to Aut(MTC): the permutations of
// the primaries preserving Ŝ and T. They are returned (as permutations of the input labels), so
// isomorphisms with partners/constructions are "canonical map ∘ Aut" (no (N_P − 1)! search).
#include <cstdint>
#include <string>
#include <vector>

#include "core/modular_data.hpp"
#include "nlohmann/json.hpp"

namespace voa::core {

struct CanonicalForm {
    std::vector<int> order;     // order[i] = input label of the primary at canonical position i
    std::vector<int> position;  // inverse: position[input label] = canonical position
    std::vector<int> dual;      // dual[input label] = input label of its conjugate
    int n_selfdual = 0;         // positions 1 .. n_selfdual
    int n_pairs = 0;            // representatives at n_selfdual+1 .. n_selfdual+n_pairs, conjugates after
    // Aut(MTC) as permutations of the input labels (a ↦ σ[a]); the identity is included.
    std::vector<std::vector<int>> automorphisms;
    uint64_t aut_order = 0;
    bool aut_complete = true;   // false when the leaf cap stopped the search (then `order` may not be canonical)
    uint64_t leaves = 0;        // search statistics
    nlohmann::json canonical;   // {"rank", "N", "c_mod8", "h": [...], "S": [[...]]} in canonical order
    std::string key;            // sha256 of canonical.dump()
};

CanonicalForm canonical_form(const ModularData& md, uint64_t max_leaves = 2'000'000);

// The modular data in another order: out.S[i][j] = md.S[order[i]][order[j]], out.h[i] = md.h[order[i]].
ModularData relabel(const ModularData& md, const std::vector<int>& order);

}  // namespace voa::core
