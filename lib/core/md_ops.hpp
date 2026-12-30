#pragma once
// Operations on modular data that keep content keys comparable:
// the conjugate (gluing partners realise the conjugate datum), the Deligne product (products of theories), and
// the content key itself, always computed after the exact descent to Q(ζ_{ord T}) as `voa-admin mtc normalise`
// does, so a key computed here equals the key of the same datum in db/mtc.json.
#include <string>

#include "core/canonical.hpp"
#include "core/modular_data.hpp"

namespace voa::core {

ModularData conjugate(const ModularData& md);                             // S̄, -h, -c (mod 8)
ModularData deligne_product(const ModularData& a, const ModularData& b);  // Ŝ_a ⊗ Ŝ_b, h_a + h_b, c_a + c_b
ModularData descend_to_ord_t(const ModularData& md);                      // the field Q(ζ_{ord T}) when Ŝ lies there
// Canonical form after the descent (its .key is the content key).
CanonicalForm canonical_after_descent(const ModularData& md);

}  // namespace voa::core
