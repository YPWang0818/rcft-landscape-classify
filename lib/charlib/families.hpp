#pragma once
// The series families of catalogue.db: known VOAs as charlib specs.
// Every spec is written in a form the earlier (Python) charlib can build too (c8/sce, explicit), except the
// native-only holomorphic kind, so each entry can be cross-checked against it.
//
// ADE rule: only Type I (block-diagonal) invariants give VOAs. Included: the D_even extensions
// (simple currents of integer weight) and the E6 / E8 extensions; never the D_odd or E7 (Type II)
// invariants, which appear only as Aut(MTC) row maps.
#include <string>
#include <vector>

#include "charlib/charlib.hpp"

namespace voa::charlib {

struct FamilyOptions {
    Fmpq max_c = Fmpq(24);
    long max_rank = 64;  // number of modules (building blocks above the rank-22 scope are kept)
};

struct CatalogueEntry {
    std::string name, name_tex, family;
    json spec;
};

// The candidate entries, holomorphic first; the builder drops those whose built table exceeds max_rank or
// max_c, and the series entries that are the same VOA as an earlier one (CatalogueEntry::dedupe).
//   minimal     unitary minimal models M(m+1, m)
//   minimal-D   their D_even extensions (m = 1, 2 mod 4, m >= 9; m = 5, 6 are Potts / tricritical Potts)
//   minimal-E   the E6 (m = 11, 12) and E8 (m = 29, 30) extensions
//   affine      L_k(g) for every simple g (A_n n>=1, B_n n>=3, C_n n>=2, D_n n>=4, E6-8, F4, G2)
//   affine-ext  their simple-current extensions by every subgroup of integer-weight currents, one per orbit of
//               the diagram automorphisms (the images give isomorphic VOAs)
//   lattice     V_{sqrt(2N) Z} = U1(2N), N >= 2, and the orbifolds V_L^+ = U1+(2N)
//   parafermion PF_k, k >= 4 (PF_2 = Ising, PF_3 = Potts)
//   holomorphic V_E8, V_E8^2, V_D16+, Schellekens' 71
// Redundant presentations are not listed: SO(n)_1 (= B/D level 1, Ising, U1(4), A1,2, A1,1^2, A3,1).
std::vector<CatalogueEntry> series_families(const FamilyOptions& opt);

// The E6 / E8 extensions of the minimal models M(12,11), M(13,12) (E6) and M(30,29), M(31,30) (E8) as explicit specs
// (null for any other model): the spec series_families lists, which lib/charlib/naming recognises.
json minimal_e_extension(long p, long pp);

}  // namespace voa::charlib
