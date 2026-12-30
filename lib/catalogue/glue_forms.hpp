#pragma once
// The gluing test of catalogue::glue (glue.hpp) as exact conditions on the coordinates a of a character space, for
// testing very many candidates at once (schema 7: `voa-admin blocks glue`, doc/candidate-blocks.md "Gluing").
//
// The target's state counts are affine in a, so for a partner p and an automorphism σ of the target every
// coefficient of the glued series
//     g_n = Σ_a Σ_{i + j + k_a = n} x_{row(a), i} y_{π(a), j}
// is affine in a. glue() asks, for SOME tested σ: g_0 = 1, g_n = H_n for first <= n <= n_max, and at total 24
// g_1 = dim V_1 of an algebra on Schellekens' list. The equations of one σ are a linear system over Q; its reduced
// row echelon form, scaled to primitive integer rows, has at most dim a rows, so a point is tested by a few integer
// dot products. The semantics are glue()'s: a σ with non-integral shifts or too few coefficients is not tested; a
// partner with no tested σ is untested and excludes nothing; a tested σ whose system has no rational solution never
// glues. The forms are built for target rows of L + 1 levels (glue() then sees rows of that length).
#include <cstdint>
#include <string>
#include <vector>

#include "catalogue/glue.hpp"
#include "catalogue/partners.hpp"
#include "core/flint.hpp"

namespace voa::vvmf {
struct CharacterSpace;
}

namespace voa::catalogue {

// v[0] + Σ_i v[1 + i] a_i, divided by a denominator kept elsewhere
using ZForm = std::vector<core::Fmpz>;

// The state counts of a character space through level L as integer forms over one common denominator:
// count(row j, level t) = rows[j][t](a) / den   (level t: the coefficient of q^{Λ_j + s_j + t}).
struct StateForms {
    std::vector<std::vector<ZForm>> rows;
    core::Fmpz den;
    int na = 0;
};
StateForms state_forms(const vvmf::CharacterSpace& cs, int L);

// (n0 + Σ n_i a_i) / den; `small`: every number fits in 63 bits (the fast path, __int128 sums).
struct IntForm {
    ZForm v;  // v[0] = n0
    core::Fmpz den;
    bool small = false;
    std::vector<std::int64_t> sv;
    std::int64_t sden = 1;
};

struct GlueAlternative {
    std::vector<IntForm> zero;  // each vanishes (den 1)
    bool has_g1 = false;        // total 24: g_1 (an integer) is the dimension of an algebra on Schellekens' list
    IntForm g1;
};

struct GlueForms {
    std::string name;  // the partner (factors joined by " x ")
    int total = 0;
    int na = 0;                          // coordinates of the target
    bool tested = false;                 // some σ was tested; otherwise the partner excludes nothing
    std::vector<GlueAlternative> alts;   // the tested σ with a rational solution (duplicates removed)
    std::vector<long> dims;              // total 24: dim V_1 of Schellekens' list, sorted
    bool always = false;                 // an alternative without conditions: every point glues
};

GlueForms glue_forms(const StateForms& states, const GlueTarget& shape, const Partner& p, int min_checked = 2);

// glue() would not return not_modular for the point a (na coordinates).
bool glues(const GlueForms& f, const std::int64_t* a);

}  // namespace voa::catalogue
