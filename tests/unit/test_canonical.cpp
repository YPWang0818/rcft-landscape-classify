#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <random>

#include "core/canonical.hpp"
#include "doctest/doctest.h"

using namespace voa::core;
using nlohmann::json;

namespace {
json sample() {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/atlas/sample.json");
    REQUIRE(in.good());
    return json::parse(in).at("records");
}
}  // namespace

TEST_CASE("canonical form: invariant under relabelling, automorphisms exact, |Aut| = Atlas") {
    std::mt19937 rng(12345);
    for (const json& rec : sample()) {
        CAPTURE(rec.at("id").get<std::string>());
        const ModularData md = modular_data_from_atlas(rec);
        const CanonicalForm cf = canonical_form(md);
        REQUIRE(cf.aut_complete);
        // Block structure: vacuum first, h non-decreasing inside the self-dual and representative blocks,
        // conjugates aligned with their representatives.
        CHECK(cf.order[0] == 0);
        for (int i = 2; i <= cf.n_selfdual; ++i)
            CHECK_FALSE(md.h[cf.order[i]] < md.h[cf.order[i - 1]]);
        for (int k = 0; k < cf.n_pairs; ++k) {
            const int rep = cf.order[1 + cf.n_selfdual + k];
            const int con = cf.order[1 + cf.n_selfdual + cf.n_pairs + k];
            CHECK(cf.dual[rep] == con);
        }
        // Every automorphism preserves S and h exactly.
        for (const auto& s : cf.automorphisms) {
            for (int a = 0; a < md.rank; ++a) {
                CHECK(md.h[s[a]] == md.h[a]);
                for (int b = 0; b < md.rank; ++b) CHECK(md.S[s[a]][s[b]] == md.S[a][b]);
            }
        }
        // |Aut| against the Atlas modular-data symmetry group (absent = trivial).
        const auto& inv = rec.at("invertibleObjectsAndSymmetryGroups");
        const uint64_t atlas_order = inv.contains("modularDataSymmetryGroup")
                                         ? inv.at("modularDataSymmetryGroup").at("order").get<uint64_t>()
                                         : 1;
        CHECK(cf.aut_order == atlas_order);
        // Invariance: random relabellings fixing the vacuum give the same key.
        for (int t = 0; t < 4; ++t) {
            std::vector<int> perm(static_cast<size_t>(md.rank));
            std::iota(perm.begin(), perm.end(), 0);
            std::shuffle(perm.begin() + 1, perm.end(), rng);
            const CanonicalForm cf2 = canonical_form(relabel(md, perm));
            CHECK(cf2.key == cf.key);
            CHECK(cf2.canonical == cf.canonical);
        }
    }
}
