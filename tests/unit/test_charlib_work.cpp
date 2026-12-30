#include "charlib/blocks.hpp"
#include "charlib/work.hpp"
#include "doctest/doctest.h"

using namespace voa::charlib;

TEST_CASE("charlib work: every named ambient is holomorphic (j^{1/3}, j^{2/3}, J + N)") {
    for (const char* a : {"E8", "E8^2", "E8^3", "D16+", "D10E7^2", "A15D9", "D8^3", "A11D7E6", "E6^4", "D12^2", "D6^4", "No.52", "No.53", "No.62",
                          "No.62xE8"})
        CHECK_NOTHROW(ambient(a, 8));
}

TEST_CASE("charlib work: rules of every kind verify as q-series identities") {
    CHECK_NOTHROW(rule("E8>E7A1", 12));     // extension
    CHECK_NOTHROW(rule("E8>G2F4", 12));     // solved conformal embedding
    CHECK_NOTHROW(rule("SO(16)>SO(8)", 12));  // free fermions
    CHECK_NOTHROW(rule("SO4=A1A1", 12));    // written
    const Rule& d = rule("A1,1xA1,3", 12);  // diagonal su(2), peeled: registers W(A1;1,3)
    CHECK(d.children[1] == "W(A1;1,3)");
    CHECK(block("W(A1;1,3)").c == Fmpq(1) + Fmpq(9, 5) - Fmpq(2));
}

TEST_CASE("charlib work: Com of E7 x A1 in E8 is the A1,1 side (a coset with no steps beyond the extension)") {
    const json recipe = {{"kind", "coset"}, {"ambient", "E8"}, {"steps", json::array({json::array({"E8>E7A1", {"E8a"}, {"E7", "A1"}})})},
                         {"sub", {"E7"}}, {"ext", nullptr}};
    const auto res = coset_modules(recipe, 10);
    CHECK(res.c == Fmpq(1));  // 8 - 7
    REQUIRE(res.modules.size() == 2);
    // the modules are the SU(2)_1 characters
    const Block& a1 = block("A1,1");
    CHECK(res.modules[0].series == a1.series(json::array({0}), 10));
    CHECK(res.modules[1].series == a1.series(json::array({1}), 10));
}
