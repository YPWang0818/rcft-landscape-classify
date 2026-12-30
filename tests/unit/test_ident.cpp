#include <algorithm>

#include "doctest/doctest.h"
#include "ident/search.hpp"

using namespace voa::ident;
using voa::core::Fmpq;
using voa::core::Fmpz;

TEST_CASE("ident: the block search finds the Ising model and SU(2)_1") {
    SearchOptions o;
    o.blocks = {"M(4,3)", "A1,1", "U1(2)", "M(5,4)"};
    const auto ising = sce_search(Fmpq(1, 2), 3, {Fmpq(0), Fmpq(1, 16), Fmpq(1, 2)}, o);
    REQUIRE_FALSE(ising.empty());
    CHECK(ising[0].blocks == std::vector<std::string>{"M(4,3)"});
    // SU(2)_1 = U(1)_2 at c = 1: both blocks, no extension
    const auto su2 = sce_search(Fmpq(1), 2, {Fmpq(0), Fmpq(1, 4)}, o);
    CHECK(su2.size() >= 2);
    // E8 x Ising at c = 17/2: the (E8)_1 factor is free
    const auto e8 = sce_search(Fmpq(17, 2), 3, {Fmpq(0), Fmpq(1, 16), Fmpq(1, 2)}, o);
    REQUIRE_FALSE(e8.empty());
    CHECK(std::find(e8[0].blocks.begin(), e8[0].blocks.end(), "E8,1") != e8[0].blocks.end());
}

TEST_CASE("ident: matching compares on the grid h mod 1") {
    Construction k;
    k.h = {Fmpq(0), Fmpq(17, 16)};                       // a module of weight 1/16 + 1
    k.rows = {{Fmpz(1), Fmpz(3), Fmpz(5)}, {Fmpz(7), Fmpz(9), Fmpz(11)}};
    Target t;
    t.h = {Fmpq(0), Fmpq(1, 16)};
    t.w2 = {1, 1};
    t.rows = {{Fmpz(1), Fmpz(3), Fmpz(5)}, {Fmpz(0), Fmpz(7), Fmpz(9)}};  // the same row, one leading zero
    CHECK(matches(k, t));
    t.rows[1][2] = Fmpz(10);
    CHECK_FALSE(matches(k, t));
    t.w2 = {1, 2};  // a pair needs two modules
    t.rows[1][2] = Fmpz(9);
    CHECK_FALSE(matches(k, t));
}
