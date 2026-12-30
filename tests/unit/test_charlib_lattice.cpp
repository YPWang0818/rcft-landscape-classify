#include <algorithm>

#include "charlib/blocks.hpp"
#include "charlib/lattice.hpp"
#include "doctest/doctest.h"

using namespace voa::charlib;

TEST_CASE("charlib lattice: V_E8^+ = SO(16)_1 (Abe-Dong module list, characters)") {
    const lattice::IMat e8 = {{2, -1, 0, 0, 0, 0, 0, 0},  {-1, 2, -1, 0, 0, 0, 0, 0}, {0, -1, 2, -1, 0, 0, 0, -1}, {0, 0, -1, 2, -1, 0, 0, 0},
                              {0, 0, 0, -1, 2, -1, 0, 0}, {0, 0, 0, 0, -1, 2, -1, 0}, {0, 0, 0, 0, 0, -1, 2, 0},  {0, 0, -1, 0, 0, 0, 0, 2}};
    const int n = 8;
    const auto mods = lattice::vl_plus_modules(e8, n);
    REQUIRE(mods.size() == 4);  // det/2 + 7|R|/2 = 1/2 + 7/2
    const Block& so16 = block("SO(16)_1");
    std::vector<std::pair<std::string, Series>> want, got;
    for (const auto& l : so16.labels()) want.push_back({so16.h(l).str(), so16.series(l, n)});
    for (const auto& m : mods) got.push_back({m.h.str(), m.s});
    auto key = [](const auto& a, const auto& b) { return a.first != b.first ? a.first < b.first : a.second[1] < b.second[1]; };
    std::sort(want.begin(), want.end(), key);
    std::sort(got.begin(), got.end(), key);
    CHECK(want == got);
}

TEST_CASE("charlib lattice: the A2 lattice VOA is SU(3)_1") {
    const auto mods = lattice::lattice_voa_modules({{2, -1}, {-1, 2}}, 6);
    REQUIRE(mods.size() == 3);
    CHECK(mods[0].s == block("A2,1").series(json::array({0, 0}), 6));
    CHECK(mods[1].h == Fmpq(1, 3));
}
