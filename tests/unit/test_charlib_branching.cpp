#include "charlib/blocks.hpp"
#include "charlib/branching.hpp"
#include "doctest/doctest.h"

using namespace voa::charlib;
using namespace voa::charlib::branch;

namespace {
Series sum_weights(const WChar& ch, size_t n) {
    Series s;
    for (size_t t = 0; t < n; ++t) {
        Fmpz a;
        for (const auto& [w, m] : ch[t]) fmpz_add(a.get(), a.get(), m.get());
        s.push_back(a);
    }
    return s;
}
}  // namespace

TEST_CASE("charlib branching: refined characters sum to the block characters (G2,1 and A2,3)") {
    const int n = 10;
    for (const auto& [ser, key, lvl] : {std::tuple<std::string, std::string, long>{"G2", "G2,1", 1}, {"A", "A2,3", 3}}) {
        const Factor f = bare_factor(ser, ser == "A" ? json(2) : json(), lvl);
        const Block& b = block(key);
        for (const auto& lab : b.labels()) {
            IV l;
            for (const auto& x : lab) l.push_back(x.get<long>());
            CHECK(sum_weights(*refined_character(f, l, n - 1), n) == b.series(lab, n));
        }
    }
}

TEST_CASE("charlib branching: the su(2) coset 1 + 1 -> 2 is the Ising model") {
    const int n = 12;
    const auto cs = coset(bare_factor("A", json(1), 1), 1, {0}, 1, {0}, n);
    REQUIRE(cs.size() == 2);
    const Block& ising = block("M(4,3)");
    Series vac, half;
    for (const auto& lab : ising.labels()) {
        if (ising.h(lab).is_zero()) vac = ising.series(lab, n);
        if (ising.h(lab) == Fmpq(1, 2)) half = ising.series(lab, n);
    }
    CHECK(Series(cs.at({0}).begin(), cs.at({0}).begin() + n) == vac);
    // L_2(2) has h = 1/2 and the Ising primary h = 1/2: the coset series starts at grade 1
    CHECK(fmpz_is_zero(cs.at({2})[0].get()));
    CHECK(Series(cs.at({2}).begin() + 1, cs.at({2}).begin() + n) == Series(half.begin(), half.begin() + n - 1));
}
