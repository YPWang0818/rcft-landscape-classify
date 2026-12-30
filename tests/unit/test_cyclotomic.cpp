#include <flint/arb.h>

#include "core/cyclotomic.hpp"
#include "doctest/doctest.h"

using namespace voa::core;

TEST_CASE("cyclotomic: basic identities") {
    auto K3 = CycloField::get(3);
    const Cyclo z = Cyclo::zeta_pow(K3, 1);
    CHECK((Cyclo(K3, 1L) + z + z * z).is_zero());  // 1 + ζ3 + ζ3² = 0
    CHECK(z.pow(3).is_one());
    CHECK(z.conj() == z * z);
    CHECK(K3->degree() == 2);
    auto K12 = CycloField::get(12);
    CHECK(Cyclo::zeta_pow(CycloField::get(4), 1).lift(K12) == Cyclo::zeta_pow(K12, 3));
    CHECK(Cyclo::zeta_pow(K12, 5).galois(5) == Cyclo::zeta_pow(K12, 25));
    CHECK(Cyclo::root_of_unity(K12, Fmpq(5, 6)) == Cyclo::zeta_pow(K12, 10));
    CHECK_THROWS(Cyclo::root_of_unity(K12, Fmpq(1, 5)));
}

TEST_CASE("cyclotomic: Gauss sum sqrt(5) and the golden ratio from Atlas syntax") {
    auto K5 = CycloField::get(5);
    auto zp = [&](long k) { return Cyclo::zeta_pow(K5, k); };
    const Cyclo s5 = zp(1) - zp(2) - zp(3) + zp(4);
    CHECK(s5 * s5 == Cyclo(K5, 5L));
    CHECK(s5.is_real());
    CHECK(s5.real_sign() == 1);
    // Fibonacci's S: -E(2/5) - E(3/5) = 2 cos(π/5) = φ, φ² = φ + 1
    const auto terms = parse_atlas_terms("-E(2/5) - E(3/5)");
    REQUIRE(terms.size() == 2);
    CHECK(atlas_conductor(terms) == 5);
    const Cyclo phi = atlas_to_cyclo(terms, K5);
    CHECK(phi * phi == phi + Cyclo(K5, 1L));
    CHECK(phi.real_sign() == 1);
    CHECK((Cyclo(K5, 1L) - phi).real_sign() == -1);
    acb_t v;
    acb_init(v);
    phi.to_acb(v, 128);
    arb_t gold;
    arb_init(gold);
    arb_sqrt_ui(gold, 5, 128);
    arb_add_ui(gold, gold, 1, 128);
    arb_mul_2exp_si(gold, gold, -1);
    CHECK(arb_overlaps(acb_realref(v), gold));
    CHECK(arb_contains_zero(acb_imagref(v)));
    arb_clear(gold);
    acb_clear(v);
}

TEST_CASE("cyclotomic: Atlas syntax with coefficients and integers") {
    auto K12 = CycloField::get(12);
    const auto t = parse_atlas_terms("2*E(1/12) - E(1/4)");
    CHECK(atlas_conductor(t) == 12);
    CHECK(atlas_to_cyclo(t, K12) == Cyclo(K12, 2L) * Cyclo::zeta_pow(K12, 1) - Cyclo::zeta_pow(K12, 3));
    auto K7 = CycloField::get(7);
    const auto u = parse_atlas_terms("-1 - E(1/7) - E(6/7)");
    CHECK(atlas_to_cyclo(u, K7) == -(Cyclo(K7, 1L) + Cyclo::zeta_pow(K7, 1) + Cyclo::zeta_pow(K7, 6)));
    CHECK(atlas_conductor(parse_atlas_terms("-3")) == 1);
    CHECK_THROWS(parse_atlas_terms("E(1/3"));
    CHECK_THROWS(parse_atlas_terms("1 E(1/3)"));
    CHECK_THROWS(parse_atlas_terms(""));
}

TEST_CASE("cyclotomic: canonical JSON round trip and rationals") {
    auto K8 = CycloField::get(8);
    const Cyclo x = Cyclo::zeta_pow(K8, 1) * Cyclo(K8, Fmpq(3, 7)) - Cyclo(K8, Fmpq(1, 2));
    const auto j = x.to_json();
    CHECK(j.at("N") == 8);
    CHECK(j.at("c").size() == 4);
    CHECK(Cyclo::from_json(j) == x);
    Fmpq q;
    CHECK(Cyclo(K8, Fmpq(-5, 3)).is_rational(&q));
    CHECK(q == Fmpq(-5, 3));
    CHECK_FALSE(x.is_rational());
    CHECK(Fmpq(-1, 3).mod(Fmpq(1)) == Fmpq(2, 3));
}

TEST_CASE("cyclotomic: descent to subfields") {
    auto K15 = CycloField::get(15);
    auto K5 = CycloField::get(5);
    auto K3 = CycloField::get(3);
    const Cyclo z5 = Cyclo::zeta_pow(K5, 2);
    Cyclo back(K5);
    REQUIRE(z5.lift(K15).descend(K5, &back));
    CHECK(back == z5);
    CHECK_FALSE(Cyclo::zeta_pow(K15, 1).descend(K5, nullptr));
    CHECK_FALSE(Cyclo::zeta_pow(K15, 1).descend(K3, nullptr));
    // Q(ζ_10) = Q(ζ_5): ζ_10 = e^{iπ/5} = -ζ_5^3 descends.
    auto K10 = CycloField::get(10);
    Cyclo d(K5);
    REQUIRE(Cyclo::zeta_pow(K10, 1).descend(K5, &d));
    CHECK(d == -Cyclo::zeta_pow(K5, 3));
}
