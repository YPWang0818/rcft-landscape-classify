// Orbits of Aut on character vectors (lib/vvmf/orbits.hpp; Part I, Sec. 2.6).
#include "doctest/doctest.h"
#include "vvmf/orbits.hpp"

using namespace voa::vvmf;

TEST_CASE("orbits: S3 on three rows of equal h; the representative is the smallest image") {
    // positions: 0 vacuum, 1..3 self-dual rows with one coordinate each (t = 0), 4 a row without coordinates
    const std::vector<std::vector<int>> aut = {{0, 1, 2, 3, 4}, {0, 2, 1, 3, 4}, {0, 2, 3, 1, 4}, {0, 3, 2, 1, 4}, {0, 1, 3, 2, 4}, {0, 3, 1, 2, 4}};
    const std::vector<std::pair<int, int>> coords = {{1, 0}, {2, 0}, {3, 0}};
    const auto om = orbit_maps(aut, 4, 0, coords);
    CHECK(om.maps.size() == 6);
    const std::vector<long> a = {3, 0, 0}, b = {0, 3, 0}, c = {0, 0, 3};
    const auto o = orbit_of(om, a);
    CHECK(o.representative == c);
    CHECK(o.size == 3);
    CHECK(orbit_of(om, b).representative == c);
    CHECK(is_orbit_representative(om, c));
    CHECK_FALSE(is_orbit_representative(om, a));
    CHECK(orbit_of(om, std::vector<long>{1, 1, 1}).size == 1);
    CHECK(orbit_of(om, std::vector<long>{0, 1, 2}).size == 6);
    // every vector of an orbit has the same representative, and exactly one is a representative
    int reps = 0;
    for (long x = 0; x < 3; ++x)
        for (long y = 0; y < 3; ++y)
            for (long z = 0; z < 3; ++z) {
                const std::vector<long> v = {x, y, z};
                const auto ov = orbit_of(om, v);
                CHECK(orbit_of(om, ov.representative).representative == ov.representative);
                reps += is_orbit_representative(om, v);
                CHECK(is_orbit_representative(om, v) == (ov.representative == v));
            }
    CHECK(reps == 10);  // multisets of size 3 from {0, 1, 2}
}

TEST_CASE("orbits: a conjugate pair shares its row; coordinates at several t move together") {
    // positions: 0 vacuum, 1 2 self-dual, 3 a pair representative, 4 its conjugate. sigma swaps 1 <-> 2 and 3 <-> 4.
    const std::vector<std::vector<int>> aut = {{0, 1, 2, 3, 4}, {0, 2, 1, 4, 3}};
    const std::vector<std::pair<int, int>> coords = {{1, 0}, {1, 1}, {2, 0}, {2, 1}, {3, 0}};
    const auto om = orbit_maps(aut, 2, 1, coords);
    REQUIRE(om.maps.size() == 2);
    const std::vector<long> a = {5, 6, 1, 2, 9};
    CHECK(orbit_image(om.maps[1], a) == std::vector<long>{1, 2, 5, 6, 9});  // the pair row is fixed
    CHECK(orbit_of(om, a).representative == std::vector<long>{1, 2, 5, 6, 9});
}

TEST_CASE("orbits: no automorphisms, or one that does not preserve the coordinates: no reduction") {
    const std::vector<std::pair<int, int>> coords = {{1, 0}, {2, 0}, {2, 1}};
    CHECK(orbit_maps({}, 2, 0, coords).trivial());
    CHECK(orbit_maps({{0, 2, 1}}, 2, 0, coords).trivial());  // row 1 has one coordinate, row 2 two
    CHECK(is_orbit_representative(orbit_maps({}, 2, 0, coords), std::vector<long>{3, 2, 1}));
}

TEST_CASE("orbits: the prefix test never rejects a prefix of a representative and is exact on full vectors") {
    // S3 on coordinates 1..3 of five (coordinate 0 and 4 fixed), and a second datum whose rows carry two coordinates
    const std::vector<std::vector<int>> s3 = {{0, 1, 2, 3, 4, 5}, {0, 1, 3, 2, 4, 5}, {0, 1, 3, 4, 2, 5}, {0, 1, 4, 3, 2, 5}, {0, 1, 2, 4, 3, 5},
                                               {0, 1, 4, 2, 3, 5}};
    const auto om1 = orbit_maps(s3, 5, 0, {{1, 0}, {2, 0}, {3, 0}, {4, 0}, {5, 0}});
    REQUIRE(om1.maps.size() == 6);
    const auto om2 = orbit_maps({{0, 1, 2, 3, 4}, {0, 2, 1, 4, 3}}, 2, 1, {{1, 0}, {1, 1}, {2, 0}, {2, 1}, {3, 0}});
    REQUIRE(om2.maps.size() == 2);
    for (const auto* om : {&om1, &om2}) {
        const PrefixTest test(*om);
        CHECK_FALSE(test.trivial());
        long reps = 0, rejected_prefixes = 0;
        std::set<std::vector<long>> seen_rejected;
        std::vector<long> a(5, 0);
        for (bool more = true; more;) {
            const bool rep = is_orbit_representative(*om, a);
            reps += rep;
            CHECK(test.has_no_representative(a) == !rep);  // exact at full length
            for (size_t k = 0; k < 5; ++k) {
                const std::vector<long> prefix(a.begin(), a.begin() + static_cast<long>(k));
                const bool rejected = test.has_no_representative(prefix);
                if (rep) CHECK_FALSE(rejected);  // sound: a representative is never cut off
                if (rejected && seen_rejected.insert(prefix).second) ++rejected_prefixes;
            }
            size_t i = 5;
            while (i-- > 0) {
                if (++a[i] <= 2) break;
                a[i] = 0;
                if (i == 0) more = false;
            }
        }
        CHECK(reps > 0);
        CHECK(rejected_prefixes > 0);  // and it does cut: e.g. the second S3 coordinate below the first
    }
    const PrefixTest t1(om1);
    CHECK(t1.has_no_representative(std::vector<long>{7, 2, 1}));        // a_2 < a_1 among the S3 coordinates
    CHECK_FALSE(t1.has_no_representative(std::vector<long>{7, 1, 2}));
    CHECK_FALSE(t1.has_no_representative(std::vector<long>{7, 2}));     // nothing to compare with yet
    CHECK(PrefixTest(orbit_maps({}, 2, 0, {{1, 0}, {2, 0}})).trivial());
}
