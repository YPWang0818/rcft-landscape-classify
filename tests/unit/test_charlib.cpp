#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"
#include "core/sha256.hpp"
#include "charlib/lie.hpp"
#include "doctest/doctest.h"

using namespace voa::charlib;

namespace {
std::vector<long> as_long(const Series& s) {
    std::vector<long> o;
    for (const auto& x : s) o.push_back(fmpz_get_si(x.get()));
    return o;
}
}  // namespace

TEST_CASE("charlib: root data") {
    const std::string e8name = "E8";
    const auto& e8 = root_data(e8name);
    CHECK(e8.dim == 248);
    CHECK(e8.h_dual == 30);
    CHECK(root_data("A1").h_dual == 2);
    CHECK(root_data("B3").dim == 21);
    CHECK(root_data("C3").h_dual == 4);
    CHECK(root_data("G2").h_dual == 4);
    CHECK(root_data("F4").dim == 52);
    CHECK(root_data("E7").h_dual == 18);
    CHECK(weyl_dimension(root_data("E7"), {0, 0, 0, 0, 0, 0, 1}) == voa::core::Fmpz(56));
    CHECK(weyl_dimension(root_data("A2"), {1, 1}) == voa::core::Fmpz(8));
    CHECK(level_weights(root_data("A2"), 2).size() == 6);
    CHECK(central_charge(root_data("A1"), 1) == Fmpq(1));
}

TEST_CASE("charlib: affine kind against known series") {
    const auto e8 = build({{"kind", "affine"}, {"g", "E8"}, {"k", 1}}, 5);
    REQUIRE(e8.modules.size() == 1);
    CHECK(e8.c == Fmpq(8));
    CHECK(as_long(e8.modules[0].coeffs) == std::vector<long>{1, 248, 4124, 34752, 213126});
    const auto su2 = build({{"kind", "affine"}, {"g", "A1"}, {"k", 1}}, 8);
    REQUIRE(su2.modules.size() == 2);
    CHECK(su2.modules[1].h == Fmpq(1, 4));
    CHECK(as_long(su2.modules[0].coeffs) == std::vector<long>{1, 3, 4, 7, 13, 19, 29, 43});
    CHECK(as_long(su2.modules[1].coeffs) == std::vector<long>{2, 2, 6, 8, 14, 20, 34, 46});
    // SU(2)_2: three modules, h = 0, 3/16, 1/2; the adjoint at level 1 of the vacuum
    const auto k2 = build({{"kind", "affine"}, {"g", "A1"}, {"k", 2}}, 3);
    REQUIRE(k2.modules.size() == 3);
    CHECK(k2.c == Fmpq(3, 2));
    CHECK(as_long(k2.modules[0].coeffs)[1] == 3);
    // spec ids are those of the reference canonical dump
    CHECK(spec_id({{"kind", "affine"}, {"g", "E8"}, {"k", 1}}) ==
          voa::core::sha256_hex(R"({"charlib":1,"g":"E8","k":1,"kind":"affine"})"));
    CHECK_THROWS(spec_id({{"kind", "series"}, {"c", 0.5}}));
}

TEST_CASE("charlib: products") {
    const auto t = build({{"kind", "product"}, {"factors", {{{"kind", "affine"}, {"g", "E8"}, {"k", 1}}, {{"kind", "affine"}, {"g", "E8"}, {"k", 1}}}}}, 3);
    REQUIRE(t.modules.size() == 1);
    CHECK(t.c == Fmpq(16));
    CHECK(as_long(t.modules[0].coeffs) == std::vector<long>{1, 496, 69752});
}

#include <cstdlib>
#include <fstream>

namespace {
void check_against_reference(const std::string& name) {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/charlib/" + name + ".json");
    REQUIRE(in.good());
    const json g = json::parse(in);
    const int depth = g.at("depth").get<int>();
    for (const auto& rec : g.at("tables")) {
        CharTable t;
        if (rec.contains("block")) {  // a bare block
            const std::string key = rec.at("block").get<std::string>();
            CAPTURE(key);
            const Block& b = block(key);
            CHECK(b.vacuum() == rec.at("vacuum"));
            t.c = b.c;
            for (const auto& l : b.labels()) t.modules.push_back(Module{b.h(l), b.series(l, depth), l, -1});
        } else {
            CAPTURE(rec.at("spec").dump());
            t = build(rec.at("spec"), depth);
            CHECK(t.spec_id == rec.at("spec_id").get<std::string>());
        }
        CHECK(t.c == Fmpq(rec.at("c").get<std::string>()));
        REQUIRE(t.modules.size() == rec.at("modules").size());
        // the reference order with the vacuum moved to position 0 (charlib::vacuum_first)
        json mods = json::array();
        for (const auto& lm : rec.at("modules"))
            if (lm.at("h") == "0") mods.push_back(lm);
        for (const auto& lm : rec.at("modules"))
            if (lm.at("h") != "0") mods.push_back(lm);
        CHECK(t.modules[0].h.is_zero());
        for (size_t i = 0; i < t.modules.size(); ++i) {
            const json& m = mods[i];
            CHECK(t.modules[i].h == Fmpq(m.at("h").get<std::string>()));
            CHECK(t.modules[i].label == m.at("label"));
            bool same = true;
            for (int k = 0; k < depth; ++k) {
                const auto& x = m.at("coeffs")[static_cast<size_t>(k)];
                const voa::core::Fmpz want = x.is_string() ? voa::core::Fmpz(x.get<std::string>()) : voa::core::Fmpz(x.get<long>());
                same = same && t.modules[i].coeffs[static_cast<size_t>(k)] == want;
            }
            CHECK(same);
        }
    }
}
}  // namespace

TEST_CASE("charlib: affine = reference charlib to depth 30") { check_against_reference("affine"); }
TEST_CASE("charlib: blocks and simple-current extensions = reference to depth 30") { check_against_reference("blocks"); }
TEST_CASE("charlib: the tracked c8 sce/product specs = reference to depth 30") { check_against_reference("c8-tracked"); }
TEST_CASE("charlib: explicit (sums of block products) = reference to depth 30") { check_against_reference("explicit"); }

TEST_CASE("charlib: series kind and the E6 Type I extension of SU(2)_10") {
    const auto t = build({{"kind", "series"}, {"c", "1/2"}, {"modules", {{{"h", "0"}, {"coeffs", {1, 0, 1}}}, {{"h", "1/2"}, {"coeffs", {1, 1, 1}}}}}}, 3);
    CHECK(t.modules.size() == 2);
    CHECK_THROWS(build({{"kind", "series"}, {"c", "1/2"}, {"modules", {{{"h", "0"}, {"coeffs", {1}}}}}}, 3));
    // Sp(4)_1 = the E6 extension of SU(2)_10: vacuum 1 + 10 q + ..., c = 5/2
    const auto e6 = build({{"kind", "explicit"}, {"blocks", {"A1,10"}},
                           {"modules", json::parse("[[[[[0]],1],[[[6]],1]],[[[[3]],1],[[[7]],1]],[[[[4]],1],[[[10]],1]]]")}}, 3);
    CHECK(e6.c == Fmpq(5, 2));
    CHECK(as_long(e6.modules[0].coeffs)[1] == 10);
}

#include <set>

#include "charlib/holomorphic.hpp"

TEST_CASE("charlib: the N_P = 1 classification (Schellekens' list)") {
    const auto& L = schellekens_list();
    REQUIRE(L.size() == 71);
    std::set<long> dims;
    for (size_t i = 0; i < L.size(); ++i) {
        CAPTURE(L[i]);
        const AlgebraData d = algebra_data(L[i]);
        dims.insert(d.dim);
        if (i >= 2) {  // non-abelian: Sugawara c = 24 and h^vee/k = (dim - 24)/24 on every factor
            CHECK(d.c == Fmpq(24));
            for (const auto& r : d.ratios) CHECK(r == Fmpq(d.dim - 24, 24));
        }
        const auto t = build({{"kind", "holomorphic"}, {"c", 24}, {"V1", L[i]}}, 4);
        CHECK(t.modules[0].coeffs[1] == voa::core::Fmpz(d.dim));
        CHECK(t.modules[0].coeffs[2] == voa::core::Fmpz(196884));
    }
    CHECK(dims.size() == 30);
    CHECK(*dims.rbegin() == 1128);
    CHECK(algebra_data("").dim == 0);
    const auto e8 = build({{"kind", "holomorphic"}, {"c", 8}, {"V1", "E8,1"}}, 5);
    CHECK(as_long(e8.modules[0].coeffs) == std::vector<long>{1, 248, 4124, 34752, 213126});
    const auto d16 = build({{"kind", "holomorphic"}, {"c", 16}, {"V1", "D16,1"}}, 3);
    CHECK(as_long(d16.modules[0].coeffs) == std::vector<long>{1, 496, 69752});
    CHECK_THROWS(build({{"kind", "holomorphic"}, {"c", 24}, {"V1", "A1,1^25"}}, 3));
    CHECK_THROWS(build({{"kind", "holomorphic"}, {"c", 16}, {"V1", "A1,1"}}, 3));
}
TEST_CASE("charlib: catalogue (every tracked spec + every buildable model) = reference to depth 30") {
    check_against_reference("catalogue");
    CHECK(catalogue_model_names().size() == 189);
    CHECK_THROWS(build({{"kind", "catalogue"}, {"models", {"Boson(R^2=2/1)"}}}, 3));  // the reference cannot build it either
}

#include "charlib/families.hpp"

TEST_CASE("charlib: series families (ADE rule, extensions)") {
    const auto fam = series_families(FamilyOptions{});
    std::map<std::string, json> by_name;
    for (const auto& e : fam) by_name[e.name] = e.spec;
    // Type I only: D extensions of minimal models for m = 1, 2 mod 4, none for m = 3, 0 mod 4 (D_odd, Type II)
    for (long m = 3; m <= 11; ++m) {
        const std::string n = "M(" + std::to_string(m + 1) + "," + std::to_string(m) + ")_D";
        CHECK_MESSAGE(by_name.count(n) == ((m % 4 == 1 || m % 4 == 2) && m >= 5 ? 1u : 0u), n);
    }
    // SU(2)_k is extended exactly for k = 0 mod 4 (h of the current = k/4)
    for (long k = 1; k <= 40; ++k)
        CHECK(by_name.count("Ex(A1," + std::to_string(k) + "; Z2)") == (k % 4 == 0 ? 1u : 0u));
    // the E-type extensions of minimal models (no E7: Type II)
    const auto ranks = [&](const std::string& n) { return build(by_name.at(n), 10).modules.size(); };
    CHECK(ranks("M(12,11)_E6") == 15);
    CHECK(ranks("M(13,12)_E6") == 18);
    CHECK(ranks("M(30,29)_E8") == 28);
    CHECK(ranks("M(31,30)_E8") == 30);
    // the E6 vacuum module contains the weight-8 primary phi_{1,7} of M(12,11): one state more at level 8
    const auto e6 = build(by_name.at("M(12,11)_E6"), 10);
    const auto m = build(by_name.at("M(12,11)"), 10);
    voa::core::Fmpz want;
    fmpz_add_ui(want.get(), m.modules[0].coeffs[8].get(), 1);
    CHECK(e6.modules[0].coeffs[8] == want);
    // holomorphic: 3 + 71, first in the list
    CHECK(fam.front().family == "holomorphic");
    long holo = 0, holo_family = 0;
    for (const auto& e : fam) {
        holo += e.spec.value("kind", "") == "holomorphic";
        holo_family += e.family == "holomorphic";
    }
    CHECK(holo == 74);
    CHECK(holo_family == 75);  // and L_1(E8), named V_E8 (doc/voa-names.md), the same VOA as the holomorphic V_E8
    // D4 triality: one extension of D4,2 by a single order-2 current up to diagram automorphisms
    long d42 = 0;
    for (const auto& e : fam) d42 += e.name == "Ex(D4,2; Z2)";
    CHECK(d42 == 1);
}
TEST_CASE("charlib: every reference-buildable series-family spec = reference (depth 12 here, 30 checked once)") {
    check_against_reference("families");
}

#include "charlib/identify.hpp"

TEST_CASE("charlib: numeric identification of the modular data of constructions") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/atlas/normalised-sample.json");
    REQUIRE(in.good());
    const json recs = json::parse(in).at("records");
    std::map<std::string, std::vector<const json*>> idx;
    for (const auto& r : recs) idx[md_lookup_key(r)].push_back(&r);
    const std::vector<std::pair<json, std::string>> cases = {
        {{{"kind", "affine"}, {"g", "A1"}, {"k", 1}}, "B02-00007"},
        {{{"kind", "affine"}, {"g", "A2"}, {"k", 1}}, "B03-00000"},  // a conjugate pair
        {{{"kind", "holomorphic"}, {"c", 8}, {"V1", "E8,1"}}, "B01-00000"},
        {{{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"Ising"}}, {"generators", json::array()}}}}, "B03-00019"},
        {{{"kind", "affine"}, {"g", "A1"}, {"k", 6}}, "B07-00067"},  // a non-trivial row map
        {{{"kind", "affine"}, {"g", "E8"}, {"k", 2}}, "B03-00020"},
        {{{"kind", "affine"}, {"g", "B4"}, {"k", 2}}, "B08-00102"},  // linearly dependent characters (c = 8)
        {json::parse(R"({"kind":"c8","recipe":{"kind":"sce","blocks":["A1,1","A1,3","B2,2"],"generators":[[[1],[3],[2,0]]]}})"),
         "B12-00715"}};  // ill-conditioned characters
    for (const auto& [spec, want] : cases) {
        CAPTURE(spec.dump());
        const CharTable t = build(spec, 40);
        const auto it = idx.find(md_lookup_key(t));
        REQUIRE(it != idx.end());
        const IdentifyResult r = identify_modular_data(t, it->second);
        CHECK(r.error.empty());
        REQUIRE(r.matches.size() == 1);
        CHECK(r.matches[0].atlas_id == want);
        CHECK(r.matches[0].row_map[0] == 0);  // vacuum to vacuum
        CHECK(r.matches[0].match_residual < 1e-40);
    }
    // the earlier |Stab|-copies rule is wrong for a fully fixed non-cyclic stabiliser: D4,2 by Z2 x Z2 is E7,1,
    // whose table (one module 2 chi) differs from four copies of chi; the wrong table matches nothing
    const CharTable bad = build(json::parse(R"({"kind":"c8","recipe":{"kind":"sce","blocks":["D4,2"],"generators":[[[0,0,0,2]],[[0,0,2,0]]]}})"), 40);
    CHECK(idx.find(md_lookup_key(bad)) == idx.end());
}
