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

// ---------------------------------------------------------------------------------------------------------------
// The identification returns groups, not a winner (lib/ident/search.hpp; doc/voa-names.md, "Several VOAs on one
// character vector").
#include "charlib/charlib.hpp"
#include "charlib/naming.hpp"

namespace {
using voa::charlib::json;
Construction built(const json& spec) {  // a catalogue-kind construction from a spec (its modular data taken as known)
    Construction k;
    k.spec = voa::charlib::canonical_spec(spec);
    const auto nm = voa::charlib::voa_name(k.spec);
    k.name = nm.name;
    k.canonical = nm.canonical;
    k.kind = "catalogue";
    k.md_check = "exact-key";
    const auto tb = voa::charlib::build(k.spec, 31);
    for (const auto& m : tb.modules) {
        k.h.push_back(m.h);
        k.rows.push_back(m.coeffs);
    }
    return k;
}
Target target_of(const Construction& k) {
    Target t;
    t.h = k.h;
    t.rows = k.rows;
    t.w2.assign(k.h.size(), 1);
    return t;
}
json holo24(const char* v1) { return {{"kind", "holomorphic"}, {"c", 24}, {"V1", v1}}; }
}  // namespace

TEST_CASE("ident: a vector with three VOAs gives three groups, none dropped, the truncation recorded") {
    // three holomorphic VOAs of c = 24 with dim V_1 = 36 (Schellekens Nos. 2-4): one character, three VOAs
    std::vector<Construction> ks;
    for (const char* v1 : {"C4,10", "A1,4^12", "D4,12 A2,6"}) ks.push_back(built(holo24(v1)));
    ks.push_back(built(holo24("A1,2^16")));  // dim V_1 = 48: another character, no match
    const Target t = target_of(ks[0]);
    const json all = identify(ks, t, json::object(), Fmpq(24));
    CHECK(all.at("identified").get<bool>());
    CHECK(all.at("n_matches") == 3);
    REQUIRE(all.at("n_groups") == 3);
    CHECK(all.at("groups").size() == 3);
    CHECK_FALSE(all.at("truncated").get<bool>());
    for (const auto& g : all.at("groups")) {
        CHECK(g.at("rebuilt").get<bool>());  // one representative per group is verified
        CHECK(g.at("n_constructions") == 1);
    }
    // the single construction of the older consumers is the first group in the stated order (by name here), and it is
    // marked as one of several
    CHECK(all.at("construction").at("name") == "V(A1,4^12)");
    CHECK(all.at("other_groups") == 2);
    CHECK(all.at("groups").at(0).value("chosen", false));
    CHECK_FALSE(all.at("order").get<std::string>().empty());
    // a shorter list: everything is still counted, and the cut is said
    const json cut = identify(ks, t, json::object(), Fmpq(24), 2);
    CHECK(cut.at("n_groups") == 3);
    CHECK(cut.at("n_matches") == 3);
    CHECK(cut.at("groups").size() == 2);
    CHECK(cut.at("listed").at("groups") == 2);
    CHECK(cut.at("truncated").get<bool>());
}

TEST_CASE("ident: three constructions of one VOA are one group (by construction and by a proven identity)") {
    const json a11 = {{"kind", "affine"}, {"g", "A1"}, {"k", 1}};
    const json sce_a11 = {{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"A1,1"}}, {"generators", json::array()}}}};
    const json u1_2 = {{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"U1(2)"}}, {"generators", json::array()}}}};
    std::vector<Construction> ks{built(u1_2), built(sce_a11), built(a11)};
    const json r = identify(ks, target_of(ks[0]), json::object(), Fmpq(1));
    CHECK(r.at("n_matches") == 3);
    REQUIRE(r.at("n_groups") == 1);
    CHECK(r.at("groups").at(0).at("n_constructions") == 3);
    CHECK(r.at("groups").at(0).at("canonical") == "A1,1");
    CHECK(r.at("other_groups") == 0);
    CHECK_FALSE(r.at("truncated").get<bool>());
}

// The members of a group are one VOA: when the first does not rebuild, the next one stands for the group (such a
// group is chosen, not passed over because its first member fails).
TEST_CASE("ident: a group whose first member does not rebuild is represented by the next member that does") {
    const json a11 = {{"kind", "affine"}, {"g", "A1"}, {"k", 1}};
    const json sce_a11 = {{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"A1,1"}}, {"generators", json::array()}}}};
    const json u1_2 = {{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"U1(2)"}}, {"generators", json::array()}}}};
    std::vector<Construction> ks{built(u1_2), built(sce_a11), built(a11)};
    // the stated order puts the affine construction first (no blocks of a recipe), then A1,1 as an extension, then U1(2)
    ks[2].rebuilt = 2;
    ks[2].rebuild_error = "made not to rebuild (test)";
    json r = identify(ks, target_of(ks[0]), json::object(), Fmpq(1));
    REQUIRE(r.at("n_groups") == 1);
    {
        const json& g = r.at("groups").at(0);
        CHECK(g.at("n_constructions") == 3);
        CHECK(g.at("member") == 1);  // deterministic: the first in the order that verifies and rebuilds
        CHECK(g.at("members_tried") == 2);
        CHECK(g.at("members_not_tried") == 1);
        CHECK(g.at("rebuilt").get<bool>());
        CHECK(g.value("chosen", false));
        REQUIRE(g.at("tried").size() == 2);
        CHECK_FALSE(g.at("tried").at(0).at("rebuilt").get<bool>());
        CHECK(g.at("tried").at(0).at("rebuild_error") == "made not to rebuild (test)");
        CHECK(g.at("tried").at(1).at("rebuilt").get<bool>());
        CHECK(g.at("spec") == ks[1].spec);
    }
    CHECK(r.at("native").get<bool>());
    CHECK(r.at("construction").at("spec") == ks[1].spec);
    CHECK(r.at("construction").at("member") == 1);
    // no member rebuilds: the group is listed with its first confirmed member and the error, and nothing is chosen
    for (auto& k : ks) {
        k.rebuilt = 2;
        k.rebuild_error = "made not to rebuild (test)";
    }
    r = identify(ks, target_of(ks[0]), json::object(), Fmpq(1));
    CHECK(r.at("groups").at(0).at("member") == 0);
    CHECK(r.at("groups").at(0).at("members_tried") == 3);
    CHECK_FALSE(r.at("groups").at(0).at("rebuilt").get<bool>());
    CHECK(r.at("construction").is_null());
    CHECK(r.at("identified").get<bool>());
}

TEST_CASE("ident: V_E8^2 and V_D16+ are two groups; the product with V_E8 factors comes first") {
    const json e8e8 = {{"kind", "holomorphic"}, {"c", 16}, {"V1", "E8,1^2"}}, d16 = {{"kind", "holomorphic"}, {"c", 16}, {"V1", "D16,1"}};
    const json a11 = {{"kind", "affine"}, {"g", "A1"}, {"k", 1}};
    std::vector<Construction> ks{built({{"kind", "product"}, {"factors", json::array({a11, d16})}}),
                                 built({{"kind", "product"}, {"factors", json::array({a11, e8e8})}})};
    const json r = identify(ks, target_of(ks[0]), json::object(), Fmpq(17));
    REQUIRE(r.at("n_groups") == 2);
    CHECK(r.at("groups").at(0).at("name") == "A1,1 x V_E8^2");
    CHECK(r.at("groups").at(1).at("name") == "A1,1 x V_D16+");
    CHECK(r.at("construction").at("name") == "A1,1 x V_E8^2");
    CHECK(r.at("other_groups") == 1);
}
