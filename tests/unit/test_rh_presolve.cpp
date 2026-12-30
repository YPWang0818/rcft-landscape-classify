// The exact presolve of the RH box (lib/rh/rh.hpp): coordinates fixed by the constraints C a + c0 = 0.
#include <cstdlib>
#include <fstream>

#include "core/modular_data.hpp"
#include "doctest/doctest.h"
#include "rh/rh.hpp"

using namespace voa::rh;
using voa::core::Fmpq;
using nlohmann::json;

namespace {

voa::vvmf::CharacterSpace synthetic(std::vector<std::vector<long>> C, std::vector<long> c0) {
    voa::vvmf::CharacterSpace cs;
    const size_t na = C.empty() ? 2 : C[0].size();
    for (size_t i = 0; i < na; ++i) cs.coords.push_back({static_cast<int>(i) + 1, 0});
    for (const auto& r : C) {
        voa::vvmf::QVec q;
        for (long x : r) q.emplace_back(x);
        cs.C.push_back(q);
    }
    for (long x : c0) cs.c0.emplace_back(x);
    return cs;
}

voa::vvmf::CharacterSpace space_of(const json& e) {
    const json& rec = e.at("record");
    const auto md = voa::core::modular_data_from_normalised(rec);
    const auto R = voa::vvmf::reduced_from_modular(md, rec.at("n_selfdual").get<int>(), rec.at("n_pairs").get<int>(),
                                                   Fmpq(e.at("c").get<std::string>()));
    const auto fm = voa::vvmf::fundamental_matrix(R);
    REQUIRE(fm.ok());
    return voa::vvmf::character_space(fm, R.Delta(), 10);
}

}  // namespace

TEST_CASE("rh presolve: fixed, related, inconsistent and non-integral constraints") {
    // a1 = 3 directly; a1 + a2 = 5 relates two coordinates and fixes neither alone
    auto p = presolve(synthetic({{1, 0}, {1, 1}}, {-3, -5}));
    CHECK(p.status == "ok");
    REQUIRE(p.fixed.size() == 2);  // the echelon form gives a1 = 3, a2 = 2
    CHECK(p.fixed.at({1, 0}).first == 3);
    CHECK(p.fixed.at({2, 0}).first == 2);
    p = presolve(synthetic({{1, 1}}, {-5}));
    CHECK(p.status == "ok");
    CHECK(p.fixed.empty());
    CHECK(presolve(synthetic({{0, 0}}, {1})).status == "empty");
    CHECK(presolve(synthetic({{2, 0}}, {-1})).status == "empty");  // a1 = 1/2
    CHECK(presolve(synthetic({{1, 0}}, {1})).status == "empty");   // a1 = -1
    CHECK(presolve(synthetic({}, {})).fixed.empty());

    // a started box: the fixed coordinate leaves the active sides; outside the certified domain it is empty
    BoxState st;
    st.started = true;
    st.box[{1, 0}] = {0, std::nullopt};
    st.box[{2, 0}] = {0, 4L};
    st.active = {{{1, 0}, "upper"}, {{1, 0}, "lower"}, {{2, 0}, "upper"}};
    Presolve q;
    q.fixed[{1, 0}] = {3, 3L};
    CHECK(apply_presolve(q, st));
    CHECK(st.box.at({1, 0}) == std::pair<long, std::optional<long>>{3, 3L});
    REQUIRE(st.active.size() == 1);
    CHECK(st.active[0].first == Coord{2, 0});
    q.fixed[{2, 0}] = {5, 5L};
    CHECK_FALSE(apply_presolve(q, st));
}

TEST_CASE("rh presolve: the s >= 2 vanishing fixes a(1,0) = 1 at B07-00068@7/4 and is inconsistent at B08-00106@4") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/presolve-records.json");
    const json g = json::parse(in);
    const auto a = space_of(g.at("data")[0]);
    REQUIRE(a.coords.size() == 1);
    const auto pa = presolve(a);
    CHECK(pa.status == "ok");
    REQUIRE(pa.fixed.size() == 1);
    CHECK(pa.fixed.begin()->second.first == 1);
    // the forced point is not a character vector (a negative leading coefficient): the selection finds nothing
    voa::catalogue::GlueTarget shape;
    const json& rec = g.at("data")[0].at("record");
    shape.h = voa::vvmf::reduced_from_modular(voa::core::modular_data_from_normalised(rec), rec.at("n_selfdual").get<int>(),
                                              rec.at("n_pairs").get<int>(), Fmpq(7, 4))
                  .h;
    shape.n_selfdual = rec.at("n_selfdual").get<int>();
    shape.n_pairs = rec.at("n_pairs").get<int>();
    SelectOptions o;
    o.depth = 10;
    const auto sel = select(a, pa.fixed, {}, shape, o);
    CHECK(sel.complete);
    CHECK(sel.points.empty());
    const auto b = space_of(g.at("data")[1]);
    CHECK(presolve(b).status == "empty");
}

TEST_CASE("rh select: a determined last coordinate, integer forms and the warm LP give the brute-force set (B12-00632@253/13)") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/rh-probe-b12.json");
    const json g = json::parse(in);
    const json& rec = g.at("record");
    const auto md = voa::core::modular_data_from_normalised(rec);
    const auto R = voa::vvmf::reduced_from_modular(md, rec.at("n_selfdual").get<int>(), rec.at("n_pairs").get<int>(), Fmpq(253, 13));
    const auto fm = voa::vvmf::fundamental_matrix(R);
    REQUIRE(fm.ok());
    const auto cs = voa::vvmf::character_space(fm, R.Delta(), 30);
    REQUIRE(cs.coords.size() == 9);
    REQUIRE(cs.C.size() == 1);  // determines the last coordinate from the others
    // a slice of the probe's certified box around a vector the probe found, (0,0,0,1,2,13,11,22,19)
    const std::vector<std::pair<long, long>> r = {{0, 0}, {0, 0}, {0, 0}, {1, 1}, {2, 2}, {12, 13}, {10, 12}, {0, 150}, {0, 235}};
    Box box;
    for (size_t i = 0; i < r.size(); ++i) box[cs.coords[i]] = {r[i].first, r[i].second};
    voa::catalogue::GlueTarget shape;
    shape.h = R.h;
    shape.n_selfdual = rec.at("n_selfdual").get<int>();
    shape.n_pairs = rec.at("n_pairs").get<int>();
    SelectOptions o;
    const auto sel = select(cs, box, {}, shape, o);
    CHECK(sel.complete);
    // the reference: every point of the slice through the exact check alone
    const std::vector<voa::catalogue::Partner> none;  // ExactCheck keeps a reference
    const ExactCheck ok(cs, none, shape, 30, 6);
    std::vector<std::vector<long>> brute;
    std::vector<long> a(r.size());
    for (size_t i = 0; i < r.size(); ++i) a[i] = r[i].first;
    for (bool more = true; more;) {
        if (ok(a)) brute.push_back(a);
        size_t i = r.size();
        while (i-- > 0) {
            if (++a[i] <= r[i].second) break;
            a[i] = r[i].first;
            if (i == 0) more = false;
        }
    }
    CHECK(brute.size() > 10);
    CHECK(sel.points == brute);  // the same points in the same (lexicographic) order
    CHECK(sel.lp_solves < sel.lp_nodes);  // the last coordinate is computed, not bounded by LPs
}

TEST_CASE("rh lp_box: the exact LP fallback (B12-01107@103/35 empty; a synthetic bound)") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/presolve-records.json");
    const json g = json::parse(in);
    const auto cs = space_of(g.at("data")[2]);
    REQUIRE(cs.coords.size() == 2);
    CHECK(presolve(cs).fixed.empty());  // 3 a1 + a2 = 2 fixes neither alone
    const auto lb = lp_box(cs, {}, 10);
    CHECK(lb.status == "empty");
    // a coordinate already bounded is left alone; nothing open: nothing to do
    Box b;
    for (const auto& k : cs.coords) b[k] = {0, 5L};
    const auto lb2 = lp_box(cs, b, 10);
    CHECK(lb2.status == "ok");
    CHECK(lb2.box == b);
}
