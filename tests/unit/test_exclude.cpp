#include <algorithm>

#include "doctest/doctest.h"
#include "core/sha256.hpp"
#include "exclude/current_cheap.hpp"
#include "exclude/exclude.hpp"
#include "exclude/second_moment.hpp"

using namespace voa::exclude;
using voa::core::Fmpq;

namespace {
std::vector<Fmpq> q(std::initializer_list<long> xs) {
    std::vector<Fmpq> v;
    for (long x : xs) v.emplace_back(x);
    return v;
}
// j^{1/3} = the E8 lattice VOA through q^9
const std::vector<Fmpq> E8 = q({1, 248, 4124, 34752, 213126, 1057504, 4530744, 17333248, 60655377, 197230000});
}  // namespace

TEST_CASE("exclude: sl2 second moments") {
    CHECK(sl2_moment_ok(Fmpq(0), 1));
    CHECK(sl2_moment_ok(Fmpq(2), 2));        // a doublet: weights +-1
    CHECK_FALSE(sl2_moment_ok(Fmpq(4), 2));  // two dimensions carry 0 or 2
    CHECK(sl2_moment_ok(Fmpq(8), 3));        // the triplet: 4 + 0 + 4
    CHECK_FALSE(sl2_moment_ok(Fmpq(6), 3));
    CHECK_FALSE(sl2_moment_ok(Fmpq(3), 5));  // odd
    CHECK(sl2_moment_ok(Fmpq(1000000), 1000));  // above the exact range: parity and the bound d(d^2-1)/3
}

TEST_CASE("exclude: simple algebras in the current_trace order") {
    const auto a = simple_algebras(248, 8);
    CHECK(a.front().name == "A1");
    CHECK(std::any_of(a.begin(), a.end(), [](const SimpleAlgebra& s) { return s.name == "E8" && s.h_dual == 30; }));
    CHECK(std::none_of(a.begin(), a.end(), [](const SimpleAlgebra& s) { return s.rank > 8; }));
}

TEST_CASE("exclude: candidate algebras") {
    auto [c3, complete3] = enumerate_candidates(3, Fmpq(1));
    REQUIRE(complete3);
    REQUIRE(c3.size() == 1);
    CHECK(c3[0].label() == "su(2)_1");
    auto [c248, complete248] = enumerate_candidates(248, Fmpq(8));
    CHECK(complete248);
    CHECK(std::any_of(c248.begin(), c248.end(), [](const AffCandidate& x) { return x.label() == "e8_1"; }));
}

TEST_CASE("exclude: the cheap tests keep E8 and refuse falling or impossible vacua") {
    const auto ok = cheap_current_tests(Fmpq(8), {Fmpq(0)}, {E8});
    CHECK_FALSE(ok.excluded());
    CHECK(ok.n1 == 248);
    auto falling = E8;
    falling[3] = Fmpq(4000);  // fewer states at level 3 than at level 2
    CHECK(cheap_current_tests(Fmpq(8), {Fmpq(0)}, {falling}).excluded());
    // 249 currents under c = 8: no reductive algebra of dimension 249 has c_Sugawara <= 8 except with u(1)s ...
    auto odd = E8;
    odd[1] = Fmpq(250);
    const auto r = cheap_current_tests(Fmpq(8), {Fmpq(0)}, {odd});
    CHECK(r.excluded());
}

TEST_CASE("exclude: the stored form of an output keeps small members and replaces long lists by size and sha256") {
    using nlohmann::json;
    json cands = json::array();
    for (int k = 0; k < 200; ++k) cands.push_back({{"algebra", std::to_string(k) + "xsu(2)_1"}, {"status", "vacuum"}});
    const json small = {{"partner", "itself"}, {"row_map", {0, 1, 2}}, {"sum", 24}};
    const json out = {{"verdict", "excluded"}, {"test", "current-algebra"}, {"reason", "every admissible algebra fails"},
                      {"certificate", {{"n1", 3}, {"complete", true}, {"by_status", {{"vacuum", 200}}}, {"candidates", cands}}},
                      {"data", {{"gluing", json::array()}, {"second_moment", {{"factors", cands}, {"levels", 10}}}, {"small", small}}}};
    const json c = compact(out);
    const std::string text = cands.dump();
    REQUIRE(text.size() > 1024);
    const json stub = {{"omitted", true}, {"bytes", text.size()}, {"sha256", voa::core::sha256_hex(text)}, {"items", 200}};
    CHECK(c.at("certificate").at("candidates") == stub);
    CHECK(c.at("data").at("second_moment").at("factors") == stub);  // nested objects are entered
    CHECK(c.at("certificate").at("by_status") == out.at("certificate").at("by_status"));
    CHECK(c.at("certificate").at("n1") == 3);
    CHECK(c.at("data").at("small") == small);
    CHECK(c.at("reason") == out.at("reason"));
    CHECK(compact(c) == c);            // the compact form of a compact form
    CHECK(compact(small) == small);    // a small certificate is unchanged
    CHECK(compact(json()) == json());  // no certificate
    CHECK(compact(cands) == stub);     // a bare list
    CHECK(c.dump().size() < 1500);
}
