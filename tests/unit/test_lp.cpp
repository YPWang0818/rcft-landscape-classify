#include "doctest/doctest.h"
#include "lp/lp.hpp"

using namespace voa::lp;

namespace {
QVec v(std::initializer_list<long> xs) { QVec o; for (long x : xs) o.emplace_back(x); return o; }
}  // namespace

TEST_CASE("lp: float LP") {
    // max x + y, x + 2y <= 4, 3x + y <= 6, x, y >= 0  ->  (8/5, 6/5), value 14/5
    const auto r = solve_float({{1, 2}, {3, 1}}, {-1e30, -1e30}, {4, 6}, {0, 0}, {1e30, 1e30}, {1, 1}, true);
    REQUIRE(r.status == FloatLpResult::Status::optimal);
    CHECK(std::abs(r.value - 2.8) < 1e-9);
}

TEST_CASE("lp: exact feasibility with an exact point or a verified Farkas certificate") {
    // x + y + z = 7/3 with x, y, z in [0, 1]: feasible
    const QMat G = {v({1, 1, 1})};
    const auto f = exact_feasibility(G, {Fmpq(7, 3)}, v({0, 0, 0}), v({1, 1, 1}));
    REQUIRE(f.status == Feasibility::Status::feasible);
    CHECK(f.method == "highs-basis");  // the HiGHS path, not the fallback
    CHECK(verify_point(G, {Fmpq(7, 3)}, v({0, 0, 0}), v({1, 1, 1}), f.point));
    // = 7/2 is infeasible (max 3)
    const auto g = exact_feasibility(G, {Fmpq(7, 2)}, v({0, 0, 0}), v({1, 1, 1}));
    REQUIRE(g.status == Feasibility::Status::infeasible);
    CHECK(g.method == "highs-farkas");
    if (!g.certificate.empty()) CHECK(verify_farkas(G, {Fmpq(7, 2)}, v({0, 0, 0}), v({1, 1, 1}), g.certificate));
    // a system that is infeasible only by a tiny rational margin: x = 1/3 + 10^-15 cannot hold with x <= 1/3
    const QMat H = {v({3})};
    const Fmpq rhs = Fmpq(1) + Fmpq(1, 1000000000000000L) * Fmpq(3);
    const auto h = exact_feasibility(H, {rhs}, v({0}), {Fmpq(1, 3)});
    CHECK(h.status == Feasibility::Status::infeasible);
}

TEST_CASE("lp: the exact simplex fallback agrees") {
    const QMat G = {v({1, -1, 0}), v({0, 1, -1})};  // x = y = z
    const auto f = exact_simplex_feasibility(G, v({0, 0}), {Fmpq(1, 2), Fmpq(0), Fmpq(0)}, v({1, 1, 1}));
    REQUIRE(f.status == Feasibility::Status::feasible);
    CHECK(verify_point(G, v({0, 0}), {Fmpq(1, 2), Fmpq(0), Fmpq(0)}, v({1, 1, 1}), f.point));
    const auto g = exact_simplex_feasibility(G, v({0, 0}), {Fmpq(1, 2), Fmpq(0), Fmpq(0)}, {Fmpq(1), Fmpq(1), Fmpq(1, 4)});
    CHECK(g.status == Feasibility::Status::infeasible);
    // degenerate, redundant rows
    const QMat R = {v({1, 1}), v({2, 2})};
    CHECK(exact_feasibility(R, v({1, 2}), v({0, 0}), v({1, 1})).status == Feasibility::Status::feasible);
    CHECK(exact_feasibility(R, v({1, 3}), v({0, 0}), v({1, 1})).status == Feasibility::Status::infeasible);
}
