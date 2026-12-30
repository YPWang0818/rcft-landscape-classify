#include <cmath>

#include "doctest/doctest.h"
#include "mlde/mlde.hpp"

#include <cstdlib>
#include <fstream>

#include "nlohmann/json.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

using namespace voa::mlde;
using voa::vvmf::ArbMatrix;

namespace {
QVec ints(std::initializer_list<long> xs) {
    QVec v;
    for (long x : xs) v.push_back(Fmpq(x));
    return v;
}
std::vector<QVec> extend(const std::vector<QVec>& rows, const QVec& hs, const Fmpq& c, int depth, int* ell_out = nullptr) {
    const Basis B = row_reduce(rows, hs, c);
    std::vector<Fmpq> al;
    for (const auto& cp : B.components) al.push_back(cp.alpha);
    const Fmpq ell = valence_ell(al);
    REQUIRE(ell_valid(ell));
    const int l = static_cast<int>(fmpz_get_si(fmpq_numref(ell.get())));
    if (ell_out) *ell_out = l;
    const Solution sol = solve_mlde(B.components, l);
    REQUIRE(sol.status == "unique");
    return extend_rows(B, sol, hs, depth);
}
// S' of SU(2)_1: (1/sqrt 2) [[1, 1], [1, -1]]
ArbMatrix su2_S(slong prec) {
    ArbMatrix S(2, 2);
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            arb_set_ui(S.at(i, j), 2);
            arb_rsqrt(S.at(i, j), S.at(i, j), prec);
            if (i == 1 && j == 1) arb_neg(S.at(i, j), S.at(i, j));
        }
    return S;
}
}  // namespace

TEST_CASE("mlde: dim M_w and the unknown count") {
    CHECK(dim_M(0) == 1);
    CHECK(dim_M(2) == 0);
    CHECK(dim_M(12) == 2);
    CHECK(dim_M(14) == 1);
    CHECK(n_unknowns(2, 0) == 2);  // f = 1 (fixed by the normalisation), g_2 = mu E4
    CHECK(n_unknowns(3, 0) == 3);  // f, g_2, g_3
    CHECK(row_length(Fmpq(1, 4), 10) == 10);
    CHECK(row_length(Fmpq(0), 10) == 11);
}

TEST_CASE("mlde: SU(2)_1 from its leading terms, (n, l) = (2, 0)") {
    int ell = -1;
    const auto rows = extend({ints({1}), ints({2})}, {Fmpq(0), Fmpq(1, 4)}, Fmpq(1), 6, &ell);
    CHECK(ell == 0);
    CHECK(rows[0] == ints({1, 3, 4, 7, 13, 19, 29}));
    CHECK(rows[1] == ints({2, 2, 6, 8, 14, 20}));  // 2 q^{1/4} (1 + q + 3 q^2 + ...)
}

TEST_CASE("mlde: Ising from its leading terms, (n, l) = (3, 0)") {
    const auto rows = extend({ints({1}), ints({1}), ints({1})}, {Fmpq(0), Fmpq(1, 16), Fmpq(1, 2)}, Fmpq(1, 2), 6);
    CHECK(rows[0] == ints({1, 0, 1, 1, 2, 2, 3}));
}

TEST_CASE("mlde: J = j - 744 from q^-1 + 0, (n, l) = (1, 6)") {
    int ell = -1;
    const auto rows = extend({ints({1, 0})}, {Fmpq(0)}, Fmpq(24), 3, &ell);
    CHECK(ell == 6);
    CHECK(rows[0] == ints({1, 0, 196884, 21493760}));
}

TEST_CASE("mlde: row reduction splits a group with equal h and finds a vanishing row") {
    const Basis B = row_reduce({ints({1, 2, 3}), ints({2, 4, 7}), ints({0, 0, 0})}, {Fmpq(1, 3), Fmpq(1, 3), Fmpq(1, 3)}, Fmpq(2));
    CHECK(B.n() == 2);
    CHECK(B.components[0].pivot == 0);
    CHECK(B.components[1].pivot == 2);
    CHECK(B.dependent);
    CHECK(B.vanishing == std::vector<int>{2});
}

TEST_CASE("mlde: extend_table certifies SU(2)_1 and the S check passes against the Cardy floor") {
    const ArbMatrix S = su2_S(256);
    const auto ex = extend_table({ints({1}), ints({2})}, {Fmpq(0), Fmpq(1, 4)}, Fmpq(1), S, {1, 1});
    CHECK(ex.outcome == "certified");
    REQUIRE(ex.scheck);
    CHECK(ex.scheck->decision == "pass");
    CHECK(ex.scheck->upper < 1e-12);
    // a wrong vacuum coefficient: the MLDE is still unique but the extension fails S
    const auto bad = extend_table({ints({1, 4}), ints({2})}, {Fmpq(0), Fmpq(1, 4)}, Fmpq(1), S, {1, 1});
    CHECK(bad.outcome != "certified");
}

TEST_CASE("mlde: the ladder started at a larger K verifies the same vectors (VectorOptions::first_K)") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/rh-xi.json");
    const nlohmann::json g = nlohmann::json::parse(in);
    nlohmann::json e;
    for (const auto& x : g.at("data"))
        if (x.at("name").get<std::string>().find("B03-00019@33/2") != std::string::npos) e = x;
    REQUIRE_FALSE(e.is_null());
    const auto R = voa::vvmf::reduced_from_spec(e.at("reduced"));
    const auto fm = voa::vvmf::fundamental_matrix(R);
    REQUIRE(fm.ok());
    voa::mlde::VectorOptions vo;
    const auto cs = voa::vvmf::character_space(fm, R.Delta(), voa::mlde::required_space_depth(vo));
    // three points of the 3.2.1@33/2 box: the default ladder, then from K = 8
    for (const std::vector<long>& p : {std::vector<long>{0, 0}, std::vector<long>{33, 1}, std::vector<long>{10, 0}}) {
        voa::mlde::QVec a;
        for (long x : p) a.emplace_back(x);
        const auto v0 = voa::mlde::check_vector(cs, R, a, vo);
        voa::mlde::VectorOptions vk = vo;
        vk.first_K = 8;
        const auto v1 = voa::mlde::check_vector(cs, R, a, vk);
        CHECK(v1.status == v0.status);
        CHECK(v1.states == v0.states);
        if (v1.status == "ok" && v0.K < 8) CHECK(v1.K >= 8);
    }
}
