#include "catalogue/glue.hpp"
#include "charlib/charlib.hpp"
#include "doctest/doctest.h"

using namespace voa::catalogue;
using voa::charlib::build;
using voa::charlib::json;
using voa::core::Fmpq;
using voa::core::Fmpz;

TEST_CASE("glue: Ising x E8^2 (c = 33/2) with SO(15)_1 = B7,1 (c = 15/2) is E8^3: J + 744") {
    const int n = 12;
    // target rows in canonical order [vacuum, h = 1/16, h = 1/2] (self-dual, ascending h)
    const auto t = build({{"kind", "product"}, {"factors", {{{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"Ising"}}, {"generators", json::array()}}}},
                                                          {{"kind", "holomorphic"}, {"c", 16}, {"V1", "E8,1^2"}}}}}, n);
    GlueTarget T;
    for (const Fmpq& h : {Fmpq(0), Fmpq(1, 16), Fmpq(1, 2)})
        for (const auto& m : t.modules)
            if (m.h == h) {
                T.h.push_back(m.h);
                T.rows.push_back(m.coeffs);
            }
    REQUIRE(T.rows.size() == 3);
    T.n_selfdual = 2;
    // partner B7,1: modules [vacuum, spinor h = 15/16, vector h = 1/2] (level_weights order)
    const auto b7 = build({{"kind", "affine"}, {"g", "B7"}, {"k", 1}}, n);
    Partner P;
    P.c = Fmpq(15, 2);
    P.total = 24;
    for (const auto& m : b7.modules) {
        P.h.push_back(m.h);
        P.rows.push_back(m.coeffs);
        P.row_map.push_back(m.h.is_zero() ? 0 : (m.h == Fmpq(15, 16) ? 1 : 2));
    }
    CHECK(glue(T, P) == GlueStatus::glue);
    // a wrong table does not glue
    fmpz_add_ui(T.rows[1][2].get(), T.rows[1][2].get(), 1);
    CHECK(glue(T, P) == GlueStatus::not_modular);
}
