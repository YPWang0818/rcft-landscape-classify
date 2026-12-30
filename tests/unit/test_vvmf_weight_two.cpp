#include <cstdlib>
#include <fstream>

#include "charlib/charlib.hpp"
#include "doctest/doctest.h"
#include "nlohmann/json.hpp"
#include "vvmf/weight_two.hpp"

using namespace voa::vvmf;
using nlohmann::json;

namespace {

// D chi = q d/dq chi of a character table, in the row coordinates of W (rows matched by h mod 1).
std::vector<QVec> modular_derivative(const WeightTwoSpace& W, const QVec& h_rows, const Fmpq& c,
                                     const voa::charlib::CharTable& t, int depth) {
    std::vector<QVec> out(h_rows.size(), QVec(static_cast<size_t>(depth + 1)));
    for (size_t j = 0; j < h_rows.size(); ++j) {
        const voa::charlib::Module* m = nullptr;
        for (const auto& mod : t.modules) {
            const Fmpq diff = mod.h - h_rows[j];
            if (fmpz_is_one(fmpq_denref(diff.get())) && fmpq_sgn(diff.get()) >= 0 &&
                (!m || mod.h < m->h))
                m = &mod;
        }
        REQUIRE(m);
        const Fmpq start = m->h - c / Fmpq(24);
        const Fmpq off = start - W.exps[j];
        REQUIRE(fmpz_is_one(fmpq_denref(off.get())));
        const long k = fmpz_get_si(fmpq_numref(off.get()));
        for (int s = 0; s + k <= depth && s < static_cast<int>(m->coeffs.size()); ++s) {
            Fmpq a;
            fmpq_set_fmpz_frac(a.get(), m->coeffs[static_cast<size_t>(s)].get(), voa::core::Fmpz(1).get());
            out[j][static_cast<size_t>(s + k)] = (start + Fmpq(s)) * a;
        }
    }
    return out;
}

ReducedData trivial(long c) {
    ReducedData R;
    R.name = "trivial";
    R.c = Fmpq(c);
    R.h = {Fmpq(0)};
    R.w2 = {1};
    R.Sp = ArbMatrix(1, 1);
    arb_one(R.Sp.at(0, 0));
    return R;
}

}  // namespace

TEST_CASE("weight-2 space, trivial rho: E6/eta^12, E10/eta^20, E14/eta^28 = D J") {
    for (long c : {8, 16, 24}) {
        CAPTURE(c);
        const ReducedData R = trivial(c);
        const WeightTwoSpace W = weight_two_space(R, 8);
        REQUIRE_MESSAGE(W.ok(), W.error);
        CHECK(W.dim == 1);
        const auto t = voa::charlib::build({{"kind", "holomorphic"}, {"c", c}, {"V1", c == 8 ? "E8,1" : c == 16 ? "D16,1" : "A1,1^24"}}, 9);
        CHECK(in_weight_two(W, modular_derivative(W, R.h, R.c, t, 8)));
    }
}

TEST_CASE("weight-2 space contains D chi of known VOAs (golden data)") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/rh-xi.json");
    const json g = json::parse(in);
    const std::map<std::string, json> theory = {
        {"su2_wzw(1,)@9", {{"kind", "product"}, {"factors", {{{"kind", "affine"}, {"g", "A1"}, {"k", 1}}, {{"kind", "affine"}, {"g", "E8"}, {"k", 1}}}}}},
        {"su2_wzw(6,)@9/4", {{"kind", "affine"}, {"g", "A1"}, {"k", 6}}},
        {"minimal_model(4, 3)@17/2", {{"kind", "product"}, {"factors", {{{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"Ising"}}, {"generators", json::array()}}}}, {{"kind", "affine"}, {"g", "E8"}, {"k", 1}}}}}}};
    int checked = 0;
    for (const auto& e : g.at("data")) {
        const auto it = theory.find(e.at("name").get<std::string>());
        if (it == theory.end()) continue;
        CAPTURE(it->first);
        const ReducedData R = reduced_from_spec(e.at("reduced"));
        const WeightTwoSpace W = weight_two_space(R, 10);
        REQUIRE_MESSAGE(W.ok(), W.error);
        CHECK(W.dim >= 1);
        const auto t = voa::charlib::build(it->second, 12);
        CHECK(in_weight_two(W, modular_derivative(W, R.h, R.c, t, 10)));
        // and a non-form is not: perturb one coefficient
        auto v = modular_derivative(W, R.h, R.c, t, 10);
        v[0][3] = v[0][3] + Fmpq(1);
        CHECK_FALSE(in_weight_two(W, v));
        ++checked;
    }
    CHECK(checked == 3);
}

TEST_CASE("weight-2 space above c = 16: SU(2)_1 x E8^2 at c = 17 (J-terms in the eta^-4 problem)") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/rh-xi.json");
    const json g = json::parse(in);
    for (const auto& e : g.at("data")) {
        if (e.at("name") != "su2_wzw(1,)@9") continue;
        ReducedData R = reduced_from_spec(e.at("reduced"));
        R.c = Fmpq(17);
        const WeightTwoSpace W = weight_two_space(R, 10);
        REQUIRE_MESSAGE(W.ok(), W.error);
        const auto t = voa::charlib::build(
            {{"kind", "product"}, {"factors", {{{"kind", "affine"}, {"g", "A1"}, {"k", 1}}, {{"kind", "holomorphic"}, {"c", 16}, {"V1", "E8,1^2"}}}}}, 12);
        CHECK(in_weight_two(W, modular_derivative(W, R.h, R.c, t, 10)));
        return;
    }
    FAIL("su2_wzw(1,)@9 not in the fixture");
}
