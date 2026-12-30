#include <cstdlib>
#include <fstream>

#include "doctest/doctest.h"
#include "nlohmann/json.hpp"
#include "vvmf/series.hpp"

using namespace voa::vvmf;
using nlohmann::json;

TEST_CASE("vvmf series: E4, Delta, J") {
    const QVec E4 = eisenstein_E4(4);
    CHECK(E4[1] == Fmpq(240));
    CHECK(E4[2] == Fmpq(2160));
    CHECK(E4[3] == Fmpq(6720));
    const QVec D = discriminant(5);
    CHECK(D[0].is_zero());
    CHECK(D[1] == Fmpq(1));
    CHECK(D[2] == Fmpq(-24));
    CHECK(D[3] == Fmpq(252));
    CHECK(D[4] == Fmpq(-1472));
    const QVec J = j_function_minus_744(3);  // index 0 = q^{-1}
    CHECK(J[0] == Fmpq(1));
    CHECK(J[1].is_zero());
    CHECK(J[2] == Fmpq(196884));
    CHECK(J[3] == Fmpq(21493760));
    const FG fg = fg_series(6);
    CHECK(fg.f[0] == Fmpq(1));
    CHECK(fg.g[1] == Fmpq(1));
}

TEST_CASE("vvmf series: the rank-1 fundamental matrix with Lambda = -1/3, chi = 248 is the E8 character") {
    const QVec Lam = {Fmpq(-1, 3)};
    const QMat chi = {{Fmpq(248)}};
    const XiSeries X = xi_series(Lam, chi, 6);
    REQUIRE(X.ok);
    const long e8[] = {1, 248, 4124, 34752, 213126, 1057504, 4530744};
    for (int n = 0; n <= 6; ++n) CHECK(X.Xi[static_cast<size_t>(n)][0][0] == Fmpq(e8[n]));
    // S' = 1: a_- = 0, Tr B2 = 0; S' T'^-1 = ω: b = (0, 1, 0), Tr B3^2 = 1/9.
    CHECK(rh_checks(Lam, chi, Fmpq(0), Fmpq(1, 9)).all());
    CHECK_FALSE(rh_checks(Lam, {{Fmpq(247)}}, Fmpq(0), Fmpq(1, 9)).all());
}

TEST_CASE("vvmf series: Xi from the reference (Lambda, chi) equals the reference Xi[0..6] exactly") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/rh-xi.json");
    REQUIRE(in.good());
    const json fx = json::parse(in);
    int checked = 0;
    for (const auto& e : fx.at("data")) {
        if (!e.contains("fundamental_matrix")) continue;
        CAPTURE(e.at("name").get<std::string>());
        const auto& fm = e.at("fundamental_matrix");
        QVec Lam;
        for (const auto& x : fm.at("Lambda")) Lam.emplace_back(x.get<std::string>());
        QMat chi;
        for (const auto& row : fm.at("chi")) {
            QVec r;
            for (const auto& x : row) r.emplace_back(x.get<std::string>());
            chi.push_back(r);
        }
        const int depth = static_cast<int>(fm.at("Xi").size()) - 1;
        const XiSeries X = xi_series(Lam, chi, depth);
        REQUIRE_MESSAGE(X.ok, X.error);
        for (int n = 0; n <= depth; ++n)
            for (size_t i = 0; i < Lam.size(); ++i)
                for (size_t j = 0; j < Lam.size(); ++j)
                    CHECK(X.Xi[static_cast<size_t>(n)][i][j] == Fmpq(fm.at("Xi")[n][i][j].get<std::string>()));
        // The reference multiplicities give the trace targets; the exact RH equations must hold.
        const auto& mu = fm.at("multiplicities");
        const Fmpq trB2(mu.at("S")[1].get<long>(), 2);
        const Fmpq trB3sq(mu.at("ST^-1")[1].get<long>() + 4 * mu.at("ST^-1")[2].get<long>(), 9);
        CHECK(rh_checks(Lam, chi, trB2, trB3sq).all());
        ++checked;
    }
    CHECK(checked == 6);
}
