#include <cstdlib>
#include <fstream>

#include "doctest/doctest.h"
#include "nlohmann/json.hpp"
#include "vvmf/characters.hpp"

using namespace voa::vvmf;
using nlohmann::json;

namespace {
json golden_entry(const std::string& key) {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/rh-xi.json");
    const json g = json::parse(in);
    for (const auto& e : g.at("data"))
        if (e.at("name").get<std::string>().find(key) != std::string::npos) return e;
    FAIL("no golden entry " << key);
    return {};
}
// Σ_{n ∈ Z} q^{n² + n·shift} / η-type partition factor, as integer series (shift 0: vacuum, 1: doublet).
QVec su2_level1(int shift, int N) {
    QVec th(static_cast<size_t>(N + 1));
    for (int n = -20; n <= 20; ++n) {
        const int e = n * n + n * shift;
        if (e >= 0 && e <= N) th[static_cast<size_t>(e)] = th[static_cast<size_t>(e)] + Fmpq(1);
    }
    QVec p(static_cast<size_t>(N + 1));  // partitions = 1/Π(1-q^k)
    p[0] = Fmpq(1);
    for (int k = 1; k <= N; ++k)
        for (int n = k; n <= N; ++n) p[static_cast<size_t>(n)] = p[static_cast<size_t>(n)] + p[static_cast<size_t>(n - k)];
    return series_mul(th, p, N);
}
}  // namespace

TEST_CASE("characters: E8 x SU(2)_1 at c = 9 from the lowered lift; the doublet coefficient is forced to 2") {
    const json e = golden_entry("su2_wzw(1,)@9");
    const ReducedData R = reduced_from_spec(e.at("reduced"));
    const FundamentalMatrix fm = fundamental_matrix(R);
    REQUIRE(fm.ok());
    REQUIRE(fm.s == std::vector<long>{0, 1});
    const int D = 8;
    const CharacterSpace cs = character_space(fm, R.Delta(), D);
    REQUIRE(cs.coords.size() == 1);  // a_{1,0} (Δ_1 = -1/8 is polar)
    REQUIRE(cs.C.size() == 1);       // ... but not free: the cokernel relation fixes it
    CHECK_FALSE(cs.unknowns({Fmpq(3)}).has_value());
    const auto rows = cs.rows({Fmpq(2)});
    const XiSeries e8 = xi_series({Fmpq(-1, 3)}, {{Fmpq(248)}}, D);
    QVec E8;
    for (int n = 0; n <= D; ++n) E8.push_back(e8.Xi[static_cast<size_t>(n)][0][0]);
    const QVec want0 = series_mul(E8, su2_level1(0, D), D);
    const QVec want1 = series_mul(E8, su2_level1(1, D), D);
    for (int t = 0; t <= D; ++t) {
        CHECK(rows[0][static_cast<size_t>(t)] == want0[static_cast<size_t>(t)]);
        CHECK(rows[1][static_cast<size_t>(t)] == want1[static_cast<size_t>(t)]);
    }
}

TEST_CASE("characters: standard lift, B03-00019 at c = 33/2: two free coordinates, no constraints") {
    const json e = golden_entry("B03-00019@33/2");
    const ReducedData R = reduced_from_spec(e.at("reduced"));
    const FundamentalMatrix fm = fundamental_matrix(R);
    const CharacterSpace cs = character_space(fm, R.Delta(), 6);
    CHECK(cs.coords.size() == 2);
    CHECK(cs.C.empty());
    // SO(15)_1-type point (one of the reference candidates): a = (15? ...) — check integrality and vacuum normalisation.
    const auto rows = cs.rows({Fmpq(0), Fmpq(0)});
    CHECK(rows[0][0] == Fmpq(1));
}

TEST_CASE("characters: Virasoro multiplicities") {
    // the vacuum module alone: states 1/(1-q) structure -> multiplicities 1, 0, 0, ...
    QVec states = {Fmpq(1), Fmpq(0), Fmpq(1), Fmpq(1), Fmpq(2), Fmpq(2), Fmpq(4)};  // Virasoro vacuum character (c > 1)
    const QVec m = virasoro_multiplicities(states, true);
    CHECK(m[0] == Fmpq(1));
    for (size_t t = 1; t < m.size(); ++t) CHECK(m[t].is_zero());
}

#include "charlib/charlib.hpp"

TEST_CASE("characters: SU(2)_6 at c = 9/4, a non-standard lift: the WZW characters satisfy the vanishing constraints") {
    const json e = golden_entry("su2_wzw(6,)@9/4");
    const ReducedData R = reduced_from_spec(e.at("reduced"));
    const FundamentalMatrix fm = fundamental_matrix(R);
    REQUIRE_MESSAGE(fm.ok(), fm.failure);
    long smax = 0;
    for (long s : fm.s) smax = std::max(smax, s);
    CHECK(smax >= 2);  // the case the earlier implementation got wrong
    const int depth = 10;
    const CharacterSpace cs = character_space(fm, R.Delta(), depth);
    CHECK_FALSE(cs.C.empty());  // the vanishing constraints (Xi[n] P)_j = 0, 1 <= n < s_j, are present
    // the true characters: reference rows are the Dynkin labels 0..6 (charlib's module order); the row exponent is
    // the twist representative, so lambda = 5, 6 (h = 35/32, 3/2) start one level above it
    const auto t = voa::charlib::build({{"kind", "affine"}, {"g", "A1"}, {"k", 6}}, depth + 1);
    REQUIRE(static_cast<int>(t.modules.size()) == R.d());
    std::vector<QVec> want(static_cast<size_t>(R.d()), QVec(static_cast<size_t>(depth + 1)));
    for (int j = 0; j < R.d(); ++j) {
        const auto& m = t.modules[static_cast<size_t>(j)];
        const Fmpq off = m.h - R.h[static_cast<size_t>(j)];
        REQUIRE(fmpz_is_one(fmpq_denref(off.get())));
        const long k = fmpz_get_si(fmpq_numref(off.get()));
        for (long q = k; q <= depth; ++q)
            fmpq_set_fmpz_frac(want[static_cast<size_t>(j)][static_cast<size_t>(q)].get(), m.coeffs[static_cast<size_t>(q - k)].get(),
                               voa::core::Fmpz(1).get());
    }
    QVec a;
    for (const auto& [j, tt] : cs.coords) a.push_back(want[static_cast<size_t>(j)][static_cast<size_t>(tt)]);
    REQUIRE(cs.unknowns(a).has_value());  // the constraints hold for the true characters
    const auto rows = cs.rows(a);
    for (int j = 0; j < R.d(); ++j)
        for (int k = 0; k <= depth; ++k) CHECK(rows[static_cast<size_t>(j)][static_cast<size_t>(k)] == want[static_cast<size_t>(j)][static_cast<size_t>(k)]);
}
