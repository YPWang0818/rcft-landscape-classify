#include <cstdlib>
#include <fstream>

#include "core/modular_data.hpp"
#include "doctest/doctest.h"

using namespace voa::core;
using nlohmann::json;

namespace {
json sample() {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/atlas/sample.json");
    REQUIRE(in.good());
    return json::parse(in).at("records");
}
}  // namespace

TEST_CASE("modular data: Fibonacci (B02-00000) parses exactly") {
    const json recs = sample();
    const json& fib = recs.at(0);
    REQUIRE(fib.at("id") == "B02-00000");
    const ModularData md = modular_data_from_atlas(fib);
    CHECK(md.rank == 2);
    CHECK(md.N() == 5);
    CHECK(md.h[1] == Fmpq(3, 5));
    CHECK(md.c_mod8 == Fmpq(26, 5));
    const Cyclo phi = md.d(1);
    CHECK(phi * phi == phi + Cyclo(md.K, 1L));  // the golden ratio
    CHECK(md.D2() == Cyclo(md.K, 2L) + phi);    // D^2 = 1 + φ^2 = 2 + φ
}

TEST_CASE("modular data: every sampled Atlas record passes every exact check") {
    for (const json& rec : sample()) {
        CAPTURE(rec.at("id").get<std::string>());
        const ModularData md = modular_data_from_atlas(rec);
        const FusionRules f = fusion_from_atlas(rec, md.rank);
        const ValidationReport rep = validate(md, f, rec);
        CHECK_MESSAGE(rep.ok(), rep.to_json().dump());
    }
}

TEST_CASE("modular data: Verlinde from S equals the Atlas fusion rules (ranks <= 3)") {
    for (const json& rec : sample()) {
        if (rec.at("identifiers").at("rank").get<int>() > 3) continue;
        CAPTURE(rec.at("id").get<std::string>());
        const ModularData md = modular_data_from_atlas(rec);
        CHECK(verlinde(md).N == fusion_from_atlas(rec, md.rank).N);
    }
}

TEST_CASE("modular data: the mirror (conjugate twists) is valid modular data with c -> -c") {
    json mirror = sample().at(0);
    mirror["modularData"]["T"][1] = "E(2/5)";
    mirror["identifiers"]["centralCharge"] = "14/5";  // -26/5 mod 8
    const ModularData md = modular_data_from_atlas(mirror);
    CHECK(validate(md, fusion_from_atlas(mirror, md.rank), mirror).ok());
}

TEST_CASE("modular data: corrupted data fail the right check") {
    const json recs = sample();
    json bad_c = recs.at(0);
    bad_c["identifiers"]["centralCharge"] = "6/5";  // off by 4 from 26/5
    {
        const ModularData md = modular_data_from_atlas(bad_c);
        const auto rep = validate(md, fusion_from_atlas(bad_c, md.rank), bad_c).to_json();
        CHECK_FALSE(rep.at("checks").at("gauss_sum_c_mod8").get<bool>());
    }
    // E(2/5) would be the mirror Fibonacci category (valid); E(1/5) is the twist of the Galois conjugate,
    // whose S has -1/φ instead of φ, so it does not fit this S.
    json bad_t = recs.at(0);
    bad_t["modularData"]["T"][1] = "E(1/5)";
    {
        const ModularData md = modular_data_from_atlas(bad_t);
        const auto rep = validate(md, fusion_from_atlas(bad_t, md.rank), bad_t).to_json();
        CHECK_FALSE(rep.at("checks").at("ST_cubed").get<bool>());
    }
    json bad_n = recs.at(0);
    bad_n["fusionRules"]["lifts"][0]["coefficients"] = json::parse("[[0,0,0,1],[0,1,1,1],[1,1,0,1],[1,1,1,2]]");
    {
        const ModularData md = modular_data_from_atlas(bad_n);
        const auto rep = validate(md, fusion_from_atlas(bad_n, md.rank), bad_n).to_json();
        CHECK_FALSE(rep.at("checks").at("fusion_verlinde").get<bool>());
    }
}
