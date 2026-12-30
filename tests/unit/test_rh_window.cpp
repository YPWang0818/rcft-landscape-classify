#include <flint/arb.h>

#include <cstdlib>
#include <fstream>

#include "doctest/doctest.h"
#include "sdp/rh_window.hpp"

using namespace voa::sdp;
using nlohmann::json;
using voa::core::Fmpq;

namespace {
json fixture() {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/sdpb/rh-window-B03-00019-c33o2-15-16.json");
    REQUIRE(in.good());
    return json::parse(in);
}
// max |a - b| / max(1, |b|) over two equally shaped JSON trees of decimal strings
double maxdiff(const json& a, const json& b) {
    if (a.is_string() && b.is_string()) {
        arb_t x, y;
        arb_init(x);
        arb_init(y);
        arb_set_str(x, a.get<std::string>().c_str(), 900);
        arb_set_str(y, b.get<std::string>().c_str(), 900);
        arb_sub(x, x, y, 900);
        arb_abs(x, x);
        arb_abs(y, y);
        if (arf_cmp_si(arb_midref(y), 1) > 0) arb_div(x, x, y, 900);
        const double d = arf_get_d(arb_midref(x), ARF_RND_UP);
        arb_clear(x);
        arb_clear(y);
        return d;
    }
    if (a.is_array() && b.is_array()) {
        if (a.size() != b.size()) return 1e300;
        double m = 0;
        for (size_t i = 0; i < a.size(); ++i) m = std::max(m, maxdiff(a[i], b[i]));
        return m;
    }
    if (a.is_object() && b.is_object()) {
        double m = 0;
        for (const char* k : {"constant", "base"})
            if (a.contains(k)) m = std::max(m, maxdiff(a.at(k), b.at(k)));
        if (a.contains("polynomials")) m = std::max(m, maxdiff(a.at("polynomials"), b.at("polynomials")));
        if (a.contains("prefactor")) m = std::max(m, maxdiff(a.at("prefactor"), b.at("prefactor")));
        return m;
    }
    return a == b ? 0 : 1e300;
}
}  // namespace

TEST_CASE("rh window: the pass-1 PMP equals the reference one (B03-00019@33/2, rung 15,16)") {
    const json g = fixture();
    const auto R = voa::vvmf::reduced_from_spec(g.at("reduced"));
    const RhWindows W(R, {g.at("rung")[0].get<int>(), g.at("rung")[1].get<int>()});
    for (const auto& w : g.at("windows")) {
        const Coord t{w.at("target")[0].get<int>(), w.at("target")[1].get<int>()};
        CAPTURE(w.at("side").get<std::string>());
        const json want = w.at("solves")[0].at("pmp");
        const json got = W.pass1_pmp({}, {}, t, w.at("side").get<std::string>());
        CHECK(got.at("objective").size() == want.at("objective").size());
        CHECK(got.at("matrices").size() == want.at("matrices").size());
        CHECK(maxdiff(got.at("objective"), want.at("objective")) < 1e-150);
        CHECK(maxdiff(got.at("normalization"), want.at("normalization")) < 1e-150);
        CHECK(maxdiff(got.at("matrices"), want.at("matrices")) < 1e-150);
    }
}

TEST_CASE("rh window: Sturm count of positive roots") {
    CHECK(sturm_positive_roots({Fmpq(2), Fmpq(-3), Fmpq(1)}) == 2);   // (x-1)(x-2)
    CHECK(sturm_positive_roots({Fmpq(2), Fmpq(3), Fmpq(1)}) == 0);    // (x+1)(x+2)
    CHECK(sturm_positive_roots({Fmpq(-1), Fmpq(0), Fmpq(1)}) == 1);   // x^2 - 1
    CHECK(sturm_positive_roots({Fmpq(1), Fmpq(-2), Fmpq(1)}) == 1);   // (x-1)^2, square-free part
    CHECK(sturm_positive_roots({Fmpq(5)}) == 0);
}
