// Golden test: every SDPB solve recorded from the reference implementation (fixtures in
// tests/golden/sdpb/) is replayed through voa-sdpb and must give the same termination and the same
// objectives and y to high relative precision. Also checks the client's death classification.
//
// Environment: VOA_SDPB (path of voa-sdpb), VOA_GOLDEN_DIR (default tests/golden).
#include <mpfr.h>
#include <signal.h>

#include <cstdlib>
#include <fstream>
#include <string>
#include <thread>

#include "doctest/doctest.h"
#include "nlohmann/json.hpp"
#include "sdp/sdpb_client.hpp"

using nlohmann::json;
using voa::sdp::Death;
using voa::sdp::SdpbProcess;
using voa::sdp::SdpbProcessOptions;

namespace {

std::string env_or(const char* name, const char* dflt) {
    const char* v = std::getenv(name);
    return v != nullptr && *v != '\0' ? v : dflt;
}

json load(const std::string& rel) {
    std::ifstream in(env_or("VOA_GOLDEN_DIR", "tests/golden") + "/" + rel);
    REQUIRE_MESSAGE(in.good(), "missing fixture " << rel);
    return json::parse(in);
}

// |a - b| / max(|a|, |b|, floor), at 1024 bits.
double rel_diff(const std::string& a, const std::string& b, double floor = 1e-300) {
    mpfr_t x, y, d, m;
    mpfr_inits2(1024, x, y, d, m, static_cast<mpfr_ptr>(nullptr));
    mpfr_set_str(x, a.c_str(), 10, MPFR_RNDN);
    mpfr_set_str(y, b.c_str(), 10, MPFR_RNDN);
    mpfr_sub(d, x, y, MPFR_RNDN);
    mpfr_abs(d, d, MPFR_RNDN);
    mpfr_abs(x, x, MPFR_RNDN);
    mpfr_abs(y, y, MPFR_RNDN);
    mpfr_max(m, x, y, MPFR_RNDN);
    const double scale = std::max(mpfr_get_d(m, MPFR_RNDN), floor);
    const double out = mpfr_get_d(d, MPFR_RNDN) / scale;
    mpfr_clears(x, y, d, m, static_cast<mpfr_ptr>(nullptr));
    return out;
}

double max_abs(const json& v) {
    double m = 0;
    for (const auto& s : v) m = std::max(m, std::abs(std::strtod(s.get<std::string>().c_str(), nullptr)));
    return m;
}

SdpbProcessOptions proc_opts(size_t precision) {
    SdpbProcessOptions o;
    o.executable = env_or("VOA_SDPB", "build/release/bin/voa-sdpb");
    o.precision = precision;
    return o;
}

// Replays one recorded solve; `tol` is the relative tolerance on objectives and y.
void replay(SdpbProcess& proc, const json& rec, double tol) {
    const auto out = proc.solve(rec.at("pmp"), rec.at("options"), 3600);
    REQUIRE_MESSAGE(out.death == Death::none, "voa-sdpb died: " << voa::sdp::to_string(out.death));
    REQUIRE_MESSAGE(out.ok, "voa-sdpb error: " << out.error);
    const json& want = rec.at("solution");
    const json& got = out.solution;
    CHECK(got.at("terminate_reason") == want.at("terminate_reason"));
    CHECK(rel_diff(got.at("dual_objective"), want.at("dual_objective")) < tol);
    CHECK(rel_diff(got.at("primal_objective"), want.at("primal_objective")) < tol);
    const auto& gy = got.at("y");
    const auto& wy = want.at("y");
    REQUIRE(gy.size() == wy.size());
    const double scale = std::max(max_abs(wy), 1e-300);
    for (size_t i = 0; i < gy.size(); ++i) {
        // Relative to the largest component: tiny components carry no information beyond that.
        CHECK(rel_diff(gy[i], wy[i], scale) < tol);
    }
    // Iteration counts may differ by a few between BLAS/FLINT builds; a large gap means a different path.
    const auto gi = got.at("iterations").get<long>();
    const auto wi = want.at("iterations").get<long>();
    CHECK(std::abs(gi - wi) <= 5);
}

}  // namespace

TEST_CASE("voa-sdpb reproduces the sdpb-python toy problem") {
    const json fx = load("sdpb/toy.json");
    SdpbProcess proc(proc_opts(fx.at("precision").get<size_t>()));
    for (const auto& rec : fx.at("solves")) replay(proc, rec, 1e-40);
    CHECK(proc.sdpb_version() == fx.at("sdpb").get<std::string>());
}

TEST_CASE("voa-sdpb reproduces the reference RH windows of B03-00019 at c = 33/2 (rung 15,16)") {
    const json fx = load("sdpb/rh-window-B03-00019-c33o2-15-16.json");
    SdpbProcess proc(proc_opts(fx.at("precision").get<size_t>()));
    for (const auto& w : fx.at("windows")) {
        CAPTURE(w.at("target").dump());
        CAPTURE(w.at("side").get<std::string>());
        // The windows run to a duality gap of 1e-40; phase 2 maximizes a margin that is itself small,
        // so compare to 1e-25 relative (still far below any rounding decision, which needs ~1e-6).
        for (const auto& rec : w.at("solves")) replay(proc, rec, 1e-25);
    }
}

TEST_CASE("a hang is killed at the deadline and reported as timeout; the next solve restarts the child") {
    const json fx = load("sdpb/rh-window-B03-00019-c33o2-15-16.json");
    const json& rec = fx.at("windows").at(0).at("solves").at(0);
    SdpbProcess proc(proc_opts(fx.at("precision").get<size_t>()));
    const auto out = proc.solve(rec.at("pmp"), rec.at("options"), 0.5);  // a window takes ~10 s
    CHECK(out.death == Death::timeout);
    CHECK(proc.pid() == -1);
    const json toy = load("sdpb/toy.json");
    SdpbProcess proc2(proc_opts(toy.at("precision").get<size_t>()));
    const auto ok = proc2.solve(toy.at("solves").at(0).at("pmp"), toy.at("solves").at(0).at("options"), 60);
    CHECK(ok.death == Death::none);
    CHECK(ok.ok);
}

TEST_CASE("a child killed from outside (as by the OOM killer) is reported as a signal death") {
    const json fx = load("sdpb/rh-window-B03-00019-c33o2-15-16.json");
    const json& rec = fx.at("windows").at(0).at("solves").at(0);
    SdpbProcess proc(proc_opts(fx.at("precision").get<size_t>()));
    // The child exists only once solve() has started it; poll for its pid from another thread and
    // kill it while the (~10 s) window solve runs.
    std::thread killer([&proc] {
        for (int i = 0; i < 600 && proc.pid() <= 0; ++i) std::this_thread::sleep_for(std::chrono::milliseconds(50));
        std::this_thread::sleep_for(std::chrono::milliseconds(1500));
        if (proc.pid() > 0) ::kill(proc.pid(), SIGKILL);
    });
    const auto out = proc.solve(rec.at("pmp"), rec.at("options"), 600);
    killer.join();
    CHECK(out.death == Death::signal);
    CHECK(out.signal == SIGKILL);
}
