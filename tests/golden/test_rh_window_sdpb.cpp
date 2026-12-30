// The native RH windows, solved by voa-sdpb and certified natively, against the reference windows of B03-00019 at
// c = 33/2 (rung 15,16; tests/golden/sdpb/rh-window-B03-00019-c33o2-15-16.json): same status, same claim.
#include <cstdlib>
#include <fstream>

#include "doctest/doctest.h"
#include "sdp/rh_window.hpp"

using nlohmann::json;

TEST_CASE("native RH windows = reference (B03-00019@33/2, rung 15,16): status and certified claim") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/sdpb/rh-window-B03-00019-c33o2-15-16.json");
    REQUIRE(in.good());
    const json g = json::parse(in);
    const auto R = voa::vvmf::reduced_from_spec(g.at("reduced"));
    const voa::sdp::RhWindows W(R, {g.at("rung")[0].get<int>(), g.at("rung")[1].get<int>()});
    voa::sdp::SdpbProcessOptions po;
    const char* exe = std::getenv("VOA_SDPB");
    po.executable = exe ? exe : "voa-sdpb";
    voa::sdp::SdpbProcess proc(po);
    for (const auto& w : g.at("windows")) {
        const voa::sdp::Coord t{w.at("target")[0].get<int>(), w.at("target")[1].get<int>()};
        const auto r = W.window(proc, {}, {}, t, w.at("side").get<std::string>(), 1800);
        CAPTURE(r.to_json().dump());
        const json& want = w.at("result");
        CHECK(r.status == want.at("status").get<std::string>());
        if (want.at("status") == "verified") CHECK(r.claim == want.at("claim").get<long>());
        MESSAGE("window " << r.to_json().dump());
    }
}
