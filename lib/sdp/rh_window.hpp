#pragma once
// One certified SDP window of the RH bootstrap (Part I, Sec. 2.5; after an earlier Python implementation, rh_window.py): a proved
// integer bound on one principal coordinate under node assumptions (fixed coordinates, lower ends of the others).
// The PMPs are built in the sdpb-python shim format and solved by the voa-sdpb child (sdp/sdpb_client.hpp); the
// claim is certified independently of SDPB (Arb balls from the exact S', exact Sturm counts).
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "nlohmann/json.hpp"
#include "sdp/sdpb_client.hpp"
#include "vvmf/fundamental.hpp"

namespace voa::sdp {

using Coord = std::pair<int, int>;  // (reduced row, level)

struct Rung {
    int D, H;
};
// The ladder of the Python original: a gain climbs a rung, no gain stops that side.
const std::vector<Rung>& rh_ladder();

struct RhProblem;  // the functional's ingredients for one reduced datum at one rung (opaque)

struct WindowResult {
    Coord target{0, 0};
    std::string side;           // "upper" | "lower"
    std::string status;         // verified | no_bound | unresolved | solver | resource
    long claim = 0;             // valid when verified
    double numeric = 0;         // the SDP bound (pass 1)
    double eps = 0;             // the margin (pass 2)
    double seconds = 0;
    std::string detail;
    SolveOutcome death;         // the SDPB outcome when status == resource (a child death: requeue the job)
    nlohmann::json to_json() const;
};

class RhWindows {
public:
    RhWindows(const vvmf::ReducedData& R, Rung rung);
    ~RhWindows();
    RhWindows(const RhWindows&) = delete;
    RhWindows& operator=(const RhWindows&) = delete;

    // The pass-1 PMP of one window (for tests against the reference fixtures) and its options.
    nlohmann::json pass1_pmp(const std::map<Coord, long>& fixed, const std::map<Coord, long>& lower, Coord target,
                             const std::string& side) const;
    static nlohmann::json solver_options(size_t precision = 768);

    // One side of one coordinate at one node: a VERIFIED integer claim or a reason.
    WindowResult window(SdpbProcess& sdpb, const std::map<Coord, long>& fixed, const std::map<Coord, long>& lower,
                        Coord target, const std::string& side, double timeout_s = 3600) const;

    int vars() const;  // the number of functional coefficients

private:
    RhProblem* p_;
};

// Distinct real roots in (0, inf) of a rational polynomial (ascending coefficients), exactly (Sturm).
int sturm_positive_roots(const std::vector<core::Fmpq>& coeffs);

}  // namespace voa::sdp
