#pragma once
// The programs of the polar-SDP search (Part I, Sec. 2.5; after an earlier Python implementation, char_sdp.py /
// char_sdp_v2.py GluedCharSDP without gluing components): for a window of blocks (i, n) and an assignment of some
// of them, the bound programs UB / LB of one target block and the exclusion program EX, on the crossing functional
// of order M shared with the RH windows. Positivity: one exact 1x1 constraint per unknown window block and per
// hybrid level (hybrid_T levels above the window), and the polynomial tail of each row above them.
//
// Outcomes follow the rules of the Python original VERBATIM (char_sdp.py): a bound is OPTIMAL (its dual objective,
// rounded with eps = max(eps_floor, eps_factor |gap|)), a CERTIFICATE (a Cholesky failure or maxComplementarity
// with dual error below 1e-20: the assignment is inconsistent), UNCONSTRAINED or UNDECIDED; a certificate is
// confirmed by a re-solve at SDPB's default start (1e20) and step (0.7). These verdicts are NOT exactly verified
// (as in the Python original; Part I, Sec. 2.5 discusses where the search trusts floats).
#include <atomic>
#include <map>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

#include "nlohmann/json.hpp"
#include "sdp/rh_window.hpp"
#include "sdp/sdpb_client.hpp"
#include "vvmf/fundamental.hpp"

namespace voa::sdp {

struct RhProblem;

enum class BoundOutcome { optimal, certificate, unconstrained, undecided, resource };

struct BoundResult {
    BoundOutcome outcome = BoundOutcome::undecided;
    double value = 0;           // OPTIMAL: U (upper) or L (lower)
    double gap = 0;             // |primal - dual objective|
    std::string first, confirmation;  // the first outcome and the confirmation kind (upheld / false_certificate / ...)
    SolveOutcome death;         // outcome resource: the SDPB child died (requeue the job)
};

struct Interval {
    long l = 0;
    std::optional<long> u;      // empty: unbounded
    bool certificate = false;   // an assignment refuted
    bool resource = false;      // an SDPB child died
    bool empty() const { return certificate || (u && *u < l); }
    std::optional<long> count() const {
        if (empty()) return 0;
        if (!u) return std::nullopt;
        return *u - l + 1;
    }
    std::optional<double> L, U;
    double eps = 0;
    bool lower_skipped = false;
    BoundResult upper, lower;
    SolveOutcome death;
    nlohmann::json to_json() const;
};

// Solve statistics of one program (profiling): per kind (bound, confirm, exclusion, exclusion_confirm).
struct SolveStats {
    long n = 0;
    double seconds = 0;
    long iterations = 0;
};

enum class ExclusionOutcome { excluded, not_excluded, undecided, resource };

struct PolarSdpOptions {
    int M = 9;
    int hybrid_T = 3;
    size_t precision = 1024;
    nlohmann::json solver = nlohmann::json::object();  // overrides of the C1 preset
    double eps_floor = 1e-6, eps_factor = 10.0;
    double cert_dual_error = 1e-20, unc_primal_error = 1e-20;
    bool confirm_certificates = true;
    double timeout_s = 3600;
};

// The C1 preset with the thresholds of the Python original (char_sdp.py).
nlohmann::json polar_solver_options(size_t precision, const nlohmann::json& overrides);

using Assignment = std::map<Coord, long>;  // (0, 0) = 1 is implicit

class PolarSdp {
public:
    // window: the blocks (i, n) of the search window (window order), (0, 0) included.
    PolarSdp(const vvmf::ReducedData& R, const std::vector<Coord>& window, const PolarSdpOptions& opt);
    ~PolarSdp();
    PolarSdp(const PolarSdp&) = delete;
    PolarSdp& operator=(const PolarSdp&) = delete;

    int M() const { return opt_.M; }
    // The bound program of one side (sigma = +1 upper, -1 lower) for a target block under an assignment.
    nlohmann::json bound_pmp(const Assignment& a, Coord target, int sigma) const;
    nlohmann::json exclusion_pmp(const Assignment& a) const;

    BoundResult bound(SdpbProcess& sdpb, const Assignment& a, Coord target, int sigma) const;
    // [l, u] of the target given the inherited bounds `known` (lower end at least known_l), as finish_interval of the Python original.
    Interval interval(SdpbProcess& sdpb, const Assignment& a, Coord target, long known_l, std::optional<long> known_u) const;
    ExclusionOutcome exclusion(SdpbProcess& sdpb, const Assignment& a, SolveOutcome* death = nullptr) const;
    long n_solves() const { return solves_; }
    std::map<std::string, SolveStats> stats() const;

private:
    json matrices(const Assignment& a, std::optional<Coord> target) const;
    std::vector<int> top_;     // the highest window level per row
    RhProblem* p_;
    PolarSdpOptions opt_;
    std::vector<Coord> window_;
    SolveOutcome timed(SdpbProcess& sdpb, const nlohmann::json& pmp, const nlohmann::json& opts, const char* kind) const;
    mutable std::atomic<long> solves_{0};
    mutable std::mutex stats_mu_;
    mutable std::map<std::string, SolveStats> stats_;
};

}  // namespace voa::sdp
