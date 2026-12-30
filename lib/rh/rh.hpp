#pragma once
// The RH bootstrap of one target (Part I, Sec. 2.5; after an earlier Python implementation, rh_search.py):
//   1. certified_box: every principal coordinate bounded by certified windows (lib/sdp/rh_window), climbing the
//      ladder per side (a gain climbs a rung, no gain stops the side), several windows in parallel;
//   2. select: every integer point of the box in the character-space coordinates whose Z = Ξ P(a) has integral,
//      non-negative Virasoro multiplicities through `depth` and which glues with every partner.
// A point is dropped only by an exact test or a certified bound; the LP pruning (HiGHS, widened by 1e-6) only
// orders the enumeration and skips empty ranges.
#include <atomic>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "catalogue/glue.hpp"
#include "catalogue/partners.hpp"
#include "nlohmann/json.hpp"
#include "sdp/rh_window.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

namespace voa::rh {

using sdp::Coord;
using Box = std::map<Coord, std::pair<long, std::optional<long>>>;  // [lo, hi]; hi empty = unbounded

struct BoxOptions {
    int jobs = 3;                        // windows in parallel (one voa-sdpb child each)
    std::string sdpb = "voa-sdpb";
    double window_timeout_s = 3600;
    std::function<void(const std::string&)> log;
    // Stop flag: checked between rounds; the box so far is returned with status "stopped".
    const std::atomic<bool>* stop = nullptr;
};

// The resumable state of the box search (checkpointed by the module after every round).
struct BoxState {
    Box box;
    std::map<std::pair<Coord, std::string>, size_t> rung;   // ladder index per (coordinate, side)
    std::vector<std::pair<Coord, std::string>> active;      // sides still climbing
    bool started = false;                                   // false: initialise from the coordinates
    nlohmann::json to_json() const;
    static BoxState from_json(const nlohmann::json& j);
};

struct BoxResult {
    Box box;
    std::string status;                  // ok | empty | stopped | resource
    nlohmann::json windows = nlohmann::json::array();  // every window record (rung, node, result)
    sdp::SolveOutcome death;             // status resource: the SDPB child death (requeue)
};

// The coordinates the exact constraints C a + c0 = 0 fix (presolve), solved before any
// window: the vanishing conditions of an s_j >= 2 row can fix a principal coordinate, and a window cannot bound
// a coordinate its program does not see (it ends in maxComplementarity on both sides). status "ok": `fixed`
// holds each fixed coordinate as a point domain; "empty": the constraints are inconsistent, or fix a coordinate
// at a non-integral or negative value (`reason` says which): the space has no vector.
struct Presolve {
    std::string status = "ok";
    Box fixed;
    std::string reason;
};
Presolve presolve(const vvmf::CharacterSpace& cs);
// Applies a presolve to a (possibly started) box state: fixed coordinates become point domains and leave the
// active sides. Returns false if a fixed value lies outside the domain already certified (the box is empty).
bool apply_presolve(const Presolve& pre, BoxState& state);

// The certified fallback for coordinates the windows leave unbounded (presolve): exact LPs
// over the constraints C a + c0 = 0, the box, and non-negativity of every state count and Virasoro multiplicity
// through `depth` (true of every character vector). A bound is taken only with an exactly verified dual certificate
// (lp::exact_lp); an exactly infeasible system makes the space empty. Weaker than the windows; it matters when
// the constraints tie a coordinate to the others (e.g. 3 a1 + a2 = 2), which the window programs do not see.
struct LpBox {
    std::string status = "ok";  // ok | empty
    Box box;
    std::vector<std::string> notes;
};
LpBox lp_box(const vvmf::CharacterSpace& cs, const Box& box, int depth);

// coords: the principal coordinates (row, level); start: known domains (lower ends default 0).
BoxResult certified_box(const vvmf::ReducedData& R, const std::vector<Coord>& coords, const Box& start, const BoxOptions& opt);
// Resumable form: `state` is updated after every round; on_round(state) is called then and returns false to
// stop (status "stopped", the state is the resume point).
BoxResult certified_box(const vvmf::ReducedData& R, const std::vector<Coord>& coords, BoxState& state, const BoxOptions& opt,
                        const std::function<bool(const BoxState&)>& on_round);

struct SelectOptions {
    int depth = 30;        // multiplicities checked through q^depth
    int glue_depth = 6;    // levels of the table used in gluing
    long cap = 1'000'000;  // a yield point: more points are not lost, the job is requeued (module)
    double time_limit_s = 0;
    std::function<void(const std::string&)> log;
    // Resumption: the enumeration restarts at this point (a coordinate prefix or a full vector, lexicographic in
    // the enumeration order); empty = from the start.
    std::vector<long> resume;
    // Called at every node; returning true stops the enumeration at that node (Selection::next = resume point).
    std::function<bool()> should_stop;
    // Called with each accepted point as it is found (e.g. to commit it); the point is also kept in `points`
    // unless keep_points is false.
    std::function<void(const std::vector<long>&)> on_point;
    bool keep_points = true;
    // Called with each coordinate prefix (and each full vector) before it is explored; true: no vector starting
    // with it is wanted, and the prefix is skipped without an LP or an exact check. The order of the enumeration
    // and the resume points are those of the unpruned one. Used for the orbits of Aut
    // (pruning by prefix, Part I, Sec. 2.6).
    std::function<bool(const std::vector<long>&)> skip_prefix;
    // > 0: no enumeration; this many random dives (Knuth's estimator) estimate the size of the LP-pruned tree
    // (Selection::est_nodes, est_leaves). A planning aid only.
    long estimate_dives = 0;
    unsigned estimate_seed = 1;
};

struct Selection {
    std::vector<std::vector<long>> points;  // coordinate vectors a (cs.coords order)
    long n_points = 0;
    bool complete = true;
    std::string stopped;  // "", "cap", "time limit", "stopped"
    std::vector<long> next;  // stopped: where to resume
    long lp_nodes = 0;
    long skipped_prefixes = 0;  // children not explored because of SelectOptions::skip_prefix
    double seconds = 0;
    // where the time goes: the float LP solves (two per node) and the exact checks at the leaves
    long lp_solves = 0, exact_calls = 0;
    double lp_seconds = 0, exact_seconds = 0;
    long n_positive = 0;      // leaves passing positivity and integrality (before gluing)
    double glue_seconds = 0;  // of exact_seconds
    double est_nodes = 0, est_leaves = 0, est_leaves_rel_err = 0;  // estimate_dives > 0 (rel. standard error)
    double est_accepted = 0;  // leaves passing the exact check (each dive's leaf is checked)
    double est_before_resume = 0;  // the share of the leaves before opt.resume (lexicographic), if given
};

// The exact acceptance of a coordinate vector a of the character space: the constraints C a + c0 = 0, integral and
// non-negative state counts and Virasoro multiplicities through `depth`, and gluing with every partner.
class ExactCheck {
public:
    ExactCheck(const vvmf::CharacterSpace& cs, const std::vector<catalogue::Partner>& partners,
               const catalogue::GlueTarget& shape, int depth, int glue_depth);
    ~ExactCheck();
    ExactCheck(const ExactCheck&) = delete;
    ExactCheck& operator=(const ExactCheck&) = delete;
    bool operator()(const std::vector<long>& a) const;
    struct Impl;
    const Impl& impl() const { return *impl_; }

private:
    Impl* impl_;
};

// The exact principal coordinates of a box point are cs.coords; the box is keyed by those coordinates.
Selection select(const vvmf::CharacterSpace& cs, const Box& box, const std::vector<catalogue::Partner>& partners,
                 const catalogue::GlueTarget& target_shape, const SelectOptions& opt);

}  // namespace voa::rh
