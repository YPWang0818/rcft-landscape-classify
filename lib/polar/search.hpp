#pragma once
// The polar-SDP search (Part I, Sec. 2.5; after CharSDPSearchV2 with search_part = polar of an earlier
// Python implementation). A depth-first search over the SEARCHED window entries (the polar and constant
// Virasoro multiplicities b_{i,n}, exponent h_i + n - c/24 <= 0) with SDP interval bounds at every node:
//   frontier = per row the lowest unassigned searched block; intervals (UB/LB, inherited bounds);
//   a certificate or an empty interval prunes; single values are assigned; fail-first branching, the
//   cutoff M raised by M_step while the count exceeds K (at M_limit: branch anyway; unbounded: unresolved);
//   the last-block rule (one block left: bound once at M_limit); the exclusion program at the root.
// A polar-complete node is finished EXACTLY instead of by the affine fill of the Python original: its coordinates a in the
// character space (state counts from the multiplicities) are accepted iff Xi P(a) passes rh::ExactCheck
// (constraints, integrality and non-negativity through depth, gluing with every partner). The node state is
// a plain stack of assignments (the checkpoint).
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "nlohmann/json.hpp"
#include "rh/rh.hpp"
#include "sdp/polar_sdp.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

namespace voa::polar {

using sdp::Assignment;
using sdp::Coord;

struct Node {
    Assignment assigned;                                    // searched blocks (0, 0) excluded
    int M = 9;
    std::map<Coord, std::pair<long, std::optional<long>>> known;  // inherited bounds
    int depth = 0;
};

struct SearchState {
    std::vector<Node> stack;
    bool started = false;
    long nodes = 0, leaves = 0, rejected = 0, solves = 0;
    std::map<std::string, long> actions;  // node outcomes
    long unresolved = 0;
    // profiling, accumulated across resumes: "phases" {exclusion, frontier, last_block, leaf}: {n, wall_s};
    // "programs" {M: {kind: {n, seconds, iterations}}} (SDPB time per program and solve kind); "wall_s"; "jobs"
    nlohmann::json profile = nlohmann::json::object();
    nlohmann::json to_json() const;
    static SearchState from_json(const nlohmann::json& j);
};

struct SearchOptions {
    int M_start = 9, M_step = 2, M_limit = 25, K = 8, hybrid_T = 3;
    size_t precision = 1024;
    std::string delta_max = "1";     // the window: blocks with h_i + n <= delta_max (raised to cover the polar part)
    bool exclusion_at_root = true;
    bool last_block_at_M_limit = true;
    long max_nodes = 100000;
    Assignment root;                 // a fixed region: the root node starts with these searched blocks assigned
    int jobs = 3;                    // frontier intervals in parallel (one voa-sdpb child each)
    std::string sdpb = "voa-sdpb";
    double timeout_s = 3600;
    nlohmann::json solver = nlohmann::json::object();
    std::function<void(const std::string&)> log;
    // Checked between nodes (boundary = true) and inside a node between solves (boundary = false; the node is then
    // redone on resume). A periodic checkpoint should stop only at boundaries, or a long node never finishes.
    std::function<bool(bool boundary)> should_stop;
    std::function<void(const std::vector<long>&)> on_leaf;  // an accepted coordinate vector a (cs.coords order)
};

struct SearchResult {
    std::string status;  // complete | incomplete (unresolved nodes) | stopped | max_nodes | resource
    sdp::SolveOutcome death;
};

// The window and the searched blocks of a datum (window order: (h + n, i)).
std::vector<Coord> window_blocks(const vvmf::ReducedData& R, const std::string& delta_max);
std::vector<Coord> searched_blocks(const vvmf::ReducedData& R, const std::vector<Coord>& window);

// Coordinates a (state counts at cs.coords) of a polar-complete assignment of multiplicities.
std::vector<long> coordinates(const vvmf::CharacterSpace& cs, const Assignment& b);

SearchResult search(const vvmf::ReducedData& R, const vvmf::CharacterSpace& cs, const rh::ExactCheck& exact,
                    SearchState& state, const SearchOptions& opt);

}  // namespace voa::polar
