#include "polar/search.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <memory>
#include <set>
#include <stdexcept>
#include <thread>

namespace voa::polar {

using core::Fmpq;
using core::Fmpz;
using nlohmann::json;

namespace {

Fmpq h_plus_n(const vvmf::ReducedData& R, const Coord& c) { return R.h[static_cast<size_t>(c.first)] + Fmpq(c.second); }

json assignment_json(const Assignment& a) {
    json j = json::array();
    for (const auto& [c, v] : a) j.push_back({c.first, c.second, v});
    return j;
}
Assignment assignment_from(const json& j) {
    Assignment a;
    for (const auto& x : j) a[{x[0].get<int>(), x[1].get<int>()}] = x[2].get<long>();
    return a;
}

}  // namespace

json SearchState::to_json() const {
    json st = json::array();
    for (const auto& n : stack) {
        json kn = json::array();
        for (const auto& [c, v] : n.known) kn.push_back({c.first, c.second, v.first, v.second ? json(*v.second) : json()});
        st.push_back({{"assigned", assignment_json(n.assigned)}, {"M", n.M}, {"known", kn}, {"depth", n.depth}});
    }
    return {{"stack", st}, {"started", started}, {"nodes", nodes}, {"leaves", leaves}, {"rejected", rejected},
            {"solves", solves}, {"actions", actions}, {"unresolved", unresolved}, {"profile", profile}};
}

SearchState SearchState::from_json(const json& j) {
    SearchState s;
    for (const auto& n : j.at("stack")) {
        Node nd;
        nd.assigned = assignment_from(n.at("assigned"));
        nd.M = n.at("M").get<int>();
        nd.depth = n.at("depth").get<int>();
        for (const auto& x : n.at("known"))
            nd.known[{x[0].get<int>(), x[1].get<int>()}] = {x[2].get<long>(), x[3].is_null() ? std::nullopt : std::optional<long>(x[3].get<long>())};
        s.stack.push_back(std::move(nd));
    }
    s.started = j.at("started").get<bool>();
    s.nodes = j.at("nodes").get<long>();
    s.leaves = j.at("leaves").get<long>();
    s.rejected = j.at("rejected").get<long>();
    s.solves = j.at("solves").get<long>();
    s.actions = j.at("actions").get<std::map<std::string, long>>();
    s.unresolved = j.at("unresolved").get<long>();
    s.profile = j.value("profile", json::object());
    return s;
}

std::vector<Coord> window_blocks(const vvmf::ReducedData& R, const std::string& delta_max) {
    Fmpq dmax(delta_max);
    const Fmpq polar = R.c / Fmpq(24);  // every searched entry must be in the window
    if (dmax < polar) dmax = polar;
    std::vector<Coord> out;
    for (int i = 0; i < R.d(); ++i)
        for (int n = 0; !(dmax < h_plus_n(R, {i, n})); ++n) out.push_back({i, n});
    std::stable_sort(out.begin(), out.end(), [&](const Coord& a, const Coord& b) {
        const Fmpq ha = h_plus_n(R, a), hb = h_plus_n(R, b);
        if (ha != hb) return ha < hb;
        return a.first < b.first;
    });
    return out;
}

std::vector<Coord> searched_blocks(const vvmf::ReducedData& R, const std::vector<Coord>& window) {
    std::vector<Coord> out;
    for (const auto& c : window)
        if (!(R.c / Fmpq(24) < h_plus_n(R, c))) out.push_back(c);
    return out;
}

std::vector<long> coordinates(const vvmf::CharacterSpace& cs, const Assignment& b) {
    // multiplicities of a row -> state counts: undo the vacuum's (1 - q), then multiply by the partitions
    std::vector<long> a;
    for (const auto& [j, t] : cs.coords) {
        std::vector<Fmpz> m(static_cast<size_t>(t) + 1);
        for (int u = 0; u <= t; ++u) {
            const auto it = b.find({j, u});
            const long v = (j == 0 && u == 0) ? 1 : (it == b.end() ? 0 : it->second);
            m[static_cast<size_t>(u)] = Fmpz(v);
        }
        if (j == 0 && t >= 1) fmpz_sub(m[1].get(), m[1].get(), m[0].get());
        // partitions p(0..t)
        std::vector<Fmpz> p(static_cast<size_t>(t) + 1);
        fmpz_one(p[0].get());
        for (int k = 1; k <= t; ++k)
            for (int n = k; n <= t; ++n) fmpz_add(p[static_cast<size_t>(n)].get(), p[static_cast<size_t>(n)].get(), p[static_cast<size_t>(n - k)].get());
        Fmpz s;
        for (int u = 0; u <= t; ++u) fmpz_addmul(s.get(), m[static_cast<size_t>(u)].get(), p[static_cast<size_t>(t - u)].get());
        a.push_back(fmpz_get_si(s.get()));
    }
    return a;
}

SearchResult search(const vvmf::ReducedData& R, const vvmf::CharacterSpace& cs, const rh::ExactCheck& exact,
                    SearchState& st, const SearchOptions& opt) {
    SearchResult res;
    auto log = [&](const std::string& m) {
        if (opt.log) opt.log(m);
    };
    const auto window = window_blocks(R, opt.delta_max);
    const auto searched = searched_blocks(R, window);
    {  // the searched blocks are (0, 0) and the coordinates of the character space
        std::set<Coord> a(searched.begin(), searched.end()), b(cs.coords.begin(), cs.coords.end());
        a.erase({0, 0});
        if (a != b) throw std::logic_error("polar search: the searched blocks are not the coordinates of the character space");
        for (const auto& [blk, v] : opt.root)
            if (!a.count(blk) || blk == Coord{0, 0} || v < 0) throw std::invalid_argument("polar search: the root region assigns a block that is not searched");
    }
    std::map<Coord, size_t> order;
    for (size_t k = 0; k < window.size(); ++k) order[window[k]] = k;
    std::map<int, std::unique_ptr<sdp::PolarSdp>> programs;
    auto prog = [&](int M) -> const sdp::PolarSdp& {
        auto it = programs.find(M);
        if (it == programs.end()) {
            sdp::PolarSdpOptions po;
            po.M = M;
            po.hybrid_T = opt.hybrid_T;
            po.precision = opt.precision;
            po.solver = opt.solver;
            po.timeout_s = opt.timeout_s;
            it = programs.emplace(M, std::make_unique<sdp::PolarSdp>(R, window, po)).first;
        }
        return *it->second;
    };
    // one voa-sdpb child per job
    std::vector<std::unique_ptr<sdp::SdpbProcess>> procs;
    for (int k = 0; k < std::max(1, opt.jobs); ++k) {
        sdp::SdpbProcessOptions po;
        po.executable = opt.sdpb;
        po.precision = opt.precision;
        procs.push_back(std::make_unique<sdp::SdpbProcess>(po));
    }
    auto stop = [&](bool boundary) { return opt.should_stop && opt.should_stop(boundary); };
    if (!st.started) {
        st.stack.push_back(Node{opt.root, opt.M_start, {}, 0});
        st.started = true;
    }
    auto count_solves = [&] {
        long s = 0;
        for (const auto& [M, p] : programs) s += p->n_solves();
        return s;
    };
    const long solves0 = st.solves;
    using clk = std::chrono::steady_clock;
    const auto t_start = clk::now();
    auto secs = [](clk::time_point t0) { return std::chrono::duration<double>(clk::now() - t0).count(); };
    if (!st.profile.is_object()) st.profile = json::object();
    auto phase = [&](const char* name, clk::time_point t0) {
        json& p = st.profile["phases"][name];
        if (!p.is_object()) p = json::object();
        p["n"] = p.value("n", 0L) + 1;
        p["wall_s"] = p.value("wall_s", 0.0) + secs(t0);
    };
    auto finish = [&](const std::string& status) {
        st.solves = solves0 + count_solves();
        st.profile["wall_s"] = st.profile.value("wall_s", 0.0) + secs(t_start);
        st.profile["jobs"] = static_cast<long>(procs.size());
        for (const auto& [M, p] : programs)
            for (const auto& [kind, x] : p->stats()) {
                json& q = st.profile["programs"][std::to_string(M)][kind];
                if (!q.is_object()) q = json::object();
                q["n"] = q.value("n", 0L) + x.n;
                q["seconds"] = q.value("seconds", 0.0) + x.seconds;
                q["iterations"] = q.value("iterations", 0L) + x.iterations;
            }
        res.status = status;
        return res;
    };
    while (!st.stack.empty()) {
        if (stop(true)) return finish("stopped");
        if (st.nodes >= opt.max_nodes) return finish("max_nodes");
        Node node = st.stack.back();
        st.stack.pop_back();
        const Node original = node;
        ++st.nodes;
        if (st.nodes % 25 == 0)
            log("progress: " + std::to_string(st.nodes) + " nodes, " + std::to_string(st.leaves) + " leaves, " +
                std::to_string(st.stack.size()) + " on the stack, " + std::to_string(solves0 + count_solves()) + " solves, " +
                std::to_string(static_cast<long>(secs(t_start))) + " s");
        // root exclusion
        if (node.depth == 0 && opt.exclusion_at_root && node.assigned.empty()) {
            sdp::SolveOutcome death;
            const auto t0 = clk::now();
            const auto ex = prog(node.M).exclusion(*procs[0], {}, &death);
            phase("exclusion", t0);
            if (ex == sdp::ExclusionOutcome::resource) {
                st.stack.push_back(original);
                res.death = death;
                return finish("resource");
            }
            if (ex == sdp::ExclusionOutcome::excluded) {
                ++st.actions["excluded"];
                log("root excluded: no character vector");
                continue;
            }
        }
        bool done = false;
        while (!done) {
            // polar complete: the exact leaf
            bool complete = true;
            for (const auto& c : searched)
                if (c != Coord{0, 0} && !node.assigned.count(c)) complete = false;
            if (complete) {
                const auto a = coordinates(cs, node.assigned);
                const auto t0 = clk::now();
                const bool accepted = exact(a);
                phase("leaf", t0);
                if (accepted) {
                    ++st.leaves;
                    ++st.actions["leaf"];
                    if (opt.on_leaf) opt.on_leaf(a);
                } else {
                    ++st.rejected;
                    ++st.actions["leaf_rejected"];
                }
                break;
            }
            // the frontier
            std::vector<Coord> frontier;
            for (int i = 0; i < R.d(); ++i)
                for (const auto& c : searched)
                    if (c.first == i && c != Coord{0, 0} && !node.assigned.count(c)) {
                        frontier.push_back(c);
                        break;
                    }
            std::sort(frontier.begin(), frontier.end(), [&](const Coord& a, const Coord& b) { return order[a] < order[b]; });
            // intervals in parallel
            std::vector<sdp::Interval> iv(frontier.size());
            {
                const auto t0 = clk::now();
                std::atomic<size_t> next{0};
                std::vector<std::thread> pool;
                const auto& P = prog(node.M);
                for (size_t w = 0; w < std::min(procs.size(), frontier.size()); ++w)
                    pool.emplace_back([&, w] {
                        for (size_t k = next++; k < frontier.size(); k = next++) {
                            const auto kn = node.known.find(frontier[k]);
                            const long kl = kn == node.known.end() ? 0 : kn->second.first;
                            const std::optional<long> ku = kn == node.known.end() ? std::nullopt : kn->second.second;
                            iv[k] = P.interval(*procs[w], node.assigned, frontier[k], kl, ku);
                        }
                    });
                for (auto& t : pool) t.join();
                phase("frontier", t0);
            }
            bool resource = false, pruned = false;
            for (size_t k = 0; k < frontier.size(); ++k) {
                if (iv[k].resource) {
                    resource = true;
                    res.death = iv[k].death;
                }
                if (iv[k].certificate) pruned = true;
            }
            if (resource) {
                st.stack.push_back(original);
                return finish("resource");
            }
            if (pruned) {
                ++st.actions["pruned_certificate"];
                break;
            }
            bool empty = false;
            for (size_t k = 0; k < frontier.size(); ++k) {
                if (iv[k].empty()) empty = true;
                auto& kn = node.known[frontier[k]];  // inherited bounds, monotone
                kn.first = std::max(kn.first, iv[k].l);
                if (iv[k].u) kn.second = kn.second ? std::min(*kn.second, *iv[k].u) : *iv[k].u;
            }
            if (empty) {
                ++st.actions["pruned_empty"];
                break;
            }
            // forced values
            bool forced = false;
            for (size_t k = 0; k < frontier.size(); ++k)
                if (iv[k].count() && *iv[k].count() == 1) {
                    node.assigned[frontier[k]] = iv[k].l;
                    forced = true;
                }
            if (forced) continue;
            if (stop(false)) {
                st.stack.push_back(original);
                return finish("stopped");
            }
            // fail-first choice
            size_t best = 0;
            auto key = [&](size_t k) {
                const auto c = iv[k].count();
                return std::make_tuple(c ? 0 : 1, c ? *c : 0, order[frontier[k]]);
            };
            for (size_t k = 1; k < frontier.size(); ++k)
                if (key(k) < key(best)) best = k;
            const Coord v = frontier[best];
            sdp::Interval chosen = iv[best];
            // the last-block rule
            size_t open = 0;
            for (const auto& c : searched)
                if (c != Coord{0, 0} && !node.assigned.count(c)) ++open;
            bool branch_now = false;  // the last block, finite at M_limit: branch at once (as char_sdp_search_v2.py of the Python original)
            if (opt.last_block_at_M_limit && open == 1 && node.M < opt.M_limit) {
                const auto kn = node.known[v];
                const auto t0 = clk::now();
                const auto lb = prog(opt.M_limit).interval(*procs[0], node.assigned, v, kn.first, kn.second);
                phase("last_block", t0);
                if (lb.resource) {
                    st.stack.push_back(original);
                    res.death = lb.death;
                    return finish("resource");
                }
                if (lb.empty()) {
                    ++st.actions[lb.certificate ? "pruned_certificate" : "pruned_empty"];
                    break;
                }
                if (lb.count() && *lb.count() == 1) {
                    node.assigned[v] = lb.l;
                    continue;
                }
                if (lb.count()) {  // finite: branch at the node's own M, whatever the count (raising M cannot beat M_limit)
                    chosen = lb;
                    branch_now = true;
                }
            }
            const auto cnt = chosen.count();
            if (!branch_now && (!cnt || *cnt > opt.K)) {
                if (node.M + opt.M_step <= opt.M_limit) {
                    node.M += opt.M_step;
                    log("raise M to " + std::to_string(node.M) + " at depth " + std::to_string(node.depth));
                    continue;
                }
                if (!cnt) {
                    ++st.unresolved;
                    ++st.actions["unresolved"];
                    log("unresolved node: an unbounded interval at M_limit");
                    break;
                }
            }
            // branch: children pushed so that the smallest value is popped first
            ++st.actions["branched"];
            for (long x = *chosen.u; x >= chosen.l; --x) {
                Node ch = node;
                ch.assigned[v] = x;
                ch.depth = node.depth + 1;
                st.stack.push_back(std::move(ch));
            }
            done = true;
        }
    }
    return finish(st.unresolved ? "incomplete" : "complete");
}

}  // namespace voa::polar
