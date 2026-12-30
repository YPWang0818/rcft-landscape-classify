// voa-admin rh run --c C [--catalogue DB] [--sdpb PATH] [--jobs 3] [--depth 30] < record
//   development options: --box FILE (a certified box, JSON [[row, t, lo, hi], ...]: no windows, and only the
//   selection with the partners is run), --resume x,y,... (the enumeration starts there), --time-limit S, --brute 1 (every point of the box
//   through the exact check, no LP: the reference set), --estimate N (N random dives
//   estimate the size of the LP-pruned tree instead of enumerating it), --orbits filter|skip (one vector per orbit
//   of Aut: `filter` enumerates everything and keeps the representatives, `skip` also prunes the prefixes that have
//   none, as the module does; the two must give the same representatives), --count-only 1 (with --box: every point
//   with non-negative integral multiplicities through the depth, counted without gluing or orbits, none kept)
// The RH bootstrap of one target end to end (lib/rh): fundamental matrix, character space, partners, certified
// box, exact selection. A development driver; the production module is rh-polar-char-sdp (engine queue).
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>

#include "catalogue/partners.hpp"
#include "core/modular_data.hpp"
#include "core/sha256.hpp"
#include "nlohmann/json.hpp"
#include "rh/rh.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/orbits.hpp"
#include "vvmf/fundamental.hpp"

using nlohmann::json;

int rh_command(int argc, char** argv) {
    try {
        if (argc < 1 || std::strcmp(argv[0], "run") != 0) {
            std::fprintf(stderr, "usage: voa-admin rh run --c C [--catalogue DB] [--sdpb PATH] [--jobs N] [--depth N] < record\n");
            return 2;
        }
        std::string c, cat = voa::catalogue::default_catalogue_path(), sdpb = "voa-sdpb";
        int jobs = 3, depth = 30;
        std::string box_file;
        std::vector<long> resume;
        double time_limit = 0;
        long estimate = 0;
        bool brute = false;
        unsigned seed = 1;
        std::string orbit_mode;
        bool count_only = false;
        for (int i = 1; i + 1 < argc; i += 2) {
            const std::string a = argv[i];
            if (a == "--c") c = argv[i + 1];
            else if (a == "--catalogue") cat = argv[i + 1];
            else if (a == "--sdpb") sdpb = argv[i + 1];
            else if (a == "--jobs") jobs = std::stoi(argv[i + 1]);
            else if (a == "--depth") depth = std::stoi(argv[i + 1]);
            else if (a == "--box") box_file = argv[i + 1];
            else if (a == "--resume") {
                std::string r = argv[i + 1];
                for (size_t q = 0; q < r.size();) {
                    const size_t e = r.find(',', q);
                    resume.push_back(std::stol(r.substr(q, e - q)));
                    q = e == std::string::npos ? r.size() : e + 1;
                }
            } else if (a == "--time-limit") time_limit = std::stod(argv[i + 1]);
            else if (a == "--estimate") estimate = std::stol(argv[i + 1]);
            else if (a == "--brute") brute = std::string(argv[i + 1]) == "1";
            else if (a == "--estimate-seed") seed = static_cast<unsigned>(std::stoul(argv[i + 1]));
            else if (a == "--orbits") orbit_mode = argv[i + 1];
            else if (a == "--count-only") count_only = std::string(argv[i + 1]) == "1";
        }
        const json rec = json::parse(std::cin);
        const auto md = voa::core::modular_data_from_normalised(rec);
        const voa::core::Fmpq cc(c);
        const auto R = voa::vvmf::reduced_from_modular(md, rec.at("n_selfdual").get<int>(), rec.at("n_pairs").get<int>(), cc);
        const auto fm = voa::vvmf::fundamental_matrix(R);
        if (!fm.ok()) throw std::runtime_error("no fundamental matrix: " + fm.failure);
        const auto cs = voa::vvmf::character_space(fm, R.Delta(), depth);
        auto log = [](const std::string& m) { std::fprintf(stderr, "  %s\n", m.c_str()); };
        std::fprintf(stderr, "Lambda %s, %zu coordinates, %zu constraints\n", fm.to_json().at("Lambda").dump().c_str(), cs.coords.size(), cs.C.size());
        voa::engine::Db db(cat, voa::engine::Db::Mode::read_only);
        auto partners = voa::catalogue::find_partners(db, md, cc);
        if (count_only) partners.clear();  // the admissible count is taken before gluing
        for (const auto& p : partners) std::fprintf(stderr, "partner %s at c~ = %s\n", p.names[0].c_str(), p.c.str().c_str());
        voa::rh::BoxOptions bo;
        bo.jobs = jobs;
        bo.sdpb = sdpb;
        bo.log = log;
        const auto pre = voa::rh::presolve(cs);
        if (pre.status == "empty") {
            std::fprintf(stderr, "empty space: %s\n", pre.reason.c_str());
            std::cout << json{{"box", json::array()}, {"positive", 0}, {"glued", 0}, {"points", json::array()}, {"complete", true},
                              {"empty", pre.reason}}
                             .dump() << "\n";
            return 0;
        }
        for (const auto& [k, v] : pre.fixed) std::fprintf(stderr, "fixed by the constraints: a(%d,%d) = %ld\n", k.first, k.second, v.first);
        if (!box_file.empty()) {  // a given box: the selection with the partners only, with its timing
            std::ifstream bin(box_file);
            voa::rh::Box gb;
            for (const auto& x : json::parse(bin))  // hi null: an open side (closed by rh::lp_box in count-only mode)
                gb[{x[0].get<int>(), x[1].get<int>()}] = {x[2].get<long>(), x[3].is_null() ? std::nullopt : std::optional<long>(x[3].get<long>())};
            voa::catalogue::GlueTarget shape;
            shape.h = R.h;
            shape.n_selfdual = rec.at("n_selfdual").get<int>();
            shape.n_pairs = rec.at("n_pairs").get<int>();
            if (rec.contains("automorphisms"))
                for (const auto& s : rec.at("automorphisms")) shape.automorphisms.push_back(s.get<std::vector<int>>());
            voa::rh::SelectOptions so;
            so.depth = depth;
            so.log = log;
            so.resume = resume;
            so.time_limit_s = time_limit;
            so.estimate_dives = estimate;
            so.estimate_seed = seed;
            so.keep_points = false;
            so.cap = 1L << 62;
            if (count_only) {  // schema 6: the admissible count of the box (every point, no orbits,
                               // no gluing, nothing kept): `positive` = the points with integral, non-negative
                               // multiplicities through the depth
                bool open = false;
                for (const auto& k : cs.coords) open = open || !gb.count(k) || !gb.at(k).second;
                if (open) {  // the stored box is the certified one: close its open sides as the module does (rh::lp_box)
                    const auto lb = voa::rh::lp_box(cs, gb, depth);
                    for (const auto& m : lb.notes) std::fprintf(stderr, "%s\n", m.c_str());
                    if (lb.status == "empty") {
                        std::cout << json{{"positive", 0}, {"depth", depth}, {"complete", true}, {"empty", "exact LP"}}.dump() << "\n";
                        return 0;
                    }
                    gb = lb.box;
                    for (const auto& k : cs.coords)
                        if (!gb.count(k) || !gb.at(k).second) throw std::runtime_error("count-only: the exact LP leaves a side unbounded");
                }
                if (cs.coords.empty()) {  // no free coordinate: one character, which select keeps unchecked; check it here
                    const voa::rh::ExactCheck ok(cs, partners, shape, depth, so.glue_depth);
                    std::cout << json{{"positive", ok(std::vector<long>{}) ? 1 : 0}, {"depth", depth}, {"complete", true}, {"stopped", ""},
                                      {"closed_by_lp", false}, {"single_point", true}}
                                     .dump()
                              << "\n";
                    return 0;
                }
                const auto sel = voa::rh::select(cs, gb, partners, shape, so);
                std::cout << json{{"positive", sel.n_positive}, {"depth", depth}, {"complete", sel.complete}, {"stopped", sel.stopped},
                                  {"closed_by_lp", open},
                                  {"lp_nodes", sel.lp_nodes}, {"exact_calls", sel.exact_calls}, {"seconds", sel.seconds}}
                                 .dump()
                          << "\n";
                return 0;
            }
            if (brute) {  // every point of the box through the exact check alone (no LP): the reference set
                const voa::rh::ExactCheck ok(cs, partners, shape, depth, so.glue_depth);
                std::vector<std::pair<long, long>> r;
                for (const auto& k : cs.coords) r.push_back({gb.at(k).first, *gb.at(k).second});
                std::vector<long> a(r.size());
                for (size_t i = 0; i < r.size(); ++i) a[i] = r[i].first;
                json pts = json::array();
                long n = 0;
                for (bool more = !r.empty(); more;) {
                    ++n;
                    if (ok(a)) pts.push_back(a);
                    size_t i = r.size();
                    while (i-- > 0) {
                        if (++a[i] <= r[i].second) break;
                        a[i] = r[i].first;
                        if (i == 0) more = false;
                    }
                }
                std::cout << json{{"brute_points", n}, {"glued", pts.size()}, {"points_sha", voa::core::sha256_hex(pts.dump())}}.dump() << "\n";
                return 0;
            }
            so.keep_points = true;
            const voa::vvmf::OrbitMaps orbits = voa::vvmf::orbit_maps(shape.automorphisms, shape.n_selfdual, shape.n_pairs, cs.coords);
            const voa::vvmf::PrefixTest prefix_test(orbits);
            if (orbit_mode == "skip" && !prefix_test.trivial())
                so.skip_prefix = [&](const std::vector<long>& f) { return prefix_test.has_no_representative(f); };
            const auto sel = voa::rh::select(cs, gb, partners, shape, so);
            if (!orbit_mode.empty()) {  // the representatives among the points, with their orbit sizes
                json reps = json::array();
                long members = 0;
                for (const auto& a : sel.points) {
                    if (!voa::vvmf::is_orbit_representative(orbits, a)) continue;
                    const long size = voa::vvmf::orbit_of(orbits, a).size;
                    members += size;
                    reps.push_back({a, size});
                }
                std::cout << json{{"orbits", orbit_mode}, {"maps", orbits.maps.size()}, {"points", sel.n_points}, {"representatives", reps.size()},
                                  {"orbit_members", members}, {"representatives_sha", voa::core::sha256_hex(reps.dump())},
                                  {"complete", sel.complete}, {"stopped", sel.stopped}, {"next", sel.next}, {"lp_nodes", sel.lp_nodes},
                                  {"exact_calls", sel.exact_calls}, {"skipped_prefixes", sel.skipped_prefixes}, {"seconds", sel.seconds}}
                                 .dump()
                          << "\n";
                return 0;
            }
            std::cout << json{{"glued", sel.n_points}, {"complete", sel.complete}, {"stopped", sel.stopped}, {"lp_nodes", sel.lp_nodes},
                              {"lp_solves", sel.lp_solves}, {"lp_seconds", sel.lp_seconds}, {"exact_calls", sel.exact_calls},
                              {"exact_seconds", sel.exact_seconds}, {"seconds", sel.seconds}, {"positive", sel.n_positive},
                              {"glue_seconds", sel.glue_seconds},
                              {"est_nodes", sel.est_nodes}, {"est_leaves", sel.est_leaves}, {"est_leaves_rel_err", sel.est_leaves_rel_err},
                              {"est_accepted", sel.est_accepted}, {"est_before_resume", sel.est_before_resume},
                              {"points_sha", voa::core::sha256_hex(json(sel.points).dump())}}
                             .dump()
                      << "\n";
            return 0;
        }
        auto box = voa::rh::certified_box(R, cs.coords, pre.fixed, bo);
        if (box.status != "ok") throw std::runtime_error("box: " + box.status);
        const auto lb = voa::rh::lp_box(cs, box.box, depth);
        for (const auto& m : lb.notes) std::fprintf(stderr, "%s\n", m.c_str());
        if (lb.status == "empty") {
            std::cout << json{{"box", json::array()}, {"positive", 0}, {"glued", 0}, {"points", json::array()}, {"complete", true},
                              {"empty", "exact LP"}}
                             .dump()
                      << "\n";
            return 0;
        }
        box.box = lb.box;
        voa::catalogue::GlueTarget shape;
        shape.h = R.h;
        shape.n_selfdual = rec.at("n_selfdual").get<int>();
        shape.n_pairs = rec.at("n_pairs").get<int>();
        if (rec.contains("automorphisms"))
            for (const auto& s : rec.at("automorphisms")) shape.automorphisms.push_back(s.get<std::vector<int>>());
        voa::rh::SelectOptions so;
        so.depth = depth;
        so.log = log;
        const auto sel0 = voa::rh::select(cs, box.box, {}, shape, so);
        const auto sel = voa::rh::select(cs, box.box, partners, shape, so);
        json bx = json::array();
        for (const auto& [k, v] : box.box) bx.push_back({k.first, k.second, v.first, v.second ? json(*v.second) : json()});
        std::cout << json{{"box", bx}, {"positive", sel0.points.size()}, {"glued", sel.points.size()}, {"points", sel.points},
                          {"complete", sel.complete}, {"lp_nodes", sel.lp_nodes}, {"windows", box.windows.size()}}
                         .dump()
                  << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin rh: %s\n", e.what());
        return 1;
    }
}

// voa-admin polar run --c C [--catalogue DB] [--sdpb PATH] [--jobs 3] [--delta-max 1] [--M 9] [--max-nodes N] [--assign i,n=v ...] < record
// The polar-SDP search of one target (lib/polar): development driver; production is the polar-char-sdp module.
#include "polar/search.hpp"

int polar_command(int argc, char** argv) {
    try {
        if (argc < 1 || std::strcmp(argv[0], "run") != 0) {
            std::fprintf(stderr, "usage: voa-admin polar run --c C [--catalogue DB] [--sdpb PATH] [--jobs N] [--delta-max D] < record\n");
            return 2;
        }
        std::string c, cat = voa::catalogue::default_catalogue_path();
        voa::polar::SearchOptions so;
        for (int i = 1; i + 1 < argc; i += 2) {
            const std::string a = argv[i];
            if (a == "--c") c = argv[i + 1];
            else if (a == "--catalogue") cat = argv[i + 1];
            else if (a == "--sdpb") so.sdpb = argv[i + 1];
            else if (a == "--jobs") so.jobs = std::stoi(argv[i + 1]);
            else if (a == "--delta-max") so.delta_max = argv[i + 1];
            else if (a == "--M") so.M_start = std::stoi(argv[i + 1]);
            else if (a == "--max-nodes") so.max_nodes = std::stol(argv[i + 1]);
            else if (a == "--assign") {  // i,n=v: a fixed region (repeatable)
                int bi, bn;
                long v;
                if (std::sscanf(argv[i + 1], "%d,%d=%ld", &bi, &bn, &v) != 3) throw std::runtime_error("--assign i,n=v");
                so.root[{bi, bn}] = v;
            }
        }
        const json rec = json::parse(std::cin);
        const auto md = voa::core::modular_data_from_normalised(rec);
        const voa::core::Fmpq cc(c);
        const auto R = voa::vvmf::reduced_from_modular(md, rec.at("n_selfdual").get<int>(), rec.at("n_pairs").get<int>(), cc,
                                                       static_cast<slong>(so.precision));
        const auto fm = voa::vvmf::fundamental_matrix(R);
        if (!fm.ok()) throw std::runtime_error("no fundamental matrix: " + fm.failure);
        const auto cs = voa::vvmf::character_space(fm, R.Delta(), 30);
        voa::engine::Db db(cat, voa::engine::Db::Mode::read_only);
        const auto partners = voa::catalogue::find_partners(db, md, cc);
        for (const auto& p : partners) std::fprintf(stderr, "partner %s at c~ = %s\n", p.names[0].c_str(), p.c.str().c_str());
        voa::catalogue::GlueTarget shape;
        shape.h = R.h;
        shape.n_selfdual = rec.at("n_selfdual").get<int>();
        shape.n_pairs = rec.at("n_pairs").get<int>();
        if (rec.contains("automorphisms"))
            for (const auto& s : rec.at("automorphisms")) shape.automorphisms.push_back(s.get<std::vector<int>>());
        const voa::rh::ExactCheck exact(cs, partners, shape, 30, 6);
        std::vector<std::vector<long>> leaves;
        so.on_leaf = [&](const std::vector<long>& a) { leaves.push_back(a); };
        so.log = [](const std::string& m) { std::fprintf(stderr, "  %s\n", m.c_str()); };
        voa::polar::SearchState st;
        const auto r = voa::polar::search(R, cs, exact, st, so);
        std::cout << json{{"status", r.status}, {"leaves", leaves.size()}, {"points", leaves}, {"state", st.to_json()}}.dump() << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin polar: %s\n", e.what());
        return 1;
    }
}
