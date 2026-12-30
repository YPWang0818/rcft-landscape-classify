// voa-admin ident: simple-voa-identification from the command line (lib/ident).
//   ident vectors --c C --points FILE [--catalogue DB] [--blocks K1;K2;...] [--max-blocks N] [--max-blocks-small N]
//                 [--max-labels N] [--subgroup-cap N] [--max-constructions N]   (the search options of lib/ident)
//                 [--keep N]   (the number of groups listed and verified, default 20; every group is counted, and
//                              the result says when the list is cut: lib/ident/search.hpp)
//         the constructions with the characters of each coordinate vector of FILE (states Xi P to depth 30)
//   ident tables --c C --tables FILE [--catalogue DB]
//         FILE: a JSON list of {id, rows: [{h, w, series}]} (true weight, number of primaries, characters)
// Input on stdin: one normalised record of db/mtc.json. The candidate constructions are built once per datum.
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>

#include "catalogue/partners.hpp"
#include "core/modular_data.hpp"
#include "engine/sqlite.hpp"
#include "ident/search.hpp"
#include "mlde/mlde.hpp"
#include "nlohmann/json.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

namespace {
using nlohmann::json;
using voa::core::Fmpq;
using voa::core::Fmpz;
Fmpq jq(const json& x) { return x.is_string() ? Fmpq(x.get<std::string>()) : Fmpq(x.get<long>()); }
Fmpz jz(const json& x) { return x.is_string() ? Fmpz(x.get<std::string>()) : Fmpz(x.get<long>()); }

}  // namespace

int ident_command(int argc, char** argv) {
    try {
        if (argc < 1) {
            std::fprintf(stderr, "usage: voa-admin ident vectors|tables --c C (--points|--tables) FILE [--catalogue DB] < record.json\n");
            return 2;
        }
        const std::string sub = argv[0];
        std::string c, file, catalogue = voa::catalogue::default_catalogue_path();
        voa::ident::SearchOptions so;
        size_t keep = 20;
        for (int i = 1; i + 1 < argc; i += 2) {
            const std::string a = argv[i];
            if (a == "--c") c = argv[i + 1];
            else if (a == "--points" || a == "--tables") file = argv[i + 1];
            else if (a == "--catalogue") catalogue = argv[i + 1];
            // the extension search (lib/ident/search.hpp SearchOptions): a block list (';'-separated keys, e.g.
            // "A1,1;U1(28);M(4,3)") and its limits, to look for a construction outside the default search
            else if (a == "--blocks") {
                const std::string v = argv[i + 1];
                for (size_t p = 0, q; p <= v.size(); p = q + 1) {
                    q = v.find(';', p);
                    if (q == std::string::npos) q = v.size();
                    if (q > p) so.blocks.push_back(v.substr(p, q - p));
                }
            } else if (a == "--max-blocks") so.max_blocks = std::stoi(argv[i + 1]);
            else if (a == "--max-blocks-small") so.max_blocks_small = std::stoi(argv[i + 1]);
            else if (a == "--max-labels") so.max_labels = std::stol(argv[i + 1]);
            else if (a == "--subgroup-cap") so.subgroup_cap = std::stoul(argv[i + 1]);
            else if (a == "--max-constructions") so.max_constructions = std::stoul(argv[i + 1]);
            else if (a == "--keep") keep = std::stoul(argv[i + 1]);
            else throw std::invalid_argument("unknown option " + a);
        }
        if (c.empty() || file.empty()) throw std::invalid_argument("--c and --points/--tables are required");
        const json in = json::parse(std::cin);
        std::ifstream fin(file);
        const json items = json::parse(fin);
        const auto md = voa::core::modular_data_from_normalised(in);
        const auto t0 = std::chrono::steady_clock::now();
        std::unique_ptr<voa::engine::Db> cat;
        if (!catalogue.empty()) cat = std::make_unique<voa::engine::Db>(catalogue, voa::engine::Db::Mode::read_only);
        json log = json::object();
        auto ks = voa::ident::candidates(cat.get(), md, in, Fmpq(c), so, &log);
        log["candidates"] = ks.size();
        auto ix = voa::ident::make_index(std::move(ks), sub == "vectors" ? 30 : 15);
        log["candidates_s"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        json out = json::array();
        if (sub == "vectors") {
            const auto R = voa::vvmf::reduced_from_modular(md, in.at("n_selfdual").get<int>(), in.at("n_pairs").get<int>(), Fmpq(c));
            const auto fm = voa::vvmf::fundamental_matrix(R);
            voa::mlde::VectorOptions vo;
            vo.ladder = {};
            const auto cs = voa::vvmf::character_space(fm, R.Delta(), voa::mlde::required_space_depth(vo));
            for (const auto& p : items) {
                voa::vvmf::QVec a;
                for (const auto& x : p) a.push_back(jq(x));
                const auto st = voa::mlde::check_vector(cs, R, a, vo).states;
                voa::ident::Target t;
                t.h = R.h;
                t.w2 = R.w2;
                for (size_t r = 0; r < st.size(); ++r) {
                    Fmpz s;
                    fmpz_fdiv_q(s.get(), fmpq_numref(R.h[r].get()), fmpq_denref(R.h[r].get()));
                    std::vector<Fmpz> row;
                    for (size_t n = static_cast<size_t>(fmpz_get_si(s.get())); n < st[r].size(); ++n) row.emplace_back(fmpq_numref(st[r][n].get()));
                    t.rows.push_back(row);
                }
                out.push_back({{"a", p}, {"ident", voa::ident::identify(ix, t, in, Fmpq(c), keep)}});
            }
        } else if (sub == "tables") {
            for (const auto& tb : items) {
                voa::ident::Target t;
                for (const auto& r : tb.at("rows")) {
                    t.h.push_back(jq(r.at("h")));
                    t.w2.push_back(r.at("w").get<int>());
                    std::vector<Fmpz> s;
                    for (const auto& x : r.at("series")) s.push_back(jz(x));
                    t.rows.push_back(s);
                }
                out.push_back({{"id", tb.value("id", json())}, {"ident", voa::ident::identify(ix, t, in, Fmpq(c), keep)}});
            }
        } else {
            throw std::invalid_argument("unknown subcommand " + sub);
        }
        std::cout << json{{"log", log}, {"results", out}}.dump() << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin ident: %s\n", e.what());
        return 1;
    }
}
