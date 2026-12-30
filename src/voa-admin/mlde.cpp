// voa-admin mlde: the MLDE extension from the command line (lib/mlde; Part I, MLDE extension).
//   mlde vectors --c C --points FILE [--states] [--depth N]   (--depth: the output depth, default the module's 30)
//         Xi P(a) against the MLDE for each coordinate vector a of FILE (a JSON list), as mlde-extensions does
//   mlde extend --c C --tables FILE [--depth 10]
//         stored tables (replay of earlier results): FILE is a JSON list of {id, h: [h_r in [0,1)], states: [[...]],
//         Sp: [[float]]} in the table's own row order; Sp (the table's reduced S', floats) fixes the map of its
//         rows onto the canonical rows (rows of equal h are told apart by S'). The extension runs with
//         the exact S' (MLDE, S step, S check); rows come back in the table's order.
// Input on stdin: one normalised record of db/mtc.json.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>

#include "core/modular_data.hpp"
#include "mlde/mlde.hpp"
#include "nlohmann/json.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

namespace {

using nlohmann::json;
using voa::core::Fmpq;
using voa::vvmf::QVec;

voa::vvmf::ReducedData reduced(const json& in, const Fmpq& c, slong prec) {
    if (!in.contains("content_key")) throw std::invalid_argument("mlde: a normalised record of db/mtc.json is required");
    const auto md = voa::core::modular_data_from_normalised(in);
    return voa::vvmf::reduced_from_modular(md, in.at("n_selfdual").get<int>(), in.at("n_pairs").get<int>(), c, prec);
}

Fmpq jq(const json& x) { return x.is_string() ? Fmpq(x.get<std::string>()) : Fmpq(x.get<long>()); }

json rows_json(const std::vector<QVec>& rs) {
    json out = json::array();
    for (const auto& r : rs) {
        json a = json::array();
        for (const auto& x : r) a.push_back(x.str());
        out.push_back(a);
    }
    return out;
}

}  // namespace

int mlde_command(int argc, char** argv) {
    try {
        if (argc < 1) {
            std::fprintf(stderr, "usage: voa-admin mlde vectors|extend --c C (--points|--tables) FILE < record.json\n");
            return 2;
        }
        const std::string sub = argv[0];
        std::string c, file;
        int depth = 10;
        bool depth_given = false;
        bool states = false;
        std::vector<int> ladder;
        bool first_k = false;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            if (a == "--states") { states = true; continue; }
            if (a == "--adaptive") { first_k = true; continue; }
            if (i + 1 >= argc) throw std::invalid_argument("missing value for " + a);
            if (a == "--c") c = argv[++i];
            else if (a == "--points" || a == "--tables") file = argv[++i];
            else if (a == "--depth") depth = std::stoi(argv[++i]), depth_given = true;
            else if (a == "--ladder") {  // K values, comma separated (default: the module's ladder)
                ladder.clear();
                std::string r = argv[++i];
                for (size_t q = 0; q < r.size();) {
                    const size_t e = r.find(',', q);
                    ladder.push_back(std::stoi(r.substr(q, e - q)));
                    q = e == std::string::npos ? r.size() : e + 1;
                }
            } else throw std::invalid_argument("unknown option " + a);
        }
        if (c.empty() || file.empty()) throw std::invalid_argument("--c and --points/--tables are required");
        const json in = json::parse(std::cin);
        std::ifstream fin(file);
        const json items = json::parse(fin);
        if (sub == "vectors") {
            const auto R = reduced(in, Fmpq(c), 768);
            const auto fm = voa::vvmf::fundamental_matrix(R);
            if (!fm.ok()) throw std::runtime_error("no fundamental matrix: " + fm.failure);
            voa::mlde::VectorOptions vo;
            if (!ladder.empty()) vo.ladder = ladder;
            if (depth_given) vo.depth = depth;
            const bool adaptive = first_k;  // as the module: start at the K that last worked
            const auto cs = voa::vvmf::character_space(fm, R.Delta(), voa::mlde::required_space_depth(vo));
            json out = json::array();
            for (const auto& p : items) {
                QVec a;
                for (const auto& x : p) a.push_back(jq(x));
                const auto vc = voa::mlde::check_vector(cs, R, a, vo);
                json j = vc.to_json();
                j["seconds"] = {{"s_check", vc.s_check_seconds}, {"mlde", vc.mlde_seconds}};
                if (adaptive && vc.status == "ok") vo.first_K = vc.K;
                if (!states) j.erase("states"), j.erase("multiplicities");
                j["a"] = p;
                out.push_back(j);
            }
            std::cout << out.dump() << "\n";
            return 0;
        }
        if (sub == "extend") {
            const auto R = reduced(in, Fmpq(c), 1100);  // the S step runs at 1024 bits
            json out = json::array();
            for (const auto& t : items) {
                QVec h_tab;
                for (const auto& x : t.at("h")) h_tab.push_back(jq(x));
                const auto map = voa::vvmf::table_row_map(R, h_tab, t.at("Sp").get<std::vector<std::vector<double>>>());
                const int d = R.d();
                std::vector<QVec> st(static_cast<size_t>(d));
                QVec hs(static_cast<size_t>(d));
                for (int i = 0; i < d; ++i) {
                    for (const auto& x : t.at("states")[static_cast<size_t>(i)]) st[static_cast<size_t>(map[static_cast<size_t>(i)])].push_back(jq(x));
                    hs[static_cast<size_t>(map[static_cast<size_t>(i)])] = h_tab[static_cast<size_t>(i)];
                }
                voa::mlde::TableOptions o;
                o.depth = depth;
                auto ex = voa::mlde::extend_with_seeds(st, hs, R.c, R.Sp, R.w2, o);
                json j = ex.to_json();
                // back to the table's row order
                if (!ex.rows.empty()) {
                    std::vector<QVec> back(static_cast<size_t>(d));
                    for (int i = 0; i < d; ++i) back[static_cast<size_t>(i)] = ex.rows[static_cast<size_t>(map[static_cast<size_t>(i)])];
                    j["rows"] = rows_json(back);
                }
                std::vector<int> seeds(static_cast<size_t>(d)), van;
                for (int i = 0; i < d; ++i) seeds[static_cast<size_t>(i)] = ex.seeds.empty() ? 0 : ex.seeds[static_cast<size_t>(map[static_cast<size_t>(i)])];
                for (int r : ex.vanishing)
                    for (int i = 0; i < d; ++i)
                        if (map[static_cast<size_t>(i)] == r) van.push_back(i);
                j["seeds"] = seeds;
                j["vanishing"] = van;
                j["row_map"] = map;
                j["id"] = t.value("id", json());
                out.push_back(j);
            }
            std::cout << out.dump() << "\n";
            return 0;
        }
        std::fprintf(stderr, "voa-admin mlde: unknown subcommand '%s'\n", sub.c_str());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin mlde: %s\n", e.what());
        return 1;
    }
}
