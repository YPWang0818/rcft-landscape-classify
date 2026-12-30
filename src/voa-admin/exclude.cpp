// voa-admin exclude: the exclusion tests from the command line (lib/exclude; Part I, Sec. 2.7).
//   exclude vectors --c C --points FILE [--catalogue DB] [--levels 10] [--eager-sl2 1] [--sm-list N] [--only-lemma-g 1]
//         every test of character-exclude on the coordinate vectors of FILE (a JSON list): the states from Xi P to
//         depth 30 (as mlde-extensions writes them), then lib/exclude (partners from catalogue.db; "" = none)
//   exclude second-moment --c C --tables FILE [--levels 10]
//         FILE: a JSON list of {id, h: [h_r in [0,1)], rows: [[state counts]], Sp: [[float]]} in the table's own row
//         order (Sp maps the rows onto the canonical ones, as in `mlde extend`); the second-moment test with the
//         datum's exact weight-2 space.
// Input on stdin: one normalised record of db/mtc.json.
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>

#include "catalogue/partners.hpp"
#include "core/modular_data.hpp"
#include "exclude/context.hpp"
#include "exclude/second_moment.hpp"
#include "mlde/mlde.hpp"
#include "nlohmann/json.hpp"
#include "vvmf/fundamental.hpp"
#include "vvmf/weight_two.hpp"

namespace {
using nlohmann::json;
using voa::core::Fmpq;
Fmpq jq(const json& x) { return x.is_string() ? Fmpq(x.get<std::string>()) : Fmpq(x.get<long>()); }
}  // namespace

int exclude_command(int argc, char** argv) {
    try {
        if (argc < 1) {
            std::fprintf(stderr, "usage: voa-admin exclude second-moment --c C --tables FILE [--levels 10] < record.json\n");
            return 2;
        }
        const std::string sub = argv[0];
        std::string c, file, catalogue = voa::catalogue::default_catalogue_path();
        int levels = 10;
        bool eager = false;  // --eager-sl2 1: every sl2 test first (the reference for the lazy search)
        size_t sm_list = 1;  // --sm-list 50: the full list of up to 50 algebras (as in the Python original)
        bool only_g = false;  // --only-lemma-g 1: tests 0 and 0b only
        for (int i = 1; i + 1 < argc; i += 2) {
            const std::string a = argv[i];
            if (a == "--c") c = argv[i + 1];
            else if (a == "--tables" || a == "--points") file = argv[i + 1];
            else if (a == "--catalogue") catalogue = argv[i + 1];
            else if (a == "--levels") levels = std::stoi(argv[i + 1]);
            else if (a == "--eager-sl2") eager = std::string(argv[i + 1]) == "1";
            else if (a == "--sm-list") sm_list = std::stoul(argv[i + 1]);
            else if (a == "--only-lemma-g") only_g = std::string(argv[i + 1]) == "1";
            else throw std::invalid_argument("unknown option " + a);
        }
        if (c.empty() || file.empty()) throw std::invalid_argument("--c and --tables are required");
        const json in = json::parse(std::cin);
        std::ifstream fin(file);
        const json items = json::parse(fin);
        if (sub == "vectors") {
            voa::exclude::ContextOptions co;
            co.levels = levels;
            co.catalogue = catalogue;
            const auto ctx = voa::exclude::make_context(in, Fmpq(c), std::nullopt, co);
            voa::mlde::VectorOptions vo;
            vo.ladder = {};  // states only: the MLDE check is mlde-extensions' job
            const auto fm = voa::vvmf::fundamental_matrix(ctx->R);
            const auto cs = voa::vvmf::character_space(fm, ctx->R.Delta(), voa::mlde::required_space_depth(vo));
            json out = json::array();
            for (const auto& p : items) {
                voa::vvmf::QVec a;
                for (const auto& x : p) a.push_back(jq(x));
                const auto vc = voa::mlde::check_vector(cs, ctx->R, a, vo);
                voa::exclude::TestOptions to;
                to.lazy_sl2 = !eager;
                to.second_moment_list = sm_list;
                to.only_lemma_g = only_g;
                json j = voa::exclude::test_vector(*ctx, a, vc.states, to).to_json();
                j["a"] = p;
                out.push_back(j);
            }
            std::cout << json{{"partners", ctx->partners.size()}, {"lagrangian", ctx->lagrangian.size()},
                              {"lagrangian_rejected", ctx->lagrangian_rejected}, {"w2_error", ctx->w2_error}, {"vectors", out}}
                             .dump()
                      << "\n";
            return 0;
        }
        const auto md = voa::core::modular_data_from_normalised(in);
        const auto R = voa::vvmf::reduced_from_modular(md, in.at("n_selfdual").get<int>(), in.at("n_pairs").get<int>(), Fmpq(c));
        if (sub != "second-moment") throw std::invalid_argument("unknown subcommand " + sub);
        const auto W = voa::vvmf::weight_two_space(R, levels);
        if (!W.ok()) throw std::runtime_error("weight-2 space: " + W.error);
        voa::exclude::Basis B;
        for (const auto& b : W.basis) {
            voa::exclude::Rows rs;
            for (const auto& r : b) rs.emplace_back(r.begin(), r.begin() + std::min<long>(levels, static_cast<long>(r.size())));
            B.push_back(rs);
        }
        voa::exclude::QVec hs;
        for (const auto& h : R.h) hs.push_back(h.mod(Fmpq(1)));
        json out = json::array();
        for (const auto& t : items) {
            voa::vvmf::QVec h_tab;
            for (const auto& x : t.at("h")) h_tab.push_back(jq(x));
            const auto map = voa::vvmf::table_row_map(R, h_tab, t.at("Sp").get<std::vector<std::vector<double>>>());
            voa::exclude::Rows rows(static_cast<size_t>(R.d()));
            for (size_t i = 0; i < map.size(); ++i) {
                voa::exclude::QVec r;
                for (const auto& x : t.at("rows")[i]) r.push_back(jq(x));
                r.resize(std::min<size_t>(r.size(), static_cast<size_t>(levels)));
                rows[static_cast<size_t>(map[i])] = r;
            }
            json j = voa::exclude::current_algebras(B, rows, hs, R.c, levels).to_json();
            j["id"] = t.value("id", json());
            j["w2_dim"] = W.dim;
            out.push_back(j);
        }
        std::cout << out.dump() << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin exclude: %s\n", e.what());
        return 1;
    }
}
