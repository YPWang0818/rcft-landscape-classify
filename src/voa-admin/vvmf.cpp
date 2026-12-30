// voa-admin vvmf: the exact VVMF machinery from the command line (lib/vvmf).
//   vvmf fundamental --c C            Λ, χ, the lift and the Ξ certificate of a datum at c
//   vvmf weight2 --c C [--depth N]    the weight-2 space (exponents (h mod 1) - c/24, reduced rows)
//   vvmf space --c C [--depth N] [--with-fundamental]
//                                     the character space: coordinates, the a -> P map and the constraints C a + c0 = 0;
//                                     with --with-fundamental also the fundamental matrix (Λ, χ, resonant, ... as
//                                     `vvmf fundamental`, without the Ξ certificate) from the same single computation
//   vvmf characters --c C --points FILE [--depth N]
//                                     state counts and Virasoro multiplicities of Ξ P(a) for each coordinate
//                                     vector a of FILE (a JSON list), rows in the reduced canonical order
// Input on stdin: one normalised record of db/mtc.json, or a raw Atlas record. Rows are the reduced rows of the canonical order [vacuum | self-dual | pairs].
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>

#include "core/canonical.hpp"
#include "core/modular_data.hpp"
#include "nlohmann/json.hpp"
#include "vvmf/certificate.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"
#include "vvmf/weight_two.hpp"

namespace {

using nlohmann::json;

voa::vvmf::ReducedData reduced(const json& in, const voa::core::Fmpq& c) {
    if (in.contains("content_key")) {  // a normalised record: already canonical
        const auto md = voa::core::modular_data_from_normalised(in);
        return voa::vvmf::reduced_from_modular(md, in.at("n_selfdual").get<int>(), in.at("n_pairs").get<int>(), c);
    }
    const auto md = voa::core::modular_data_from_atlas(in);  // a raw Atlas record
    const auto cf = voa::core::canonical_form(md);
    return voa::vvmf::reduced_from_modular(voa::core::relabel(md, cf.order), cf.n_selfdual, cf.n_pairs, c);
}

json qvec(const voa::vvmf::QVec& v) {
    json a = json::array();
    for (const auto& x : v) a.push_back(x.str());
    return a;
}

}  // namespace

int vvmf_command(int argc, char** argv) {
    try {
        if (argc < 1) {
            std::fprintf(stderr, "usage: voa-admin vvmf fundamental|space|characters|weight2 --c C [--depth N] < record.json\n");
            return 2;
        }
        const std::string sub = argv[0];
        std::string c, points;
        int depth = 10;
        bool with_fundamental = false;
        for (int i = 1; i < argc; ++i) {
            if (std::strcmp(argv[i], "--with-fundamental") == 0) {
                with_fundamental = true;
                continue;
            }
            if (i + 1 >= argc) throw std::invalid_argument(std::string("option ") + argv[i] + " needs a value");
            if (std::strcmp(argv[i], "--c") == 0) c = argv[i + 1];
            else if (std::strcmp(argv[i], "--depth") == 0) depth = std::stoi(argv[i + 1]);
            else if (std::strcmp(argv[i], "--points") == 0) points = argv[i + 1];
            else throw std::invalid_argument(std::string("unknown option ") + argv[i]);
            ++i;
        }
        if (with_fundamental && sub != "space") throw std::invalid_argument("--with-fundamental is an option of vvmf space");
        if (c.empty()) throw std::invalid_argument("--c is required");
        const json in = json::parse(std::cin);
        const voa::vvmf::ReducedData R = reduced(in, voa::core::Fmpq(c));
        if (sub == "fundamental") {
            const auto fm = voa::vvmf::fundamental_matrix(R);
            json out = fm.to_json();
            out["h_rows"] = qvec(R.h);
            if (fm.ok()) out["xi_certificate"] = voa::vvmf::xi_certificate(R, fm).to_json();
            std::cout << out.dump() << "\n";
            return fm.ok() ? 0 : 3;
        }
        if (sub == "space") {
            const auto fm = voa::vvmf::fundamental_matrix(R);
            if (!fm.ok()) throw std::runtime_error("no fundamental matrix: " + fm.failure);
            const auto cs = voa::vvmf::character_space(fm, R.Delta(), depth);
            json out = cs.a_to_p_json();
            out["Lambda"] = qvec(cs.Lam);
            out["s"] = cs.s;
            out["h_rows"] = qvec(R.h);
            if (with_fundamental) out["fundamental"] = fm.to_json();
            std::cout << out.dump() << "\n";
            return 0;
        }
        if (sub == "characters") {
            const auto fm = voa::vvmf::fundamental_matrix(R);
            if (!fm.ok()) throw std::runtime_error("no fundamental matrix: " + fm.failure);
            const auto cs = voa::vvmf::character_space(fm, R.Delta(), depth);
            std::ifstream pin(points);
            const json pts = json::parse(pin);
            json out = json::array();
            for (const auto& p : pts) {
                voa::vvmf::QVec a;
                for (const auto& x : p) a.emplace_back(x.get<long>());
                const auto rows = cs.rows(a);
                json st = json::array(), mu = json::array();
                for (size_t j = 0; j < rows.size(); ++j) {
                    st.push_back(qvec(rows[j]));
                    mu.push_back(qvec(voa::vvmf::virasoro_multiplicities(rows[j], j == 0)));
                }
                out.push_back({{"a", p}, {"states", st}, {"multiplicities", mu}});
            }
            std::cout << json{{"h_rows", qvec(R.h)}, {"coords", cs.coords}, {"vectors", out}}.dump() << "\n";
            return 0;
        }
        if (sub == "weight2") {
            const auto W = voa::vvmf::weight_two_space(R, depth);
            json basis = json::array();
            for (const auto& b : W.basis) {
                json rows = json::array();
                for (const auto& r : b) rows.push_back(qvec(r));
                basis.push_back(rows);
            }
            json piv = json::array();
            for (const auto& [r, l] : W.pivots) piv.push_back({r, l});
            std::cout << json{{"ok", W.ok()}, {"error", W.error}, {"dim", W.dim}, {"h_rows", qvec(R.h)}, {"exps", qvec(W.exps)},
                              {"pivots", piv}, {"basis", basis}}
                             .dump()
                      << "\n";
            return W.ok() ? 0 : 3;
        }
        std::fprintf(stderr, "voa-admin vvmf: unknown subcommand '%s'\n", sub.c_str());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin vvmf: %s\n", e.what());
        return 1;
    }
}
