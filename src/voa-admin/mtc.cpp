// voa-admin mtc check: exact validation of Anyon Atlas records.
//
//   voa-admin mtc check [--nu-max N] < records.jsonl > reports.jsonl
//
// One Atlas record (a JSON object) per input line; one JSON line per record on output:
//   {"id", "rank", "N", "ord_T", "c_mod8", "ok", "checks": {name: bool}, "failures": [...], "seconds"}
// or {"id", "error"} when the record cannot be parsed. Exit status 0 even when records fail: the
// caller aggregates the report.
#include <chrono>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>

#include "core/modular_data.hpp"
#include "nlohmann/json.hpp"

using nlohmann::json;
using namespace voa::core;

int mtc_check(int argc, char** argv) {
    ValidationOptions opts;
    for (int i = 0; i < argc; ++i) {
        if (std::strcmp(argv[i], "--nu-max") == 0 && i + 1 < argc) {
            opts.nu_n_max = std::atoi(argv[++i]);
        } else if (std::strcmp(argv[i], "--no-nu") == 0) {
            opts.check_nu = false;
        } else {
            std::fprintf(stderr, "usage: voa-admin mtc check [--nu-max N] [--no-nu] < records.jsonl\n");
            return 2;
        }
    }
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        json out;
        const auto t0 = std::chrono::steady_clock::now();
        try {
            const json rec = json::parse(line);
            out["id"] = rec.value("id", "");
            const ModularData md = modular_data_from_atlas(rec);
            const FusionRules f = fusion_from_atlas(rec, md.rank);
            const ValidationReport rep = validate(md, f, rec, opts);
            out.update(rep.to_json());
            out["rank"] = md.rank;
            out["N"] = md.N();
            out["ord_T"] = md.ord_T();
            out["c_mod8"] = md.c_mod8.str();
        } catch (const std::exception& e) {
            out["ok"] = false;
            out["error"] = e.what();
        }
        out["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << out.dump() << "\n" << std::flush;
    }
    return 0;
}

// voa-admin mtc normalise: one canonical record per Atlas record (db/mtc.json).
//
//   voa-admin mtc normalise < records.jsonl > normalised.jsonl
//
// Output fields: content_key, atlas_id, rank, N (= ord T after exact descent when possible), c_mod8,
// h and S (canonical order, exact), dual, n_selfdual, n_pairs, pseudo_unitary, atlas_to_canonical
// (canonical position of each Atlas object index), aut_order, automorphisms (canonical labels; listed
// when |Aut| <= 5040), fusion (canonical, sparse [i, j, k, N] with i <= j), checks (the cheap exact
// checks; the full validation incl. the ν_n bound is `mtc check`), and "atlas": every other field
// of the record verbatim, still in Atlas object indices.
#include "core/canonical.hpp"

int mtc_normalise(int argc, char** argv) {
    (void)argv;
    if (argc != 0) {
        std::fprintf(stderr, "usage: voa-admin mtc normalise < records.jsonl\n");
        return 2;
    }
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        json out;
        try {
            json rec = json::parse(line);
            out["atlas_id"] = rec.value("id", "");
            ModularData md = modular_data_from_atlas(rec);
            const FusionRules f = fusion_from_atlas(rec, md.rank);
            ValidationOptions vo;
            vo.check_nu = false;
            const ValidationReport rep = validate(md, f, rec, vo);
            out["checks_ok"] = rep.ok();
            if (!rep.ok()) out["failures"] = rep.to_json().at("failures");
            // Canonical field: Q(ζ_{ord T}) (Ng–Schauenburg), reached by exact descent.
            const ulong ordT = md.ord_T();
            bool descended = md.N() == ordT;
            if (!descended && md.N() % ordT == 0) {
                const FieldPtr F = CycloField::get(ordT);
                std::vector<std::vector<Cyclo>> S2(md.S.size());
                descended = true;
                for (size_t a = 0; a < md.S.size() && descended; ++a)
                    for (const auto& x : md.S[a]) {
                        Cyclo y(F);
                        if (!x.descend(F, &y)) { descended = false; break; }
                        S2[a].push_back(std::move(y));
                    }
                if (descended) { md.S = std::move(S2); md.K = F; }
            }
            out["field_is_ord_T"] = descended;
            const CanonicalForm cf = canonical_form(md);
            const int r = md.rank;
            out["content_key"] = cf.key;
            out["rank"] = r;
            out["N"] = md.N();
            out["ord_T"] = ordT;
            out["c_mod8"] = md.c_mod8.str();
            out["h"] = cf.canonical.at("h");
            out["S"] = cf.canonical.at("S");
            json dual = json::array();
            for (int i = 0; i < r; ++i) dual.push_back(cf.position[static_cast<size_t>(cf.dual[static_cast<size_t>(cf.order[static_cast<size_t>(i)])])]);
            out["dual"] = dual;
            out["n_selfdual"] = cf.n_selfdual;
            out["n_pairs"] = cf.n_pairs;
            bool pu = true;
            for (int a = 0; a < r; ++a) if (md.d(a).real_sign() <= 0) pu = false;
            out["pseudo_unitary"] = pu;
            out["atlas_to_canonical"] = cf.position;
            out["aut_order"] = cf.aut_order;
            out["aut_complete"] = cf.aut_complete;
            if (cf.aut_order <= 5040) {
                json autos = json::array();
                for (const auto& s : cf.automorphisms) {  // to canonical labels: i -> position[s[order[i]]]
                    json p = json::array();
                    for (int i = 0; i < r; ++i) p.push_back(cf.position[static_cast<size_t>(s[static_cast<size_t>(cf.order[static_cast<size_t>(i)])])]);
                    autos.push_back(p);
                }
                out["automorphisms"] = autos;
            }
            json fus = json::array();
            for (int i = 0; i < r; ++i)
                for (int j = i; j < r; ++j)
                    for (int k = 0; k < r; ++k) {
                        const int n = f.at(cf.order[static_cast<size_t>(i)], cf.order[static_cast<size_t>(j)], cf.order[static_cast<size_t>(k)]);
                        if (n != 0) fus.push_back({i, j, k, n});
                    }
            out["fusion"] = fus;
            rec.erase("modularData");
            rec.erase("fusionRules");
            out["atlas"] = rec;
        } catch (const std::exception& e) {
            out["error"] = e.what();
        }
        std::cout << out.dump() << "\n" << std::flush;
    }
    return 0;
}
