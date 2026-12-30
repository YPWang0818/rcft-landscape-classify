// voa-admin charlib: the exact character engine from the command line (lib/charlib; doc/charlib.md).
//   charlib build [--depth N] SPEC         SPEC a JSON spec (or @file); prints the table as JSON
//   charlib kinds                          the native kinds
//   charlib compare FIXTURE...             FIXTURE a reference charlib file ({"depth", "tables": [{"spec", "spec_id", "c",
//                                          "modules": [{"h", "label", "coeffs"}]}]}): builds every table natively at
//                                          its depth and compares c, h, labels and series; prints a JSON summary
//   charlib coverage [--depth N] FILE...   FILE a spec file ({"tables": {key: {"spec", "spec_id"}}}):
//                                          builds every spec, checks the spec id, prints a JSON summary per
//                                          kind (recipe kind for c8) of built / failed, with the failures
//   charlib names                          the names of a set of constructions (lib/charlib/naming, doc/voa-names.md):
//                                          stdin a JSON array of {"key", "spec"}; prints {"names": [{"key", "name",
//                                          "name_tex" (null: described), "family", "error", "canonical"}],
//                                          "unresolved": [[key, ...]], "described": n}. Discriminators are chosen over
//                                          the whole set. "canonical" is the canonical form of the construction
//                                          (naming.hpp): equal for two specs only if they are one construction, hence
//                                          one VOA; "" for a described construction. Never shown, never stored.
//                                          Each name also has "construction_form" (the form by construction alone),
//                                          "identities" (the proven identities and rules "canonical" used) and
//                                          "current_group" (the whole current group of a simple-current extension,
//                                          null otherwise: rcft.db 8, construction.current_group). An item can carry
//                                          "set": items with one value are named together, apart from the others.
//                                          --rcft DB: with the identities of that database (schema 8).
//   charlib name SPEC                      the name of one construction, without discriminators
//   charlib identities [--depth N]         the proven identities (data/voa/identities.json; doc/voa-names.md, "Proven
//                                          identities"), each checked: its sides get one canonical form, and their
//                                          characters agree as multisets of (h, N coefficients). Equal characters
//                                          are necessary, not sufficient: an identity holds by its reference. Exit 1
//                                          when a check fails; a side charlib cannot build is "checked": false.
//   charlib split [--depth N] SPEC         the rule e8-split on one construction: the product it equals (or
//                                          "splits": false), with the same check on characters
// VOA_IDENTITIES=FILE replaces the identity table for one call (to try an identity before it is recorded).
//   charlib model-check [--depth N] FILE   FILE [{"name": catalogue model, "specs": [spec, ...]}, ...]: the first spec
//                                          of each that reproduces the model's stored weights and rows through N
//                                          terms, with the reasons of the others
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>

#include "charlib/charlib.hpp"
#include "charlib/naming.hpp"
#include "core/flint.hpp"
#include "engine/sqlite.hpp"
#include "voas.hpp"

namespace {

using voa::charlib::json;

std::string slurp(const std::string& arg) {
    if (arg.empty() || arg[0] != '@') return arg;
    std::ifstream in(arg.substr(1));
    if (!in) throw std::runtime_error("cannot read " + arg.substr(1));
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

json table_json(const voa::charlib::CharTable& t) {
    json mods = json::array();
    for (const auto& m : t.modules) {
        json c = json::array();
        for (const auto& x : m.coeffs) {
            if (fmpz_bits(x.get()) <= 53) c.push_back(fmpz_get_si(x.get()));  // exact JSON numbers below 2^53
            else c.push_back(x.str());
        }
        mods.push_back({{"h", m.h.str()}, {"label", m.label}, {"coeffs", c}});
    }
    return {{"spec_id", t.spec_id}, {"c", t.c.str()}, {"depth", t.depth}, {"modules", mods}};
}

// c and the multiset of (h, the first `depth` coefficients) of a table: equal keys = equal characters as multisets
std::string multiset_key(const voa::charlib::CharTable& t, int depth) {
    std::vector<std::string> rows;
    for (const auto& m : t.modules) {
        std::string r = m.h.str() + ":";
        for (int n = 0; n < depth && n < static_cast<int>(m.coeffs.size()); ++n) r += m.coeffs[static_cast<size_t>(n)].str() + ",";
        rows.push_back(r);
    }
    std::sort(rows.begin(), rows.end());
    std::string out = t.c.str() + "|";
    for (const auto& r : rows) out += r + ";";
    return out;
}

std::string kind_of(const json& spec) {
    std::string k = spec.value("kind", std::string("?"));
    if (k == "c8" && spec.contains("recipe")) k += "/" + spec["recipe"].value("kind", std::string("?"));
    return k;
}

}  // namespace

int charlib_command(int argc, char** argv) {
    try {
        if (argc < 1) {
            std::fprintf(stderr, "usage: voa-admin charlib build|kinds|coverage ...\n");
            return 2;
        }
        const std::string sub = argv[0];
        int depth = 30, i = 1;
        if (i + 1 < argc && std::strcmp(argv[i], "--depth") == 0) {
            depth = std::stoi(argv[i + 1]);
            i += 2;
        }
        if (sub == "names") {
            // --rcft DB: the identities of that database (schema 8), not the built-in table
            for (int a = 1; a + 1 < argc; ++a)
                if (std::strcmp(argv[a], "--rcft") == 0) {
                    voa::engine::Db db(argv[a + 1], voa::engine::Db::Mode::read_only);
                    voa::admin::use_identities_of(db);
                }
            const json in = json::parse(std::cin);
            // "set": the constructions with one value are named together (discriminators over that set); without it
            // all are one set
            std::map<std::string, std::vector<size_t>> sets;
            std::vector<std::string> order;
            for (size_t k = 0; k < in.size(); ++k) {
                const std::string st = in[k].contains("set") ? in[k].at("set").dump() : std::string();
                if (!sets.count(st)) order.push_back(st);
                sets[st].push_back(k);
            }
            json names = json::array(), unresolved = json::array();
            for (size_t k = 0; k < in.size(); ++k) names.push_back(nullptr);
            long described = 0;
            for (const auto& st : order) {
                const auto& idx = sets.at(st);
                std::vector<json> specs;
                for (size_t k : idx) specs.push_back(in[k].at("spec"));
                const auto set = voa::charlib::voa_names(specs);
                for (size_t q = 0; q < idx.size(); ++q) {
                    const auto& v = set.names[q];
                    described += v.described();
                    const auto status = voa::charlib::current_group_status(specs[q]);
                    const auto& g = status.group;
                    names[idx[q]] = {{"key", in[idx[q]].at("key")}, {"name", v.name}, {"name_tex", v.described() ? json() : json(v.tex)},
                                     {"family", v.family}, {"error", v.error}, {"canonical", v.canonical},
                                     {"construction_form", v.construction_form}, {"identities", v.identities},
                                     {"current_group", g ? json(g->group) : json()}};
                    // null group and a reason: the group is NOT decided (which is not "no group")
                    if (!status.undecided.empty()) names[idx[q]]["current_group_undecided"] = status.undecided;
                }
                for (const auto& g : set.unresolved) {
                    json ks = json::array();
                    for (size_t q : g) ks.push_back(in[idx[q]].at("key"));
                    unresolved.push_back(ks);
                }
            }
            std::printf("%s\n", json{{"names", names}, {"unresolved", unresolved}, {"described", described}}.dump().c_str());
            return 0;
        }
        if (sub == "name" && i < argc) {
            const auto v = voa::charlib::voa_name(json::parse(slurp(argv[i])));
            std::printf("%s\n", json{{"name", v.name}, {"name_tex", v.described() ? json() : json(v.tex)}, {"family", v.family},
                                      {"error", v.error}, {"canonical", v.canonical}, {"construction_form", v.construction_form},
                                      {"identities", v.identities}}
                                      .dump()
                                      .c_str());
            return 0;
        }
        if (sub == "identities") {
            // every identity of the table: do its sides get one canonical form, and do their characters agree
            const json table = voa::charlib::identities();
            json out = json::array();
            long bad = 0, unchecked = 0;
            for (const auto& e : table.value("identities", json::array())) {
                json sides = json::array();
                std::set<std::string> forms;
                std::vector<std::string> tables;
                std::string why;
                for (const auto& sd : e.at("sides")) {
                    const auto v = voa::charlib::voa_name(sd.at("spec"));
                    forms.insert(v.canonical);
                    json x = {{"name", v.name}, {"canonical", v.canonical}, {"construction_form", v.construction_form}};
                    try {
                        tables.push_back(multiset_key(voa::charlib::build(sd.at("spec"), depth), depth));
                    } catch (const std::exception& ex) {
                        x["build_error"] = ex.what();
                        if (why.empty()) why = std::string("a side does not build: ") + ex.what();
                    }
                    sides.push_back(x);
                }
                json ch = {{"depth", depth}};
                if (!why.empty()) {
                    ch["checked"] = false;
                    ch["why"] = why;
                    ++unchecked;
                } else {
                    ch["checked"] = true;
                    ch["agree"] = std::set<std::string>(tables.begin(), tables.end()).size() == 1;
                    if (!ch["agree"].get<bool>()) ++bad;
                }
                const bool one = forms.size() == 1 && !forms.begin()->empty();
                if (!one) ++bad;
                out.push_back({{"id", e.at("id")}, {"statement", e.value("statement", std::string())}, {"basis", e.value("basis", std::string())},
                               {"reference", e.value("reference", std::string())}, {"sides", sides}, {"one_canonical_form", one},
                               {"characters", ch}});
            }
            std::printf("%s\n", json{{"identities", out}, {"rules", table.value("rules", json::array())},
                                      {"symmetries", table.value("symmetries", json::array())}, {"failed", bad}, {"unchecked", unchecked},
                                      {"note", "an identity holds by its reference; equal characters are necessary, not sufficient"},
                                      {"ok", bad == 0}}
                                      .dump(1)
                                      .c_str());
            return bad ? 1 : 0;
        }
        if (sub == "split" && i < argc) {
            // the rule e8-split on one construction: the product it equals, and the characters of both
            const json spec = json::parse(slurp(argv[i]));
            const auto sp = voa::charlib::split_spec(spec);
            json o = {{"name", voa::charlib::voa_name(spec).name}, {"splits", sp.has_value()}};
            if (sp) {
                o["product"] = *sp;
                o["product_name"] = voa::charlib::voa_name(*sp).name;
                o["characters"] = {{"depth", depth}, {"agree", multiset_key(voa::charlib::build(spec, depth), depth) ==
                                                                  multiset_key(voa::charlib::build(*sp, depth), depth)}};
            }
            std::printf("%s\n", o.dump(1).c_str());
            return sp && !o["characters"]["agree"].get<bool>() ? 1 : 0;
        }
        if (sub == "kinds") {
            for (const auto& k : voa::charlib::kinds()) std::printf("%s\n", k.c_str());
            return 0;
        }
        if (sub == "model-check") {
            if (i >= argc) throw std::invalid_argument("charlib model-check: a candidate file is required");
            const json cands = json::parse(slurp(std::string("@") + argv[i]));
            json out = json::array();
            for (const auto& c : cands) {
                json r{{"name", c.at("name")}, {"match", nullptr}, {"why", json::array()}};
                int k = 0;
                for (const auto& spec : c.at("specs")) {
                    const std::string why = voa::charlib::check_catalogue_model(c.at("name").get<std::string>(), spec, depth);
                    if (why.empty()) {
                        r["match"] = k;
                        break;
                    }
                    r["why"].push_back(why);
                    ++k;
                }
                out.push_back(r);
            }
            std::cout << out.dump(1) << "\n";
            return 0;
        }
        if (sub == "build") {
            if (i >= argc) throw std::invalid_argument("charlib build: a spec is required");
            std::cout << table_json(voa::charlib::build(json::parse(slurp(argv[i])), depth)).dump() << "\n";
            return 0;
        }
        if (sub == "compare") {
            int total = 0, equal = 0, reference_failed = 0;
            json diffs = json::array();
            for (; i < argc; ++i) {
                const json f = json::parse(slurp(std::string("@") + argv[i]));
                const int d = f.at("depth").get<int>();
                for (const auto& rec : f.at("tables")) {
                    if (!rec.contains("spec")) continue;
                    if (rec.contains("error")) {
                        ++reference_failed;
                        continue;
                    }
                    ++total;
                    std::string why;
                    try {
                        const auto t = voa::charlib::build(rec.at("spec"), d);
                        if (t.spec_id != rec.at("spec_id").get<std::string>()) why = "spec id";
                        else if (t.c != voa::core::Fmpq(rec.at("c").get<std::string>())) why = "c";
                        else if (t.modules.size() != rec.at("modules").size()) why = "number of modules";
                        else {
                            json lmods = json::array();  // the fixture's order, vacuum moved to position 0
                            for (const auto& x : rec.at("modules"))
                                if (x.at("h") == "0") lmods.push_back(x);
                            for (const auto& x : rec.at("modules"))
                                if (x.at("h") != "0") lmods.push_back(x);
                            for (size_t m = 0; m < t.modules.size() && why.empty(); ++m) {
                                const json& lm = lmods[m];
                                if (t.modules[m].h != voa::core::Fmpq(lm.at("h").get<std::string>())) why = "h of module " + std::to_string(m);
                                else if (t.modules[m].label != lm.at("label")) why = "label of module " + std::to_string(m);
                                else
                                    for (int k = 0; k < d && why.empty(); ++k) {
                                        const json& x = lm.at("coeffs")[static_cast<size_t>(k)];
                                        const voa::core::Fmpz w = x.is_string() ? voa::core::Fmpz(x.get<std::string>()) : voa::core::Fmpz(x.get<long>());
                                        if (t.modules[m].coeffs[static_cast<size_t>(k)] != w) why = "series of module " + std::to_string(m);
                                    }
                            }
                        }
                    } catch (const std::exception& e) {
                        why = std::string("native build failed: ") + e.what();
                    }
                    if (why.empty()) ++equal;
                    else diffs.push_back({{"spec", rec.at("spec")}, {"difference", why}});
                }
            }
            std::cout << json{{"total", total}, {"equal", equal}, {"reference_failed", reference_failed}, {"differences", diffs}}.dump(1) << "\n";
            return diffs.empty() ? 0 : 1;
        }
        if (sub == "coverage") {
            std::map<std::string, std::pair<int, int>> per;  // kind -> (built, failed)
            std::map<std::string, double> ksecs;              // kind -> seconds (sub-builds shared through the cache count once)
            std::vector<std::pair<double, std::string>> slow;  // (seconds, key)
            json failures = json::array();
            int total = 0, built = 0, idmismatch = 0, nospec = 0;
            const auto t0 = std::chrono::steady_clock::now();
            for (; i < argc; ++i) {
                const json f = json::parse(slurp(std::string("@") + argv[i]));
                for (auto it = f.at("tables").begin(); it != f.at("tables").end(); ++it) {
                    const json& spec = it.value().at("spec");
                    if (!spec.is_object()) {
                        ++nospec;
                        continue;
                    }
                    const std::string k = kind_of(spec);
                    ++total;
                    const auto s0 = std::chrono::steady_clock::now();
                    try {
                        const auto t = voa::charlib::build(spec, depth);
                        if (it.value().contains("spec_id") && it.value()["spec_id"] != t.spec_id) ++idmismatch;
                        ++per[k].first;
                        ++built;
                    } catch (const std::exception& e) {
                        ++per[k].second;
                        failures.push_back({{"file", argv[i]}, {"key", it.key()}, {"kind", k}, {"error", e.what()}});
                    }
                    const double ds = std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count();
                    ksecs[k] += ds;
                    slow.push_back({ds, it.key()});
                }
            }
            std::sort(slow.rbegin(), slow.rend());
            json slowest = json::array();
            for (size_t j = 0; j < slow.size() && j < 15; ++j) slowest.push_back({{"key", slow[j].second}, {"seconds", slow[j].first}});
            json byk = json::object();
            for (const auto& [k, v] : per) byk[k] = {{"built", v.first}, {"failed", v.second}, {"seconds", ksecs[k]}};
            const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << json{{"depth", depth}, {"total", total}, {"built", built}, {"without_spec", nospec}, {"spec_id_mismatch", idmismatch},
                              {"seconds", secs}, {"by_kind", byk}, {"slowest", slowest}, {"failures", failures}}
                             .dump(1)
                      << "\n";
            return idmismatch ? 1 : 0;
        }
        std::fprintf(stderr, "voa-admin charlib: unknown subcommand '%s'\n", sub.c_str());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin charlib: %s\n", e.what());
        return 1;
    }
}
