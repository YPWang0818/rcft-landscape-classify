// voa-admin catalogue: build catalogue.db (schema/catalogue.sql).
//   catalogue families                      the series-family entries (JSON), before building and dedupe
//   catalogue partners --c C [--catalogue DB] < record   gluing partners of a datum (normalised record) at c
//   catalogue identify [--mtc db/mtc.json] SPEC...   the Atlas datum of each construction (numeric)
//   catalogue build --out PATH [--depth 40] [--max-rank 64] [--version N] [--mtc db/mtc.json]
//                   [--specs FILE ...] [--series FIXTURE] [--no-families]
//                   --no-families: only the specs of the files (no series family, no catalogue model): a catalogue of its
//                   own, e.g. the exotic VOAs known by theorem (data/charlib/exotic.json)
//   catalogue add-rcft --in CAT --rcft RCFT --mtc MTC --out NEW --version N [--extra FILE] [--jobs 3]
//                   CAT plus every identified VOA of RCFT as a theory (characters from its vector, exact): the gluing
//                   partners of schema 7 (all known VOAs)
//   catalogue rename --in OLD --out NEW --version N   a copy of OLD with every theory's name, name_tex and family
//                   computed again (lib/charlib/naming, doc/voa-names.md), as catalogue version N: nothing else changes
// Names, TeX forms and families come from the one naming function, with discriminators over the whole catalogue
// (voa_names); no name is taken from a spec file (its theory text, datum key or table key).
// Entries: the series families of lib/charlib/families.cpp, then every spec of the --specs files
// ({"tables": {key: {"spec", "spec_id", "theory"?, "datum"?}}}). A spec charlib cannot build natively
// takes its series from FIXTURE ({"depth", "source"?, "tables": [{"spec_id", "c", "modules": [{"h", "coeffs"}]}]}),
// marked 'series:<source>';
// with neither, it is reported and left out. The file is written under a temporary name and renamed.
//
// One entry per chiral algebra: a series-family entry whose c and characters equal those of an
// earlier series entry is left out and reported under "same_voa" with every earlier entry of those
// characters. These are the diagram-automorphism images, the simple-current extensions that are conformal
// embeddings (A1,4/Z2 = A2,1, B_n,2/Z2 = A_2n,1, D8,1/Z2 = E8,1, D16,1/Z2 = V_D16+, ...) and V_sqrt6Z^+ = PF_4;
// the report is the list to review. Two holomorphic entries are kept (equal characters, different V1), and
// entries from the --specs files are kept with same_characters_as.
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <filesystem>
#include <set>
#include <thread>
#include <array>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "charlib/charlib.hpp"
#include "charlib/families.hpp"
#include "charlib/naming.hpp"
#include "catalogue/glue.hpp"
#include "catalogue/partners.hpp"
#include "charlib/identify.hpp"
#include "core/modular_data.hpp"
#include "core/sha256.hpp"
#include "core/version.hpp"
#include "engine/schema.hpp"
#include "engine/sqlite.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

namespace {

using voa::charlib::json;

json read_json(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    return json::parse(in);
}

std::string series_json(const voa::charlib::Series& s) {
    json a = json::array();
    for (const auto& x : s) {
        if (fmpz_bits(x.get()) <= 53) a.push_back(fmpz_get_si(x.get()));
        else a.push_back(x.str());
    }
    return a.dump();
}

struct Row {
    std::string content_key, name, name_tex, family, c, spec, source;
    std::vector<std::pair<std::string, std::string>> modules;  // (h, series json)
    std::string md_key;                                        // identified Atlas datum (empty: none)
    json row_map;
};

voa::charlib::CharTable table_of(const Row& r) {
    voa::charlib::CharTable t;
    t.c = voa::core::Fmpq(r.c);
    for (const auto& [h, s] : r.modules) {
        voa::charlib::Module m;
        m.h = voa::core::Fmpq(h);
        for (const auto& x : json::parse(s)) m.coeffs.push_back(x.is_string() ? voa::core::Fmpz(x.get<std::string>()) : voa::core::Fmpz(x.get<long>()));
        t.modules.push_back(std::move(m));
    }
    return t;
}

std::string fingerprint(const Row& r) {
    std::vector<std::string> m;
    for (const auto& [h, s] : r.modules) m.push_back(h + "|" + s);
    std::sort(m.begin(), m.end());
    std::string all = r.c;
    for (const auto& x : m) all += "\n" + x;
    return voa::core::sha256_hex(all);
}

}  // namespace

int catalogue_command(int argc, char** argv) {
    try {
        if (argc >= 1 && std::strcmp(argv[0], "families") == 0) {  // the series-family entries as JSON
            json a = json::array();
            for (const auto& e : voa::charlib::series_families(voa::charlib::FamilyOptions{}))
                a.push_back({{"name", e.name}, {"name_tex", e.name_tex}, {"family", e.family}, {"spec", voa::charlib::canonical_spec(e.spec)}});
            std::printf("%s\n", a.dump().c_str());
            return 0;
        }
        if (argc >= 1 && std::strcmp(argv[0], "partners") == 0) {  // partners --catalogue DB --c C < record
            std::string dbp = voa::catalogue::default_catalogue_path(), c;
            for (int i = 1; i + 1 < argc; i += 2) {
                if (std::strcmp(argv[i], "--catalogue") == 0) dbp = argv[i + 1];
                else if (std::strcmp(argv[i], "--c") == 0) c = argv[i + 1];
            }
            if (c.empty()) throw std::invalid_argument("--c is required");
            const json rec = json::parse(std::cin);
            voa::engine::Db db(dbp, voa::engine::Db::Mode::read_only);
            const auto ps = voa::catalogue::find_partners(db, voa::core::modular_data_from_normalised(rec), voa::core::Fmpq(c));
            json a = json::array();
            for (const auto& p : ps)
                a.push_back({{"names", p.names}, {"theory_ids", p.theory_ids}, {"c", p.c.str()}, {"total", p.total}, {"row_map", p.row_map}});
            std::printf("%s\n", a.dump().c_str());
            return 0;
        }
        if (argc >= 1 && std::strcmp(argv[0], "identify") == 0) {  // identify SPEC... against --mtc
            std::string mtc = "db/mtc.json";
            int depth = 40;
            std::vector<std::string> specs;
            for (int i = 1; i < argc; ++i) {
                if (std::strcmp(argv[i], "--mtc") == 0 && i + 1 < argc) mtc = argv[++i];
                else if (std::strcmp(argv[i], "--depth") == 0 && i + 1 < argc) depth = std::stoi(argv[++i]);
                else specs.push_back(argv[i]);
            }
            const json all = read_json(mtc);
            std::map<std::string, std::vector<const json*>> idx;
            for (const auto& r : all.at("records")) idx[voa::charlib::md_lookup_key(r)].push_back(&r);
            for (const auto& s : specs) {
                const auto t = voa::charlib::build(json::parse(s), depth);
                const auto it = idx.find(voa::charlib::md_lookup_key(t));
                const auto res = voa::charlib::identify_modular_data(t, it == idx.end() ? std::vector<const json*>{} : it->second);
                json ms = json::array();
                for (const auto& m : res.matches)
                    ms.push_back({{"atlas_id", m.atlas_id}, {"content_key", m.content_key}, {"row_map", m.row_map}, {"match_residual", m.match_residual}});
                std::printf("%s\n", json{{"spec", json::parse(s)}, {"candidates", it == idx.end() ? 0 : it->second.size()},
                                         {"fit_residual", res.fit_residual}, {"error", res.error}, {"matches", ms}}
                                         .dump()
                                         .c_str());
            }
            return 0;
        }
        if (argc >= 1 && std::strcmp(argv[0], "add-rcft") == 0) {
            // add-rcft --in CAT --rcft RCFT --mtc MTC --out NEW --version N [--extra FILE] [--jobs 3]
            // The catalogue CAT plus one theory per VOA of every identified or classified vector of RCFT (rcft.db 8:
            // a VOA under its primary construction, not one per construction; a vector has any number of VOAs: the
            // first with the characters, the others same_characters_as it) and per line of --extra (JSON lines
            // {space_key, a, voa: {content_key, name, name_tex, family, construction, label}}: identifications not
            // yet in RCFT). Module m of such a theory is canonical primary m of the space's datum (row map the
            // identity); its characters are the vector's exact state counts Xi P(a) (vvmf::CharacterSpace::rows), to
            // the depth of CAT; md_content_key is the datum's. A theory whose datum and characters equal those of an
            // earlier theory is stored with same_characters_as (find_partners skips it). Theories already in CAT
            // (same content key) are not added again. The gluing partners of schema 7 (catalogue::find_partners).
            std::string in, rcftp, mtcp, outp, version, extra;
            int jobs = 3;
            for (int i = 1; i + 1 < argc; i += 2) {
                const std::string a = argv[i];
                if (a == "--in") in = argv[i + 1];
                else if (a == "--rcft") rcftp = argv[i + 1];
                else if (a == "--mtc") mtcp = argv[i + 1];
                else if (a == "--out") outp = argv[i + 1];
                else if (a == "--version") version = argv[i + 1];
                else if (a == "--extra") extra = argv[i + 1];
                else if (a == "--jobs") jobs = std::stoi(argv[i + 1]);
            }
            if (in.empty() || rcftp.empty() || mtcp.empty() || outp.empty() || version.empty())
                throw std::invalid_argument("--in, --rcft, --mtc, --out and --version are required");
            const auto t0 = std::time(nullptr);
            const std::string tmp = outp + ".partial";
            std::filesystem::copy_file(in, tmp, std::filesystem::copy_options::overwrite_existing);
            voa::engine::Db out(tmp);
            int depth = 40;
            {
                voa::engine::Stmt q(out, "SELECT value FROM meta WHERE key = 'depth'");
                if (q.step()) depth = std::stoi(q.col_text(0));
            }
            // what CAT has: content keys, and the characters of its theories per datum
            auto sig_of = [](const std::vector<std::pair<std::string, std::string>>& mods) {  // (h, series) sorted
                auto m = mods;
                std::sort(m.begin(), m.end());
                std::string s;
                for (const auto& [h, ser] : m) s += h + "|" + ser + ";";
                return s;
            };
            std::set<std::string> keys;
            std::map<std::string, std::int64_t> by_sig;  // md key + "#" + characters -> theory id
            {
                voa::engine::Stmt q(out, "SELECT id, content_key, md_content_key FROM theory ORDER BY id");
                voa::engine::Stmt m(out, "SELECT h, series FROM module_character WHERE theory_id = ?1 ORDER BY module");
                while (q.step()) {
                    keys.insert(q.col_text(1));
                    if (q.col_null(2)) continue;
                    std::vector<std::pair<std::string, std::string>> mods;
                    m.reset();
                    m.bind(1, q.col_int(0));
                    while (m.step()) mods.emplace_back(m.col_text(0), m.col_text(1));
                    by_sig.emplace(q.col_text(2) + "#" + sig_of(mods), q.col_int(0));
                }
            }
            struct Voa {
                std::string key, name, name_tex, family, construction, label;
            };
            struct Vec7 {
                json a;
                std::string label;
                std::vector<Voa> voas;
            };
            struct Space7 {
                std::string key, label, c, md_key;
                int nsd = 0, npr = 0;
                std::vector<Vec7> vecs;
            };
            std::map<std::string, Space7> spaces;
            voa::engine::Db rc(rcftp, voa::engine::Db::Mode::read_only);
            if (rc.meta("schema_version").value_or("") != "8")
                throw std::runtime_error(rcftp + " is not at schema 8 (voa-admin rcft migrate-voas; doc/schema8.md)");
            {
                voa::engine::Stmt q(rc, "SELECT s.content_key, s.label, s.c, m.content_key, m.n_selfdual, m.n_pairs, v.id, v.a, v.label "
                                        "FROM character_vector v JOIN character_space s ON s.id = v.space_id JOIN modular_data m ON m.id = s.md_id "
                                        "WHERE v.status != 'open' ORDER BY s.id, v.id");
                // rcft.db 8: one partner per VOA of the vector (any number of them), under its primary construction
                // (the view voa_shown); the further constructions of a VOA are the same VOA and add no partner
                voa::engine::Stmt w(rc, "SELECT x.content_key, x.name, COALESCE(x.name_tex, ''), x.family, x.construction, x.label FROM voa_shown x "
                                        "WHERE x.id IN (SELECT c.voa_id FROM realization r JOIN construction c ON c.id = r.construction_id "
                                        "WHERE r.vector_id = ?1) ORDER BY x.id");
                while (q.step()) {
                    auto& sp = spaces[q.col_text(0)];
                    sp.key = q.col_text(0);
                    sp.label = q.col_text(1);
                    sp.c = q.col_text(2);
                    sp.md_key = q.col_text(3);
                    sp.nsd = static_cast<int>(q.col_int(4));
                    sp.npr = static_cast<int>(q.col_int(5));
                    Vec7 v;
                    v.a = json::parse(q.col_text(7));
                    v.label = q.col_text(8);
                    w.reset();
                    w.bind(1, q.col_int(6));
                    while (w.step()) v.voas.push_back({w.col_text(0), w.col_text(1), w.col_text(2), w.col_text(3), w.col_text(4), w.col_text(5)});
                    if (!v.voas.empty()) sp.vecs.push_back(std::move(v));
                }
            }
            std::int64_t n_extra = 0;
            if (!extra.empty()) {
                std::ifstream f(extra);
                std::string line;
                voa::engine::Stmt q(rc, "SELECT s.label, s.c, m.content_key, m.n_selfdual, m.n_pairs FROM character_space s JOIN modular_data m ON m.id = s.md_id "
                                        "WHERE s.content_key = ?1");
                while (std::getline(f, line)) {
                    if (line.empty()) continue;
                    const json e = json::parse(line);
                    q.reset();
                    q.bind(1, e.at("space_key").get<std::string>());
                    if (!q.step()) throw std::runtime_error("--extra: space " + e.at("space_key").get<std::string>() + " not in " + rcftp);
                    auto& sp = spaces[e.at("space_key").get<std::string>()];
                    sp.key = e.at("space_key").get<std::string>();
                    sp.label = q.col_text(0);
                    sp.c = q.col_text(1);
                    sp.md_key = q.col_text(2);
                    sp.nsd = static_cast<int>(q.col_int(3));
                    sp.npr = static_cast<int>(q.col_int(4));
                    const json& x = e.at("voa");
                    sp.vecs.push_back({e.at("a"), x.value("label", std::string("extra")),
                                       {{x.at("content_key"), x.at("name"), x.value("name_tex", std::string()), x.at("family"),
                                         x.at("construction").is_string() ? x.at("construction").get<std::string>() : x.at("construction").dump(),
                                         x.value("label", std::string("extra"))}}});
                    ++n_extra;
                }
            }
            // the records of the spaces' data (db/mtc.json filtered while it is parsed)
            std::map<std::string, json> records;
            {
                std::set<std::string> want;
                for (const auto& [k, sp] : spaces) want.insert(sp.md_key);
                std::ifstream f(mtcp);
                if (!f) throw std::runtime_error("cannot read " + mtcp);
                json::parser_callback_t keep = [&](int d, json::parse_event_t ev, json& parsed) {
                    if (d == 2 && ev == json::parse_event_t::object_end) {
                        const auto it = parsed.find("content_key");
                        if (it != parsed.end() && it->is_string() && want.count(it->get<std::string>())) records[it->get<std::string>()] = parsed;
                        return false;
                    }
                    return true;
                };
                const json rest = json::parse(f, keep);
                (void)rest;
            }
            // characters per vector, the spaces in parallel
            struct Done {
                std::vector<std::vector<std::pair<std::string, std::string>>> mods;  // per vector: (h, series) per module
                std::string error;
            };
            std::vector<const Space7*> todo;
            for (const auto& [k, sp] : spaces) todo.push_back(&sp);
            std::vector<Done> done(todo.size());
            std::atomic<size_t> next{0};
            auto worker = [&]() {
                for (;;) {
                    const size_t i = next++;
                    if (i >= todo.size()) return;
                    const Space7& sp = *todo[i];
                    try {
                        const json& rec = records.at(sp.md_key);
                        const auto md = voa::core::modular_data_from_normalised(rec);
                        const voa::core::Fmpq c(sp.c);
                        const auto R = voa::vvmf::reduced_from_modular(md, sp.nsd, sp.npr, c);
                        const auto fm = voa::vvmf::fundamental_matrix(R);
                        if (!fm.ok()) throw std::runtime_error("no fundamental matrix: " + fm.failure);
                        const auto cs = voa::vvmf::character_space(fm, R.Delta(), depth);
                        voa::catalogue::GlueTarget shape;
                        shape.n_selfdual = sp.nsd;
                        shape.n_pairs = sp.npr;
                        for (const auto& v : sp.vecs) {
                            voa::vvmf::QVec qa;
                            for (const auto& x : v.a) qa.push_back(voa::core::Fmpq(x.get<long>()));
                            const auto rows = cs.rows(qa);
                            std::vector<std::pair<std::string, std::string>> mods;
                            for (int m = 0; m < md.rank; ++m) {
                                const int r = voa::catalogue::reduced_row(shape, m);
                                json ser = json::array();
                                for (int t = 0; t < depth; ++t) {
                                    const auto& x = rows[static_cast<size_t>(r)][static_cast<size_t>(t)];
                                    if (!fmpz_is_one(fmpq_denref(x.get()))) throw std::runtime_error(v.label + ": a state count is not an integer");
                                    const voa::core::Fmpz z(fmpq_numref(x.get()));
                                    if (fmpz_fits_si(z.get())) ser.push_back(fmpz_get_si(z.get()));
                                    else ser.push_back(z.str());
                                }
                                mods.emplace_back(R.h[static_cast<size_t>(r)].str(), ser.dump());
                            }
                            done[i].mods.push_back(std::move(mods));
                        }
                    } catch (const std::exception& e) {
                        done[i].error = e.what();
                        done[i].mods.clear();
                    }
                }
            };
            std::vector<std::thread> th;
            for (int t = 0; t < std::max(1, jobs); ++t) th.emplace_back(worker);
            for (auto& t : th) t.join();
            // write
            json errors = json::array();
            std::int64_t added = 0, same = 0, present = 0, mds_added = 0;
            {  // the statements are finished before the journal mode changes below
            voa::engine::Transaction tx(out);
            voa::engine::Stmt has_md(out, "SELECT 1 FROM modular_datum WHERE content_key = ?1");
            voa::engine::Stmt put_md(out, "INSERT INTO modular_datum (content_key, atlas_id, rank, record) VALUES (?1, ?2, ?3, ?4)");
            voa::engine::Stmt put_t(out, "INSERT INTO theory (content_key, name, name_tex, c, family, spec, md_content_key, row_map, n_modules, depth, source, same_characters_as) "
                                         "VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11, ?12)");
            voa::engine::Stmt put_m(out, "INSERT INTO module_character (theory_id, module, h, series) VALUES (?1, ?2, ?3, ?4)");
            for (size_t i = 0; i < todo.size(); ++i) {
                const Space7& sp = *todo[i];
                if (!done[i].error.empty()) {
                    errors.push_back({{"space", sp.label}, {"error", done[i].error}});
                    continue;
                }
                has_md.reset();
                has_md.bind(1, sp.md_key);
                if (!has_md.step()) {
                    const json& rec = records.at(sp.md_key);
                    put_md.reset();
                    put_md.bind(1, sp.md_key).bind(2, rec.value("atlas_id", std::string())).bind(3, rec.at("rank").get<std::int64_t>()).bind(4, rec.dump()).run();
                    ++mds_added;
                }
                for (size_t j = 0; j < sp.vecs.size(); ++j) {
                    const auto& mods = done[i].mods[j];
                    const std::string sig = sp.md_key + "#" + sig_of(mods);
                    json rm = json::array();
                    for (size_t m = 0; m < mods.size(); ++m) rm.push_back(m);
                    for (const auto& x : sp.vecs[j].voas) {
                        if (keys.count(x.key)) {
                            ++present;
                            continue;
                        }
                        const auto it = by_sig.find(sig);
                        put_t.reset();
                        put_t.bind(1, x.key).bind(2, x.name);
                        if (x.name_tex.empty()) put_t.bind_null(3);
                        else put_t.bind(3, x.name_tex);
                        put_t.bind(4, sp.c).bind(5, x.family).bind(6, x.construction).bind(7, sp.md_key).bind(8, rm.dump())
                            .bind(9, static_cast<std::int64_t>(mods.size())).bind(10, depth).bind(11, "rcft:" + x.label);
                        if (it != by_sig.end()) put_t.bind(12, it->second);
                        else put_t.bind_null(12);
                        put_t.run();
                        const std::int64_t tid = out.last_insert_rowid();
                        for (size_t m = 0; m < mods.size(); ++m) {
                            put_m.reset();
                            put_m.bind(1, tid).bind(2, static_cast<std::int64_t>(m)).bind(3, mods[m].first).bind(4, mods[m].second).run();
                        }
                        keys.insert(x.key);
                        if (it != by_sig.end()) ++same;
                        else by_sig.emplace(sig, tid);
                        ++added;
                    }
                }
            }
            voa::engine::Stmt mv(out, "INSERT OR REPLACE INTO meta (key, value) VALUES (?1, ?2)");
            for (const auto& [k, v] : std::vector<std::pair<std::string, std::string>>{
                     {"catalogue_version", version}, {"built_at", std::to_string(std::time(nullptr))},
                     {"rcft_added_from", rcftp}, {"rcft_added_to", in}, {"rcft_extra", extra}}) {
                mv.reset();
                mv.bind(1, k).bind(2, v).run();
            }
            tx.commit();
            }
            out.exec("PRAGMA journal_mode = DELETE");
            std::filesystem::rename(tmp, outp);
            std::printf("%s\n", json{{"out", outp}, {"spaces", todo.size()}, {"theories_added", added}, {"of_them_same_characters_as", same},
                                     {"already_in_catalogue", present}, {"extra_lines", n_extra}, {"modular_data_added", mds_added},
                                     {"errors", errors}, {"seconds", std::time(nullptr) - t0}}.dump().c_str());
            return errors.empty() ? 0 : 3;
        }
        if (argc >= 1 && std::strcmp(argv[0], "rename") == 0) {  // rename --in OLD --out NEW --version N
            std::string in, out, version;
            for (int i = 1; i + 1 < argc; i += 2) {
                if (std::strcmp(argv[i], "--in") == 0) in = argv[i + 1];
                else if (std::strcmp(argv[i], "--out") == 0) out = argv[i + 1];
                else if (std::strcmp(argv[i], "--version") == 0) version = argv[i + 1];
                else throw std::invalid_argument(std::string("unknown option ") + argv[i]);
            }
            if (in.empty() || out.empty() || version.empty()) throw std::invalid_argument("rename needs --in, --out and --version");
            if (std::ifstream(out).good()) throw std::invalid_argument(out + " exists");
            const std::string tmp = out + ".tmp." + std::to_string(::getpid());
            std::remove(tmp.c_str());
            {
                voa::engine::Db src(in, voa::engine::Db::Mode::read_only);
                voa::engine::Stmt v(src, "VACUUM INTO ?");
                v.bind(1, tmp).run();
            }
            json report = {{"in", in}, {"out", out}, {"version", version}};
            {
                voa::engine::Db db(tmp);
                std::vector<std::int64_t> ids;
                std::vector<json> specs;
                std::vector<std::array<std::string, 3>> old;
                {
                    voa::engine::Stmt q(db, "SELECT id, spec, name, coalesce(name_tex, ''), family FROM theory ORDER BY id");
                    while (q.step()) {
                        ids.push_back(q.col_int(0));
                        specs.push_back(json::parse(q.col_text(1)));
                        old.push_back({q.col_text(2), q.col_text(3), q.col_text(4)});
                    }
                }
                const auto set = voa::charlib::voa_names(specs);
                voa::engine::Transaction tx(db);
                voa::engine::Stmt up(db, "UPDATE theory SET name = ?, name_tex = ?, family = ? WHERE id = ?");
                long changed = 0;
                json fam = json::object(), described = json::array(), shared = json::array();
                for (size_t i = 0; i < ids.size(); ++i) {
                    const auto& v = set.names[i];
                    up.bind(1, v.name);
                    if (v.described()) {
                        up.bind_null(2);
                        described.push_back({{"name", v.name}, {"error", v.error}});
                    } else up.bind(2, v.tex);
                    up.bind(3, v.family).bind(4, ids[i]).run();
                    up.reset();
                    changed += old[i][0] != v.name || old[i][1] != (v.described() ? std::string() : v.tex) || old[i][2] != v.family;
                    fam[v.family] = fam.value(v.family, 0) + 1;
                }
                for (const auto& g : set.unresolved) shared.push_back(set.names[g[0]].name);
                voa::engine::Stmt meta(db, "INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)");
                for (const auto& [k, val] : std::vector<std::pair<std::string, std::string>>{
                         {"catalogue_version", version}, {"renamed_from", in}, {"renamed_at", std::to_string(std::time(nullptr))},
                         {"names_code_version", std::string(voa::core::version())}}) {
                    meta.bind(1, k).bind(2, val).run();
                    meta.reset();
                }
                tx.commit();
                report["theories"] = ids.size();
                report["changed"] = changed;
                report["families"] = fam;
                report["described"] = described;
                report["shared_names"] = shared;
            }
            if (std::rename(tmp.c_str(), out.c_str()) != 0) throw std::runtime_error("cannot rename " + tmp + " to " + out);
            std::printf("%s\n", report.dump(1).c_str());
            return 0;
        }
        if (argc < 1 || std::strcmp(argv[0], "build") != 0) {
            std::fprintf(stderr, "usage: voa-admin catalogue build --out PATH [--depth N] [--max-rank R] [--version V] "
                                 "[--specs FILE ...] [--series FIXTURE] [--no-families] [--mtc db/mtc.json]\n"
                                 "       voa-admin catalogue rename --in OLD --out NEW --version N\n");
            return 2;
        }
        std::string out, fixture, version = "1", mtc_path;
        int depth = 40;
        voa::charlib::FamilyOptions opt;
        std::vector<std::string> spec_files;
        bool families = true;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            auto next = [&]() -> std::string {
                if (i + 1 >= argc) throw std::invalid_argument(a + " needs a value");
                return argv[++i];
            };
            if (a == "--out") out = next();
            else if (a == "--depth") depth = std::stoi(next());
            else if (a == "--max-rank") opt.max_rank = std::stol(next());
            else if (a == "--version") version = next();
            else if (a == "--series") fixture = next();
            else if (a == "--mtc") mtc_path = next();
            else if (a == "--no-families") families = false;
            else if (a == "--specs") {
                while (i + 1 < argc && argv[i + 1][0] != '-') spec_files.push_back(argv[++i]);
            } else throw std::invalid_argument("unknown option " + a);
        }
        if (out.empty()) throw std::invalid_argument("--out is required");
        // series from the fixture, by spec id
        std::map<std::string, json> fixture_series;
        std::string series_source;
        if (!fixture.empty()) {
            const json f = read_json(fixture);
            if (f.at("depth").get<int>() < depth) throw std::invalid_argument("the series fixture is shallower than --depth");
            series_source = f.value("source", std::string("fixture"));
            for (const auto& t : f.at("tables"))
                if (!t.contains("error")) fixture_series[t.at("spec_id").get<std::string>()] = t;
        }
        std::vector<Row> rows;
        std::map<std::string, size_t> by_key;
        json report = {{"native", 0}, {"series", 0}, {"dropped_rank", 0}, {"duplicate_spec", 0}, {"failed", json::array()},
                       {"same_voa", json::array()}};
        std::map<std::string, std::vector<std::pair<std::string, std::string>>> series_by_fp;  // fp -> (name, family)
        // dedupe: a series-family or catalogue-model entry with the characters of an earlier one is left out (the
        // entries of the --specs files are kept, with same_characters_as)
        auto add_built = [&](const json& spec, bool dedupe) {
            const auto nm = voa::charlib::voa_name(spec);  // the final names, with discriminators, are set before writing
            const std::string name = nm.name, tex = nm.tex, family = nm.family;
            const std::string key = voa::charlib::spec_id(spec);
            if (by_key.count(key)) {
                report["duplicate_spec"] = report["duplicate_spec"].get<int>() + 1;
                return;
            }
            Row r{key, name, tex, family, "", voa::charlib::canonical_spec(spec).dump(), "native", {}, "", json()};
            try {
                const auto t = voa::charlib::build(spec, depth);
                if (static_cast<long>(t.modules.size()) > opt.max_rank || opt.max_c < t.c) {
                    report["dropped_rank"] = report["dropped_rank"].get<int>() + 1;
                    return;
                }
                r.c = t.c.str();
                for (const auto& m : t.modules) r.modules.emplace_back(m.h.str(), series_json(m.coeffs));
                report["native"] = report["native"].get<int>() + 1;
            } catch (const std::exception& e) {
                const auto it = fixture_series.find(key);
                if (it == fixture_series.end()) {
                    report["failed"].push_back({{"name", name}, {"family", family}, {"error", e.what()}});
                    return;
                }
                r.c = it->second.at("c").get<std::string>();
                r.source = "series:" + series_source;
                for (const auto& m : it->second.at("modules")) {
                    json s = json::array();
                    for (int k = 0; k < depth; ++k) s.push_back(m.at("coeffs").at(static_cast<size_t>(k)));
                    r.modules.emplace_back(m.at("h").get<std::string>(), s.dump());
                }
                // the vacuum at position 0, as charlib::build does for native tables
                const auto v = std::find_if(r.modules.begin(), r.modules.end(), [](const auto& x) { return x.first == "0"; });
                if (v == r.modules.end() || std::count_if(r.modules.begin(), r.modules.end(), [](const auto& x) { return x.first == "0"; }) != 1)
                    throw std::runtime_error("the fixture series of " + name + ": no unique vacuum");
                std::rotate(r.modules.begin(), v, v + 1);
                if (static_cast<long>(r.modules.size()) > opt.max_rank) {
                    report["dropped_rank"] = report["dropped_rank"].get<int>() + 1;
                    return;
                }
                report["series"] = report["series"].get<int>() + 1;
            }
            if (dedupe) {
                auto& earlier = series_by_fp[fingerprint(r)];
                bool keep = earlier.empty();
                // holomorphic entries of equal characters are kept (V_E8^2 and V_D16+: different V_1); by the spec's kind,
                // not the family: L_1(E8) is named V_E8 (family holomorphic) and is the same VOA as the holomorphic V_E8
                if (!keep && spec.value("kind", std::string()) == "holomorphic") {
                    keep = true;
                    for (const auto& [n, fam] : earlier) keep = keep && fam == "holomorphic";
                }
                if (!keep) {
                    json as = json::array();
                    for (const auto& [n, fam] : earlier) as.push_back(n);
                    report["same_voa"].push_back({{"name", name}, {"family", family}, {"as", as}});
                    (r.source == "native" ? report["native"] : report["series"]) =
                        (r.source == "native" ? report["native"] : report["series"]).get<int>() - 1;
                    return;
                }
                earlier.emplace_back(name, family);
            }
            by_key[key] = rows.size();
            rows.push_back(std::move(r));
        };
        if (families)
            for (const auto& e : voa::charlib::series_families(opt)) add_built(e.spec, true);
        // every buildable catalogue model (data/charlib/catalogue-models.json) on its own (e.g. Lattice[[2,1],[1,4]], the partner of 7.1.2@22);
        // a series family, so the ones that are the same VOA as an earlier entry are dropped
        for (const auto& name : families ? voa::charlib::catalogue_model_names() : std::vector<std::string>{}) {
            const json spec = {{"kind", "catalogue"}, {"models", {name}}};
            try {
                voa::charlib::build(spec, 1);
            } catch (const std::exception&) {
                continue;  // not buildable (Boson(R^2=...))
            }
            add_built(spec, true);
        }
        for (const auto& path : spec_files) {
            const json f = read_json(path);
            for (auto it = f.at("tables").begin(); it != f.at("tables").end(); ++it) {
                const json& v = it.value();
                if (!v.at("spec").is_object()) continue;
                add_built(v.at("spec"), false);
            }
        }
        // modular data of the theories (numeric identification against the Atlas)
        std::map<std::string, json> md_records;  // content key -> normalised record (subset of fields)
        json all;
        if (!mtc_path.empty()) {
            all = read_json(mtc_path);
            std::map<std::string, std::vector<const json*>> idx;
            for (const auto& rec : all.at("records")) idx[voa::charlib::md_lookup_key(rec)].push_back(&rec);
            json unident = json::array(), ambiguous = json::array();
            int identified = 0;
            for (auto& r : rows) {
                const auto t = table_of(r);
                const auto it = idx.find(voa::charlib::md_lookup_key(t));
                if (it == idx.end()) {
                    unident.push_back({{"name", r.name}, {"family", r.family}, {"why", "no Atlas datum with this rank, twists and c mod 8"}});
                    continue;
                }
                const auto res = voa::charlib::identify_modular_data(t, it->second);
                if (!res.error.empty() || res.matches.empty()) {
                    unident.push_back({{"name", r.name}, {"family", r.family},
                                       {"why", res.error.empty() ? "no candidate S matches the characters" : res.error}});
                    continue;
                }
                if (res.matches.size() > 1) ambiguous.push_back({{"name", r.name}, {"n", res.matches.size()}});
                r.md_key = res.matches[0].content_key;
                r.row_map = res.matches[0].row_map;
                for (const json* rec : it->second)
                    if (rec->at("content_key") == r.md_key) {
                        json keep = json::object();
                        for (const char* f : {"atlas_id", "content_key", "rank", "N", "c_mod8", "h", "S", "n_selfdual", "n_pairs", "dual"})
                            if (rec->contains(f)) keep[f] = rec->at(f);
                        md_records[r.md_key] = keep;
                    }
                ++identified;
            }
            report["md_identified"] = identified;
            report["md_unidentified"] = unident;
            report["md_ambiguous"] = ambiguous;
        }
        // the names of the whole catalogue: discriminators where two theories would share a name (doc/voa-names.md)
        {
            std::vector<json> specs;
            for (const auto& r : rows) specs.push_back(json::parse(r.spec));
            const auto set = voa::charlib::voa_names(specs);
            json described = json::array(), shared = json::array();
            for (size_t i = 0; i < rows.size(); ++i) {
                const auto& v = set.names[i];
                rows[i].name = v.name;
                rows[i].name_tex = v.described() ? std::string() : v.tex;
                rows[i].family = v.family;
                if (v.described()) described.push_back({{"name", v.name}, {"error", v.error}});
            }
            for (const auto& g : set.unresolved) shared.push_back(rows[g[0]].name);
            report["described"] = described;
            report["shared_names"] = shared;
        }
        // write
        const std::string tmp = out + ".tmp." + std::to_string(::getpid());
        std::remove(tmp.c_str());
        {
            voa::engine::Db db(tmp);
            voa::engine::init_database(db, "catalogue");
            voa::engine::Transaction tx(db);
            voa::engine::Stmt meta(db, "INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)");
            for (const auto& [k, v] : std::vector<std::pair<std::string, std::string>>{
                     {"catalogue_version", version}, {"depth", std::to_string(depth)}, {"max_rank", std::to_string(opt.max_rank)},
                     {"code_version", std::string(voa::core::version())}, {"series_source", series_source}}) {
                meta.bind(1, k).bind(2, v).run();
                meta.reset();
            }
            meta.bind(1, "built_at").bind(2, std::to_string(std::time(nullptr))).run();
            voa::engine::Stmt th(db, "INSERT INTO theory (content_key, name, name_tex, c, family, spec, md_content_key, row_map, "
                                     "n_modules, depth, source, same_characters_as) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)");
            voa::engine::Stmt mc(db, "INSERT INTO module_character (theory_id, module, h, series) VALUES (?, ?, ?, ?)");
            std::map<std::string, std::int64_t> first_with;
            int same = 0;
            for (const auto& r : rows) {
                const std::string fp = fingerprint(r);
                const auto f = first_with.find(fp);
                th.bind(1, r.content_key).bind(2, r.name);
                if (r.name_tex.empty()) th.bind_null(3);
                else th.bind(3, r.name_tex);
                th.bind(4, r.c).bind(5, r.family).bind(6, r.spec);
                if (r.md_key.empty()) th.bind_null(7).bind_null(8);
                else th.bind(7, r.md_key).bind(8, r.row_map.dump());
                th.bind(9, static_cast<std::int64_t>(r.modules.size())).bind(10, depth).bind(11, r.source);
                if (f == first_with.end()) th.bind_null(12);
                else {
                    th.bind(12, f->second);
                    ++same;
                }
                th.run();
                th.reset();
                const std::int64_t id = db.last_insert_rowid();
                if (f == first_with.end()) first_with[fp] = id;
                for (size_t m = 0; m < r.modules.size(); ++m) {
                    mc.bind(1, id).bind(2, static_cast<std::int64_t>(m)).bind(3, r.modules[m].first).bind(4, r.modules[m].second).run();
                    mc.reset();
                }
            }
            voa::engine::Stmt md(db, "INSERT INTO modular_datum (content_key, atlas_id, rank, record) VALUES (?, ?, ?, ?)");
            for (const auto& [k, rec] : md_records) {
                md.bind(1, k).bind(2, rec.value("atlas_id", std::string())).bind(3, rec.at("rank").get<std::int64_t>()).bind(4, rec.dump()).run();
                md.reset();
            }
            tx.commit();
            report["same_characters"] = same;
            report["modular_data"] = md_records.size();
        }
        if (std::rename(tmp.c_str(), out.c_str()) != 0) throw std::runtime_error("cannot rename " + tmp + " to " + out);
        report["theories"] = rows.size();
        report["out"] = out;
        std::printf("%s\n", report.dump(1).c_str());
        return report["failed"].empty() ? 0 : 3;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin catalogue: %s\n", e.what());
        return 1;
    }
}
