// voa-admin db ...: database administration (doc/db-schema.md).
//
//   voa-admin db init --kind {rcft|bootstrap_data|archive|catalogue} --path FILE
//   voa-admin db status --path bootstrap_data.db            JSON: jobs by module/state, running jobs, results
//   voa-admin db snapshot --path FILE --out SNAPSHOT        consistent copy (VACUUM INTO)
//   voa-admin db migrate --path FILE                         add what a newer schema has (idempotent):
//       bootstrap_data 3 = vector.orbit_size, 4 = the scan indexes; rcft 2 = character_vector.orbit_size,
//       rcft 3 = completeness 'counted' and character_space.candidate_count (the table is rebuilt: one transaction),
//       rcft 4 = names and families by doc/voa-names.md (voa rebuilt), rcft 5 = the table retired_label (empty),
//       rcft 6 = admissible counts and candidate_state (character_space rebuilt again; counted spaces 'pending').
//       Schema 8 (VOAs and constructions) is a migration of its own, from schema 7 and with archive.db:
//       voa-admin rcft migrate-voas (doc/schema8.md).
//   voa-admin db orbit-reduce --path bootstrap_data.db [--dry-run 1]
//       One vector per Aut(datum) orbit (Part I, Sec. 2.6): in every result the vectors that are
//       not the smallest of their orbit are deleted and the representative gets orbit_size. An orbit whose
//       finished members disagree on the verdict, or whose representative is missing, is left alone and reported.
//   voa-admin db seed-test --path FILE --targets N --module M --budget S [--params JSON]
//       (engine tests only: one dummy datum, N targets and a job per target)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <optional>
#include <regex>
#include <string>
#include <vector>

#include "charlib/naming.hpp"
#include "engine/queue.hpp"
#include "engine/schema.hpp"
#include "engine/worker.hpp"
#include "nlohmann/json.hpp"
#include "vvmf/orbits.hpp"

using nlohmann::json;
using namespace voa::engine;

namespace {

std::string arg(int argc, char** argv, const char* name, const char* dflt = nullptr) {
    for (int i = 0; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
    if (dflt) return dflt;
    throw std::invalid_argument(std::string(name) + " is required");
}

int db_status(const std::string& path) {
    Db db(path, Db::Mode::read_only);
    json out;
    out["path"] = path;
    out["kind"] = db.meta("kind").value_or("?");
    out["schema_version"] = db.meta("schema_version").value_or("?");
    json jobs = json::object();
    {
        Stmt s(db, "SELECT module, state, COUNT(*) FROM job GROUP BY module, state");
        while (s.step()) jobs[s.col_text(0)][s.col_text(1)] = s.col_int(2);
    }
    out["jobs"] = jobs;
    json running = json::array();
    {
        Stmt s(db, "SELECT id, module, lease_owner, lease_epoch, started_at, lease_until, rounds, attempts FROM job "
                   "WHERE state = 'running' ORDER BY id");
        const auto now = unix_now();
        while (s.step())
            running.push_back({{"job", s.col_int(0)}, {"module", s.col_text(1)}, {"owner", s.col_text(2)},
                               {"epoch", s.col_int(3)}, {"age_s", now - s.col_int(4)}, {"lease_left_s", s.col_int(5) - now},
                               {"rounds", s.col_int(6)}, {"attempts", s.col_int(7)}});
    }
    out["running"] = running;
    json failed = json::array();
    {
        Stmt s(db, "SELECT id, module, error FROM job WHERE state = 'failed' ORDER BY id LIMIT 20");
        while (s.step()) failed.push_back({{"job", s.col_int(0)}, {"module", s.col_text(1)}, {"error", s.col_text(2)}});
    }
    out["failed"] = failed;
    {
        Stmt s(db, "SELECT COUNT(*), MAX(finished_at) FROM result");
        s.step();
        out["results"] = s.col_int(0);
        if (!s.col_null(1)) out["last_result_at"] = s.col_int(1);
    }
    std::cout << out.dump(1) << "\n";
    return 0;
}

bool has_column(Db& db, const std::string& table, const std::string& column) {
    Stmt s(db, "SELECT 1 FROM pragma_table_info(?1) WHERE name = ?2");
    s.bind(1, table).bind(2, column);
    return s.step();
}

// rcft schema 3 (completeness 'counted', character_space.candidate_count). SQLite cannot alter a CHECK constraint, so
// the table is rebuilt the documented way (sqlite.org/lang_altertable.html, "Making Other Kinds Of Table Schema
// Changes"): with the foreign keys off, in one transaction, the table of schema/rcft.sql is created under another
// name, every row copied with its id, the old table dropped, the new one renamed and its indexes created; the
// foreign key check and the row count must pass before the commit. character_vector refers to the table by name and
// keeps its ids, so nothing else changes. Every column the old table has and schema/rcft.sql keeps is copied (schema
// 3 added candidate_count, schema 6 the admissible columns and candidate_state: new columns start NULL).
void rebuild_character_space(Db& db) {
    const std::string sql(schema_sql("rcft"));
    const std::string head = "CREATE TABLE character_space (";
    const auto b = sql.find(head);
    const auto e = b == std::string::npos ? b : sql.find("\n);", b);
    if (e == std::string::npos) throw std::runtime_error("schema/rcft.sql: no CREATE TABLE character_space");
    std::string ddl = sql.substr(b, e + 3 - b);
    ddl.replace(0, head.size(), "CREATE TABLE character_space_v3 (");
    std::vector<std::string> indexes;  // the indexes schema/rcft.sql makes on the table
    for (size_t p = sql.find("CREATE INDEX "); p != std::string::npos; p = sql.find("CREATE INDEX ", p + 1)) {
        const std::string stmt = sql.substr(p, sql.find(';', p) - p);
        if (stmt.find(" ON character_space(") != std::string::npos) indexes.push_back(stmt);
    }
    std::string cols;
    {
        Stmt q(db, "SELECT name FROM pragma_table_info('character_space')");
        while (q.step()) {
            const std::string col = q.col_text(0);
            const bool kept = ddl.find("\n    " + col + " ") != std::string::npos;  // a column line of the new DDL
            if (kept) cols += (cols.empty() ? "" : ", ") + col;
        }
    }
    auto count = [&](const std::string& table) {
        Stmt s(db, "SELECT COUNT(*) FROM " + table);
        s.step();
        return s.col_int(0);
    };
    db.exec("PRAGMA foreign_keys = OFF");  // not inside a transaction: SQLite ignores it there
    try {
        Transaction tx(db);
        const auto before = count("character_space");
        db.exec(ddl);
        db.exec("INSERT INTO character_space_v3 (" + cols + ") SELECT " + cols + " FROM character_space ORDER BY id");
        if (count("character_space_v3") != before) throw std::runtime_error("character_space: rows lost in the copy");
        db.exec("DROP TABLE character_space");
        db.exec("ALTER TABLE character_space_v3 RENAME TO character_space");
        for (const auto& ix : indexes) db.exec(ix);
        {
            Stmt fk(db, "PRAGMA foreign_key_check");
            if (fk.step()) throw std::runtime_error("character_space rebuilt: the foreign key check fails (" + fk.col_text(0) + ")");
        }
        if (count("character_space") != before) throw std::runtime_error("character_space: rows lost in the rebuild");
        tx.commit();
    } catch (...) {
        db.exec("PRAGMA foreign_keys = ON");
        throw;
    }
    db.exec("PRAGMA foreign_keys = ON");
}

// The remark an old VOA name held (rcft schema 4, doc/voa-names.md principle 5: remarks go to the reference): Schellekens'
// number; a hand-written description (V_1, the automorphism, another construction of the same VOA), kept whole; the
// note that V_D16+ has the characters of V_E8^2. A respelling (SU(3)_1, Ex(...)/n, calG_11) leaves nothing, and neither
// does a key of the earlier databases (nrw:...): rcft.db refers to Atlas records only.
std::string remark_of(const std::string& old, const std::string& family) {
    for (const char* key : {"nrw:", "freec:", "family:", "isolated:"})
        if (old.find(key) != std::string::npos) return "";
    std::smatch m;
    static const std::regex schell(R"(^Schellekens (\d+): )");
    if (std::regex_search(old, m, schell)) return "No. " + m[1].str() + " of Schellekens' list (hep-th/9205072).";
    static const std::vector<std::string> marks = {" = ", "V_1", "inner", "both constructed", "Com of", "Com_", "lattice theory", "mirror", "Klein",
                                                   "charge conjugation", "extension of", "glued by", " // ", " / Z", "^(w x theta)"};
    bool desc = false;
    for (const auto& k : marks) desc = desc || old.find(k) != std::string::npos;
    // an earlier extension name of a VOA whose stored construction is another (a commutant): another description
    static const std::regex manual_ex(R"(^Ex\([^;]*\)$)");
    if (!desc && std::regex_match(old, manual_ex) && old.find(" x ") == std::string::npos && family != "extension" && family != "affine-ext")
        desc = true;
    if (desc) {
        static const std::regex on_label(R"( on \d+\.\d+\.\d+)"), label(R"((^|[^\w:@.])\d+\.\d+\.\d+($|[^\w@.]))");
        const std::string t = std::regex_replace(old, on_label, "");  // "on 6.15.1": a datum of the NRW list
        if (std::regex_search(t, label)) return "";
        return "Also described as: " + t + ".";
    }
    if (old.find("(or V_D16+)") != std::string::npos) return "The same characters with V_D16+ in place of V_E8^2.";
    return "";
}

// rcft schema 4 (doc/voa-names.md): voa.name_tex becomes nullable and voa.family is checked against the 13 families,
// so the table is rebuilt as in rebuild_character_space. Every row keeps its id, label, content key, c and construction;
// name, name_tex and family are computed from the construction (lib/charlib/naming, discriminators over the whole
// table), and the remark of the old name is added to the reference (remark_of). Returns a report.
json rebuild_voa(Db& db) {
    // the table `voa` of schema 4 to 7 (schema/rcft.sql now declares the one of schema 8, where a row is a VOA and
    // the constructions are rows of `construction`: voa-admin rcft migrate-voas)
    const std::string ddl =
        "CREATE TABLE voa_v4 (id INTEGER PRIMARY KEY, label TEXT NOT NULL UNIQUE, content_key TEXT NOT NULL UNIQUE, name TEXT NOT NULL, "
        "name_tex TEXT, c TEXT NOT NULL, family TEXT NOT NULL CHECK (family IN ('holomorphic', 'exotic', 'minimal', 'minimal-D', 'minimal-E', "
        "'affine', 'affine-ext', 'lattice', 'parafermion', 'product', 'extension', 'orbifold', 'commutant')), construction TEXT NOT NULL, "
        "reference TEXT);";
    const std::vector<std::string> indexes;
    struct Row {
        std::int64_t id;
        std::string label, key, name, tex, c, family, construction;
        std::optional<std::string> reference;
    };
    std::vector<Row> rows;
    {
        Stmt q(db, "SELECT id, label, content_key, name, name_tex, c, family, construction, reference FROM voa ORDER BY id");
        while (q.step())
            rows.push_back({q.col_int(0), q.col_text(1), q.col_text(2), q.col_text(3), q.col_opt_text(4).value_or(""), q.col_text(5),
                            q.col_text(6), q.col_text(7), q.col_opt_text(8)});
    }
    std::vector<json> specs;
    for (const auto& r : rows) specs.push_back(json::parse(r.construction));
    const auto set = voa::charlib::voa_names(specs);
    json report = {{"voas", rows.size()}, {"renamed", 0}, {"family_changed", 0}, {"remarks", 0}, {"described", json::array()},
                   {"shared_names", json::array()}, {"families", json::object()}};
    for (const auto& g : set.unresolved) {
        json labels = json::array();
        for (size_t i : g) labels.push_back(rows[i].label);
        report["shared_names"].push_back({{"name", set.names[g[0]].name}, {"voas", labels}});
    }
    db.exec("PRAGMA foreign_keys = OFF");  // not inside a transaction: SQLite ignores it there
    try {
        Transaction tx(db);
        db.exec(ddl);
        Stmt ins(db, "INSERT INTO voa_v4 (id, label, content_key, name, name_tex, c, family, construction, reference) "
                     "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)");
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& r = rows[i];
            const auto& v = set.names[i];
            if (v.family.empty()) throw std::runtime_error(r.label + ": no family (" + v.error + ")");
            std::optional<std::string> ref = r.reference;
            const std::string rem = remark_of(r.name, v.family);
            if (!rem.empty() && (!ref || ref->find(rem) == std::string::npos)) {
                ref = ref && !ref->empty() ? *ref + " " + rem : rem;
                report["remarks"] = report["remarks"].get<long>() + 1;
            }
            ins.bind(1, r.id).bind(2, r.label).bind(3, r.key).bind(4, v.name);
            if (v.described()) {
                ins.bind_null(5);
                report["described"].push_back({{"voa", r.label}, {"name", v.name}, {"error", v.error}});
            } else ins.bind(5, v.tex);
            ins.bind(6, r.c).bind(7, v.family).bind(8, r.construction);
            if (ref) ins.bind(9, *ref);
            else ins.bind_null(9);
            ins.run();
            ins.reset();
            report["renamed"] = report["renamed"].get<long>() + (r.name != v.name || r.tex != (v.described() ? std::string() : v.tex));
            report["family_changed"] = report["family_changed"].get<long>() + (r.family != v.family);
            report["families"][v.family] = report["families"].value(v.family, 0L) + 1;
        }
        auto count = [&](const std::string& table) {
            Stmt s(db, "SELECT COUNT(*) FROM " + table);
            s.step();
            return s.col_int(0);
        };
        if (count("voa_v4") != static_cast<std::int64_t>(rows.size())) throw std::runtime_error("voa: rows lost in the copy");
        db.exec("DROP TABLE voa");
        db.exec("ALTER TABLE voa_v4 RENAME TO voa");
        for (const auto& ix : indexes) db.exec(ix);
        {
            Stmt fk(db, "PRAGMA foreign_key_check");
            if (fk.step()) throw std::runtime_error("voa rebuilt: the foreign key check fails (" + fk.col_text(0) + ")");
        }
        if (count("voa") != static_cast<std::int64_t>(rows.size())) throw std::runtime_error("voa: rows lost in the rebuild");
        Stmt s(db, "UPDATE meta SET value = '4' WHERE key = 'schema_version' AND CAST(value AS INTEGER) < 4");
        s.run();
        tx.commit();
    } catch (...) {
        db.exec("PRAGMA foreign_keys = ON");
        throw;
    }
    db.exec("PRAGMA foreign_keys = ON");
    return report;
}

// rcft schema 5: the table retired_label and its index as schema 5 to 7 had them (created empty; schema 8 rebuilds
// the table with its foreign key and triggers: voa-admin rcft migrate-voas)
void add_retired_label(Db& db) {
    Transaction tx(db);
    db.exec("CREATE TABLE retired_label (label TEXT PRIMARY KEY, kind TEXT NOT NULL CHECK (kind IN ('voa', 'vector')), replaced_by TEXT, "
            "content_key TEXT NOT NULL, reason TEXT NOT NULL, retired_at TEXT NOT NULL);");
    db.exec("CREATE INDEX retired_label_key ON retired_label(kind, content_key);");
    Stmt s(db, "UPDATE meta SET value = '5' WHERE key = 'schema_version' AND CAST(value AS INTEGER) < 5");
    s.run();
    tx.commit();
}

bool has_table(Db& db, const std::string& table) {
    Stmt s(db, "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ?1");
    s.bind(1, table);
    return s.step();
}

bool column_not_null(Db& db, const std::string& table, const std::string& column) {
    Stmt s(db, "SELECT \"notnull\" FROM pragma_table_info(?1) WHERE name = ?2");
    s.bind(1, table).bind(2, column);
    return s.step() && s.col_int(0) != 0;
}

int db_migrate(const std::string& path) {
    Db db(path);
    const std::string kind = db.meta("kind").value_or("");
    json done = json::array(), names;
    auto add = [&](const std::string& table, const std::string& column, const std::string& decl, const std::string& version) {
        if (!has_column(db, table, column)) {
            db.exec("ALTER TABLE " + table + " ADD COLUMN " + column + " " + decl);
            done.push_back(table + "." + column);
        }
        Stmt s(db, "UPDATE meta SET value = ?1 WHERE key = 'schema_version' AND CAST(value AS INTEGER) < CAST(?1 AS INTEGER)");
        s.bind(1, version).run();
    };
    if (kind == "bootstrap_data") {
        add("vector", "orbit_size", "INTEGER NOT NULL DEFAULT 1", "3");
        // schema 4: the scan indexes (schema/bootstrap_data.sql, lib/engine/scan.hpp); on a live database each
        // CREATE INDEX is one write transaction that reads every vector row
        const std::vector<std::pair<std::string, std::string>> indexes = {
            {"vector_result", "vector(result_id, id)"},  // missing in older databases
            {"vector_mlde_todo", "vector(result_id, id, lease_until) WHERE mlde_status = 'pending'"},
            {"vector_excl_todo", "vector(result_id, mlde_status, id, lease_until) WHERE excl_status = 'pending'"},
            {"vector_ident_todo", "vector(result_id, excl_status, id, lease_until) WHERE ident_status = 'pending'"},
            {"vector_mlde_deferred", "vector(result_id, id) WHERE mlde_status = 'deferred'"},
            {"vector_excl_deferred", "vector(result_id, id) WHERE excl_status = 'deferred'"},
            {"vector_ident_deferred", "vector(result_id, id) WHERE ident_status = 'deferred'"},
            {"vector_mlde_input", "vector(result_id, mlde_input) WHERE mlde_status IN ('done', 'failed')"},
            {"vector_excl_input", "vector(result_id, excl_input) WHERE excl_status IN ('done', 'failed')"},
            {"vector_ident_input", "vector(result_id, ident_input) WHERE ident_status IN ('done', 'failed')"}};
        for (const auto& [name, on] : indexes) {
            Stmt s(db, "SELECT 1 FROM sqlite_master WHERE type = 'index' AND name = ?1");
            s.bind(1, name);
            if (s.step()) continue;
            db.exec("CREATE INDEX " + name + " ON " + on);
            done.push_back(name);
        }
        Stmt s(db, "UPDATE meta SET value = '4' WHERE key = 'schema_version' AND CAST(value AS INTEGER) < 4");
        s.run();
    } else if (kind == "rcft") {
        add("character_vector", "orbit_size", "INTEGER NOT NULL DEFAULT 1", "2");
        if (!has_column(db, "character_space", "candidate_count")) {
            rebuild_character_space(db);
            done.push_back("character_space.candidate_count");
            done.push_back("character_space.completeness 'counted'");
        }
        Stmt s(db, "UPDATE meta SET value = '3' WHERE key = 'schema_version' AND CAST(value AS INTEGER) < 3");
        s.run();
        if (column_not_null(db, "voa", "name_tex")) {  // schema 4: names and families by doc/voa-names.md
            names = rebuild_voa(db);
            done.push_back("voa.name_tex nullable");
            done.push_back("voa.family checked");
        }
        Stmt s4(db, "UPDATE meta SET value = '4' WHERE key = 'schema_version' AND CAST(value AS INTEGER) < 4");
        s4.run();
        if (!has_table(db, "retired_label")) {  // schema 5: labels are append-only, the retired ones are listed
            add_retired_label(db);
            done.push_back("retired_label");
        }
        Stmt s5(db, "UPDATE meta SET value = '5' WHERE key = 'schema_version' AND CAST(value AS INTEGER) < 5");
        s5.run();
        if (!has_column(db, "character_space", "admissible_count")) {  // schema 6 (new CHECKs: the table is rebuilt)
            rebuild_character_space(db);
            done.push_back("character_space.admissible_count, admissible_depth, admissible_source, candidate_state");
        }
        {
            // schema 6: a counted space's candidate_count becomes the orbits of the candidates after Lemma G; a count
            // of the earlier meaning (before every exclusion test) is kept but marked 'pending' until it is replaced
            Transaction tx(db);
            Stmt p(db, "UPDATE character_space SET candidate_state = 'pending' WHERE completeness = 'counted' AND candidate_state IS NULL");
            p.run();
            Stmt s6(db, "UPDATE meta SET value = '6' WHERE key = 'schema_version' AND CAST(value AS INTEGER) < 6");
            s6.run();
            tx.commit();
        }
    }
    json out = {{"path", path}, {"kind", kind}, {"added", done}, {"schema_version", db.meta("schema_version").value_or("?")}};
    if (!names.is_null()) out["names"] = names;
    std::cout << out.dump() << "\n";
    return 0;
}

// the vector a as machine integers (nullopt: an entry does not fit; such a result is not reduced)
std::optional<std::vector<long>> parse_longs(const std::string& text) {
    std::vector<long> out;
    for (const auto& x : json::parse(text)) {
        if (!x.is_number_integer()) return std::nullopt;
        out.push_back(x.get<long>());
    }
    return out;
}

int db_orbit_reduce(int argc, char** argv) {
    const std::string path = arg(argc, argv, "--path");
    const bool dry = std::string(arg(argc, argv, "--dry-run", "0")) != "0";
    Db db(path);
    if (!has_column(db, "vector", "orbit_size")) throw std::runtime_error("run `voa-admin db migrate` first (vector.orbit_size is missing)");
    struct Res {
        std::int64_t id;
        std::string atlas, c, a_to_p, dual, aut;
    };
    std::vector<Res> rs;
    {
        Stmt s(db, "SELECT r.id, m.atlas_id, t.c, r.a_to_p, m.dual, m.automorphisms FROM result r JOIN target t ON t.id = r.target_id "
                   "JOIN mtc m ON m.id = t.mtc_id WHERE r.a_to_p IS NOT NULL AND m.automorphisms IS NOT NULL ORDER BY r.id");
        while (s.step()) rs.push_back({s.col_int(0), s.col_text(1), s.col_text(2), s.col_text(3), s.col_text(4), s.col_text(5)});
    }
    json report = json::array();
    long total_deleted = 0, total_kept = 0, total_conflict = 0, total_missing = 0;
    for (const auto& r : rs) {
        const json dual = json::parse(r.dual);
        int nsd = 0;
        for (size_t a = 1; a < dual.size(); ++a) nsd += dual[a].get<size_t>() == a;
        const int np = (static_cast<int>(dual.size()) - 1 - nsd) / 2;
        std::vector<std::pair<int, int>> coords;
        const json a_to_p = json::parse(r.a_to_p);  // named: a range-for over parse(...).at(...) would dangle
        for (const auto& x : a_to_p.at("coords")) coords.emplace_back(x[0].get<int>(), x[1].get<int>());
        std::vector<std::vector<int>> auts;
        for (const auto& x : json::parse(r.aut)) auts.push_back(x.get<std::vector<int>>());
        const auto om = voa::vvmf::orbit_maps(auts, nsd, np, coords);
        if (om.trivial()) continue;
        struct Member {
            std::int64_t id;
            bool rep;
            std::string verdict;
        };
        std::map<std::vector<long>, std::pair<long, std::vector<Member>>> orbits;  // representative -> (size, members)
        bool big = false;
        {
            Stmt v(db, "SELECT id, a, verdict FROM vector WHERE result_id = ?");
            v.bind(1, r.id);
            while (v.step()) {
                const auto a = parse_longs(v.col_text(1));
                if (!a) { big = true; break; }
                const auto o = voa::vvmf::orbit_of(om, *a);
                auto& e = orbits[o.representative];
                e.first = o.size;
                e.second.push_back({v.col_int(0), o.representative == *a, v.col_text(2)});
            }
        }
        if (big) {
            report.push_back({{"result", r.id}, {"atlas_id", r.atlas}, {"c", r.c}, {"skipped", "an entry of a is not a machine integer"}});
            continue;
        }
        std::vector<std::int64_t> del;
        std::vector<std::pair<std::int64_t, long>> sizes;
        long conflict = 0, missing = 0, vectors = 0;
        for (const auto& [rep, e] : orbits) {
            vectors += static_cast<long>(e.second.size());
            std::string verdict;
            bool agree = true;
            std::int64_t rep_id = 0;
            for (const auto& m : e.second) {
                if (m.rep) rep_id = m.id;
                if (m.verdict == "pending") continue;
                if (verdict.empty()) verdict = m.verdict;
                else agree = agree && verdict == m.verdict;
            }
            if (!agree) { ++conflict; continue; }  // the tests are invariant: a disagreement is a bug, nothing is deleted
            if (!rep_id) { ++missing; continue; }
            sizes.emplace_back(rep_id, e.first);
            for (const auto& m : e.second)
                if (!m.rep) del.push_back(m.id);
        }
        if (del.empty() && conflict == 0 && missing == 0 && sizes.empty()) continue;
        report.push_back({{"result", r.id}, {"atlas_id", r.atlas}, {"c", r.c}, {"aut_maps", om.maps.size()}, {"vectors", vectors},
                          {"orbits", orbits.size()}, {"deleted", del.size()}, {"verdict_conflicts", conflict}, {"missing_representative", missing}});
        total_deleted += static_cast<long>(del.size());
        total_kept += static_cast<long>(orbits.size());
        total_conflict += conflict;
        total_missing += missing;
        if (dry) continue;
        // short transactions: the workers write to the same database
        for (size_t k = 0; k < sizes.size(); k += 5000) {
            Transaction tx(db);
            Stmt u(db, "UPDATE vector SET orbit_size = ?1 WHERE id = ?2");
            for (size_t i = k; i < std::min(sizes.size(), k + 5000); ++i) {
                u.bind(1, static_cast<std::int64_t>(sizes[i].second)).bind(2, sizes[i].first).run();
                u.reset();
            }
            tx.commit();
        }
        for (size_t k = 0; k < del.size(); k += 5000) {
            Transaction tx(db);
            Stmt d(db, "DELETE FROM vector WHERE id = ?1");
            for (size_t i = k; i < std::min(del.size(), k + 5000); ++i) {
                d.bind(1, del[i]).run();
                d.reset();
            }
            tx.commit();
        }
    }
    std::cout << json{{"path", path}, {"dry_run", dry}, {"deleted", total_deleted}, {"orbits_in_reduced_results", total_kept},
                      {"verdict_conflicts", total_conflict}, {"missing_representative", total_missing}, {"results", report}}.dump(1) << "\n";
    return total_conflict ? 3 : 0;
}

int db_seed_test(int argc, char** argv) {
    const std::string path = arg(argc, argv, "--path");
    const int n = std::stoi(arg(argc, argv, "--targets"));
    const std::string module = arg(argc, argv, "--module");
    const int budget = std::stoi(arg(argc, argv, "--budget", "60"));
    const std::string params = arg(argc, argv, "--params", "{}");
    Db db(path);
    init_database(db, "bootstrap_data");
    db.exec("INSERT OR IGNORE INTO mtc (content_key, atlas_id, rank, conductor, c_mod8, h, s_hat, dual, fusion) "
            "VALUES ('test', 'B01-00000', 1, 1, '0', '[\"0\"]', '[[{\"N\":1,\"c\":[\"1\"]}]]', '[0]', '[[0,0,0,1]]')");
    Queue q(db);
    for (int t = 1; t <= n; ++t) {
        Stmt s(db, "INSERT OR IGNORE INTO target (content_key, mtc_id, c) VALUES (?1, 1, ?2)");
        s.bind(1, "test-" + std::to_string(t)).bind(2, std::to_string(t));
        s.run();
        Stmt id(db, "SELECT id FROM target WHERE content_key = ?1");
        id.bind(1, "test-" + std::to_string(t));
        id.step();
        q.enqueue(module, id.col_int(0), params, budget, unix_now());
    }
    std::cout << "seeded " << n << " targets and jobs of module " << module << " in " << path << "\n";
    return 0;
}

}  // namespace

int db_command(int argc, char** argv) {
    if (argc < 1) {
        std::fprintf(stderr, "usage: voa-admin db {init|status|snapshot|migrate|orbit-reduce|seed-test} ...\n");
        return 2;
    }
    const std::string sub = argv[0];
    try {
        if (sub == "init") {
            Db db(arg(argc, argv, "--path"));
            init_database(db, arg(argc, argv, "--kind"));
            std::cout << "initialised " << db.path() << " as " << arg(argc, argv, "--kind") << "\n";
            return 0;
        }
        if (sub == "status") return db_status(arg(argc, argv, "--path"));
        if (sub == "snapshot") {
            Db db(arg(argc, argv, "--path"), Db::Mode::read_only);
            db.snapshot_to(arg(argc, argv, "--out"));
            std::cout << arg(argc, argv, "--out") << "\n";
            return 0;
        }
        if (sub == "migrate") return db_migrate(arg(argc, argv, "--path"));
        if (sub == "orbit-reduce") return db_orbit_reduce(argc, argv);
        if (sub == "seed-test") return db_seed_test(argc, argv);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin db %s: %s\n", sub.c_str(), e.what());
        return 1;
    }
    std::fprintf(stderr, "voa-admin db: unknown subcommand '%s'\n", sub.c_str());
    return 2;
}
