// voa-admin rcft migrate-voas | counts | identities: rcft.db schema 8 (doc/db-schema.md; doc/schema8.md).
//
//   voa-admin rcft migrate-voas --rcft rcft.db --archive archive.db [--decisions FILE] [--depth 30] [--charlib-cache DIR]
//                               [--now ISO] [--report FILE]
//       rcft.db 7 -> 8, in one transaction (archive.db is only read). A row of the schema-7 table `voa` is one
//       construction; schema 8 has one row of `voa` per VOA and one row of `construction` per construction.
//         1. construction := every row of voa (same id), realization := voa_realization.
//         2. voa := one row per VOA. The rows of a vector are grouped as `rcft same-characters` groups them (by
//            construction, by a proven identity, by a recorded group); the migration REFUSES to run while that check
//            reports an undecided vector or a problem. A VOA keeps the id, the label and the reference of its first
//            row (smallest id), which is its defining and its primary construction; the labels of its other rows are
//            retired with replaced_by (old links redirect).
//         3. The rows that the stored-twice merges retired (archive.db provenance, kind construction, method
//            stored-twice) come back as constructions of the VOA their label was replaced by, with the row maps kept
//            there, when something links them to a construction of that VOA today: the construction form, a proven
//            identity, the decision archived with the row (an --also merge), or a group of the record. A row that
//            nothing links goes to pending_construction, and its retired label loses replaced_by (the reason keeps
//            what it was; the report lists it): a label cannot say what the tables do not.
//         4. The seed's "alternatives" (provenance, method seed: recorded as the same VOA as a stored row without any
//            reason): linked to a construction of that VOA by the construction form or an identity they are
//            constructions of it; the others go to pending_construction. Their row maps are computed from the
//            characters (to --depth coefficients, against the VOA's defining construction).
//            What every further construction of a VOA says (`how`, `same_as`, `reason`, construction_identity) is THE
//            CHAIN of the VOA (voas.hpp `chain`; doc/db-schema.md "The chain of a VOA"), computed once all its
//            constructions are known: each names the construction of the VOA it is linked to, the links lead to the
//            defining construction, and a decision is stored with its own text for a construction it is about.
//         5. identity, identity_side := the identity table built into this binary (data/voa/identities.json; the
//            migration refuses to run with VOA_IDENTITIES set: a trial table is never written as proven); vector_relation, its
//            members and voa_invariant := the record (data/voa/same-characters.json, or --decisions FILE).
//         6. voa.reference: a sentence "Also described as: X." is removed when X is the name of a construction the VOA
//            now has (the row says it); the others stay. The remark on V_D16+ stays (the twins are not decided).
//         7. meta.schema_version = 8, meta.updated_at = --now.
//       Every construction gets its current_group; the constructions that come back get their names from the naming
//       code over the whole table, and no name of a row of schema 7 is changed (a name the pass would change is
//       reported). The transaction is rolled back unless every row of the old voa and voa_realization is found
//       again, every other table is untouched, every vector with a VOA still has one and the foreign keys hold.
//       Everything is read inside that one transaction (BEGIN IMMEDIATE before the first read).
//       On a file at schema 8 nothing is written (the file is opened read-only first). --now fixes every time stamp
//       the migration writes, so two runs from one copy give the same content. Prints the report (JSON).
//   voa-admin rcft counts --rcft rcft.db
//       The three counts: vectors with a VOA, VOAs, constructions (and what goes with them). Schema 8 only.
//   voa-admin rcft identities --rcft rcft.db [--record [FILE]] [--replace 1]
//       The identity tables against the table built into this binary; --record writes the tables from the built-in
//       table (or FILE): after an identity was added to data/voa/identities.json.
#include "voas.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <set>

#include "charlib/charlib.hpp"
#include "core/sha256.hpp"
#include "engine/schema.hpp"
#include "voa_data.hpp"

using nlohmann::json;
using voa::engine::Db;
using voa::engine::Stmt;
using voa::engine::Transaction;

// src/voa-admin/rcft.cpp
std::string same_characters(const voa::charlib::CharTable& A, const std::vector<int>& ra, const voa::charlib::CharTable& B,
                            const std::vector<int>& rb, int depth);

namespace voa::admin {

int schema_version(Db& db) {
    const auto v = db.meta("schema_version");
    return v ? std::atoi(v->c_str()) : 0;
}

void require_schema8(Db& db, const std::string& command) {
    const int v = schema_version(db);
    if (v != 8)
        throw std::runtime_error(command + ": " + db.path() + " is at schema " + std::to_string(v) + ", this command needs 8 "
                                 "(voa-admin rcft migrate-voas --rcft ... --archive ...; doc/schema8.md)");
}

namespace {
const std::vector<std::string>& code_rules() {  // the rules lib/charlib/naming applies when they are not "off"
    static const std::vector<std::string> r = {"e8-split"};
    return r;
}
bool has_table(Db& db, const std::string& table) {
    Stmt s(db, "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ?1");
    s.bind(1, table);
    return s.step();
}
std::int64_t scalar(Db& db, const std::string& sql) {
    Stmt s(db, sql);
    s.step();
    return s.col_int(0);
}
}  // namespace

json identities_of(Db& db) {
    json doc = {{"identities", json::array()}, {"rules", json::array()}, {"symmetries", json::array()}};
    std::set<std::string> rules;
    Stmt q(db, "SELECT id, kind, statement, basis, reference, reviewed, note, body FROM identity ORDER BY id");
    Stmt sd(db, "SELECT name, spec FROM identity_side WHERE identity_id = ?1 ORDER BY n");
    while (q.step()) {
        json e = {{"id", q.col_text(0)}, {"statement", q.col_text(2)}, {"basis", q.col_text(3)}, {"reference", q.col_text(4)}};
        if (!q.col_null(5)) e["reviewed"] = q.col_text(5);
        if (!q.col_null(6)) e["note"] = q.col_text(6);
        const std::string kind = q.col_text(1);
        if (kind == "list") {
            e["sides"] = json::array();
            sd.reset();
            sd.bind(1, q.col_text(0));
            while (sd.step()) e["sides"].push_back({{"name", sd.col_text(0)}, {"spec", json::parse(sd.col_text(1))}});
            doc["identities"].push_back(e);
        } else if (kind == "rule") {
            rules.insert(q.col_text(0));
            doc["rules"].push_back(e);
        } else {
            if (!q.col_null(7)) e.update(json::parse(q.col_text(7)));
            doc["symmetries"].push_back(e);
        }
    }
    json off = json::array();
    for (const auto& r : code_rules())
        if (!rules.count(r)) off.push_back(r);
    if (!off.empty()) doc["off"] = off;
    return doc;
}

bool use_identities_of(Db& db) {
    if (schema_version(db) < 8 || !has_table(db, "identity")) return false;
    if (const char* f = std::getenv("VOA_IDENTITIES"); f && *f) return false;  // a table named for this call stands
    voa::charlib::set_identities(identities_of(db));
    return true;
}

namespace {
// an entry of the file as the columns of `identity`: what the database keeps of it (the remark "stored" of a side
// names labels of a day and is not kept)
struct IdRow {
    std::string id, kind, statement, basis, reference;
    std::optional<std::string> reviewed, note, body;
    std::vector<std::pair<std::string, std::string>> sides;  // name, spec
    bool operator==(const IdRow& o) const {
        return id == o.id && kind == o.kind && statement == o.statement && basis == o.basis && reference == o.reference && reviewed == o.reviewed &&
               note == o.note && body == o.body && sides == o.sides;
    }
};
std::map<std::string, IdRow> id_rows(const json& table) {
    std::map<std::string, IdRow> out;
    auto common = [](const json& e, const std::string& kind) {
        IdRow r;
        r.id = e.at("id").get<std::string>();
        r.kind = kind;
        r.basis = e.at("basis").get<std::string>();
        r.reference = e.at("reference").get<std::string>();
        if (e.contains("reviewed")) r.reviewed = e.at("reviewed").get<std::string>();
        if (e.contains("note")) r.note = e.at("note").get<std::string>();
        return r;
    };
    for (const auto& e : table.value("identities", json::array())) {
        IdRow r = common(e, "list");
        r.statement = e.at("statement").get<std::string>();
        for (const auto& s : e.at("sides")) r.sides.emplace_back(s.value("name", std::string()), s.at("spec").dump());
        out[r.id] = r;
    }
    for (const auto& e : table.value("rules", json::array())) {
        IdRow r = common(e, "rule");
        r.statement = e.at("statement").get<std::string>();
        out[r.id] = r;
    }
    for (const auto& e : table.value("symmetries", json::array())) {
        IdRow r = common(e, "symmetry");
        json body = json::object();
        for (const char* k : {"rule", "ambient", "interchangeable"})
            if (e.contains(k)) body[k] = e.at(k);
        r.body = body.dump();
        if (e.contains("statement")) r.statement = e.at("statement").get<std::string>();
        else  // an entry without a statement: what its parameters say
            r.statement = (e.contains("rule") ? "The outputs of the step " + e.at("rule").get<std::string>() + " of a recipe"
                                              : "The copies of the ambient VOA " + e.at("ambient").get<std::string>()) +
                          " at the positions " + e.at("interchangeable").dump() + " are interchangeable";
        out[r.id] = r;
    }
    return out;
}
}  // namespace

json record_identities(Db& db, const json& table, bool replace) {
    const auto want = id_rows(table);
    const auto have = id_rows(identities_of(db));
    json rep = {{"added", json::array()}, {"changed", json::array()}, {"removed", json::array()}, {"kept_in_use", json::array()},
                {"only_in_database", json::array()}};
    for (const auto& [id, r] : want) {
        const auto it = have.find(id);
        if (it != have.end() && it->second == r) continue;
        rep[it == have.end() ? "added" : "changed"].push_back(id);
        Stmt del(db, "DELETE FROM identity_side WHERE identity_id = ?1");
        del.bind(1, id).run();
        Stmt up(db, "INSERT INTO identity (id, kind, statement, basis, reference, reviewed, note, body) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8) "
                    "ON CONFLICT(id) DO UPDATE SET kind = excluded.kind, statement = excluded.statement, basis = excluded.basis, "
                    "reference = excluded.reference, reviewed = excluded.reviewed, note = excluded.note, body = excluded.body");
        up.bind(1, r.id).bind(2, r.kind).bind(3, r.statement).bind(4, r.basis).bind(5, r.reference).bind(6, r.reviewed).bind(7, r.note).bind(8, r.body);
        up.run();
        Stmt ins(db, "INSERT INTO identity_side (identity_id, n, spec, name) VALUES (?1, ?2, ?3, ?4)");
        for (size_t n = 0; n < r.sides.size(); ++n) {
            ins.bind(1, r.id).bind(2, static_cast<std::int64_t>(n)).bind(3, r.sides[n].second).bind(4, r.sides[n].first).run();
            ins.reset();
        }
    }
    for (const auto& [id, r] : have) {
        if (want.count(id)) continue;
        if (!replace) {
            rep["only_in_database"].push_back(id);
            continue;
        }
        Stmt used(db, "SELECT COUNT(*) FROM construction_identity WHERE identity_id = ?1");
        used.bind(1, id);
        used.step();
        if (used.col_int(0)) {
            rep["kept_in_use"].push_back(id);
            continue;
        }
        Stmt d1(db, "DELETE FROM identity_side WHERE identity_id = ?1");
        d1.bind(1, id).run();
        Stmt d2(db, "DELETE FROM identity WHERE id = ?1");
        d2.bind(1, id).run();
        rep["removed"].push_back(id);
    }
    return rep;
}

json identities_against_built_in(Db& db) {
    const auto have = id_rows(identities_of(db));
    const auto built = id_rows(json::parse(voa::data::identities));
    json only_db = json::array(), only_built = json::array(), differ = json::array();
    for (const auto& [id, r] : have) {
        const auto it = built.find(id);
        if (it == built.end()) only_db.push_back(id);
        else if (!(it->second == r)) differ.push_back(id);
    }
    for (const auto& [id, r] : built)
        if (!have.count(id)) only_built.push_back(id);
    return {{"in_database", have.size()},
            {"built_in", built.size()},
            {"equal", only_db.empty() && only_built.empty() && differ.empty()},
            {"only_in_database", only_db},
            {"only_built_in", only_built},
            {"different", differ},
            {"note", "the tools take the identities of the database; after a change of data/voa/identities.json: voa-admin rcft identities --record"}};
}

json counts(Db& db) {
    require_schema8(db, "rcft counts");
    json c = {{"vectors_with_a_voa", scalar(db, "SELECT COUNT(*) FROM character_vector WHERE status IN ('identified', 'classified')")},
              {"voas", scalar(db, "SELECT COUNT(*) FROM voa")},
              {"constructions", scalar(db, "SELECT COUNT(*) FROM construction")},
              {"vectors_realized", scalar(db, "SELECT COUNT(DISTINCT vector_id) FROM realization")},
              {"realizations", scalar(db, "SELECT COUNT(*) FROM realization")},
              {"vectors_with_several_voas",
               scalar(db, "SELECT COUNT(*) FROM (SELECT r.vector_id FROM realization r JOIN construction c ON c.id = r.construction_id "
                          "GROUP BY r.vector_id HAVING COUNT(DISTINCT c.voa_id) > 1)")},
              {"voas_with_several_constructions", scalar(db, "SELECT COUNT(*) FROM (SELECT voa_id FROM construction GROUP BY voa_id HAVING COUNT(*) > 1)")},
              {"relations", scalar(db, "SELECT COUNT(*) FROM vector_relation")},
              {"vectors_with_an_unknown_relation", scalar(db, "SELECT COUNT(DISTINCT vector_id) FROM vector_relation WHERE status = 'unknown'")},
              {"pending_constructions", scalar(db, "SELECT COUNT(*) FROM pending_construction")},
              {"vectors_with_a_pending_construction", scalar(db, "SELECT COUNT(DISTINCT vector_id) FROM pending_construction")},
              {"retired_voa_labels", scalar(db, "SELECT COUNT(*) FROM retired_label WHERE kind = 'voa'")},
              {"identities", scalar(db, "SELECT COUNT(*) FROM identity")}};
    c["note"] = "vectors_with_a_voa: character vectors that are identified or classified (the paper's tables count these). voas: rows of voa, "
                "one per VOA. constructions: rows of construction. The number of VOAs is exact when no vector is undecided "
                "(voa-admin rcft same-characters) and no relation is `unknown`: the members of an `unknown` relation are counted as "
                "separate VOAs, so with vectors_with_an_unknown_relation > 0 it is an upper bound. A pending construction is no VOA.";
    return c;
}

}  // namespace voa::admin

namespace {

using voa::admin::Row;

std::string arg(int argc, char** argv, const char* name, const std::string& dflt = "") {
    for (int i = 0; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
    return dflt;
}
bool flag(int argc, char** argv, const char* name) {
    for (int i = 0; i < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return true;
    return false;
}

std::string now_iso() {
    char buf[32];
    const std::time_t t = std::time(nullptr);
    std::tm tm{};
    localtime_r(&t, &tm);
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", &tm);
    return buf;
}
std::string utc_iso(std::int64_t epoch) {
    char buf[32];
    const std::time_t t = static_cast<std::time_t>(epoch);
    std::tm tm{};
    gmtime_r(&t, &tm);
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%SZ", &tm);
    return buf;
}

// one statement of schema/rcft.sql: from `head` to the first `end` after it (inclusive)
std::string ddl(const std::string& sql, const std::string& head, const std::string& end) {
    const auto b = sql.find(head);
    const auto e = b == std::string::npos ? b : sql.find(end, b);
    if (e == std::string::npos) throw std::runtime_error("schema/rcft.sql: no " + head);
    return sql.substr(b, e + end.size() - b);
}

// the digest of every row of a table (rows in the order of all columns): a table the migration must not touch
std::string table_digest(Db& db, const std::string& table) {
    int ncols = 0;
    {
        Stmt q(db, "SELECT COUNT(*) FROM pragma_table_info('" + table + "')");
        q.step();
        ncols = static_cast<int>(q.col_int(0));
    }
    std::string order;
    for (int i = 1; i <= ncols; ++i) order += (i > 1 ? ", " : "") + std::to_string(i);
    Stmt q(db, "SELECT * FROM " + table + " ORDER BY " + order);
    std::string acc;
    long n = 0;
    while (q.step()) {
        std::string row;
        for (int i = 0; i < ncols; ++i) row += q.col_null(i) ? std::string("\x01") : "\x02" + q.col_text(i);
        acc = voa::core::sha256_hex(acc + voa::core::sha256_hex(row));
        ++n;
    }
    return std::to_string(n) + ":" + acc;
}

// module -> canonical primary of `spec`, from the characters: the modules of the table B are matched to those of the
// table A (whose row map is ra) by weight and the first `depth` coefficients; modules with equal characters are
// taken in order (as the merge does for a row map "from the characters"). nullopt: the characters are not those of A.
std::optional<std::vector<int>> row_map_through(const voa::charlib::CharTable& A, const std::vector<int>& ra, const voa::charlib::CharTable& B,
                                                int depth) {
    if (!(A.c == B.c) || A.modules.size() != B.modules.size() || ra.size() != A.modules.size()) return std::nullopt;
    auto key = [&](const voa::charlib::Module& m) -> std::optional<std::string> {
        if (static_cast<int>(m.coeffs.size()) < depth) return std::nullopt;
        std::string k = m.h.str() + ":";
        for (int n = 0; n < depth; ++n) k += m.coeffs[static_cast<size_t>(n)].str() + ",";
        return k;
    };
    std::map<std::string, std::vector<int>> free;  // character -> the primaries of A's modules with it, in module order
    for (size_t m = 0; m < A.modules.size(); ++m) {
        const auto k = key(A.modules[m]);
        if (!k) return std::nullopt;
        free[*k].push_back(ra[m]);
    }
    std::vector<int> out;
    for (const auto& m : B.modules) {
        const auto k = key(m);
        if (!k) return std::nullopt;
        auto it = free.find(*k);
        if (it == free.end() || it->second.empty()) return std::nullopt;
        out.push_back(it->second.front());
        it->second.erase(it->second.begin());
    }
    return out;
}

}  // namespace

int rcft_counts(int argc, char** argv) {
    const std::string path = arg(argc, argv, "--rcft");
    if (path.empty()) throw std::invalid_argument("--rcft is required");
    Db db(path, Db::Mode::read_only);
    std::cout << voa::admin::counts(db).dump(1) << "\n";
    return 0;
}

int rcft_identities(int argc, char** argv) {
    const std::string path = arg(argc, argv, "--rcft");
    if (path.empty()) throw std::invalid_argument("--rcft is required");
    if (!flag(argc, argv, "--record")) {
        Db db(path, Db::Mode::read_only);
        voa::admin::require_schema8(db, "rcft identities");
        const json out = voa::admin::identities_against_built_in(db);
        std::cout << out.dump(1) << "\n";
        return 0;
    }
    std::string file = arg(argc, argv, "--record");
    if (!file.empty() && file.rfind("--", 0) == 0) file.clear();
    json table;
    if (file.empty()) table = json::parse(voa::data::identities);
    else {
        std::ifstream in(file);
        if (!in) throw std::runtime_error("cannot read " + file);
        table = json::parse(in);
    }
    voa::charlib::set_identities(table);
    (void)voa::charlib::voa_name(json{{"kind", "affine"}, {"g", "A1"}, {"k", 1}});  // a broken table throws here, before any write
    Db db(path);
    voa::admin::require_schema8(db, "rcft identities --record");
    Transaction tx(db);
    json rep = voa::admin::record_identities(db, table, arg(argc, argv, "--replace", "0") == "1");
    const bool wrote = !rep["added"].empty() || !rep["changed"].empty() || !rep["removed"].empty();
    if (wrote) {
        Stmt s(db, "INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?1)");
        s.bind(1, arg(argc, argv, "--now", now_iso())).run();
    }
    tx.commit();
    rep["source"] = file.empty() ? "built-in (data/voa/identities.json)" : file;
    rep["written"] = wrote;
    std::cout << rep.dump(1) << "\n";
    return 0;
}

// ---------------------------------------------------------------------------------------------- 7 -> 8
int rcft_migrate_voas(int argc, char** argv) {
    const std::string path = arg(argc, argv, "--rcft"), apath = arg(argc, argv, "--archive"), report_path = arg(argc, argv, "--report");
    const int depth = std::stoi(arg(argc, argv, "--depth", "30"));
    const std::string now = arg(argc, argv, "--now", now_iso());
    if (path.empty()) throw std::invalid_argument("--rcft is required");
    if (const std::string cdir = arg(argc, argv, "--charlib-cache"); !cdir.empty()) voa::charlib::set_cache_dir(cdir);
    auto finish = [&](const json& rep, int rc) {
        if (!report_path.empty()) {
            std::ofstream f(report_path);
            f << rep.dump(1) << "\n";
        }
        std::cout << rep.dump(1) << "\n";
        return rc;
    };
    {  // read-only first: a file at schema 8 is not opened for writing (nothing changes, not even its header)
        Db ro(path, Db::Mode::read_only);
        const int v = voa::admin::schema_version(ro);
        if (v == 8) return finish({{"rcft", path}, {"schema_version", 8}, {"migrated", false}, {"note", "already at schema 8: nothing written"}}, 0);
        if (v != 7) throw std::runtime_error(path + " is at schema " + std::to_string(v) + ": migrate-voas takes schema 7");
    }
    if (apath.empty()) throw std::invalid_argument("--archive is required (the constructions of the retired rows are there)");
    // The identities the migration groups the rows by are written into the database as its proven identities: they
    // must be the reviewed table built into this binary, never a trial table of one call.
    if (const char* f = std::getenv("VOA_IDENTITIES"); f && *f)
        throw std::runtime_error(std::string("migrate-voas: VOA_IDENTITIES=") + f + " is set: the migration writes the identity table into the "
                                 "database, so it takes the table built into voa-admin only (unset the variable)");
    const voa::admin::Decisions dec = voa::admin::load_decisions(arg(argc, argv, "--decisions"));
    const json id_table = json::parse(voa::data::identities);  // the built-in table (data/voa/identities.json), nothing else
    voa::charlib::set_identities(id_table);
    Db db(path);
    Db ar(apath, Db::Mode::read_only);
    // One transaction from the first read to the commit (BEGIN IMMEDIATE: no other writer between what is read and what
    // is written; a bare `voa-admin rcft migrate-voas` beside a merge waits for it or is refused, and never works on
    // rows that the merge then changes). foreign_keys is switched outside the transaction: SQLite ignores it inside.
    db.exec("PRAGMA foreign_keys = OFF");
    struct ForeignKeysOn {
        Db& d;
        ~ForeignKeysOn() {
            try {
                d.exec("PRAGMA foreign_keys = ON");
            } catch (...) {
            }
        }
    } foreign_keys_on{db};
    std::optional<Transaction> tx_holder;  // declared after the guard: rolled back (or committed) before the pragma is set again
    tx_holder.emplace(db);
    Transaction& tx = *tx_holder;
    if (voa::admin::schema_version(db) != 7) throw std::runtime_error(path + " is no longer at schema 7 (another process migrated it)");

    // ---- the check that must pass first: no undecided vector, no record that does not hold
    voa::admin::Seven S = voa::admin::analyse_schema7(db, dec, false, depth, false);
    if (!S.ok) {
        json undecided = json::array();
        for (const auto& v : S.vectors)
            if (v.judgment.verdict == "undecided" || !v.judgment.problems.empty()) undecided.push_back(v.label);
        finish({{"rcft", path}, {"schema_version", 7}, {"migrated", false}, {"refused", "voa-admin rcft same-characters does not pass: a vector "
                 "carries several rows and nothing records whether they are one VOA, or a record does not hold"}, {"vectors", undecided},
                {"same_characters", S.report}}, 1);
        return 1;
    }

    // ---- schema 7, in memory
    struct Old {
        std::int64_t id = 0;
        std::string label, key, name, c, family, spec;
        std::optional<std::string> tex, reference;
        std::vector<std::pair<std::int64_t, std::string>> real;  // vector id, row map
    };
    std::vector<Old> olds;
    std::map<std::int64_t, size_t> old_at;
    {
        Stmt q(db, "SELECT id, label, content_key, name, name_tex, c, family, construction, reference FROM voa ORDER BY id");
        while (q.step()) {
            old_at[q.col_int(0)] = olds.size();
            olds.push_back({q.col_int(0), q.col_text(1), q.col_text(2), q.col_text(3), q.col_text(5), q.col_text(6), q.col_text(7), q.col_opt_text(4),
                            q.col_opt_text(8), {}});
        }
    }
    std::int64_t n_real_old = 0;
    {
        Stmt q(db, "SELECT voa_id, vector_id, row_map FROM voa_realization ORDER BY voa_id, vector_id");
        while (q.step()) {
            olds[old_at.at(q.col_int(0))].real.emplace_back(q.col_int(1), q.col_text(2));
            ++n_real_old;
        }
    }
    struct Retired {
        std::string label, kind, key, reason, at;
        std::optional<std::string> replaced_by;
    };
    std::vector<Retired> retired;
    {
        Stmt q(db, "SELECT label, kind, replaced_by, content_key, reason, retired_at FROM retired_label ORDER BY rowid");
        while (q.step()) retired.push_back({q.col_text(0), q.col_text(1), q.col_text(3), q.col_text(4), q.col_text(5), q.col_opt_text(2)});
    }
    std::map<std::int64_t, std::string> vector_label, vector_key;
    std::map<std::string, std::int64_t> vector_id;
    {
        Stmt q(db, "SELECT id, label, content_key FROM character_vector");
        while (q.step()) {
            vector_label[q.col_int(0)] = q.col_text(1);
            vector_key[q.col_int(0)] = q.col_text(2);
            vector_id[q.col_text(1)] = q.col_int(0);
        }
    }
    const std::int64_t bare_before = [&] {
        Stmt q(db, "SELECT COUNT(*) FROM character_vector cv WHERE NOT EXISTS (SELECT 1 FROM voa_realization r WHERE r.vector_id = cv.id)");
        q.step();
        return q.col_int(0);
    }();

    // ---- step 2: the VOAs. Rows are one VOA where the check groups them, on every vector they share
    std::vector<size_t> up(olds.size());
    std::iota(up.begin(), up.end(), 0);
    std::function<size_t(size_t)> find = [&](size_t i) { return up[i] == i ? i : up[i] = find(up[i]); };
    for (const auto& v : S.vectors)
        for (const auto& g : v.judgment.groups)
            for (size_t q = 1; q < g.size(); ++q) {
                const size_t a = find(old_at.at(v.rows[g[0]].id)), b = find(old_at.at(v.rows[g[q]].id));
                if (a != b) up[std::max(a, b)] = std::min(a, b);
            }
    json problems = json::array();
    // the rows of one VOA must realize the same vectors (every construction of a VOA realizes every vector of it)
    for (size_t i = 0; i < olds.size(); ++i) {
        const size_t r = find(i);
        if (r == i) continue;
        std::set<std::int64_t> a, b;
        for (const auto& x : olds[r].real) a.insert(x.first);
        for (const auto& x : olds[i].real) b.insert(x.first);
        if (a != b) problems.push_back({{"problem", "rows that are one VOA do not realize the same vectors"}, {"rows", json::array({olds[r].label, olds[i].label})}});
    }
    // two rows on one vector in different VOAs with the vector undecided cannot happen (S.ok); a row without a vector
    // a VOA has exactly one character vector (readers rely on it): a row with none or with several is refused
    for (const auto& o : olds)
        if (o.real.size() != 1)
            problems.push_back({{"problem", o.real.empty() ? "a row of voa realizes no vector" : "a row of voa realizes several vectors: a VOA has exactly one"},
                                {"row", o.label}, {"vectors", o.real.size()}});

    // ---- step 3 and 4: what archive.db holds
    struct Back {
        std::string key, method, name, target_key, spec, label;  // label: the retired label (stored-twice)
        std::optional<std::string> decision, replaced_by;
        std::map<std::string, std::string> row_maps;  // vector label -> row map
        std::int64_t merged_at = 0;
        bool same_construction = false;
    };
    std::vector<Back> backs;
    {
        Stmt q(ar, "SELECT content_key, method, algo_versions, merged_at FROM provenance WHERE object_kind = 'construction' "
                   "AND method IN ('stored-twice', 'seed') ORDER BY CASE method WHEN 'stored-twice' THEN 0 ELSE 1 END, merged_at, content_key");
        while (q.step()) {
            const json d = json::parse(q.col_text(2));
            if (!d.contains("same_voa_as") || !d.contains("construction")) continue;
            Back b;
            b.key = q.col_text(0);
            b.method = q.col_text(1);
            b.merged_at = q.col_int(3);
            b.name = d.value("name", std::string());
            b.target_key = d.at("same_voa_as").get<std::string>();
            b.spec = voa::charlib::canonical_spec(d.at("construction")).dump();
            b.label = d.value("label", std::string());
            if (d.contains("replaced_by")) b.replaced_by = d.at("replaced_by").get<std::string>();
            if (d.contains("decision")) b.decision = d.at("decision").get<std::string>();
            b.same_construction = d.value("same_construction", false);
            const json maps = d.value("row_maps", json::object());  // named: a range-for over a temporary would dangle
            for (const auto& [vl, rm] : maps.items()) b.row_maps[vl] = rm.dump();
            backs.push_back(std::move(b));
        }
    }

    const std::string sql(voa::engine::schema_sql("rcft"));
    json rep = {{"rcft", path}, {"archive", apath}, {"decisions", dec.source}, {"now", now}, {"from_schema", 7}};
    json digests_before = json::object();
    std::vector<std::string> other_tables;
    {
        Stmt q(db, "SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%' ORDER BY name");
        while (q.step())
            if (const std::string t = q.col_text(0); t != "voa" && t != "voa_realization" && t != "retired_label" && t != "meta") other_tables.push_back(t);
    }
    for (const auto& t : other_tables) digests_before[t] = table_digest(db, t);
    const std::string meta_before = [&] {
        std::string m;
        Stmt q(db, "SELECT key, value FROM meta WHERE key NOT IN ('schema_version', 'updated_at') ORDER BY key");
        while (q.step()) m += q.col_text(0) + "=" + q.col_text(1) + ";";
        return m;
    }();

    bool committed = false;
    {
        db.exec("DROP INDEX IF EXISTS voa_realization_vector; DROP INDEX IF EXISTS retired_label_key;"
                "DROP TABLE voa_realization; DROP TABLE voa; DROP TABLE retired_label;");
        for (const char* t : {"voa", "construction", "realization", "identity", "identity_side", "construction_identity", "vector_relation",
                              "vector_relation_member", "voa_invariant", "pending_construction", "retired_label"})
            db.exec(ddl(sql, std::string("CREATE TABLE ") + t + " (", "\n);"));
        for (const char* x : {"CREATE UNIQUE INDEX construction_defining ", "CREATE INDEX construction_voa ", "CREATE INDEX realization_vector ",
                              "CREATE INDEX vector_relation_vector ", "CREATE INDEX vector_relation_member_voa ",
                              "CREATE INDEX pending_construction_vector ", "CREATE INDEX retired_label_key ", "CREATE VIEW voa_shown ",
                              "CREATE VIEW voa_vector "})
            db.exec(ddl(sql, x, ";"));

        // ---- step 5a: the identities (before any construction refers to one)
        rep["identities"] = voa::admin::record_identities(db, id_table, false);

        auto group_of = [](const json& spec) -> std::optional<std::string> {
            const auto g = voa::charlib::current_group_of(spec);
            return g ? std::optional<std::string>(g->group) : std::nullopt;
        };
        Stmt ins_voa(db, "INSERT INTO voa (id, label, c, primary_construction, reference) VALUES (?1, ?2, ?3, ?4, ?5)");
        Stmt ins_con(db, "INSERT INTO construction (id, content_key, spec, name, name_tex, family, current_group, voa_id, how, reason, reference, same_as) "
                         "VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11, ?12)");
        Stmt ins_real(db, "INSERT INTO realization (construction_id, vector_id, row_map) VALUES (?1, ?2, ?3)");
        Stmt ins_cid(db, "INSERT INTO construction_identity (construction_id, identity_id) VALUES (?1, ?2)");
        Stmt ins_ret(db, "INSERT INTO retired_label (label, kind, replaced_by, content_key, reason, retired_at) VALUES (?1, ?2, ?3, ?4, ?5, ?6)");
        Stmt ins_pend(db, "INSERT INTO pending_construction (content_key, vector_id, spec, name, name_tex, family, row_map, first_seen, source) "
                          "VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9)");

        // ---- the constructions of every VOA, in memory: the rows of schema 7 (steps 1 and 2), then what archive.db
        // holds (steps 3 and 4). A VOA is the set of rows grouped above; its first row (smallest id) is its defining
        // construction. What each further construction says (`how`, same_as, the reason, the identities) is THE CHAIN
        // of the VOA (voas.hpp, `chain`), computed once all its constructions are known: a link is always between two
        // constructions, and a record's decision is stored with its own text on a construction it is about.
        struct Member {
            std::int64_t id = 0;         // the construction id (a row of schema 7: its id)
            long old = -1;               // index into olds, or -1: back from archive.db
            long back = -1;              // index into backs
            std::string name, family;    // of a construction that came back (named alone; the name pass below)
            std::optional<std::string> tex;
            std::map<std::int64_t, std::string> maps;  // of a construction that came back: vector -> row map
        };
        struct VoaSet {
            std::vector<Row> rows;       // rows[0]: the defining construction
            std::vector<Member> members;
            std::vector<voa::admin::RecordedLink> links;  // from archive.db: the decisions of the --also merges
            const json* entry = nullptr; // the record's entry of the VOA's vector
        };
        std::map<std::int64_t, VoaSet> sets;               // by VOA id (the id of its first row)
        std::map<std::string, std::int64_t> voa_of_key;    // content key of a construction -> its VOA
        std::map<std::string, std::int64_t> voa_of_label;  // the label of a VOA
        std::map<std::string, std::string> label_now;      // the label of a row that is no VOA any more -> its VOA's label
        for (size_t i = 0; i < olds.size(); ++i) {
            const Old& o = olds[i];
            const Old& first = olds[find(i)];
            VoaSet& vs = sets[first.id];
            Row r{first.label, o.key, o.name, o.family, json::parse(o.spec), {}, {}, true, o.id};
            r.nm = voa::charlib::voa_name(r.spec);
            vs.rows.push_back(std::move(r));
            vs.members.push_back({o.id, static_cast<long>(i), -1, "", "", std::nullopt, {}});
            voa_of_key[o.key] = first.id;
            if (find(i) == i) {
                voa_of_label[o.label] = first.id;
                if (!first.real.empty())
                    if (const auto d = dec.by_vector.find(vector_key[first.real[0].first]); d != dec.by_vector.end()) vs.entry = &d->second;
            } else {
                label_now[o.label] = first.label;
                if (!(o.c == first.c))
                    problems.push_back({{"problem", "rows that are one VOA have different central charges"}, {"rows", json::array({first.label, o.label})}});
            }
        }
        std::map<std::string, const Retired*> retired_by_label;
        for (const auto& r : retired) retired_by_label[r.label] = &r;
        std::int64_t next_id = olds.empty() ? 1 : olds.back().id + 1;
        std::vector<std::int64_t> new_cons;  // named by the pass below
        json back_rep = {{"stored_twice", {{"in_archive", 0}, {"construction", 0}, {"identity", 0}, {"decision", 0}, {"pending", 0}, {"already_stored", 0}}},
                         {"seed", {{"in_archive", 0}, {"construction", 0}, {"identity", 0}, {"pending", 0}, {"already_stored", 0}}},
                         {"pending", json::array()}, {"not_restored", json::array()}, {"by_decision", json::array()},
                         {"retired_labels_without_a_voa", json::array()}};
        std::map<std::string, std::string> unpointed;  // a retired label whose construction is pending -> what is added to its reason
        std::set<std::string> seen_keys;
        for (size_t bi = 0; bi < backs.size(); ++bi) {
            const Back& b = backs[bi];
            json& tally = back_rep[b.method == "seed" ? "seed" : "stored_twice"];
            tally["in_archive"] = tally["in_archive"].get<long>() + 1;
            if (voa_of_key.count(b.key) || !seen_keys.insert(b.key).second) {
                tally["already_stored"] = tally["already_stored"].get<long>() + 1;
                continue;
            }
            // the VOA: the one its retired label was replaced by; for a seed alternative the VOA of the row it was
            // recorded with. The two ways of saying it must agree.
            std::optional<std::int64_t> vid;
            if (b.method == "stored-twice") {
                const auto rl = retired_by_label.find(b.label);
                std::string to = rl != retired_by_label.end() && rl->second->replaced_by ? *rl->second->replaced_by : b.replaced_by.value_or("");
                if (label_now.count(to)) to = label_now.at(to);
                if (voa_of_label.count(to)) vid = voa_of_label.at(to);
                const auto tk = voa_of_key.find(b.target_key);
                if (!vid || tk == voa_of_key.end() || tk->second != *vid) {
                    problems.push_back({{"problem", "a retired row of archive.db does not lead to one VOA (its label's replaced_by and its same_voa_as differ)"},
                                        {"label", b.label}, {"key", b.key}});
                    continue;
                }
            } else {
                const auto tk = voa_of_key.find(b.target_key);
                if (tk == voa_of_key.end()) {
                    back_rep["not_restored"].push_back({{"key", b.key}, {"name", b.name}, {"why", "the row it was recorded with is not stored"}});
                    continue;
                }
                vid = tk->second;
            }
            const json spec = json::parse(b.spec);
            if (voa::core::sha256_hex(b.spec) != b.key) {
                problems.push_back({{"problem", "the content key of a construction of archive.db is not the sha256 of its spec"}, {"key", b.key}});
                continue;
            }
            VoaSet& vs = sets.at(*vid);
            Row nr{vs.rows[0].label, b.key, "", "", spec, {}, {}, true, 0};
            nr.nm = voa::charlib::voa_name(spec);
            const voa::charlib::VoaName& x = nr.nm;
            nr.name = x.name;
            // Is it one VOA with a construction of that VOA today, and by what: its construction form, a proven identity,
            // the decision archived with the row (an --also merge: a statement about this row and the row it was merged
            // into, same_voa_as), or a group of the record. Otherwise nothing says so: pending.
            std::vector<voa::admin::RecordedLink> its_links;
            std::optional<std::string> archived_reason;
            if (b.method == "stored-twice" && b.decision) {
                archived_reason = *b.decision + " (merged as stored twice, " + (retired_by_label.count(b.label) ? retired_by_label.at(b.label)->at : utc_iso(b.merged_at)) + ")";
                for (size_t q = 0; q < vs.rows.size(); ++q)
                    if (vs.rows[q].key == b.target_key) its_links.push_back({vs.rows.size(), q, "decision", *archived_reason});
            }
            std::vector<Row> with_new = vs.rows;
            with_new.push_back(nr);
            std::vector<size_t> others(vs.rows.size());
            std::iota(others.begin(), others.end(), 0);
            const std::string how = voa::admin::how_same(with_new, vs.rows.size(), others, vs.entry, its_links).at("how").get<std::string>();
            // its vectors and row maps: the VOA's vectors, each with a row map
            const Old& def = olds[old_at.at(*vid)];
            std::map<std::int64_t, std::string> maps;
            std::string map_problem;
            for (const auto& [vl, rm] : b.row_maps) {
                const auto it = vector_id.find(vl);
                if (it != vector_id.end()) maps[it->second] = rm;
            }
            bool all = true;
            for (const auto& [vec, rm] : def.real) all = all && maps.count(vec);
            if (!all || maps.size() != def.real.size()) {
                // from the characters, against the defining construction through its row maps
                maps.clear();
                try {
                    const auto A = voa::charlib::build(json::parse(def.spec), depth + 1), B = voa::charlib::build(spec, depth + 1);
                    for (const auto& [vec, rm] : def.real) {
                        const auto m = row_map_through(A, json::parse(rm).get<std::vector<int>>(), B, depth);
                        if (!m) {
                            map_problem = "its characters are not those of " + def.label + " on " + vector_label[vec];
                            break;
                        }
                        maps[vec] = json(*m).dump();
                    }
                } catch (const std::exception& e) {
                    map_problem = std::string("a construction does not build: ") + e.what();
                }
            }
            if (!map_problem.empty()) {
                if (how == "construction" || how == "identity")
                    problems.push_back({{"problem", "a construction of archive.db is one VOA with a stored one and has no row map"}, {"key", b.key},
                                        {"name", x.name}, {"why", map_problem}});
                else back_rep["not_restored"].push_back({{"key", b.key}, {"name", x.name}, {"why", map_problem}});
                continue;
            }
            const std::string source = b.method == "seed"
                                           ? "the seed of the catalogue (archive.db provenance, seed:catalogue, " + utc_iso(b.merged_at) + "): recorded as the "
                                             "same VOA as " + def.label + " without a reason"
                                           : "a row retired as stored twice (archive.db provenance, " + utc_iso(b.merged_at) + ", label " + b.label +
                                             "): its form is no longer that of a construction of " + def.label;
            if (how.empty()) {  // nothing says that it is that VOA: pending on the VOA's vectors
                std::string on;
                for (const auto& [vec, rm] : maps) {
                    ins_pend.bind(1, b.key).bind(2, vec).bind(3, b.spec).bind(4, x.name).bind(5, x.described() ? std::optional<std::string>() : x.tex)
                        .bind(6, x.family).bind(7, rm).bind(8, utc_iso(b.merged_at)).bind(9, source);
                    ins_pend.run();
                    ins_pend.reset();
                    back_rep["pending"].push_back({{"key", b.key}, {"name", x.name}, {"vector", vector_label[vec]}, {"recorded_with", def.label},
                                                   {"name_of_that_voa", def.name}, {"from", b.method}});
                    on += (on.empty() ? "" : ", ") + vector_label[vec];
                }
                tally["pending"] = tally["pending"].get<long>() + 1;
                // Its label was retired with replaced_by = that VOA (the row was merged into it when their forms agreed).
                // Today nothing says that the construction is that VOA, so the label cannot say it either: replaced_by is
                // taken away, and the reason keeps what it was (reported; a decision that places the pending construction
                // is the way back).
                if (b.method == "stored-twice" && retired_by_label.count(b.label) && retired_by_label.at(b.label)->replaced_by) {
                    const std::string was = *retired_by_label.at(b.label)->replaced_by;
                    unpointed[b.label] = " [schema 8: its construction " + x.name + " is pending on " + on + ": nothing records that it is the VOA " +
                                         def.label + ", which replaced_by named until then (" + was + ")]";
                    back_rep["retired_labels_without_a_voa"].push_back({{"label", b.label}, {"replaced_by_was", was}, {"voa_now", def.label},
                                                                        {"construction", x.name}, {"key", b.key}, {"pending_on", on}});
                }
                continue;
            }
            if (x.family.empty()) {
                problems.push_back({{"problem", "a construction of archive.db has no family (the naming code does not cover it)"}, {"key", b.key}});
                continue;
            }
            const std::int64_t cid = next_id++;
            nr.id = cid;
            for (auto& l : its_links) vs.links.push_back(l);  // index a = vs.rows.size(): the position it gets now
            Member m{cid, -1, static_cast<long>(bi), x.name, x.family, x.described() ? std::optional<std::string>() : std::optional<std::string>(x.tex), maps};
            vs.members.push_back(std::move(m));
            voa_of_key[b.key] = *vid;
            new_cons.push_back(cid);
            if (archived_reason && how == "decision") back_rep["by_decision"].push_back({{"label", b.label}, {"voa", def.label}, {"reason", *archived_reason}});
            vs.rows.push_back(std::move(nr));  // last: x refers to its name
        }

        // ---- the chain of every VOA with several constructions, and the rows
        std::map<std::int64_t, json> spec_of;  // construction id -> spec (the name pass)
        json merged = json::array();
        std::map<std::string, long> by_how;
        struct Why {
            std::string how, with_name;
            bool with_defining = true;
            std::optional<std::string> reason;
            std::vector<std::string> identities;
        };
        std::map<size_t, Why> why;  // a row of schema 7 that is not the first of its VOA -> how it is that VOA
        json links_not_used = json::array();
        for (auto& [vid, vs] : sets) {
            const Old& first = olds[old_at.at(vid)];
            ins_voa.bind(1, first.id).bind(2, first.label).bind(3, first.c).bind(4, first.id).bind(5, first.reference).run();
            ins_voa.reset();
            voa::admin::Chain ch;
            if (vs.rows.size() > 1) {
                std::vector<size_t> all(vs.rows.size());
                std::iota(all.begin(), all.end(), 0);
                std::vector<voa::admin::RecordedLink> links = voa::admin::recorded_links(vs.rows, vs.entry);
                const size_t from_record = links.size();
                links.insert(links.end(), vs.links.begin(), vs.links.end());
                ch = voa::admin::chain(vs.rows, all, 0, links);
                for (size_t i : ch.unreached)
                    problems.push_back({{"problem", "a row is grouped with the other rows of its VOA and nothing links it to the defining construction"},
                                        {"voa", first.label}, {"row", vs.rows[i].name}, {"key", vs.rows[i].key}});
                for (size_t i : ch.not_used)
                    links_not_used.push_back({{"voa", first.label}, {"a", vs.rows[links[i].a].name}, {"b", vs.rows[links[i].b].name}, {"how", links[i].how},
                                              {"reason", links[i].reason}, {"from", i < from_record ? "the record" : "archive.db"}});
            }
            for (size_t i = 0; i < vs.rows.size(); ++i) {
                const Member& m = vs.members[i];
                const Row& r = vs.rows[i];
                const auto st = ch.of.find(i);
                if (i > 0 && st == ch.of.end()) continue;  // unreached: a problem above, the transaction is rolled back
                const std::string how = i == 0 ? "defining" : st->second.how;
                ++by_how[how];
                spec_of[m.id] = r.spec;
                const std::optional<std::int64_t> same_as = i == 0 ? std::optional<std::int64_t>() : std::optional<std::int64_t>(vs.members[st->second.with].id);
                const std::optional<std::string> reason = i == 0 ? std::optional<std::string>() : st->second.reason;
                if (m.old >= 0) {
                    const Old& o = olds[static_cast<size_t>(m.old)];
                    ins_con.bind(1, o.id).bind(2, o.key).bind(3, o.spec).bind(4, o.name).bind(5, o.tex).bind(6, o.family).bind(7, group_of(r.spec))
                        .bind(8, first.id).bind(9, how).bind(10, reason).bind(11, i == 0 ? std::optional<std::string>() : o.reference);
                    if (same_as) ins_con.bind(12, *same_as);
                    else ins_con.bind_null(12);
                    ins_con.run();
                    ins_con.reset();
                    for (const auto& [vec, rm] : o.real) {
                        ins_real.bind(1, o.id).bind(2, vec).bind(3, rm).run();
                        ins_real.reset();
                    }
                    if (i > 0) {
                        Why w{how, vs.rows[st->second.with].name, st->second.with == 0, reason, st->second.identities};
                        why[static_cast<size_t>(m.old)] = w;
                        merged.push_back({{"label", o.label}, {"replaced_by", first.label}, {"how", how}, {"identities", w.identities},
                                          {"reason", w.reason ? json(*w.reason) : json()}, {"name", o.name}, {"name_of_the_voa", first.name},
                                          {"same_as", vs.rows[st->second.with].name}});
                    }
                } else {
                    const Back& b = backs[static_cast<size_t>(m.back)];
                    ins_con.bind(1, m.id).bind(2, b.key).bind(3, b.spec).bind(4, m.name).bind(5, m.tex).bind(6, m.family).bind(7, group_of(r.spec))
                        .bind(8, first.id).bind(9, how).bind(10, reason).bind_null(11);
                    if (same_as) ins_con.bind(12, *same_as);
                    else ins_con.bind_null(12);
                    ins_con.run();
                    ins_con.reset();
                    for (const auto& [vec, rm] : m.maps) {
                        ins_real.bind(1, m.id).bind(2, vec).bind(3, rm).run();
                        ins_real.reset();
                    }
                    json& tally = back_rep[b.method == "seed" ? "seed" : "stored_twice"];
                    tally[how] = tally.value(how, 0L) + 1;
                }
                if (i > 0)
                    for (const auto& id : st->second.identities) {
                        ins_cid.bind(1, m.id).bind(2, id).run();
                        ins_cid.reset();
                    }
            }
        }
        // ---- retired labels: the old ones (replaced_by re-pointed to the VOA when its row is no VOA any more; taken
        // away when the row's construction is pending), then the labels of the rows that became further constructions
        json repointed = json::array();
        for (const auto& r : retired) {
            std::optional<std::string> to = r.replaced_by;
            std::string reason = r.reason;
            if (const auto u = unpointed.find(r.label); u != unpointed.end()) {
                to.reset();
                reason += u->second;
            } else if (to && label_now.count(*to)) {
                repointed.push_back({{"label", r.label}, {"from", *to}, {"to", label_now.at(*to)}});
                to = label_now.at(*to);
            }
            ins_ret.bind(1, r.label).bind(2, r.kind).bind(3, to).bind(4, r.key).bind(5, reason).bind(6, r.at).run();
            ins_ret.reset();
        }
        for (size_t i = 0; i < olds.size(); ++i) {
            if (find(i) == i || !why.count(i)) continue;
            const Why& w = why.at(i);
            std::string by = w.how == "construction" ? "one construction" : w.how == "identity" ? "by the proven identities " : "by " + w.how;
            if (w.how == "identity")
                for (size_t k = 0; k < w.identities.size(); ++k) by += (k ? ", " : "") + w.identities[k];
            if (w.reason) by += ": " + *w.reason;
            if (!w.with_defining) by += "; with its construction " + w.with_name;  // the link is to that construction of the VOA
            ins_ret.bind(1, olds[i].label).bind(2, "voa").bind(3, olds[find(i)].label).bind(4, olds[i].key)
                .bind(5, "schema 8: one VOA with " + olds[find(i)].label + " (" + by + "); its row is a construction of " + olds[find(i)].label)
                .bind(6, now);
            ins_ret.run();
            ins_ret.reset();
        }
        rep["rows_of_schema7"] = olds.size();
        rep["voas"] = static_cast<long>(sets.size());
        rep["rows_now_further_constructions"] = merged;
        rep["retired_labels_repointed"] = repointed;
        rep["from_archive"] = back_rep;
        rep["constructions_by_how"] = by_how;
        rep["recorded_links_not_used"] = links_not_used;  // a recorded link both of whose constructions are joined by stronger ones

        // ---- names: the naming code over the whole table (discriminators). A row of schema 7 keeps its name; one the
        // pass would change is reported. A construction that came back takes the pass's name.
        {
            std::vector<std::int64_t> order;
            std::vector<json> specs;
            for (const auto& [cid, sp] : spec_of) {
                order.push_back(cid);
                specs.push_back(sp);
            }
            const auto set = voa::charlib::voa_names(specs);
            json would = json::array();
            Stmt upd(db, "UPDATE construction SET name = ?1, name_tex = ?2, family = ?3 WHERE id = ?4");
            const std::set<std::int64_t> fresh(new_cons.begin(), new_cons.end());
            for (size_t k = 0; k < order.size(); ++k) {
                const auto& n = set.names[k];
                if (fresh.count(order[k])) {
                    if (n.family.empty()) continue;  // kept as named alone
                    upd.bind(1, n.name).bind(2, n.described() ? std::optional<std::string>() : n.tex).bind(3, n.family).bind(4, order[k]).run();
                    upd.reset();
                } else {
                    const Old& o = olds[old_at.at(order[k])];
                    if (o.name != n.name || o.tex.value_or("") != n.tex || o.family != n.family)
                        would.push_back({{"label", o.label}, {"name", o.name}, {"computed", n.name}});
                }
            }
            rep["names"] = {{"constructions_named", new_cons.size()}, {"rows_the_name_pass_would_rename", would},
                            {"note", "the migration changes no name of a row of schema 7; scripts/update-rcft-db.py --rename-voas is the name pass"}};
        }

        // a pending construction is named among the constructions of its vector, stored and pending (the name pass of
        // scripts/update-rcft-db.py does the same)
        {
            std::map<std::int64_t, std::vector<std::pair<std::string, json>>> pend;  // vector -> (key, spec)
            Stmt q(db, "SELECT vector_id, content_key, spec FROM pending_construction ORDER BY vector_id, content_key");
            while (q.step()) pend[q.col_int(0)].emplace_back(q.col_text(1), json::parse(q.col_text(2)));
            Stmt on(db, "SELECT c.spec FROM realization r JOIN construction c ON c.id = r.construction_id WHERE r.vector_id = ?1 ORDER BY c.id");
            Stmt upd(db, "UPDATE pending_construction SET name = ?1, name_tex = ?2, family = ?3 WHERE content_key = ?4 AND vector_id = ?5");
            for (const auto& [vec, ps] : pend) {
                std::vector<json> specs;
                on.reset();
                on.bind(1, vec);
                while (on.step()) specs.push_back(json::parse(on.col_text(0)));
                const size_t first = specs.size();
                for (const auto& p : ps) specs.push_back(p.second);
                const auto set = voa::charlib::voa_names(specs);
                for (size_t k = 0; k < ps.size(); ++k) {
                    const auto& n = set.names[first + k];
                    if (n.family.empty()) continue;
                    upd.bind(1, n.name).bind(2, n.described() ? std::optional<std::string>() : n.tex).bind(3, n.family).bind(4, ps[k].first).bind(5, vec).run();
                    upd.reset();
                }
            }
        }

        // ---- step 5b: relations and invariants, from the record, for every vector with several VOAs
        Stmt ins_rel(db, "INSERT INTO vector_relation (vector_id, status, evidence_kind, evidence, reference, decided_by, decided_at) "
                         "VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7)");
        Stmt ins_mem(db, "INSERT INTO vector_relation_member (relation_id, voa_id) VALUES (?1, ?2)");
        // a plain INSERT: the table is new, and two values for one VOA would be a conflict (the statement fails, nothing
        // is overwritten)
        Stmt ins_inv(db, "INSERT INTO voa_invariant (voa_id, kind, value, source) VALUES (?1, ?2, ?3, ?4)");
        long n_rel = 0, n_mem = 0, n_inv = 0;
        json rel_vectors = json::array();
        auto opt = [](const json& x) { return x.is_null() ? std::optional<std::string>() : std::optional<std::string>(x.get<std::string>()); };
        for (const auto& v : S.vectors) {
            if (v.judgment.groups.size() < 2 || !v.entry) continue;
            std::map<std::string, std::string> token, stated;
            for (const auto& r : v.rows) {
                const std::string t = std::to_string(olds[find(old_at.at(r.id))].id);
                token[r.key] = t;
                if (const std::string v1 = voa::admin::v1_of(r.spec); !v1.empty()) stated.emplace(t, v1);
            }
            const json w = voa::admin::relation_rows(*v.entry, dec, token, stated, now);
            for (const auto& r : w.at("relations")) {
                ins_rel.bind(1, v.vector_id).bind(2, r.at("status").get<std::string>()).bind(3, opt(r.at("evidence_kind"))).bind(4, opt(r.at("evidence")))
                    .bind(5, opt(r.at("reference"))).bind(6, r.at("decided_by").get<std::string>()).bind(7, r.at("decided_at").get<std::string>());
                ins_rel.run();
                ins_rel.reset();
                const std::int64_t rid = db.last_insert_rowid();
                ++n_rel;
                for (const auto& m : r.at("members")) {
                    ins_mem.bind(1, rid).bind(2, static_cast<std::int64_t>(std::stoll(m.get<std::string>()))).run();
                    ins_mem.reset();
                    ++n_mem;
                }
            }
            for (const auto& iv : w.at("invariants")) {
                ins_inv.bind(1, static_cast<std::int64_t>(std::stoll(iv.at("voa").get<std::string>()))).bind(2, iv.at("kind").get<std::string>())
                    .bind(3, iv.at("value").get<std::string>()).bind(4, iv.at("source").get<std::string>());
                ins_inv.run();
                ins_inv.reset();
                ++n_inv;
            }
            rel_vectors.push_back({{"vector", v.label}, {"voas", v.judgment.groups.size()}, {"relations", w.at("relations").size()}});
        }
        rep["relations"] = {{"vectors", rel_vectors}, {"relations", n_rel}, {"members", n_mem}, {"invariants", n_inv}};

        // ---- step 6: "Also described as: X." in voa.reference, where a construction of the VOA is named X
        {
            long with = 0, removed = 0, twin_remark = 0;
            json removed_list = json::array();
            Stmt q(db, "SELECT id, label, reference FROM voa WHERE reference IS NOT NULL ORDER BY id");
            Stmt names(db, "SELECT name FROM construction WHERE voa_id = ?1");
            Stmt upd(db, "UPDATE voa SET reference = ?1 WHERE id = ?2");
            std::vector<std::tuple<std::int64_t, std::string, std::string>> rows;
            while (q.step()) rows.emplace_back(q.col_int(0), q.col_text(1), q.col_text(2));
            for (const auto& [id, label, ref] : rows) {
                twin_remark += ref.find("The same characters with V_D16+ in place of V_E8^2.") != std::string::npos;
                const std::string mark = "Also described as: ";
                const auto a = ref.find(mark);
                if (a == std::string::npos) continue;
                ++with;
                auto e = ref.find(". ", a);
                if (e == std::string::npos) e = ref.size() - (ref.back() == '.' ? 1 : 0);
                const std::string text = ref.substr(a + mark.size(), e - a - mark.size());
                std::set<std::string> have;
                names.reset();
                names.bind(1, id);
                while (names.step()) have.insert(names.col_text(0));
                if (!have.count(text)) continue;
                std::string rest = ref.substr(0, a) + (e + 2 <= ref.size() ? ref.substr(std::min(ref.size(), e + 2)) : "");
                while (!rest.empty() && rest.back() == ' ') rest.pop_back();
                upd.bind(1, rest.empty() ? std::optional<std::string>() : rest).bind(2, id).run();
                upd.reset();
                ++removed;
                removed_list.push_back({{"voa", label}, {"removed", mark + text + "."}});
            }
            rep["references"] = {{"also_described_as", with}, {"removed_because_a_construction_row_says_it", removed}, {"removed", removed_list},
                                 {"kept", with - removed},
                                 {"v_d16_remark_kept", twin_remark},
                                 {"note", "a sentence \"Also described as: X.\" goes only when a construction of the VOA is named X; the others are "
                                          "earlier free-text descriptions and stay in voa.reference. The remark on V_D16+ stays until the twins "
                                          "X x V_D16+ are decided (rows or a rule)."}};
        }

        // ---- step 7
        {
            Stmt s(db, "UPDATE meta SET value = '8' WHERE key = 'schema_version'");
            s.run();
            Stmt u(db, "INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?1)");
            u.bind(1, now).run();
        }
        // every trigger of schema/rcft.sql on the tables made above (after the rows: a trigger is for the tools that
        // write later). The list is checked against the schema file: a trigger added there and forgotten here would
        // leave a migrated file with another schema than a fresh one.
        {
            const std::vector<std::string> triggers = {"realization_one_vector_per_voa", "realization_vector_fixed", "construction_one_vector_per_voa",
                                                       "construction_not_replaced", "construction_key_fixed", "vector_relation_member_on_vector",
                                                       "vector_relation_member_stays_on_vector", "vector_relation_vector_fixed",
                                                       "pending_construction_not_stored", "construction_not_pending", "pending_construction_key_fixed",
                                                       "retired_label_not_live", "voa_label_never_reused", "voa_label_fixed", "voa_not_replaced",
                                                       "retired_label_fixed", "retired_label_not_replaced"};
            size_t in_file = 0;
            for (size_t at = sql.find("CREATE TRIGGER "); at != std::string::npos; at = sql.find("CREATE TRIGGER ", at + 1)) ++in_file;
            if (in_file != triggers.size())
                throw std::logic_error("migrate-voas: schema/rcft.sql has " + std::to_string(in_file) + " triggers and the migration creates " +
                                       std::to_string(triggers.size()));
            for (const auto& x : triggers) db.exec(ddl(sql, "CREATE TRIGGER " + x + " ", "\nEND;"));
        }

        // ---- nothing lost, nothing else touched
        auto count = [&](const std::string& s) {
            Stmt q(db, s);
            q.step();
            return q.col_int(0);
        };
        for (const auto& o : olds) {
            Stmt q(db, "SELECT id, spec, name, name_tex, family FROM construction WHERE content_key = ?1");
            q.bind(1, o.key);
            if (!q.step() || q.col_int(0) != o.id || q.col_text(1) != o.spec || q.col_text(2) != o.name || q.col_opt_text(3) != o.tex || q.col_text(4) != o.family)
                problems.push_back({{"problem", "a row of schema 7 is not a construction with its id, spec, name and family"}, {"row", o.label}});
        }
        if (count("SELECT COUNT(*) FROM realization r JOIN construction c ON c.id = r.construction_id WHERE c.id <= " + std::to_string(olds.empty() ? 0 : olds.back().id)) != n_real_old)
            problems.push_back({{"problem", "the realizations of the rows of schema 7 are not all there"}});
        if (count("SELECT COUNT(*) FROM character_vector cv WHERE NOT EXISTS (SELECT 1 FROM realization r WHERE r.vector_id = cv.id)") != bare_before)
            problems.push_back({{"problem", "the number of vectors without a VOA changed"}});
        if (count("SELECT COUNT(*) FROM voa v WHERE (SELECT COUNT(*) FROM construction c WHERE c.voa_id = v.id AND c.how = 'defining') != 1"))
            problems.push_back({{"problem", "a VOA without exactly one defining construction"}});
        if (count("SELECT COUNT(*) FROM voa v WHERE (SELECT COUNT(DISTINCT r.vector_id) FROM construction c JOIN realization r ON r.construction_id = c.id "
                  "WHERE c.voa_id = v.id) != 1") ||
            count("SELECT COUNT(*) FROM construction c WHERE (SELECT COUNT(*) FROM realization r WHERE r.construction_id = c.id) != 1"))
            problems.push_back({{"problem", "a VOA must have exactly one character vector, realized by each of its constructions"}});
        for (const auto& t : other_tables)
            if (table_digest(db, t) != digests_before[t].get<std::string>()) problems.push_back({{"problem", "another table changed"}, {"table", t}});
        {
            std::string m;
            Stmt q(db, "SELECT key, value FROM meta WHERE key NOT IN ('schema_version', 'updated_at') ORDER BY key");
            while (q.step()) m += q.col_text(0) + "=" + q.col_text(1) + ";";
            if (m != meta_before) problems.push_back({{"problem", "meta changed"}});
        }
        {
            Stmt fk(db, "PRAGMA foreign_key_check");
            if (fk.step()) problems.push_back({{"problem", "foreign_key_check"}, {"table", fk.col_text(0)}});
        }
        rep["counts"] = {{"vectors_with_a_voa", count("SELECT COUNT(*) FROM character_vector WHERE status IN ('identified', 'classified')")},
                         {"voas", count("SELECT COUNT(*) FROM voa")},
                         {"constructions", count("SELECT COUNT(*) FROM construction")},
                         {"realizations", count("SELECT COUNT(*) FROM realization")},
                         {"pending_constructions", count("SELECT COUNT(*) FROM pending_construction")},
                         {"retired_voa_labels", count("SELECT COUNT(*) FROM retired_label")},
                         {"retired_by_this_migration", merged.size()},
                         {"constructions_with_a_current_group", count("SELECT COUNT(*) FROM construction WHERE current_group IS NOT NULL")}};
        rep["problems"] = problems;
        if (problems.empty()) {
            tx.commit();
            committed = true;
        }
    }
    tx_holder.reset();  // not committed: rolled back here, and the file is at schema 7 as it was
    if (!committed) {
        rep["migrated"] = false;
        rep["refused"] = "the migration is rolled back: a rule does not hold";
        rep["schema_version"] = 7;
        return finish(rep, 1);
    }
    rep["migrated"] = true;
    rep["schema_version"] = 8;
    return finish(rep, 0);
}
