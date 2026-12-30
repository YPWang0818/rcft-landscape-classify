// voa-admin rcft same-characters / decide: the VOAs of a character vector and the constructions of a VOA.
//
// A character vector does not determine a VOA (doc/voa-names.md, "Several VOAs on one character vector"): a vector can
// carry any number of VOAs, and a VOA any number of constructions. Whether two constructions on one vector are one VOA
// is never read off the characters. It is known in exactly three ways, and otherwise it is not known:
//   construction  the specs have one form by construction (VoaName::construction_form): one VOA;
//   identity      the specs have one canonical form by the proven identities (the tables identity / identity_side of
//                 rcft.db, from data/voa/identities.json; VoaName::canonical): one VOA;
//   decision      a record says so: groups of constructions that are one VOA (with the theorem or the person's
//                 decision), and relations between the VOAs of a vector, `different` (with the evidence, e.g. the Lie
//                 algebras V_1, and a reference) or `unknown`.
// rcft.db schema 8 STORES all of this (doc/db-schema.md; doc/schema8.md): construction.voa_id with `how` and `reason`,
// construction_identity, vector_relation with its members, voa_invariant. The record data/voa/same-characters.json
// (compiled in; --decisions FILE for another) is what a person writes BEFORE the database has it: the merge and
// `decide --record` bring it into the tables.
//
//   voa-admin rcft same-characters --rcft rcft.db [--check-characters 1] [--depth 30] [--charlib-cache DIR] [--template 1]
//       The check of schema 8 (read-only). For every vector with several VOAs: its VOAs with their constructions, the
//       relations stored for it, and its verdict: `different` (every pair of its VOAs is covered by a relation
//       `different`), `unknown` (every pair covered, some only by `unknown`), `undecided` (a pair that no relation
//       covers). For every VOA with several constructions: how each further one is known to be that VOA. The rules:
//         - a VOA has exactly ONE character vector, and each of its constructions realizes it (any number of VOAs per
//           vector, any number of constructions per VOA; readers of the database rely on this invariant);
//         - a VOA has exactly one construction with how = 'defining';
//         - THE CHAIN: every further construction names the construction of its VOA that its `how` links it to
//           (same_as), and following same_as ends at the defining construction. how = 'construction': the two have
//           one form by construction; how = 'identity': one canonical form, and the identities listed for it suffice
//           (any sufficient set); theorem, decision: the reason is stored. No link is weaker than what is known;
//         - two VOAs of one vector are not one VOA by construction or by identity (then they must be merged);
//         - a relation has at least two members, all VOAs of its vector; `different` by V_1 has a voa_invariant v1 for
//           every member, pairwise different, each equal to what a construction of the VOA states;
//         - a pending construction is none of the stored ones; a retired label with replaced_by has its construction
//           stored as a construction of that VOA.
//       With the three counts (vectors with a VOA, VOAs, constructions; also `voa-admin rcft counts`), the number of
//       vectors with an `unknown` relation and the pending constructions. --check-characters 1: the constructions of
//       every VOA with several are also built and compared through their row maps to --depth coefficients (equal
//       characters are necessary, not sufficient). --template 1: for every undecided vector an entry for the
//       decisions file, to be completed by a person. Exit 1 when a vector is undecided or a rule fails.
//       On a database at schema 7 (not migrated) the check runs over the rows of `voa` of that schema, with the
//       record ([--decisions FILE]); the migration `rcft migrate-voas` refuses to run unless it passes.
//   voa-admin rcft decide [--decisions FILE] [--rcft rcft.db]
//           < {"items": [{"vector", "vector_key", "stored": [{"label", "key", "spec"}], "new": {"key", "spec"}}, ...]}
//       For the merge (scripts/update-rcft-db.py): a construction that is not stored arrives on a vector that carries
//       the constructions `stored` ("label": the label of the VOA each belongs to; several can share one). Per item
//       "verdict": `same` (one VOA with the stored VOA "as": "how" = construction | identity | theorem | decision,
//       with "identities" or "reason", and "with": the stored construction the link is to; the merge stores it as a
//       further construction with same_as = that one), `different` (the record lists
//       this construction on this vector as a VOA different from every VOA there: a new VOA, with "write": the rows
//       of vector_relation and voa_invariant to store), `undecided` (nothing is recorded: the merge must not store it
//       as a VOA and must not drop it; it goes to pending_construction). --rcft: the identities of that database.
//   voa-admin rcft decide --record [FILE] --rcft rcft.db
//       The record against the tables (read-only; a plan for scripts/update-rcft-db.py --record-decisions): for EVERY
//       vector with several VOAs (with or without an entry in the record) and every vector of the record that the
//       database holds: the stored VOAs that the record, a construction form or an identity calls one VOA ("merge",
//       each with "how": the link between ONE construction of the VOA, "from", and one of the VOA it joins, "with"),
//       the relations and invariants the tables lack, and "invariant_conflicts": invariants the tables hold with
//       another value (never overwritten; the record's group can carry "v1_replaces": the stored value it corrects).
//       Exit 1 on a record that does not hold or a conflict.
//   voa-admin rcft chain [--rcft rcft.db] < {"voas": [...]}
//       The chain of a VOA from its constructions and the recorded links among them (see rcft_chain below).
#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "charlib/charlib.hpp"
#include "charlib/naming.hpp"
#include "engine/sqlite.hpp"
#include "nlohmann/json.hpp"
#include "voa_data.hpp"
#include "voas.hpp"

using nlohmann::json;
using voa::engine::Db;
using voa::engine::Stmt;

using voa::admin::Decisions;
using voa::admin::Judgment;
using voa::admin::Row;

// src/voa-admin/rcft.cpp: equal characters of two constructions through their row maps ("" or the first difference)
std::string same_characters(const voa::charlib::CharTable& A, const std::vector<int>& ra, const voa::charlib::CharTable& B,
                            const std::vector<int>& rb, int depth);

namespace voa::admin {

Decisions load_decisions(const std::string& path) {
    Decisions d;
    json doc;
    if (path.empty()) {
        doc = json::parse(voa::data::same_characters);
        d.source = "built-in (data/voa/same-characters.json)";
    } else {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("cannot read " + path);
        doc = json::parse(in);
        d.source = path;
    }
    d.decided_by = doc.value("decided_by", std::string());
    d.decided_at = doc.value("decided_at", std::string());
    for (const auto& v : doc.value("vectors", json::array())) {
        const std::string k = v.at("vector_key").get<std::string>();
        if (!d.by_vector.emplace(k, v).second) throw std::runtime_error("decisions: two entries for the vector " + v.value("vector", k));
    }
    return d;
}

std::string v1_of(const json& spec) {  // the Lie algebra of the currents, where the spec states it
    return spec.value("kind", std::string()) == "holomorphic" ? spec.value("V1", std::string()) : std::string();
}

}  // namespace voa::admin

namespace {

using voa::admin::v1_of;

std::string arg(int argc, char** argv, const char* name, const std::string& dflt = "") {
    for (int i = 0; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
    return dflt;
}
bool flag(int argc, char** argv, const char* name) {  // "--record" with or without a value
    for (int i = 0; i < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return true;
    return false;
}

json reference_of(const std::string& id) {
    const json t = voa::charlib::identities();
    for (const char* sec : {"identities", "rules", "symmetries"})
        for (const auto& e : t.value(sec, json::array()))
            if (e.value("id", std::string()) == id)
                return {{"id", id}, {"statement", e.value("statement", std::string())}, {"basis", e.value("basis", std::string())},
                        {"reference", e.value("reference", std::string())}};
    return {{"id", id}};
}

json unique_labels(const std::vector<Row>& rows, const std::vector<size_t>& idx) {
    json labels = json::array();
    std::set<std::string> seen;
    for (size_t i : idx)
        if (seen.insert(rows[i].label).second) labels.push_back(rows[i].label);
    return labels;
}

}  // namespace

namespace voa::admin {

Judgment judge(const std::vector<Row>& rows, const json* entry, bool stored_voas) {
    Judgment J;
    const size_t n = rows.size();
    std::vector<size_t> up(n);
    std::iota(up.begin(), up.end(), 0);
    std::function<size_t(size_t)> find = [&](size_t i) { return up[i] == i ? i : up[i] = find(up[i]); };
    std::vector<json> reasons;  // why rows are one VOA: {"rows": [labels], "by", ...}
    auto unite = [&](size_t a, size_t b) {
        a = find(a);
        b = find(b);
        if (a != b) up[std::max(a, b)] = std::min(a, b);
    };
    // 0. stored as one VOA (schema 8: the rows are constructions, the label is their VOA's)
    if (stored_voas) {
        std::map<std::string, size_t> first;
        for (size_t i = 0; i < n; ++i) {
            if (!rows[i].stored) continue;
            const auto [it, fresh] = first.emplace(rows[i].label, i);
            if (!fresh) unite(it->second, i);
        }
    }
    // 1. by construction, 2. by the proven identities
    {
        std::map<std::string, std::vector<size_t>> by_form;
        for (size_t i = 0; i < n; ++i)
            if (!rows[i].nm.canonical.empty()) by_form[rows[i].nm.canonical].push_back(i);
        for (const auto& [form, idx] : by_form) {
            if (idx.size() < 2) continue;
            std::set<std::string> cf;
            std::vector<json> specs;
            for (size_t i : idx) {
                cf.insert(rows[i].nm.construction_form);
                specs.push_back(rows[i].spec);
                unite(idx[0], i);
            }
            const json labels = unique_labels(rows, idx);
            if (stored_voas && labels.size() < 2) continue;  // constructions of one stored VOA: said by their rows
            const std::vector<std::string> need = cf.size() == 1 ? std::vector<std::string>{} : voa::charlib::identities_needed(specs);
            if (need.empty()) {  // one construction form, or one canonical form without any identity
                reasons.push_back({{"rows", labels}, {"by", "construction"}, {"text", "one construction: equal forms by construction"}});
            } else {
                json refs = json::array();
                for (const auto& id : need) refs.push_back(reference_of(id));
                reasons.push_back({{"rows", labels}, {"by", "identity"}, {"identities", refs},
                                   {"text", "the same VOA by identity; the identity holds by its reference, not by the characters"}});
            }
        }
    }
    // 3. by the recorded decisions: groups of rows
    std::map<std::string, size_t> row_of_key;
    for (size_t i = 0; i < n; ++i) row_of_key[rows[i].key] = i;
    std::map<std::string, size_t> row_of_id;  // a decision's VOA id -> one of its rows on this vector
    std::map<std::string, std::string> v1_recorded;
    if (entry) {
        for (const auto& g : entry->value("voas", json::array())) {
            const std::string gid = g.at("id").get<std::string>();
            std::vector<size_t> here;
            for (const auto& r : g.at("rows")) {
                const auto it = row_of_key.find(r.at("key").get<std::string>());
                if (it == row_of_key.end()) {  // not an error: a record can be ahead of the database, or a row was retired;
                    // a wrong key decides nothing, and the row it was meant for stays undecided
                    J.absent.push_back({{"voa", gid}, {"row", r.value("label", std::string())}, {"key", r.at("key")}});
                    continue;
                }
                here.push_back(it->second);
            }
            if (here.empty()) continue;
            row_of_id[gid] = here[0];
            if (g.contains("v1")) {
                v1_recorded[gid] = g.at("v1").get<std::string>();
                for (size_t i : here)
                    if (const std::string v1 = v1_of(rows[i].spec); !v1.empty() && v1 != v1_recorded[gid])
                        J.problems.push_back({{"problem", "the recorded V_1 is not the one of the stored construction"}, {"voa", gid},
                                              {"recorded", v1_recorded[gid]}, {"construction", v1}});
            }
            if (unique_labels(rows, here).size() > 1) {
                const json labels = unique_labels(rows, here);
                if (!g.contains("same") || g.at("same").value("reference", std::string()).empty())
                    J.problems.push_back({{"problem", "a recorded group of several rows has no reason (\"same\": {\"how\", \"reference\"})"},
                                          {"voa", gid}, {"rows", labels}});
                else {
                    for (size_t i : here) unite(here[0], i);
                    reasons.push_back({{"rows", labels}, {"by", g.at("same").value("how", std::string("decision"))},
                                       {"reference", g.at("same").at("reference")}});
                }
            }
        }
    }
    std::map<size_t, std::vector<size_t>> gs;
    for (size_t i = 0; i < n; ++i) gs[find(i)].push_back(i);
    J.group_of.assign(n, 0);
    for (const auto& [root, idx] : gs) {
        for (size_t i : idx) J.group_of[i] = J.groups.size();
        J.groups.push_back(idx);
    }
    const size_t k = J.groups.size();
    for (size_t g = 0; g < k; ++g) {
        const json labels = unique_labels(rows, J.groups[g]);
        json same = json::array();
        std::set<std::string> in;
        for (const auto& l : labels) in.insert(l.get<std::string>());
        for (const auto& r : reasons)
            if (in.count(r.at("rows").at(0).get<std::string>())) same.push_back(r);
        json e = {{"voa", rows[J.groups[g][0]].label}, {"rows", labels}};
        if (labels.size() > 1) e["same"] = same;
        J.group_json.push_back(e);
    }
    // the relations between the groups
    J.status.assign(k, std::vector<std::string>(k));
    std::vector<std::vector<json>> why(k, std::vector<json>(k));
    if (entry) {
        for (const auto& rel : entry->value("relations", json::array())) {
            const std::string status = rel.at("status").get<std::string>();
            if (status != "different" && status != "unknown") {
                J.problems.push_back({{"problem", "a relation has a status other than different or unknown"}, {"status", status}});
                continue;
            }
            std::vector<size_t> g;
            std::vector<std::string> ids;
            for (const auto& x : rel.at("voas")) {
                const auto it = row_of_id.find(x.get<std::string>());
                if (it == row_of_id.end()) continue;  // a VOA of the record that is not (or not yet) on this vector
                g.push_back(J.group_of[it->second]);
                ids.push_back(x.get<std::string>());
            }
            if (status == "different" && rel.value("reference", std::string()).empty()) {
                J.problems.push_back({{"problem", "a relation `different` has no reference"}, {"voas", rel.at("voas")}});
                continue;
            }
            if (status == "different" && !rel.contains("evidence")) {
                J.problems.push_back({{"problem", "a relation `different` has no evidence"}, {"voas", rel.at("voas")}});
                continue;
            }
            // evidence that the code can check: the Lie algebras V_1 must be recorded and pairwise different
            const bool by_v1 = status == "different" && rel.at("evidence").is_object() && rel.at("evidence").value("kind", std::string()) == "v1";
            for (size_t a = 0; a < g.size(); ++a)
                for (size_t b = a + 1; b < g.size(); ++b) {
                    if (g[a] == g[b]) {
                        if (status == "different")
                            J.problems.push_back({{"problem", "a relation calls two VOAs different that are one VOA by construction, identity or decision"},
                                                  {"voas", json::array({ids[a], ids[b]})}});
                        continue;
                    }
                    if (by_v1) {
                        const auto x = v1_recorded.find(ids[a]), y = v1_recorded.find(ids[b]);
                        if (x == v1_recorded.end() || y == v1_recorded.end() || x->second == y->second) {
                            J.problems.push_back({{"problem", "the evidence V_1 does not separate two VOAs of a relation"},
                                                  {"voas", json::array({ids[a], ids[b]})}});
                            continue;
                        }
                    }
                    std::string& s = J.status[g[a]][g[b]];
                    if (s != "different") s = status;  // `different` stands over `unknown`
                    J.status[g[b]][g[a]] = s;
                    json w = {{"status", status}};
                    for (const char* f : {"evidence", "reference", "note"})
                        if (rel.contains(f)) w[f] = rel.at(f);
                    if (s == status) why[g[a]][g[b]] = why[g[b]][g[a]] = w;
                }
        }
    }
    bool undecided = false, unknown = false;
    for (size_t a = 0; a < k; ++a)
        for (size_t b = a + 1; b < k; ++b) {
            json p = {{"voas", json::array({rows[J.groups[a][0]].label, rows[J.groups[b][0]].label})}};
            if (J.status[a][b].empty()) {
                p["status"] = "undecided";
                undecided = true;
            } else {
                p.update(why[a][b]);
                unknown = unknown || J.status[a][b] == "unknown";
            }
            J.pairs.push_back(p);
        }
    J.verdict = k == 1 ? "same" : undecided ? "undecided" : unknown ? "unknown" : "different";
    return J;
}

Direct direct_link(const Row& x, const Row& y) {
    Direct d;
    if (!x.nm.construction_form.empty() && x.nm.construction_form == y.nm.construction_form) {
        d.how = "construction";
        return d;
    }
    if (x.nm.canonical.empty() || x.nm.canonical != y.nm.canonical) return d;
    // one canonical form: with which identities? A smallest sufficient set, by the stated rule of
    // charlib::identities_sufficient (never a class id, never "all that were used"); none: by construction
    const auto ids = voa::charlib::identities_sufficient({x.spec, y.spec});
    if (!ids) return d;  // the forms of the rows are not those of the table in use: no link is claimed
    d.how = ids->empty() ? "construction" : "identity";
    d.identities = *ids;
    return d;
}

std::vector<RecordedLink> recorded_links(const std::vector<Row>& rows, const json* entry) {
    std::vector<RecordedLink> out;
    if (!entry) return out;
    std::map<std::string, size_t> row_of_key;
    for (size_t i = 0; i < rows.size(); ++i) row_of_key.emplace(rows[i].key, i);
    for (const auto& g : entry->value("voas", json::array())) {
        if (!g.contains("same") || g.at("same").value("reference", std::string()).empty()) continue;
        const std::string how = g.at("same").value("how", std::string("decision")) == "theorem" ? "theorem" : "decision";
        const std::string reason = g.at("same").at("reference").get<std::string>();
        std::vector<size_t> here;
        for (const auto& row : g.at("rows")) {
            const auto it = row_of_key.find(row.at("key").get<std::string>());
            if (it != row_of_key.end()) here.push_back(it->second);
        }
        std::sort(here.begin(), here.end());
        for (size_t i = 0; i < here.size(); ++i)
            for (size_t j = i + 1; j < here.size(); ++j) out.push_back({here[i], here[j], how, reason});
    }
    return out;
}

namespace {
int rank_of(const std::string& how) { return how == "construction" ? 0 : how == "identity" ? 1 : how == "theorem" ? 2 : how == "decision" ? 3 : 4; }

// the strongest link between two rows: by the naming code, else the first recorded link of the strongest kind
struct Best {
    int rank = 4;
    Statement st;
    long recorded = -1;  // index of the recorded link used
};
Best best_between(const std::vector<Row>& rows, size_t x, size_t y, const std::vector<RecordedLink>& recorded,
                  std::map<std::pair<size_t, size_t>, Direct>* cache) {
    Best b;
    const std::pair<size_t, size_t> k{std::min(x, y), std::max(x, y)};
    Direct d;
    if (cache) {
        auto it = cache->find(k);
        if (it == cache->end()) it = cache->emplace(k, direct_link(rows[x], rows[y])).first;
        d = it->second;
    } else {
        d = direct_link(rows[x], rows[y]);
    }
    if (!d.how.empty()) {
        b.rank = rank_of(d.how);
        b.st = {d.how, y, std::nullopt, d.identities};
        return b;
    }
    for (size_t i = 0; i < recorded.size(); ++i) {
        const auto& l = recorded[i];
        if (!((l.a == x && l.b == y) || (l.a == y && l.b == x)) || rank_of(l.how) >= b.rank) continue;
        b.rank = rank_of(l.how);
        b.st = {l.how, y, l.reason, {}};
        b.recorded = static_cast<long>(i);
    }
    return b;
}
}  // namespace

json how_same(const std::vector<Row>& rows, size_t r, const std::vector<size_t>& others, const json* entry, const std::vector<RecordedLink>& more) {
    std::vector<RecordedLink> recorded = recorded_links(rows, entry);
    recorded.insert(recorded.end(), more.begin(), more.end());
    Best best;
    for (size_t q : others) {
        if (q == r) continue;
        const Best b = best_between(rows, r, q, recorded, nullptr);
        if (b.rank < best.rank) best = b;
    }
    if (best.rank >= 4) return {{"how", ""}};
    json out = {{"how", best.st.how}, {"with", rows[best.st.with].key}};
    if (best.st.how == "identity") out["identities"] = best.st.identities;
    if (best.st.reason) out["reason"] = *best.st.reason;
    return out;
}

Chain chain(const std::vector<Row>& rows, const std::vector<size_t>& members, size_t root, const std::vector<RecordedLink>& recorded) {
    Chain out;
    // the order "smallest id first" (a row without an id, the arrival of a merge, after the stored ones; then by index)
    std::vector<size_t> order(members.begin(), members.end());
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        const auto ka = std::make_pair(rows[a].id > 0 ? rows[a].id : INT64_MAX, a), kb = std::make_pair(rows[b].id > 0 ? rows[b].id : INT64_MAX, b);
        return ka < kb;
    });
    order.erase(std::unique(order.begin(), order.end()), order.end());
    if (std::find(order.begin(), order.end(), root) == order.end()) throw std::logic_error("chain: the root is not a member");
    std::set<size_t> inside{root};
    std::set<long> used;
    std::map<std::pair<size_t, size_t>, Direct> cache;
    for (;;) {
        Best best;
        size_t who = 0;
        for (size_t x : order) {      // outside, smallest id first
            if (inside.count(x)) continue;
            for (size_t y : order) {  // inside, smallest id first
                if (!inside.count(y)) continue;
                const Best b = best_between(rows, x, y, recorded, &cache);
                if (b.rank < best.rank) {
                    best = b;
                    who = x;
                }
            }
        }
        if (best.rank >= 4) break;
        out.of[who] = best.st;
        if (best.recorded >= 0) used.insert(best.recorded);
        inside.insert(who);
    }
    for (size_t x : members)
        if (!inside.count(x) && std::find(out.unreached.begin(), out.unreached.end(), x) == out.unreached.end()) out.unreached.push_back(x);
    const std::set<size_t> in(order.begin(), order.end());
    for (size_t i = 0; i < recorded.size(); ++i)
        if (!used.count(static_cast<long>(i)) && in.count(recorded[i].a) && in.count(recorded[i].b)) out.not_used.push_back(i);
    return out;
}

json relation_rows(const json& entry, const Decisions& dec, const std::map<std::string, std::string>& token_of_key,
                   const std::map<std::string, std::string>& v1_stated, const std::string& now) {
    json out = {{"relations", json::array()}, {"invariants", json::array()}};
    std::map<std::string, std::string> token_of_id;  // the record's VOA id -> the token of the VOA that carries its rows
    std::map<std::string, std::string> v1;           // token -> recorded V_1
    std::map<std::string, std::string> v1_replaces;  // token -> the stored V_1 that the record says it corrects ("v1_replaces")
    for (const auto& g : entry.value("voas", json::array())) {
        for (const auto& r : g.at("rows")) {
            const auto it = token_of_key.find(r.at("key").get<std::string>());
            if (it == token_of_key.end()) continue;
            token_of_id.emplace(g.at("id").get<std::string>(), it->second);
            if (g.contains("v1")) v1.emplace(it->second, g.at("v1").get<std::string>());
            if (g.contains("v1_replaces")) v1_replaces.emplace(it->second, g.at("v1_replaces").get<std::string>());
        }
    }
    const std::string src = "record: " + dec.source;
    std::map<std::string, std::string> v1_reference;  // token -> the reference of a relation that uses its V_1
    for (const auto& rel : entry.value("relations", json::array())) {
        json members = json::array();
        std::set<std::string> seen;
        for (const auto& x : rel.at("voas")) {
            const auto it = token_of_id.find(x.get<std::string>());
            if (it != token_of_id.end() && seen.insert(it->second).second) members.push_back(it->second);
        }
        if (members.size() < 2) continue;
        json row = {{"status", rel.at("status")}, {"members", members}};
        std::string kind, text;
        if (rel.contains("evidence")) {
            if (rel.at("evidence").is_object()) {
                kind = rel.at("evidence").value("kind", std::string("text"));
                text = rel.at("evidence").value("text", std::string());
            } else {
                kind = "text";
                text = rel.at("evidence").get<std::string>();
            }
        }
        row["evidence_kind"] = kind.empty() ? json() : json(kind);
        row["evidence"] = text.empty() ? json() : json(text);
        row["reference"] = rel.contains("reference") ? rel.at("reference") : json();
        auto pick = [&](const char* f, const std::string& file_value, const std::string& dflt) {
            if (rel.contains(f)) return rel.at(f).get<std::string>();
            if (entry.contains(f)) return entry.at(f).get<std::string>();
            return file_value.empty() ? dflt : file_value;
        };
        row["decided_by"] = pick("decided_by", dec.decided_by, src);
        row["decided_at"] = pick("decided_at", dec.decided_at, now.substr(0, 10));
        if (kind == "v1" && rel.contains("reference"))
            for (const auto& m : members) v1_reference.emplace(m.get<std::string>(), rel.at("reference").get<std::string>());
        out["relations"].push_back(row);
    }
    for (const auto& [token, value] : v1) {
        const auto st = v1_stated.find(token);
        const auto ref = v1_reference.find(token);
        out["invariants"].push_back({{"voa", token}, {"kind", "v1"}, {"value", value},
                                     {"source", st != v1_stated.end() && st->second == value ? std::string("spec")
                                                : ref != v1_reference.end() ? ref->second : src}});
        // an invariant never overwrites a stored one with another value, unless the record names the value it corrects
        if (const auto rp = v1_replaces.find(token); rp != v1_replaces.end()) out["invariants"].back()["replaces"] = rp->second;
    }
    return out;
}

}  // namespace voa::admin

namespace {

using voa::admin::how_same;
using voa::admin::judge;
using voa::admin::relation_rows;

json row_json(const Row& r) {
    json e = {{"voa", r.label}, {"key", r.key}, {"name", r.name}, {"family", r.family}, {"kind", r.spec.value("kind", std::string())},
              {"canonical", r.nm.canonical}, {"identities", r.nm.identities}};
    if (const std::string v1 = v1_of(r.spec); !v1.empty()) e["v1"] = v1;
    return e;
}

// pairs of one relation list, compressed: a relation over several VOAs is shown once
json relations_json(const Judgment& J) {
    // groups joined by `different` with one and the same record are one relation over all of them
    std::map<std::string, std::set<std::string>> by_record;
    json rest = json::array();
    for (const auto& p : J.pairs) {
        if (p.at("status") != "different") {
            rest.push_back(p);
            continue;
        }
        json rec = p;
        rec.erase("voas");
        for (const auto& x : p.at("voas")) by_record[rec.dump()].insert(x.get<std::string>());
    }
    json out = json::array();
    for (const auto& [rec, voas] : by_record) {
        json e = json::parse(rec);
        e["voas"] = voas;
        out.push_back(e);
    }
    for (const auto& p : rest) out.push_back(p);
    return out;
}

std::string now_iso() {
    char buf[32];
    const std::time_t t = std::time(nullptr);
    std::tm tm{};
    localtime_r(&t, &tm);
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", &tm);
    return buf;
}

}  // namespace

// ====================================================================================== schema 7 (not migrated)
namespace voa::admin {

Seven analyse_schema7(Db& db, const Decisions& dec, bool check, int depth, bool tmpl) {
    Seven S;
    {
        Stmt q(db, "SELECT cv.label, cv.content_key, cs.label, cs.c, v.label, v.content_key, v.name, v.family, v.construction, r.row_map, "
                   "cv.id, v.id FROM voa_realization r JOIN voa v ON v.id = r.voa_id JOIN character_vector cv ON cv.id = r.vector_id "
                   "JOIN character_space cs ON cs.id = cv.space_id WHERE r.vector_id IN "
                   "(SELECT vector_id FROM voa_realization GROUP BY vector_id HAVING COUNT(*) > 1) ORDER BY cv.id, v.id");
        while (q.step()) {
            if (S.vectors.empty() || S.vectors.back().key != q.col_text(1)) {
                SevenVector v;
                v.vector_id = q.col_int(10);
                v.label = q.col_text(0);
                v.key = q.col_text(1);
                v.space = q.col_text(2);
                v.c = q.col_text(3);
                S.vectors.push_back(std::move(v));
            }
            Row r{q.col_text(4), q.col_text(5), q.col_text(6), q.col_text(7), json::parse(q.col_text(8)),
                  json::parse(q.col_text(9)).get<std::vector<int>>(), {}, true, q.col_int(11)};
            r.nm = voa::charlib::voa_name(r.spec);
            S.vectors.back().rows.push_back(std::move(r));
        }
    }
    long n_vectors = 0, n_rows = 0;
    {
        Stmt q(db, "SELECT COUNT(DISTINCT vector_id), COUNT(*) FROM voa_realization");
        q.step();
        n_vectors = q.col_int(0);
        n_rows = q.col_int(1);
    }
    long n_voa_rows = 0;
    {
        Stmt q(db, "SELECT COUNT(*) FROM voa");
        q.step();
        n_voa_rows = q.col_int(0);
    }
    json out_vecs = json::array(), templates = json::array(), stale = json::array();
    std::map<std::string, long> verdicts{{"same", 0}, {"different", 0}, {"unknown", 0}, {"undecided", 0}};
    long further = 0, problems = 0;  // rows that are a further construction of a VOA of their vector
    std::set<std::string> seen_keys;
    for (auto& v : S.vectors) {
        seen_keys.insert(v.key);
        const auto it = dec.by_vector.find(v.key);
        if (it != dec.by_vector.end()) v.entry = it->second;
        const json* entry = v.entry ? &*v.entry : nullptr;
        v.judgment = judge(v.rows, entry);
        Judgment& J = v.judgment;
        json rows = json::array();
        for (const auto& r : v.rows) rows.push_back(row_json(r));
        json e = {{"vector", v.label}, {"space", v.space}, {"c", v.c}, {"rows", rows}, {"voas", J.group_json}, {"n_rows", v.rows.size()},
                  {"n_voas", J.groups.size()}, {"verdict", J.verdict}, {"relations", relations_json(J)}, {"recorded", entry != nullptr}};
        if (check) {  // necessary, not sufficient: the characters of the rows of one group
            json cj = json::array();
            for (const auto& g : J.groups) {
                for (size_t q = 1; q < g.size(); ++q) {
                    std::string why;
                    try {
                        why = same_characters(voa::charlib::build(v.rows[g[0]].spec, depth + 1), v.rows[g[0]].row_map,
                                              voa::charlib::build(v.rows[g[q]].spec, depth + 1), v.rows[g[q]].row_map, depth);
                    } catch (const std::exception& ex) {
                        why = std::string("a construction does not build: ") + ex.what();
                    }
                    cj.push_back({{"rows", json::array({v.rows[g[0]].label, v.rows[g[q]].label})}, {"depth", depth}, {"agree", why.empty()}});
                    if (!why.empty()) {
                        cj.back()["why"] = why;
                        J.problems.push_back({{"problem", "two rows recorded as one VOA have different characters"},
                                              {"rows", cj.back()["rows"]}, {"why", why}});
                    }
                }
            }
            e["characters"] = cj;
        }
        if (!J.problems.empty()) e["problems"] = J.problems;
        if (!J.absent.empty()) e["recorded_rows_not_on_the_vector"] = J.absent;
        problems += static_cast<long>(J.problems.size());
        ++verdicts[J.verdict];
        further += static_cast<long>(v.rows.size() - J.groups.size());
        if (tmpl && J.verdict == "undecided") {
            json voas = json::array(), ids = json::array();
            for (const auto& g : J.groups) {
                json rr = json::array();
                for (size_t i : g) rr.push_back({{"label", v.rows[i].label}, {"key", v.rows[i].key}, {"name", v.rows[i].name}});
                json x = {{"id", v.rows[g[0]].label}, {"rows", rr}};
                if (const std::string v1 = v1_of(v.rows[g[0]].spec); !v1.empty()) x["v1"] = v1;
                voas.push_back(x);
                ids.push_back(v.rows[g[0]].label);
            }
            templates.push_back({{"vector", v.label}, {"vector_key", v.key}, {"c", v.c}, {"voas", voas},
                                 {"relations", json::array({{{"voas", ids}, {"status", "TO DECIDE"},
                                                             {"note", "to be decided by a person: different (with evidence and a reference) or "
                                                                      "unknown. As it stands this entry is refused: a template decides nothing"}}})}});
        }
        out_vecs.push_back(e);
    }
    // a record for a vector that no longer carries several rows is not an error (a row may have been retired), but it is said
    for (const auto& [k, v] : dec.by_vector)
        if (!seen_keys.count(k)) stale.push_back({{"vector", v.value("vector", std::string())}, {"vector_key", k}});
    S.ok = verdicts["undecided"] == 0 && problems == 0;
    S.report = {{"rcft", db.path()},
                {"schema_version", 7},
                {"decisions", dec.source},
                {"counts",
                 {{"vectors_with_a_voa", n_vectors},
                  {"constructions", n_voa_rows},
                  {"realizations", n_rows},
                  {"further_constructions_of_a_voa", further},
                  {"voas", n_voa_rows - further},
                  {"note", "schema 7: constructions = rows of voa; voas = rows minus the rows that are a further construction of a VOA of "
                           "their vector (by construction, identity or decision); exact only when no vector is undecided or unknown"}}},
                {"vectors_with_several_rows", S.vectors.size()},
                {"verdicts", verdicts},
                {"vectors", out_vecs},
                {"records_without_such_a_vector", stale},
                {"problems", problems},
                {"ok", S.ok}};
    if (tmpl) S.report["template"] = templates;
    return S;
}

}  // namespace voa::admin

// ====================================================================================== schema 8
namespace {

struct Con {  // a construction of rcft.db 8
    std::int64_t id = 0, voa_id = 0;
    std::string key, name, family, how;
    std::optional<std::int64_t> same_as;  // the construction of the VOA that `how` links this one to (NULL: defining)
    std::optional<std::string> reason, tex;
    json spec;
    std::set<std::int64_t> vectors;
    std::map<std::int64_t, std::vector<int>> row_maps;
    std::vector<std::string> identities;  // construction_identity
    std::optional<voa::charlib::VoaName> nm;
};
struct Voa8 {
    std::int64_t id = 0, primary = 0;
    std::string label, c;
    std::vector<std::int64_t> constructions;  // by id
    std::map<std::string, std::string> invariants;
};

int same_characters8(Db& db, int argc, char** argv) {
    const bool check = arg(argc, argv, "--check-characters", "0") == "1", tmpl = arg(argc, argv, "--template", "0") == "1";
    const int depth = std::stoi(arg(argc, argv, "--depth", "30"));
    voa::admin::use_identities_of(db);
    json problems = json::array();
    auto problem = [&](json p) { problems.push_back(std::move(p)); };
    std::map<std::int64_t, Voa8> voas;
    std::map<std::int64_t, Con> cons;
    {
        Stmt q(db, "SELECT id, label, c, primary_construction FROM voa ORDER BY id");
        while (q.step()) voas[q.col_int(0)] = {q.col_int(0), q.col_int(3), q.col_text(1), q.col_text(2), {}, {}};
    }
    {
        Stmt q(db, "SELECT id, voa_id, content_key, name, name_tex, family, how, reason, spec, same_as FROM construction ORDER BY id");
        while (q.step()) {
            Con c;
            c.id = q.col_int(0);
            if (!q.col_null(9)) c.same_as = q.col_int(9);
            c.voa_id = q.col_int(1);
            c.key = q.col_text(2);
            c.name = q.col_text(3);
            c.tex = q.col_opt_text(4);
            c.family = q.col_text(5);
            c.how = q.col_text(6);
            c.reason = q.col_opt_text(7);
            c.spec = json::parse(q.col_text(8));
            voas.at(c.voa_id).constructions.push_back(c.id);
            cons[c.id] = std::move(c);
        }
    }
    std::map<std::int64_t, std::set<std::int64_t>> voas_of_vector, cons_of_vector;
    {
        Stmt q(db, "SELECT construction_id, vector_id, row_map FROM realization ORDER BY vector_id, construction_id");
        while (q.step()) {
            Con& c = cons.at(q.col_int(0));
            c.vectors.insert(q.col_int(1));
            c.row_maps[q.col_int(1)] = json::parse(q.col_text(2)).get<std::vector<int>>();
            voas_of_vector[q.col_int(1)].insert(c.voa_id);
            cons_of_vector[q.col_int(1)].insert(c.id);
        }
    }
    {
        Stmt q(db, "SELECT construction_id, identity_id FROM construction_identity ORDER BY construction_id, identity_id");
        while (q.step()) cons.at(q.col_int(0)).identities.push_back(q.col_text(1));
    }
    {
        Stmt q(db, "SELECT voa_id, kind, value FROM voa_invariant");
        while (q.step()) voas.at(q.col_int(0)).invariants[q.col_text(1)] = q.col_text(2);
    }
    auto name_of = [&](Con& c) -> const voa::charlib::VoaName& {
        if (!c.nm) c.nm = voa::charlib::voa_name(c.spec);
        return *c.nm;
    };
    auto con_json = [&](const Con& c) {
        json e = {{"key", c.key}, {"name", c.name}, {"family", c.family}, {"kind", c.spec.value("kind", std::string())}, {"how", c.how}};
        if (c.same_as) e["same_as"] = cons.count(*c.same_as) ? json(cons.at(*c.same_as).key) : json(*c.same_as);
        if (c.reason) e["reason"] = *c.reason;
        if (!c.identities.empty()) e["identities"] = c.identities;
        return e;
    };
    // ---- every VOA: one defining construction; the constructions of a VOA realize the same vectors
    std::map<std::string, long> by_how;
    long several = 0, most_constructions = 0;
    json voa_list = json::array();
    std::map<int, voa::charlib::CharTable> tables;
    for (auto& [vid, v] : voas) {
        long defining = 0;
        for (auto cid : v.constructions) {
            ++by_how[cons.at(cid).how];
            defining += cons.at(cid).how == "defining";
        }
        if (v.constructions.empty()) {
            problem({{"problem", "a VOA without a construction"}, {"voa", v.label}});
            continue;
        }
        if (defining != 1)
            problem({{"problem", "a VOA must have exactly one construction with how = 'defining'"}, {"voa", v.label}, {"defining", defining}});
        most_constructions = std::max<long>(most_constructions, static_cast<long>(v.constructions.size()));
        // INVARIANT (readers of the database rely on it): a VOA has exactly one character vector, and each of its constructions
        // realizes that vector
        std::set<std::int64_t> all;
        for (auto cid : v.constructions) all.insert(cons.at(cid).vectors.begin(), cons.at(cid).vectors.end());
        if (all.size() != 1)
            problem({{"problem", "a VOA must have exactly one character vector"}, {"voa", v.label}, {"vectors", all.size()}});
        for (auto cid : v.constructions) {
            const Con& c = cons.at(cid);
            if (c.vectors != all || c.vectors.empty())
                problem({{"problem", "a construction does not realize the one vector of its VOA"}, {"voa", v.label}, {"construction", c.name},
                         {"key", c.key}, {"vectors", c.vectors.size()}});
        }
        if (v.constructions.size() < 2) continue;
        ++several;
        // THE CHAIN (doc/db-schema.md "The chain of a VOA"): `how` of a construction is a statement about that
        // construction and the one it names (same_as), and every link is checked for THAT pair:
        //   - same_as is a construction of this VOA, and following it ends at the defining construction (no circle of
        //     constructions that vouch for each other);
        //   - construction: the two have one form by construction; identity: one canonical form, not by construction,
        //     and the identities listed SUFFICE (any sufficient set passes; with two identities that each suffice
        //     either one does); theorem, decision: the reason is stored (a CHECK); the text is the person's;
        //   - no statement is weaker than what is known: two constructions that are equal by construction (or by
        //     identity) are not joined through a link by identity, theorem or decision (the chain uses the strongest
        //     links; `voa-admin rcft chain`).
        json cj = json::array();
        auto row_of_con = [&](Con& c) { return Row{v.label, c.key, c.name, c.family, c.spec, {}, name_of(c), true, c.id}; };
        const std::set<std::int64_t> mine(v.constructions.begin(), v.constructions.end());
        std::map<std::int64_t, int> level;  // construction -> its distance from the defining one (-1: no chain)
        std::function<int(std::int64_t, int)> depth_of = [&](std::int64_t cid, int guard) -> int {
            if (const auto it = level.find(cid); it != level.end()) return it->second;
            const Con& c = cons.at(cid);
            int d = -1;
            if (c.how == "defining") d = 0;
            else if (c.same_as && mine.count(*c.same_as) && guard < static_cast<int>(mine.size())) {
                const int up = depth_of(*c.same_as, guard + 1);
                d = up < 0 ? -1 : up + 1;
            }
            if (guard == 0 || d >= 0) level[cid] = d;
            return d;
        };
        bool chain_ok = true;
        for (auto cid : v.constructions) {
            Con& c = cons.at(cid);
            cj.push_back(con_json(c));
            if (c.how == "defining") {
                if (c.same_as) problem({{"problem", "the defining construction names another construction (same_as)"}, {"voa", v.label}, {"key", c.key}});
                continue;
            }
            if (!c.same_as || !mine.count(*c.same_as)) {
                problem({{"problem", "a further construction does not name a construction of its VOA that it is linked to (same_as)"}, {"voa", v.label},
                         {"construction", c.name}, {"key", c.key}});
                chain_ok = false;
                continue;
            }
            if (depth_of(cid, 0) < 0) {
                problem({{"problem", "the chain of a construction does not end at the defining construction of its VOA: its `how` is not "
                                     "linked to the VOA"}, {"voa", v.label}, {"construction", c.name}, {"key", c.key}, {"how", c.how}});
                chain_ok = false;
            }
            Con& p = cons.at(*c.same_as);
            if (c.how == "construction" || c.how == "identity") {
                const voa::admin::Direct d = voa::admin::direct_link(row_of_con(c), row_of_con(p));
                if (c.how == "construction" && d.how != "construction")
                    problem({{"problem", "how = 'construction', but the construction and the one it names (same_as) do not have one form by construction"},
                             {"voa", v.label}, {"construction", c.name}, {"key", c.key}, {"same_as", p.key}});
                if (c.how == "identity") {
                    if (d.how == "construction")
                        problem({{"problem", "how = 'identity', but the construction is equal by construction to the one it names (same_as)"},
                                 {"voa", v.label}, {"construction", c.name}, {"key", c.key}, {"same_as", p.key}});
                    else if (d.how.empty())
                        problem({{"problem", "how = 'identity', but the construction and the one it names (same_as) do not have one canonical form"},
                                 {"voa", v.label}, {"construction", c.name}, {"key", c.key}, {"same_as", p.key}});
                    else if (!voa::charlib::identities_suffice({c.spec, p.spec}, c.identities))
                        problem({{"problem", "how = 'identity': the identities listed do not suffice for the construction and the one it names"},
                                 {"voa", v.label}, {"construction", c.name}, {"key", c.key}, {"same_as", p.key}, {"listed", c.identities},
                                 {"a_sufficient_set", d.identities}});
                }
            }
            if (c.how == "theorem" || c.how == "decision") {
                // a theorem or a person's decision for two constructions that the naming code itself links says less
                // than what is known (and would hide it: the row would not name the identity)
                const voa::admin::Direct d = voa::admin::direct_link(row_of_con(c), row_of_con(p));
                if (!d.how.empty())
                    problem({{"problem", "a construction is linked by a weaker statement than what is known (the chain must use the strongest "
                                         "links): restate with scripts/update-rcft-db.py --record-decisions"},
                             {"voa", v.label}, {"construction", c.name}, {"key", c.key}, {"how", c.how},
                             {"known", {{"how", d.how}, {"between", json::array({c.key, p.key})}, {"identities", d.identities}}}});
            }
            if (c.how != "identity" && !c.identities.empty())
                problem({{"problem", "identities are listed for a construction whose how is not 'identity'"}, {"voa", v.label}, {"key", c.key}});
        }
        // no statement weaker than what is known: for two constructions that the naming code links, every link of the
        // chain between them is at least as strong
        if (chain_ok && v.constructions.size() > 2) {
            auto rank = [](const std::string& how) { return how == "construction" ? 0 : how == "identity" ? 1 : how == "theorem" ? 2 : 3; };
            std::set<std::int64_t> said;
            for (size_t i = 0; i < v.constructions.size(); ++i)
                for (size_t j = i + 1; j < v.constructions.size(); ++j) {
                    Con& x = cons.at(v.constructions[i]);
                    Con& y = cons.at(v.constructions[j]);
                    if ((x.same_as && *x.same_as == y.id) || (y.same_as && *y.same_as == x.id)) continue;  // a link of the chain: checked above
                    const voa::admin::Direct d = voa::admin::direct_link(row_of_con(x), row_of_con(y));
                    if (d.how.empty()) continue;
                    std::int64_t a = x.id, b = y.id;  // walk both up to their meeting point
                    while (a != b) {
                        std::int64_t& low = level.at(a) >= level.at(b) ? a : b;
                        const Con& e = cons.at(low);
                        if (rank(e.how) > rank(d.how) && said.insert(e.id).second)
                            problem({{"problem", "a construction is linked by a weaker statement than what is known (the chain must use the strongest "
                                                 "links): restate with scripts/update-rcft-db.py --record-decisions"},
                                     {"voa", v.label}, {"construction", e.name}, {"key", e.key}, {"how", e.how},
                                     {"known", {{"how", d.how}, {"between", json::array({x.key, y.key})}}}});
                        low = *e.same_as;
                    }
                }
        }
        json e = {{"voa", v.label}, {"n_constructions", v.constructions.size()}, {"constructions", cj}};
        if (check) {  // necessary, not sufficient: equal characters through the row maps, on every vector
            json cc = json::array();
            auto table = [&](std::int64_t cid) -> const voa::charlib::CharTable& {
                auto it = tables.find(static_cast<int>(cid));
                if (it == tables.end()) it = tables.emplace(static_cast<int>(cid), voa::charlib::build(cons.at(cid).spec, depth + 1)).first;
                return it->second;
            };
            const Con& first = cons.at(v.constructions[0]);
            for (size_t q = 1; q < v.constructions.size(); ++q) {
                const Con& c = cons.at(v.constructions[q]);
                std::string why;
                for (const auto& [vec, rm] : c.row_maps) {
                    if (!why.empty() || !first.row_maps.count(vec)) break;
                    try {
                        why = same_characters(table(first.id), first.row_maps.at(vec), table(c.id), rm, depth);
                    } catch (const std::exception& ex) {
                        why = std::string("a construction does not build: ") + ex.what();
                    }
                }
                cc.push_back({{"key", c.key}, {"depth", depth}, {"agree", why.empty()}});
                if (!why.empty()) {
                    cc.back()["why"] = why;
                    problem({{"problem", "two constructions of one VOA have different characters"}, {"voa", v.label}, {"key", c.key}, {"why", why}});
                }
            }
            tables.clear();
            e["characters"] = cc;
        }
        voa_list.push_back(e);
    }
    // ---- relations
    struct Rel {
        std::int64_t id = 0, vector = 0;
        std::string status, by, at;
        std::optional<std::string> kind, evidence, reference;
        std::vector<std::int64_t> members;
    };
    std::map<std::int64_t, std::vector<Rel>> rels;  // by vector
    {
        std::map<std::int64_t, std::vector<std::int64_t>> members;
        Stmt m(db, "SELECT relation_id, voa_id FROM vector_relation_member ORDER BY relation_id, voa_id");
        while (m.step()) members[m.col_int(0)].push_back(m.col_int(1));
        Stmt q(db, "SELECT id, vector_id, status, evidence_kind, evidence, reference, decided_by, decided_at FROM vector_relation ORDER BY id");
        while (q.step()) {
            Rel r{q.col_int(0), q.col_int(1), q.col_text(2), q.col_text(6), q.col_text(7), q.col_opt_text(3), q.col_opt_text(4), q.col_opt_text(5),
                  members[q.col_int(0)]};
            rels[r.vector].push_back(std::move(r));
        }
    }
    std::map<std::int64_t, std::array<std::string, 4>> vec_info;  // id -> label, key, space, c
    {
        Stmt q(db, "SELECT cv.id, cv.label, cv.content_key, cs.label, cs.c FROM character_vector cv JOIN character_space cs ON cs.id = cv.space_id");
        while (q.step()) vec_info[q.col_int(0)] = {q.col_text(1), q.col_text(2), q.col_text(3), q.col_text(4)};
    }
    std::map<std::int64_t, json> pending_of;  // vector -> [pending constructions]
    long n_pending = 0;
    {
        Stmt q(db, "SELECT p.vector_id, p.content_key, p.name, p.first_seen, p.source, "
                   "(SELECT COUNT(*) FROM construction c WHERE c.content_key = p.content_key) FROM pending_construction p ORDER BY p.vector_id, p.content_key");
        while (q.step()) {
            ++n_pending;
            pending_of[q.col_int(0)].push_back({{"key", q.col_text(1)}, {"name", q.col_text(2)}, {"first_seen", q.col_text(3)}, {"source", q.col_text(4)}});
            if (q.col_int(5)) problem({{"problem", "a pending construction is a stored construction"}, {"key", q.col_text(1)}});
            if (!voas_of_vector.count(q.col_int(0)))
                problem({{"problem", "a pending construction on a vector without a VOA"}, {"key", q.col_text(1)}, {"vector", vec_info[q.col_int(0)][0]}});
        }
    }
    std::map<std::string, long> verdicts{{"different", 0}, {"unknown", 0}, {"undecided", 0}};
    json out_vecs = json::array(), templates = json::array();
    long with_unknown = 0, most_voas = 0;
    for (const auto& [vec, vs] : voas_of_vector) {
        most_voas = std::max<long>(most_voas, static_cast<long>(vs.size()));
        const auto rl = rels.find(vec);
        if (vs.size() < 2) {
            if (rl != rels.end()) problem({{"problem", "a relation on a vector with one VOA"}, {"vector", vec_info[vec][0]}});
            continue;
        }
        const std::vector<std::int64_t> ids(vs.begin(), vs.end());
        std::map<std::int64_t, size_t> pos;
        for (size_t i = 0; i < ids.size(); ++i) pos[ids[i]] = i;
        // two VOAs of the vector that are one VOA by construction or by identity must be merged
        std::vector<Row> rows;
        for (auto cid : cons_of_vector.at(vec)) {
            Con& c = cons.at(cid);
            Row r{voas.at(c.voa_id).label, c.key, c.name, c.family, c.spec, c.row_maps.at(vec), name_of(c), true, c.id};
            rows.push_back(std::move(r));
        }
        const Judgment J = judge(rows, nullptr, true);
        for (const auto& g : J.group_json)
            if (g.at("rows").size() > 1)
                problem({{"problem", "VOAs of one vector are one VOA by construction or by identity: merge them (scripts/update-rcft-db.py "
                                     "--merge-stored-twice, or --record-decisions: both look at every vector)"}, {"vector", vec_info[vec][0]},
                         {"voas", g.at("rows")}, {"same", g.value("same", json::array())}});
        std::vector<std::vector<std::string>> status(ids.size(), std::vector<std::string>(ids.size()));
        json rj = json::array();
        if (rl != rels.end())
            for (const auto& r : rl->second) {
                json labels = json::array();
                bool on_vector = true;
                for (auto m : r.members) {
                    labels.push_back(voas.count(m) ? voas.at(m).label : "?");
                    on_vector = on_vector && pos.count(m);
                }
                json e = {{"status", r.status}, {"voas", labels}, {"decided_by", r.by}, {"decided_at", r.at}};
                if (r.kind) e["evidence_kind"] = *r.kind;
                if (r.evidence) e["evidence"] = *r.evidence;
                if (r.reference) e["reference"] = *r.reference;
                rj.push_back(e);
                if (r.members.size() < 2) {
                    problem({{"problem", "a relation with fewer than two members"}, {"vector", vec_info[vec][0]}, {"relation", r.id}});
                    continue;
                }
                if (!on_vector) {
                    problem({{"problem", "a member of a relation is not a VOA of the relation's vector"}, {"vector", vec_info[vec][0]}, {"voas", labels}});
                    continue;
                }
                bool holds = true;
                if (r.status == "different" && r.kind && *r.kind == "v1") {
                    std::map<std::string, std::string> seen;  // V_1 -> the VOA that has it
                    for (auto m : r.members) {
                        const Voa8& v = voas.at(m);
                        const auto it = v.invariants.find("v1");
                        if (it == v.invariants.end()) {
                            problem({{"problem", "a relation `different` by V_1 has a member without a voa_invariant v1"}, {"voa", v.label}});
                            holds = false;
                            continue;
                        }
                        const auto [s, fresh] = seen.emplace(it->second, v.label);
                        if (!fresh) {
                            problem({{"problem", "the evidence V_1 does not separate two VOAs of a relation"}, {"voas", json::array({s->second, v.label})},
                                     {"v1", it->second}});
                            holds = false;
                        }
                        for (auto cid : v.constructions)
                            if (const std::string st = v1_of(cons.at(cid).spec); !st.empty() && st != it->second) {
                                problem({{"problem", "the stored V_1 is not the one a construction of the VOA states"}, {"voa", v.label},
                                         {"stored", it->second}, {"construction", st}});
                                holds = false;
                            }
                    }
                }
                if (!holds) continue;  // a relation whose evidence fails covers nothing
                for (size_t a = 0; a < r.members.size(); ++a)
                    for (size_t b = a + 1; b < r.members.size(); ++b) {
                        std::string& s = status[pos[r.members[a]]][pos[r.members[b]]];
                        if (s != "different") s = r.status;  // `different` stands over `unknown`
                        status[pos[r.members[b]]][pos[r.members[a]]] = s;
                    }
            }
        bool undecided = false, unknown = false;
        json open = json::array();
        for (size_t a = 0; a < ids.size(); ++a)
            for (size_t b = a + 1; b < ids.size(); ++b) {
                if (status[a][b].empty()) {
                    undecided = true;
                    open.push_back(json::array({voas.at(ids[a]).label, voas.at(ids[b]).label}));
                } else unknown = unknown || status[a][b] == "unknown";
            }
        const std::string verdict = undecided ? "undecided" : unknown ? "unknown" : "different";
        ++verdicts[verdict];
        with_unknown += unknown;
        json vj = json::array();
        long ncons = 0;
        for (auto id : ids) {
            const Voa8& v = voas.at(id);
            json cj = json::array();
            for (auto cid : v.constructions) {
                cj.push_back(con_json(cons.at(cid)));
                ++ncons;
            }
            json e = {{"voa", v.label}, {"constructions", cj}};
            if (v.invariants.count("v1")) e["v1"] = v.invariants.at("v1");
            vj.push_back(e);
        }
        json e = {{"vector", vec_info[vec][0]}, {"space", vec_info[vec][2]}, {"c", vec_info[vec][3]}, {"n_voas", ids.size()},
                  {"n_constructions", ncons}, {"voas", vj}, {"verdict", verdict}, {"relations", rj}};
        if (!open.empty()) e["undecided_pairs"] = open;
        if (pending_of.count(vec)) e["pending"] = pending_of.at(vec);
        out_vecs.push_back(e);
        if (tmpl && undecided) {
            json tv = json::array(), tids = json::array();
            for (auto id : ids) {
                const Voa8& v = voas.at(id);
                json rr = json::array();
                for (auto cid : v.constructions) rr.push_back({{"label", v.label}, {"key", cons.at(cid).key}, {"name", cons.at(cid).name}});
                json x = {{"id", v.label}, {"rows", rr}};
                if (v.invariants.count("v1")) x["v1"] = v.invariants.at("v1");
                else
                    for (auto cid : v.constructions)
                        if (const std::string st = v1_of(cons.at(cid).spec); !st.empty()) x["v1"] = st;
                tv.push_back(x);
                tids.push_back(v.label);
            }
            templates.push_back({{"vector", vec_info[vec][0]}, {"vector_key", vec_info[vec][1]}, {"c", vec_info[vec][3]}, {"voas", tv},
                                 {"relations", json::array({{{"voas", tids}, {"status", "TO DECIDE"},
                                                             {"note", "to be decided by a person: different (with evidence and a reference) or "
                                                                      "unknown. As it stands this entry is refused: a template decides nothing"}}})}});
        }
    }
    for (const auto& [vec, rl] : rels)
        if (!voas_of_vector.count(vec)) problem({{"problem", "a relation on a vector without a VOA"}, {"vector", vec_info[vec][0]}});
    // ---- identified vectors and realizations; retired labels
    {
        Stmt q(db, "SELECT cv.label FROM character_vector cv WHERE NOT EXISTS (SELECT 1 FROM realization r WHERE r.vector_id = cv.id)");
        while (q.step()) problem({{"problem", "an identified or classified vector without a VOA"}, {"vector", q.col_text(0)}});
    }
    {
        Stmt q(db, "SELECT r.label, r.replaced_by, (SELECT v.label FROM construction c JOIN voa v ON v.id = c.voa_id WHERE c.content_key = r.content_key) "
                   "FROM retired_label r WHERE r.kind = 'voa' AND r.replaced_by IS NOT NULL");
        while (q.step())
            if (q.col_null(2) || q.col_text(2) != q.col_text(1))
                problem({{"problem", "the construction of a retired label is not a construction of the VOA that replaced it"}, {"label", q.col_text(0)},
                         {"replaced_by", q.col_text(1)}, {"construction_of", q.col_null(2) ? json() : json(q.col_text(2))}});
    }
    json counts = voa::admin::counts(db);
    counts["by_how"] = by_how;
    counts["most_voas_on_a_vector"] = most_voas;
    counts["most_constructions_of_a_voa"] = most_constructions;
    counts["vectors_with_an_unknown_relation"] = with_unknown;
    const bool ok = verdicts["undecided"] == 0 && problems.empty();
    json out = {{"rcft", db.path()},
                {"schema_version", 8},
                {"counts", counts},
                {"vectors_with_several_voas", out_vecs.size()},
                {"verdicts", verdicts},
                {"vectors", out_vecs},
                {"voas_with_several_constructions", several},
                {"voas", voa_list},
                {"pending_constructions", n_pending},
                {"identities", voa::admin::identities_against_built_in(db)},
                {"problems", problems},
                {"ok", ok}};
    if (tmpl) out["template"] = templates;
    std::cout << out.dump(1) << "\n";
    return ok ? 0 : 1;
}

}  // namespace

int same_characters_cmd(int argc, char** argv) {
    const std::string path = arg(argc, argv, "--rcft");
    if (path.empty()) throw std::invalid_argument("--rcft is required");
    if (const std::string cdir = arg(argc, argv, "--charlib-cache"); !cdir.empty()) voa::charlib::set_cache_dir(cdir);
    Db db(path, Db::Mode::read_only);
    if (voa::admin::schema_version(db) >= 8) return same_characters8(db, argc, argv);
    const Decisions dec = voa::admin::load_decisions(arg(argc, argv, "--decisions"));
    const auto S = voa::admin::analyse_schema7(db, dec, arg(argc, argv, "--check-characters", "0") == "1",
                                               std::stoi(arg(argc, argv, "--depth", "30")), arg(argc, argv, "--template", "0") == "1");
    std::cout << S.report.dump(1) << "\n";
    return S.ok ? 0 : 1;
}

// ---------------------------------------------------------------------------------------------- merges of VOAs
namespace {

// The VOAs of one group of a judgment (rows that are one VOA), as merges into ONE of them: the VOA with the smallest
// id keeps its label. Each merge says how the VOA is known to be the VOAs joined so far: the strongest link between
// ONE of its constructions ("from") and ONE construction of the VOAs joined so far ("with"), strongest links first,
// then the VOA with the smallest id, then the constructions with the smallest ids. Never a stand-in: a VOA whose
// first construction is not the linked one is still merged, by the construction that is. A VOA that nothing links
// gets "how": "" and is not merged by anybody.
struct MergeStep {
    std::string keep, merge;
    std::int64_t keep_id = 0, merge_id = 0;
    size_t from = 0, with = 0;  // rows
    json how;
};
std::vector<MergeStep> merge_steps(const std::vector<Row>& rows, const std::vector<size_t>& group, const std::vector<std::int64_t>& voa_of_row,
                                   const std::vector<voa::admin::RecordedLink>& recorded) {
    std::map<std::int64_t, std::vector<size_t>> by_voa;  // VOA id -> its rows of the group, in row order
    for (size_t i : group) by_voa[voa_of_row[i]].push_back(i);
    std::vector<MergeStep> out;
    if (by_voa.size() < 2) return out;
    const std::int64_t keep = by_voa.begin()->first;
    std::vector<size_t> inside = by_voa.begin()->second;
    std::set<std::int64_t> left;
    for (const auto& [v, x] : by_voa)
        if (v != keep) left.insert(v);
    while (!left.empty()) {
        int best = 4;
        json how;
        std::int64_t who = 0;
        size_t from = 0, with = 0;
        for (auto v : left)
            for (size_t x : by_voa.at(v)) {
                const json h = voa::admin::how_same(rows, x, inside, nullptr, recorded);
                const std::string hw = h.at("how").get<std::string>();
                const int r = hw == "construction" ? 0 : hw == "identity" ? 1 : hw == "theorem" ? 2 : hw == "decision" ? 3 : 4;
                if (r < best) {
                    best = r;
                    how = h;
                    who = v;
                    from = x;
                    for (size_t y : inside)
                        if (rows[y].key == h.at("with").get<std::string>()) with = y;
                }
            }
        if (best >= 4) break;
        how["from"] = rows[from].key;
        how["from_name"] = rows[from].name;
        how["with_name"] = rows[with].name;
        out.push_back({rows[inside[0]].label, rows[from].label, keep, who, from, with, how});
        inside.insert(inside.end(), by_voa.at(who).begin(), by_voa.at(who).end());
        left.erase(who);
    }
    for (auto v : left) out.push_back({rows[by_voa.begin()->second[0]].label, rows[by_voa.at(v)[0]].label, keep, v, by_voa.at(v)[0], 0, json{{"how", ""}}});
    return out;
}

}  // namespace

// ---------------------------------------------------------------------------------------------- twice (schema 8)
// The VOAs of one vector that are one VOA by construction or by a proven identity: the plan of their merge.
int twice8_cmd(Db& db, int argc, char** argv) {
    const int depth = std::stoi(arg(argc, argv, "--depth", "30"));
    voa::admin::use_identities_of(db);
    struct C {
        std::int64_t id, voa;
        std::string label, key, name, how;
        json spec;
        std::map<std::int64_t, std::vector<int>> maps;
        voa::charlib::VoaName nm;
    };
    std::map<std::int64_t, std::vector<C>> by_vector;  // only vectors with several VOAs
    {
        Stmt q(db, "SELECT r.vector_id, c.id, c.voa_id, v.label, c.content_key, c.name, c.spec, r.row_map, c.how FROM realization r "
                   "JOIN construction c ON c.id = r.construction_id JOIN voa v ON v.id = c.voa_id WHERE r.vector_id IN "
                   "(SELECT r2.vector_id FROM realization r2 JOIN construction c2 ON c2.id = r2.construction_id GROUP BY r2.vector_id "
                   "HAVING COUNT(DISTINCT c2.voa_id) > 1) ORDER BY r.vector_id, c.id");
        while (q.step()) {
            C c{q.col_int(1), q.col_int(2), q.col_text(3), q.col_text(4), q.col_text(5), q.col_text(8), json::parse(q.col_text(6)), {}, {}};
            c.maps[q.col_int(0)] = json::parse(q.col_text(7)).get<std::vector<int>>();
            c.nm = voa::charlib::voa_name(c.spec);
            by_vector[q.col_int(0)].push_back(std::move(c));
        }
    }
    std::map<std::int64_t, std::string> vlabel;
    {
        Stmt q(db, "SELECT id, label FROM character_vector");
        while (q.step()) vlabel[q.col_int(0)] = q.col_text(1);
    }
    // equal characters of the two constructions a link is about, through their row maps: necessary, never sufficient
    auto characters = [&](const C& a, const C& b, std::int64_t vec) {
        std::string why;
        try {
            why = same_characters(voa::charlib::build(a.spec, depth + 1), a.maps.at(vec), voa::charlib::build(b.spec, depth + 1), b.maps.at(vec), depth);
        } catch (const std::exception& ex) {
            why = std::string("a construction does not build: ") + ex.what();
        }
        return why;
    };
    json sets = json::array();
    long mergeable = 0, to_merge = 0;
    for (const auto& [vec, cs] : by_vector) {
        std::vector<Row> rows;
        std::vector<std::int64_t> voa_of_row;
        for (const auto& c : cs) {
            rows.push_back(Row{c.label, c.key, c.name, c.nm.family, c.spec, c.maps.at(vec), c.nm, true, c.id});
            voa_of_row.push_back(c.voa);
        }
        const Judgment J = judge(rows, nullptr, true);
        for (const auto& g : J.groups) {
            const auto steps = merge_steps(rows, g, voa_of_row, {});
            if (steps.empty()) continue;
            size_t k0 = g[0];
            for (size_t i : g)
                if (cs[i].voa == steps[0].keep_id) {
                    k0 = i;
                    break;
                }
            json e = {{"vector", vlabel[vec]}, {"keep", {{"id", steps[0].keep_id}, {"label", cs[k0].label}, {"name", cs[k0].name}}}, {"merge", json::array()}};
            std::string cwhy;
            bool linked = true;
            for (const auto& st : steps) {
                // "name": of the construction of that VOA the link is about (the one that IS a construction of the kept VOA)
                e["merge"].push_back({{"id", st.merge_id}, {"label", st.merge}, {"name", cs[st.from].name}, {"how", st.how}});
                if (st.how.at("how") == "") {
                    linked = false;
                    continue;
                }
                if (cwhy.empty()) {
                    cwhy = characters(cs[st.with], cs[st.from], vec);
                    if (!cwhy.empty()) cwhy = st.merge + ": " + cwhy;
                }
            }
            e["characters"] = {{"ok", cwhy.empty()}, {"depth", depth}};
            if (!cwhy.empty()) e["characters"]["why"] = cwhy;
            const bool ok = cwhy.empty() && linked;
            e["mergeable"] = ok;
            if (!linked) e["why"] = "a VOA of the set is not linked to the others by one of its constructions";
            mergeable += ok;
            to_merge += ok ? static_cast<long>(steps.size()) : 0;
            sets.push_back(e);
        }
    }
    // --pairs KEEP=MERGE,...: two VOAs of one vector that a PERSON calls one VOA (scripts/update-rcft-db.py
    // --merge-stored-twice --also, with --reason). Nothing here says they are one: "how" is empty and the set is marked
    // "pair" (the script writes 'decision' with the reason given for THIS pair, and for no other set). The statement of
    // a person about two VOAs is about the constructions that define them: "from" and "with" are the two defining
    // constructions. Equal characters through the row maps are still required: they are necessary.
    json pair_problems = json::array();
    if (const std::string pairs = arg(argc, argv, "--pairs"); !pairs.empty()) {
        std::map<std::string, const C*> defining;  // of a VOA of a vector with several
        std::map<std::string, std::int64_t> vec_of;
        for (const auto& [vec, cs] : by_vector)
            for (const auto& c : cs) {
                if (c.how == "defining") defining[c.label] = &c;
                vec_of[c.label] = vec;
            }
        size_t at = 0;
        while (at <= pairs.size()) {
            const size_t end = std::min(pairs.find(',', at), pairs.size());
            const std::string item = pairs.substr(at, end - at);
            at = end + 1;
            if (item.empty()) continue;
            const size_t eq = item.find('=');
            const std::string keep = item.substr(0, eq), gone = eq == std::string::npos ? "" : item.substr(eq + 1);
            if (!defining.count(keep) || !defining.count(gone) || keep == gone || vec_of[keep] != vec_of[gone]) {
                pair_problems.push_back(item + ": two different VOAs of one vector are wanted");
                continue;
            }
            bool known = false;  // already a set above: nothing to add
            for (const auto& e : sets) {
                std::set<std::string> in = {e.at("keep").at("label").get<std::string>()};
                for (const auto& m : e.at("merge")) in.insert(m.at("label").get<std::string>());
                known = known || (in.count(keep) && in.count(gone));
            }
            if (known) continue;
            const C& a = *defining[keep];
            const C& b = *defining[gone];
            const std::int64_t vec = vec_of[keep];
            const std::string cwhy = characters(a, b, vec);
            json e = {{"vector", vlabel[vec]}, {"pair", true}, {"keep", {{"id", a.voa}, {"label", a.label}, {"name", a.name}}},
                      {"merge", json::array({json{{"id", b.voa}, {"label", b.label}, {"name", b.name},
                                                  {"how", {{"how", ""}, {"from", b.key}, {"with", a.key}, {"from_name", b.name}, {"with_name", a.name}}}}})},
                      {"characters", {{"ok", cwhy.empty()}, {"depth", depth}}}, {"mergeable", cwhy.empty()}};
            if (!cwhy.empty()) e["characters"]["why"] = cwhy;
            mergeable += cwhy.empty();
            to_merge += cwhy.empty();
            sets.push_back(e);
        }
    }
    std::cout << json{{"rcft", db.path()}, {"schema_version", 8}, {"depth", depth}, {"sets", sets}, {"mergeable", mergeable}, {"to_merge", to_merge},
                      {"pair_problems", pair_problems}}.dump(1) << "\n";
    return 0;
}

// ---------------------------------------------------------------------------------------------- chain
// voa-admin rcft chain [--rcft rcft.db]
//     < {"voas": [{"voa": label, "root": key, "constructions": [{"key", "spec", "id"}],
//                  "links": [{"a": key, "b": key, "how": "theorem"|"decision", "reason": text}]}]}
//     The chain of each VOA (voas.hpp, `chain`; doc/db-schema.md "The chain of a VOA"): what every construction other
//     than the root (the defining one) says, as scripts/update-rcft-db.py stores it. "links": the recorded links among
//     the constructions (those the rows hold now as theorem / decision, each between a construction and its same_as,
//     and the new ones of a record or of --also). Per VOA: "statements": [{"key", "how", "same_as": key, "reason",
//     "identities"}], "unreached": the keys that nothing links to the root (then the VOA is not one VOA by what is
//     known), "links_not_used": the recorded links that the chain does not need. --rcft: the identities of that database.
int rcft_chain(int argc, char** argv) {
    if (const std::string rcft = arg(argc, argv, "--rcft"); !rcft.empty()) {
        Db db(rcft, Db::Mode::read_only);
        voa::admin::use_identities_of(db);
    }
    const json in = json::parse(std::cin);
    json out = json::array();
    for (const auto& v : in.at("voas")) {
        std::vector<Row> rows;
        std::map<std::string, size_t> at;
        for (const auto& c : v.at("constructions")) {
            Row r{v.value("voa", std::string()), c.at("key").get<std::string>(), "", "", c.at("spec"), {}, {}, true, c.value("id", std::int64_t{0})};
            r.nm = voa::charlib::voa_name(r.spec);
            r.name = r.nm.name;
            if (!at.emplace(r.key, rows.size()).second) throw std::invalid_argument("chain: a construction is listed twice: " + r.key);
            rows.push_back(std::move(r));
        }
        std::vector<voa::admin::RecordedLink> links;
        for (const auto& l : v.value("links", json::array())) {
            const std::string how = l.at("how").get<std::string>();
            if (how != "theorem" && how != "decision") throw std::invalid_argument("chain: a recorded link is a theorem or a decision, not '" + how + "'");
            if (l.at("reason").get<std::string>().find_first_not_of(" \t\n") == std::string::npos) throw std::invalid_argument("chain: a recorded link without its reason");
            links.push_back({at.at(l.at("a").get<std::string>()), at.at(l.at("b").get<std::string>()), how, l.at("reason").get<std::string>()});
        }
        std::vector<size_t> members(rows.size());
        std::iota(members.begin(), members.end(), 0);
        const voa::admin::Chain ch = voa::admin::chain(rows, members, at.at(v.at("root").get<std::string>()), links);
        json st = json::array(), un = json::array(), nu = json::array();
        for (const auto& [i, x] : ch.of) {
            json e = {{"key", rows[i].key}, {"how", x.how}, {"same_as", rows[x.with].key}, {"reason", x.reason ? json(*x.reason) : json()},
                      {"identities", x.identities}};
            st.push_back(e);
        }
        for (size_t i : ch.unreached) un.push_back(rows[i].key);
        for (size_t i : ch.not_used) nu.push_back({{"a", rows[links[i].a].key}, {"b", rows[links[i].b].key}, {"how", links[i].how}, {"reason", links[i].reason}});
        out.push_back({{"voa", v.value("voa", std::string())}, {"root", v.at("root")}, {"statements", st}, {"unreached", un}, {"links_not_used", nu}});
    }
    std::cout << json{{"voas", out}}.dump() << "\n";
    return 0;
}

// ---------------------------------------------------------------------------------------------- decide
namespace {

Row row_of(const std::string& label, const std::string& key, const json& spec, bool stored) {
    Row r{label, key, "", "", spec, {}, {}, stored, 0};
    r.nm = voa::charlib::voa_name(r.spec);
    r.name = r.nm.name;
    r.family = r.nm.family;
    return r;
}

// the V_1 that the constructions state, per label
std::map<std::string, std::string> stated_v1(const std::vector<Row>& rows) {
    std::map<std::string, std::string> out;
    for (const auto& r : rows)
        if (const std::string v1 = v1_of(r.spec); !v1.empty()) out.emplace(r.label, v1);
    return out;
}

// decide --record: the record against the tables of rcft.db 8. EVERY vector with several VOAs is looked at, with or
// without an entry in the record (two VOAs that an identity recorded yesterday makes one are on a vector the record
// never mentions), and every vector of the record that the database holds.
int record_plan(Db& db, const Decisions& dec) {
    voa::admin::require_schema8(db, "rcft decide --record");
    voa::admin::use_identities_of(db);
    const std::string now = now_iso();
    json vectors = json::array(), absent = json::array();
    long n_rel = 0, n_inv = 0, n_merge = 0, n_problems = 0, n_conflicts = 0, n_looked = 0;
    std::vector<std::pair<std::string, std::int64_t>> todo;  // vector content key, id; in the order of the ids
    {
        std::set<std::string> seen;
        Stmt q(db, "SELECT cv.content_key, cv.id FROM character_vector cv WHERE (SELECT COUNT(DISTINCT c.voa_id) FROM realization r "
                   "JOIN construction c ON c.id = r.construction_id WHERE r.vector_id = cv.id) > 1 ORDER BY cv.id");
        while (q.step())
            if (seen.insert(q.col_text(0)).second) todo.emplace_back(q.col_text(0), q.col_int(1));
        Stmt one(db, "SELECT id FROM character_vector WHERE content_key = ?1");
        for (const auto& [vkey, entry] : dec.by_vector) {
            if (seen.count(vkey)) continue;
            one.reset();
            one.bind(1, vkey);
            if (one.step()) todo.emplace_back(vkey, one.col_int(0));
            else absent.push_back({{"vector", entry.value("vector", std::string())}, {"vector_key", vkey}});
        }
        std::sort(todo.begin(), todo.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
    }
    for (const auto& [vkey, vec] : todo) {
        const auto d = dec.by_vector.find(vkey);
        const json* entry = d == dec.by_vector.end() ? nullptr : &d->second;
        std::vector<Row> rows;
        std::vector<std::int64_t> voa_of_row;
        std::string vlabel;
        {
            Stmt q(db, "SELECT cv.label, v.label, c.content_key, c.spec, c.id, v.id FROM character_vector cv JOIN realization r ON r.vector_id = cv.id "
                       "JOIN construction c ON c.id = r.construction_id JOIN voa v ON v.id = c.voa_id WHERE cv.id = ?1 ORDER BY c.id");
            q.bind(1, vec);
            while (q.step()) {
                vlabel = q.col_text(0);
                rows.push_back(row_of(q.col_text(1), q.col_text(2), json::parse(q.col_text(3)), true));
                rows.back().id = q.col_int(4);
                voa_of_row.push_back(q.col_int(5));
            }
        }
        if (rows.empty()) {  // a vector of the record without a VOA
            absent.push_back({{"vector", entry ? entry->value("vector", std::string()) : std::string()}, {"vector_key", vkey}});
            continue;
        }
        ++n_looked;
        const Judgment J = judge(rows, entry, true);
        json e = {{"vector", vlabel}, {"vector_key", vkey}, {"recorded", entry != nullptr}, {"merge", json::array()}, {"relations", json::array()},
                  {"invariants", json::array()}};
        // stored VOAs that the record or the naming code (construction, identity) calls one VOA: each with the link
        // between the two constructions that say so
        const std::vector<voa::admin::RecordedLink> recorded = voa::admin::recorded_links(rows, entry);
        for (const auto& g : J.groups)
            for (const auto& st : merge_steps(rows, g, voa_of_row, recorded)) {
                e["merge"].push_back({{"keep", st.keep}, {"merge", st.merge}, {"how", st.how}});
                ++n_merge;
            }
        if (entry) {
            std::map<std::string, std::string> token;
            for (const auto& r : rows) token[r.key] = r.label;
            const json want = relation_rows(*entry, dec, token, stated_v1(rows), now);
            // what the tables have
            std::set<std::string> have;  // status | sorted member labels
            {
                Stmt q(db, "SELECT vr.id, vr.status, (SELECT group_concat(l, '|') FROM (SELECT v.label AS l FROM vector_relation_member m JOIN voa v "
                           "ON v.id = m.voa_id WHERE m.relation_id = vr.id ORDER BY v.label)) FROM vector_relation vr WHERE vr.vector_id = ?1");
                q.bind(1, vec);
                while (q.step()) have.insert(q.col_text(1) + "#" + q.col_text(2));
            }
            for (const auto& r : want.at("relations")) {
                std::vector<std::string> m = r.at("members").get<std::vector<std::string>>();
                std::sort(m.begin(), m.end());
                std::string k = r.at("status").get<std::string>() + "#";
                for (size_t i = 0; i < m.size(); ++i) k += (i ? "|" : "") + m[i];
                if (have.count(k)) continue;
                e["relations"].push_back(r);
                ++n_rel;
            }
            // an invariant the tables hold with ANOTHER value is a conflict: it is never overwritten. The record can say
            // that it corrects the stored value ("v1_replaces": that value, in the group of the VOA); then the plan
            // carries "replaces" with the stored row, and the script reports the row it replaces in full.
            for (const auto& iv : want.at("invariants")) {
                Stmt q(db, "SELECT i.value, i.source FROM voa_invariant i JOIN voa v ON v.id = i.voa_id WHERE v.label = ?1 AND i.kind = ?2");
                q.bind(1, iv.at("voa").get<std::string>()).bind(2, iv.at("kind").get<std::string>());
                if (!q.step()) {
                    e["invariants"].push_back(iv);
                    ++n_inv;
                    continue;
                }
                if (q.col_text(0) == iv.at("value").get<std::string>()) continue;
                json x = iv;
                x["stored"] = {{"value", q.col_text(0)}, {"source", q.col_text(1)}};
                if (iv.contains("replaces") && iv.at("replaces") == q.col_text(0)) {
                    e["invariants"].push_back(x);
                    ++n_inv;
                } else {
                    e["invariant_conflicts"].push_back({{"voa", iv.at("voa")}, {"kind", iv.at("kind")}, {"stored", x.at("stored")},
                                                        {"recorded", {{"value", iv.at("value")}, {"source", iv.at("source")}}}});
                    ++n_conflicts;
                }
            }
        }
        if (!J.problems.empty()) e["problems"] = J.problems;
        if (!J.absent.empty()) e["recorded_rows_not_on_the_vector"] = J.absent;
        n_problems += static_cast<long>(J.problems.size());
        if (!e["merge"].empty() || !e["relations"].empty() || !e["invariants"].empty() || e.contains("problems") || e.contains("invariant_conflicts"))
            vectors.push_back(e);
    }
    std::cout << json{{"decisions", dec.source}, {"rcft", db.path()}, {"vectors", vectors}, {"records_without_such_a_vector", absent},
                      {"vectors_looked_at", n_looked},
                      {"to_write", {{"relations", n_rel}, {"invariants", n_inv}, {"merges", n_merge}}}, {"problems", n_problems},
                      {"invariant_conflicts", n_conflicts}, {"ok", n_problems == 0 && n_conflicts == 0}}
                     .dump(1)
              << "\n";
    return n_problems == 0 && n_conflicts == 0 ? 0 : 1;
}

}  // namespace

int decide_cmd(int argc, char** argv) {
    const std::string rcft = arg(argc, argv, "--rcft");
    if (flag(argc, argv, "--record")) {
        std::string file = arg(argc, argv, "--record");
        if (!file.empty() && file.rfind("--", 0) == 0) file.clear();  // --record without a file: the built-in record
        if (file.empty()) file = arg(argc, argv, "--decisions");
        if (rcft.empty()) throw std::invalid_argument("decide --record needs --rcft");
        Db db(rcft, Db::Mode::read_only);
        return record_plan(db, voa::admin::load_decisions(file));
    }
    const Decisions dec = voa::admin::load_decisions(arg(argc, argv, "--decisions"));
    if (!rcft.empty()) {
        Db db(rcft, Db::Mode::read_only);
        voa::admin::use_identities_of(db);
    }
    const std::string now = now_iso();
    const json in = json::parse(std::cin);
    json out = json::array();
    for (const auto& it : in.at("items")) {
        std::vector<Row> rows;
        for (const auto& s : it.at("stored")) rows.push_back(row_of(s.at("label").get<std::string>(), s.at("key").get<std::string>(), s.at("spec"), true));
        const Row nw = row_of("(new)", it.at("new").at("key").get<std::string>(), it.at("new").at("spec"), false);
        rows.push_back(nw);
        const size_t m = rows.size() - 1;
        const auto d = dec.by_vector.find(it.at("vector_key").get<std::string>());
        const json* entry = d == dec.by_vector.end() ? nullptr : &d->second;
        const Judgment J = judge(rows, entry, true);
        const size_t g = J.group_of[m];
        json e = {{"vector", it.value("vector", std::string())}, {"vector_key", it.at("vector_key")}, {"new", row_json(nw)},
                  {"recorded", entry != nullptr}};
        e["new"].erase("voa");
        json stored = json::array();
        for (size_t i = 0; i < m; ++i) stored.push_back(row_json(rows[i]));
        e["stored"] = stored;
        json problems = J.problems;
        // stored VOAs that this judgment would join are not this construction's business, but it cannot be placed
        // while they are open: said, and the construction stays undecided
        for (const auto& gj : J.group_json) {
            long stored_labels = 0;
            for (const auto& l : gj.at("rows")) stored_labels += l != "(new)";
            if (stored_labels > 1)
                problems.push_back({{"problem", "stored VOAs of this vector are one VOA by construction, identity or the record: merge them first"},
                                    {"voas", gj.at("rows")}});
        }
        if (J.groups[g].size() > 1) {
            std::vector<size_t> others;
            for (size_t i : J.groups[g])
                if (i != m) others.push_back(i);
            const json how = how_same(rows, m, others, entry);
            if (how.at("how") == "") {
                e["verdict"] = "undecided";
                problems.push_back({{"problem", "the construction is in a group with stored ones and nothing says how"}});
            } else {
                e["verdict"] = "same";
                // the VOA of the construction it is linked to, and that construction ("with": the merge stores it as
                // same_as). The others of the group are of one VOA here (several stored VOAs in the group: a problem above)
                for (size_t i : others)
                    if (rows[i].key == how.at("with").get<std::string>()) e["as"] = rows[i].label;
                e["with"] = how.at("with");
                e["how"] = how.at("how");
                if (how.contains("identities")) {
                    e["identities"] = how.at("identities");
                    json refs = json::array();
                    for (const auto& id : how.at("identities")) refs.push_back(reference_of(id.get<std::string>()));
                    e["identity_references"] = refs;
                }
                if (how.contains("reason")) e["reason"] = how.at("reason");
            }
        } else {
            bool all = true;
            json refs = json::array(), open = json::array();
            for (size_t h = 0; h < J.groups.size(); ++h) {
                if (h == g) continue;
                if (J.status[g][h] != "different") {
                    all = false;
                    open.push_back({{"voa", rows[J.groups[h][0]].label}, {"status", J.status[g][h].empty() ? "undecided" : J.status[g][h]}});
                }
            }
            for (const auto& p : J.pairs)
                if (p.at("voas").at(1) == "(new)" && p.at("status") == "different") refs.push_back(p);
            e["verdict"] = all ? "different" : "undecided";
            if (all) {
                e["different"] = refs;
                std::map<std::string, std::string> token;
                for (const auto& r : rows) token[r.key] = r.label;
                json w = relation_rows(*entry, dec, token, stated_v1(rows), now);
                json mine = json::array();  // the relations that have the new VOA among their members
                for (const auto& r : w.at("relations"))
                    if (std::find(r.at("members").begin(), r.at("members").end(), "(new)") != r.at("members").end()) mine.push_back(r);
                w["relations"] = mine;
                e["write"] = w;
            } else e["not_recorded_against"] = open;
        }
        if (!problems.empty()) {
            e["problems"] = problems;
            if (e["verdict"] != "undecided") e["verdict"] = "undecided";  // a record that does not hold decides nothing
        }
        out.push_back(e);
    }
    std::cout << json{{"decisions", dec.source}, {"items", out}}.dump() << "\n";
    return 0;
}
