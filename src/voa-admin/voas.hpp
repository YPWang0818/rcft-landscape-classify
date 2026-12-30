#pragma once
// rcft.db schema 8: VOAs, constructions and what is known about the VOAs of a character vector (doc/db-schema.md;
// doc/schema8.md). What the commands of voa-admin share when they read these
// tables: the schema version, the proven identities as the database holds them, the three counts, and the decisions
// record (data/voa/same-characters.json) with what it says about the constructions of one vector.
//
// The rule behind every function here: a character vector carries any number of VOAs and a
// VOA has any number of constructions. Nothing takes a first, an only or "the other" one.
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "charlib/naming.hpp"
#include "engine/sqlite.hpp"
#include "nlohmann/json.hpp"

namespace voa::admin {

using nlohmann::json;

// meta.schema_version of an rcft.db (0: no such row)
int schema_version(voa::engine::Db& db);
// throws with the migration hint unless the file is at schema 8
void require_schema8(voa::engine::Db& db, const std::string& command);

// ---- the proven identities (tables identity, identity_side) ----------------------------------------------------
// The tables as a document of the shape of data/voa/identities.json ({"identities", "rules", "symmetries"}), in the
// order of the ids. A rule the naming code knows and the database does not list is switched "off".
json identities_of(voa::engine::Db& db);
// The naming code takes the identities of this database for the rest of the process (set_identities), unless
// VOA_IDENTITIES names a table for this call. Returns false (and changes nothing) below schema 8.
bool use_identities_of(voa::engine::Db& db);
// Writes the identity tables from a document of the file's shape, inside the caller's transaction: every entry of the
// document is inserted or replaced; an entry of the database that the document does not have stays unless `replace`
// (then it is deleted when no construction_identity row uses it, and reported otherwise). Returns a report.
json record_identities(voa::engine::Db& db, const json& table, bool replace);
// {"equal": bool, "only_in_database": [ids], "only_built_in": [ids], "different": [ids]}: the tables against the table
// built into this binary (data/voa/identities.json)
json identities_against_built_in(voa::engine::Db& db);

// ---- the three counts ---------------------------------------------------------------------------------------------
// {"vectors_with_a_voa", "voas", "constructions", ...}: SQL only (doc/db-schema.md, "The three counts")
json counts(voa::engine::Db& db);

// ---- the decisions record (same_characters.cpp) --------------------------------------------------------------------
struct Decisions {
    std::string source;                    // "built-in (data/voa/same-characters.json)" or the path
    std::string decided_by, decided_at;    // of the file; a relation can carry its own
    std::map<std::string, json> by_vector; // vector content key -> its entry
};
Decisions load_decisions(const std::string& path);

// one construction on a vector, for the judgment of that vector
struct Row {
    std::string label;   // schema 7: the label of the row; schema 8: the label of its VOA; "(new)" for an arrival
    std::string key, name, family;
    json spec;
    std::vector<int> row_map;
    voa::charlib::VoaName nm;
    bool stored = true;  // false: the construction a merge brings (decide)
    std::int64_t id = 0; // the row's id (schema 7: voa.id; schema 8: construction.id)
};

// The judgment of the constructions of ONE vector by what is recorded: groups (one group = one VOA) and the status of
// every pair of groups. Rows are one VOA by construction (one construction_form), by the proven identities (one
// canonical form), by a recorded group of the record's entry, and, with `stored_voas`, when they are stored as one
// VOA (equal labels). Never by the characters.
struct Judgment {
    std::vector<std::vector<size_t>> groups;       // indices of rows, each group sorted, groups by their first row
    json group_json = json::array();               // per group {"voa", "rows": [labels], "same": [reasons]}
    json pairs = json::array();                    // per pair of groups {"voas": [first labels], "status", ...}
    json problems = json::array();
    json absent = json::array();                   // rows of the record that the vector does not carry
    std::string verdict;                           // same | different | unknown | undecided
    std::vector<size_t> group_of;                  // row -> group
    std::vector<std::vector<std::string>> status;  // group x group: "" (no record) | different | unknown
};
Judgment judge(const std::vector<Row>& rows, const json* entry, bool stored_voas = false);

// ---- links between constructions, and the chain of a VOA (doc/db-schema.md "The chain of a VOA") -----------------
// What is KNOWN about two constructions being one VOA is a link between the two, of one of four kinds, strongest first:
//   construction  one construction form, or one canonical form without any identity (lib/charlib/naming);
//   identity      one canonical form with proven identities: a smallest sufficient set (charlib::identities_sufficient);
//   theorem       a record says so, with its reference;
//   decision      a person's decision, with its text (who, when, why).
// Equal characters are no link.
struct Direct {
    std::string how;                       // "construction" | "identity" | "" (the naming code knows no link)
    std::vector<std::string> identities;   // identity: the smallest sufficient set
};
Direct direct_link(const Row& x, const Row& y);

struct RecordedLink {                      // rows a and b are one VOA by a record
    size_t a = 0, b = 0;                   // indices into the rows
    std::string how;                       // "theorem" | "decision"
    std::string reason;
};
// the links a record's entry gives among the rows: every pair of rows of one group with "same" (a group of the record
// is a statement about all of its constructions, so about every pair of them)
std::vector<RecordedLink> recorded_links(const std::vector<Row>& rows, const json* entry);

// The strongest link of the row `r` to ONE of the rows `others` (indices), with that row:
// {"how": "construction", "with": key} | {"how": "identity", "identities": [ids], "with": key} |
// {"how": "theorem"|"decision", "reason": text, "with": key} | {"how": ""} when nothing links r to any of them.
// Among links of one kind the first row of `others` is taken. Never a stand-in: the link is between r and "with".
json how_same(const std::vector<Row>& rows, size_t r, const std::vector<size_t>& others, const json* entry,
              const std::vector<RecordedLink>& more = {});

// THE CHAIN OF A VOA: for each of its constructions other than the root (the defining one), ONE link to another
// construction of the VOA, such that following the links ends at the root. It is the spanning tree of what is known
// that uses the strongest links, grown from the root: at each step the strongest link from a construction outside
// the tree to one inside is added (construction before identity before theorem before decision); among equal ones
// the outside construction with the smallest id, then the inside one with the smallest id, then the recorded link
// listed first. So the statement stored for a construction (`how`, `reason`, its identities, `same_as`) is true for
// THAT construction and the one it names, and a recorded decision is stored with its own text on one of the two
// constructions it is about. A recorded link that the tree does not need (both ends are joined by stronger links) is
// returned in `not_used`: the callers report it in full, it is never dropped silently.
struct Statement {
    std::string how;                       // construction | identity | theorem | decision
    size_t with = 0;                       // index of the row it is linked to
    std::optional<std::string> reason;
    std::vector<std::string> identities;
};
struct Chain {
    std::map<size_t, Statement> of;        // row -> its statement; the root has none
    std::vector<size_t> unreached;         // members that nothing links to the root (in the order of `members`)
    std::vector<size_t> not_used;          // indices into `recorded`: links among the members that the tree does not use
};
Chain chain(const std::vector<Row>& rows, const std::vector<size_t>& members, size_t root, const std::vector<RecordedLink>& recorded);

// The rows of vector_relation and voa_invariant that a record's entry gives for the constructions present:
// `token_of_key` maps the content key of a construction to a token of its VOA (an id, a label, "(new)"). Returns
// {"relations": [{"status", "evidence_kind", "evidence", "reference", "decided_by", "decided_at", "members": [tokens]}],
//  "invariants": [{"voa": token, "kind": "v1", "value", "source"}]}; a relation with fewer than two members present is
// left out. `v1_stated`: token -> the V_1 a construction of that VOA states (source 'spec' when equal).
json relation_rows(const json& entry, const Decisions& dec, const std::map<std::string, std::string>& token_of_key,
                   const std::map<std::string, std::string>& v1_stated, const std::string& now);

// the Lie algebra V_1 that a spec states (kind holomorphic), or ""
std::string v1_of(const json& spec);

// ---- schema 7, for the migration and for a database not yet migrated ----------------------------------------------
struct SevenVector {
    std::int64_t vector_id = 0;
    std::string label, key, space, c;
    std::vector<Row> rows;  // by row id
    Judgment judgment;
    std::optional<json> entry;  // the record's entry of this vector
};
struct Seven {
    std::vector<SevenVector> vectors;  // every vector with more than one row
    json report;                       // what `rcft same-characters` prints
    bool ok = false;
};
Seven analyse_schema7(voa::engine::Db& db, const Decisions& dec, bool check_characters, int depth, bool with_template);

}  // namespace voa::admin

int rcft_chain(int argc, char** argv);         // same_characters.cpp
int rcft_migrate_voas(int argc, char** argv);  // voas.cpp
int rcft_counts(int argc, char** argv);
int rcft_identities(int argc, char** argv);
