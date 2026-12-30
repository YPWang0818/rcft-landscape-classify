#pragma once
// simple-voa-identification: constructions with the characters of a vector.
//   catalogue   theories of catalogue.db and products of up to three of them realising the datum (exact content keys,
//               lib/catalogue/partners; theories with the characters of an earlier one included: equal characters do
//               not make one VOA), times the holomorphic VOAs of c = 8 and 16, which leave the datum unchanged: V_E8,
//               and at c = 16 BOTH V_E8^2 and V_D16+ (two VOAs with one character);
//   sce         simple-current extensions of block products (after c8_search.py of an earlier Python
//               implementation): block multisets of total c, groups of integer-weight simple currents, filtered by the
//               module count and the multiset of weights mod 1, characters built by charlib.
// A construction matches a vector when the multiset of (true weight, character) of its modules equals that of the
// vector's primaries (a conjugate pair counted twice) on the common depth (30 for the vector).
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "charlib/charlib.hpp"
#include "core/flint.hpp"
#include "core/modular_data.hpp"
#include "nlohmann/json.hpp"

namespace voa::engine {
class Db;
}

namespace voa::ident {

using core::Fmpq;
using core::Fmpz;
using nlohmann::json;

struct Construction {
    std::string name;
    json spec;               // charlib spec (canonical form: {"kind": "c8", "recipe": {...}} or {"kind": "product", ...})
    std::string kind;        // catalogue | sce
    std::string md_check;    // exact-key (the datum's content key) | numeric | none | pending (sce, not yet checked)
    std::vector<Fmpq> h;     // true weight of each module
    std::vector<std::vector<Fmpz>> rows;  // characters (state counts at q^{h - c/24 + t})
    // the canonical form of the spec with the proven identities (charlib/naming.hpp; "" for a described construction):
    // matches with one canonical form are one VOA and make one group of an identification
    std::string canonical;
    // has charlib::build(spec) these characters? Asked once per construction (the verification of a group's
    // representative), whatever the number of vectors: 0 not asked, 1 yes, 2 no (rebuild_error says why)
    int rebuilt = 0;
    std::string rebuild_error;
};

struct SearchOptions {
    int depth = 31;               // coefficients built per module (t = 0..30)
    int max_blocks = 3, max_blocks_small = 4, small = 12;
    long max_labels = 4000;
    size_t subgroup_cap = 2000;
    size_t max_constructions = 20000;  // characters built at most
    std::vector<std::string> blocks;  // the block list (empty: default_blocks())
};

// The block list: the original c <= 8 list (all_blocks(extended)) and the level-one algebras of rank <= 24.
std::vector<std::string> default_blocks();

struct SceHit {
    std::vector<std::string> blocks;
    json generators;  // label tuples
    size_t order = 0;
};
// The (product, H) pairs with `rank` modules and these weights mod 1 (sorted), at total central charge c.
std::vector<SceHit> sce_search(const Fmpq& c, int rank, const std::vector<Fmpq>& weights_mod1, const SearchOptions& opt = {});

// Every candidate construction of a datum at c (md: canonical modular data, its record for the numeric check).
std::vector<Construction> candidates(engine::Db* catalogue, const core::ModularData& md, const json& record, const Fmpq& c,
                                     const SearchOptions& opt = {}, json* log = nullptr);

struct Target {
    std::vector<Fmpq> h;                       // true weight per reduced row
    std::vector<int> w2;                       // primaries per row (2 for a conjugate pair)
    std::vector<std::vector<Fmpz>> rows;       // state counts per row in the true grid
};

// Does the construction have exactly these characters? Rows are compared on the grid h mod 1 (a module of weight
// h + n is n leading zeros), on the common depth.
bool matches(const Construction& k, const Target& t);

// The numeric modular-data check of a construction against the datum's record (charlib::identify_modular_data):
// "pending" becomes "numeric" (it fits) or "none".
void check_md(Construction& k, const json& record, const Fmpq& c);

// The identification of one vector. A character vector does not determine a VOA, so the result is not a winner: it is
// every GROUP of matching constructions (doc/voa-names.md, "Several VOAs on one character vector").
//   - A group is the set of matches with one canonical form (charlib/naming.hpp: one VOA by construction or by a proven
//     identity). Two groups may still be one VOA: nothing here says they are, and nothing says they are not.
//   - Order (stated, not a judgment): catalogue constructions before extension searches; fewer blocks; a product with
//     V_E8 factors before one with V_D16+; then by name. The groups are ordered by their first member, which is the
//     group's representative.
//   - One representative per group is verified, for the first `keep` groups: its modular data (exact key, or the
//     numeric check of check_md) and that charlib::build(spec) has exactly the vector's characters. The members of a
//     group are one VOA, so any of them can stand for it: they are tried in the group's order (at most five), and the
//     representative is the first whose modular data is confirmed and whose spec rebuilds; when none rebuilds, the
//     first whose modular data is confirmed; else the first. "member" says which one was taken, "members_tried" and
//     "members_not_tried" how many were looked at, "tried" what each gave (when more than the first was looked at).
//   - Truncation is recorded: "n_matches" and "n_groups" count everything; "listed" says how many matches and groups
//     the result holds; "truncated" is true when either list is cut.
// {"identified": bool (a listed group whose representative's modular data is confirmed), "n_matches", "n_groups",
//  "matches": the first `keep` matches, each {name, kind, md_check, spec, group},
//  "groups": the first `keep` groups, each {name, kind, md_check, spec, canonical, n_constructions, constructions (the
//            names of its first members), member, members_tried, members_not_tried, tried?, rebuilt, rebuild_error?,
//            chosen?},
//  "listed": {"matches", "groups"}, "truncated", "order", "grouping",
//  "construction": the representative of the first listed group that is confirmed and rebuilds (null: none), kept as
//                  one field for the consumers that store one construction; "other_groups": the number of groups
//                  besides its own (the stored construction is one of several whenever this is not 0), "native"}.
// `md_checks`: no longer a limit (every listed group's representative is checked); kept for the callers.
json identify(std::vector<Construction>& ks, const Target& t, const json& record, const Fmpq& c, size_t keep = 20, size_t md_checks = 3);

// The constructions keyed by their characters on the grid h mod 1 cut to L coefficients: a vector looks its
// matches up instead of comparing with every construction (L <= every row's length on the grid).
struct Index {
    std::vector<Construction> ks;
    size_t L = 30;
    std::map<std::string, std::vector<size_t>> by_key;
};
Index make_index(std::vector<Construction> ks, size_t L);
std::string grid_key(const Target& t, size_t L);
json identify(Index& ix, const Target& t, const json& record, const Fmpq& c, size_t keep = 20, size_t md_checks = 3);

}  // namespace voa::ident
