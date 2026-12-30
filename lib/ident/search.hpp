#pragma once
// simple-voa-identification: constructions with the characters of a vector.
//   catalogue   theories of catalogue.db and products of up to three of them realising the datum (exact content keys,
//               lib/catalogue/partners), times (E8)_1^k and the c = 16 lattice VOAs, which leave the datum unchanged;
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

// The identification of one vector: every matching construction, best first (an exact-key catalogue match, then
// extensions by fewer blocks and smaller groups); the numeric check runs on the first `md_checks` extensions.
// {"identified": bool (a match whose modular data is confirmed: exact key or numeric fit), "n_matches",
//  "matches": the first `keep`, each {name, kind, md_check, spec}}.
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
