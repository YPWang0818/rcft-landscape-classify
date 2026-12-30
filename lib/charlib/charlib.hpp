#pragma once
// charlib: the exact character engine (doc/charlib.md). build(spec, n) -> every irreducible
// module of the construction with its true conformal weight and exactly n q-series coefficients.
//
// Specs are canonical JSON, byte-compatible with the earlier (Python) charlib: {"charlib": 1,
// "kind": ..., ...}, rationals as "p/q", no floats; spec_id = sha256 of the sorted, compact dump.
#include <map>
#include <string>
#include <vector>

#include "core/flint.hpp"
#include "nlohmann/json.hpp"

namespace voa::charlib {

using core::Fmpq;
using core::Fmpz;
using nlohmann::json;
using Series = std::vector<Fmpz>;

struct Module {
    Fmpq h;              // true conformal weight
    Series coeffs;       // state counts at q^{h - c/24 + t}, t = 0..n-1
    json label;          // construction label (Dynkin labels, coset labels, ...)
    int conj = -1;       // index of the conjugate module (-1 unknown)
};

struct CharTable {
    Fmpq c;
    std::vector<Module> modules;
    std::string spec_id;
    int depth = 0;
};

json canonical_spec(const json& spec);   // adds "charlib": 1, rejects floats
std::string spec_id(const json& spec);   // sha256 of the canonical dump
// Every module of the construction, the vacuum (the unique module of weight 0) at index 0, the other
// modules in the kind's order (the original order; labels identify them).
CharTable build(const json& spec, int n);
// The entry of data/charlib/exotic.json of an exotic VOA known by theorem (kind_exotic.cpp); throws if there is none.
const json& exotic_entry(const std::string& id);
const json& exotic_entries();            // all of them, in file order
// build() in the kind's own module order (no vacuum_first): composite kinds (product, manual) use it for their parts,
// so their module order and labels are the original ones; the outermost build() then moves the vacuum to position 0.
CharTable build_in_kind_order(const json& spec, int n);
void vacuum_first(CharTable& t);  // throws unless exactly one module has h = 0

// Disk cache of builds (doc/charlib.md "Build cache"). Off unless a directory is set. A build that takes at least
// `min_seconds` is written to <dir>/<charlib source hash>/<id[0:2]>/<id>.json (exact: h, labels, conj, the
// coefficients); a later build of the same spec at the same or a smaller depth reads it back, truncated. Nested
// builds (the parts of a product, the factors of a commutant) go through the cache too. The source hash covers
// lib/charlib and lib/core, so any change to the character code starts a fresh cache.
void set_cache_dir(const std::string& dir, double min_seconds = 1.0);
std::string cache_dir();          // "" when off; else <dir>/<source hash>
struct CacheStats {
    long hits = 0, misses = 0, writes = 0;
};
CacheStats cache_stats();

using KindFn = CharTable (*)(const json& spec, int n);
// Registers a kind (called from static initialisers of the kind files).
bool register_kind(const std::string& name, KindFn fn);
std::vector<std::string> kinds();
std::vector<std::string> catalogue_model_names();  // the catalogue models of the earlier implementation (kind "catalogue")
// does `spec` reproduce the stored rows of the catalogue model `name` through `depth` terms? "" when it does, else why
std::string check_catalogue_model(const std::string& name, const json& spec, int depth);

// Series helpers.
Series series_mul(const Series& a, const Series& b, int n);
Series inv_eta_power(long d, int n);  // Π (1 - q^m)^{-d}

}  // namespace voa::charlib
