#pragma once
// Gluing partners from catalogue.db: the known theories, and products of up to three of
// them, that realise the CONJUGATE modular datum of a target at c~ = 8k - c (k = 1, 2, 3; c~ > 0). A product with a
// rank-one factor ((E8)_1, the c = 16 and 24 holomorphic VOAs) is left out: such a factor adds no gluing equation
// (as known_partners of the Python original). Partner and target data are compared by exact content keys; the theories' own modular
// data come from catalogue.db (md_content_key, row_map, modular_datum). A theory with the characters of an earlier
// one (same_characters_as) adds no gluing equation of its own and is skipped, unless the earlier one is itself left out
// by skip_families: then it stands for those characters (one theory per set of equal characters among those kept).
#include <string>
#include <vector>

#include "core/flint.hpp"
#include "core/modular_data.hpp"
#include "engine/sqlite.hpp"

namespace voa::catalogue {

struct Partner {
    std::vector<std::int64_t> theory_ids;   // the factors (catalogue theory ids)
    std::vector<std::string> names;
    core::Fmpq c;                           // c~
    int total = 0;                          // c + c~
    // module of the partner (product order: the first factor's module index varies slowest) -> the primary of
    // the TARGET (canonical label) it glues to; composing with Aut(target) gives the other row maps
    std::vector<int> row_map;
    // characters of the partner's modules (same order), exact, to the catalogue depth; and their true weights
    std::vector<std::vector<core::Fmpz>> rows;
    std::vector<core::Fmpq> h;
};

struct PartnerOptions {
    int max_factors = 3;
    std::vector<int> totals = {8, 16, 24};
    // theory families left out as factors (e.g. "exotic": V_Haagerup)
    std::vector<std::string> skip_families;
    // also the theories with the characters of an earlier one (same_characters_as). Gluing leaves them out: equal
    // characters give the same gluing equation. The identification takes them: they can be another VOA.
    bool with_same_characters = false;
};

// target: canonical modular data (the db/mtc.json record order); c: its central charge.
std::vector<Partner> find_partners(engine::Db& catalogue, const core::ModularData& target, const core::Fmpq& c,
                                   const PartnerOptions& opt = {});

// The catalogue a command uses when none is given: <dir>/current.db if present (a link to the current catalogue), else the
// highest-numbered <dir>/catalogue-<n>.db; "" if there is none.
std::string default_catalogue_path(const std::string& dir = "db/catalogue");

}  // namespace voa::catalogue
