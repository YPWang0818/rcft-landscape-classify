#pragma once
// Everything character-exclude needs about one (datum, c), built once per result: the character space (test 0),
// the gluing partners and Aut (test 1), the validated Lagrangian algebras (test 4) and the weight-2 basis (test 3).
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "catalogue/glue.hpp"
#include "core/modular_data.hpp"
#include "exclude/exclude.hpp"
#include "nlohmann/json.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"

namespace voa::exclude {

struct ContextOptions {
    int levels = 10;            // levels of the current-algebra tests
    std::string catalogue;      // catalogue.db path ("" = no gluing partners)
    slong precision = 768;
};

struct Context {
    nlohmann::json record;
    core::ModularData md;
    vvmf::ReducedData R;
    vvmf::CharacterSpace cs;
    std::vector<int> dual;
    Basis w2;
    std::string w2_error;
    std::vector<catalogue::Partner> partners;
    catalogue::GlueTarget shape;  // rows filled per vector
    std::vector<int> label_row;
    std::vector<std::vector<long>> lagrangian;  // validated
    std::vector<std::string> lagrangian_rejected;
    ContextOptions opt;
};

// The Lagrangian candidates of a record: its "lagrangian" list (bootstrap_data.db mtc.lagrangian), or derived from the
// Atlas condensation block of a db/mtc.json record (a condensate of rank 1, guaranteed, matched; canonical order).
std::vector<std::vector<long>> lagrangian_candidates(const nlohmann::json& record);

// record: a normalised record (db/mtc.json form; "automorphisms" and "lagrangian" used when present). fm: the
// space's fundamental matrix as stored by the bootstrap (nullopt: computed by the lift search).
std::unique_ptr<Context> make_context(const nlohmann::json& record, const core::Fmpq& c, const std::optional<vvmf::FundamentalMatrix>& fm,
                                      const ContextOptions& opt);

// The verdict of one vector: coordinates a and its state counts in the table grid h_r mod 1 (mlde_output "states").
Verdict test_vector(const Context& ctx, const vvmf::QVec& a, const Rows& states, const TestOptions& opt = {});

}  // namespace voa::exclude
