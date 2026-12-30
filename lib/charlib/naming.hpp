#pragma once
// VOA names and families from construction specs (doc/voa-names.md, the style guide). The one naming
// function of the engine: every name in catalogue.db and rcft.db comes from here.
//   - the plain name is computed from the spec (an expression of the guide's grammar);
//   - the TeX form is computed from the plain name (tex_of), so a name has a TeX form exactly when it parses;
//   - a construction the grammar cannot express yet is "described": a pure-text description and no TeX form;
//   - the family is the outermost step of the construction (one of voa_families());
//   - discriminators are added only where two different constructions of a set get the same name (voa_names).
#include <optional>
#include <string>
#include <vector>

#include "charlib/charlib.hpp"

namespace voa::charlib {

struct VoaName {
    std::string name;    // a plain name of the grammar or, when tex is empty, a pure-text description
    std::string tex;     // the TeX form of name (math mode); empty for a described construction
    std::string family;  // one of voa_families()
    std::string error;   // why a construction is described (diagnostics; never stored)
    // The canonical form of the construction (never shown, never stored; "" for a described construction): the name
    // with every candidate discriminator, the factors of a product as a sorted multiset, and for a construction that
    // its name and discriminator do not determine (an embedding, an automorphism, a list of modules) the sha256 of
    // its own spec. Two specs with the same canonical form are one construction, hence one VOA; two specs of one VOA
    // may still have different forms (the form identifies only what is equal by construction: products reordered,
    // catalogue models, recipes and manual theories lowered, isomorphic Lie algebras, simple-current extensions whose
    // group splits over the blocks).
    std::string canonical;
    bool described() const { return tex.empty(); }
};

// The 13 families, in the order of doc/voa-names.md principle 7 (proper names first, commutants last).
const std::vector<std::string>& voa_families();

// The name of one construction, without discriminators.
VoaName voa_name(const json& spec);

// The names of a set of constructions (each spec once): where two different specs get the same name, every one of
// them shows its discriminators, those that tell the specs apart. `unresolved` lists the sets of indices that still
// share a name (no discriminator of the guide separates them).
struct NameSet {
    std::vector<VoaName> names;
    std::vector<std::vector<size_t>> unresolved;
};
NameSet voa_names(const std::vector<json>& specs);

// The TeX form of a plain name; nullopt when the name does not parse by the grammar.
std::optional<std::string> tex_of(const std::string& plain);

// "" when `text` is a valid description (pure text: no backslash, $, braces; one line of at most 80 characters; no
// key of another database or name of a code path), else the rule it breaks.
std::string description_problem(const std::string& text);

// The construction kinds that must never appear in a name (code paths: vl_plus, calG_11, nrw:...).
bool has_forbidden_token(const std::string& name);

}  // namespace voa::charlib
