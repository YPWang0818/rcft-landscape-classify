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
    //
    // The canonical form also applies the PROVEN identities (doc/voa-names.md, "Proven identities";
    // data/voa/identities.json): sets of constructions that are one VOA by a theorem, each with its reference, applied
    // to factors so that products inherit them; the normal form of a commutant's recipe (slot names, unused steps and
    // the declared symmetries of steps do not matter); and the splitting of a commutant in a tensor power of V_E8 whose
    // subalgebra's factors lie in different copies. Two specs with one canonical form are one VOA: by construction,
    // or by the identities listed in `identities`. Characters are never a reason.
    std::string canonical;
    std::string construction_form;        // the form by construction alone, without the proven identities
    std::vector<std::string> identities;  // the ids of the identities and rules `canonical` used (empty: none)
    bool described() const { return tex.empty(); }
};

// The identity table in use, as data: {"identities": [{"id", "reference", "sides": [{"spec"}, ...]}, ...],
// "symmetries": [...]}; by default the embedded data/voa/identities.json. set_identities replaces it (the unit tests;
// voa-admin --identities FILE to try an identity before it is recorded). An identity whose side cannot be named
// makes every naming call throw: a broken table must not pass silently.
// "off": [id, ...] in the table leaves those identities, symmetries and rules ("e8-split") out.
json identities();
void set_identities(const json& table);

// A smallest set of identities, symmetries and rules WITH WHICH these constructions have one canonical form, by a
// stated rule: of the sets that suffice, the one with the fewest ids, and among those the first in the lexicographic
// order of their sorted ids. Two identities that each suffice give the one with the smaller id; a triangle A = B,
// B = C, C = A gives for {A, C} the one identity that lists both. An id here is always the id of ONE entry of the
// table (never a class id joined with '+').
//   identities_sufficient: nullopt when the specs do not have one canonical form at all; an empty set when they have
//                          one without any identity (equal by construction);
//   identities_needed:     the same, with nothing for both of these cases (the reason a report shows);
//   identities_suffice:    do the specs have one canonical form when ONLY `ids` are applied (every other identity,
//                          symmetry and rule of the table switched off)? Any sufficient set passes, minimal or not.
std::optional<std::vector<std::string>> identities_sufficient(const std::vector<json>& specs);
std::vector<std::string> identities_needed(const std::vector<json>& specs);
bool identities_suffice(const std::vector<json>& specs, const std::vector<std::string>& ids);

// The product spec that a construction equals by the rule "e8-split" (a commutant in V_E8^k whose subalgebra's factors
// lie in different copies), or nothing: for checking the rule on characters. Only the outermost step is split.
std::optional<json> split_spec(const json& spec);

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

// The test behind the group of an extension that is given by a list of modules (doc/voa-names.md, "The group of an
// extension"): one entry for every such extension in the construction `spec` (kind explicit, also inside a product, a
// c8 recipe, a catalogue model or a manual theory). Throws what the naming throws (an undecided test included).
struct ExtensionTest {
    std::string name;    // Ex(B) or Ex(B; G), without discriminators
    long modules = 0;    // the modules of the base B that make up V, with multiplicity
    std::string group;   // "" : V is not a direct sum of simple currents of B
    std::string reason;  // what decided it
};
std::vector<ExtensionTest> extension_tests(const json& spec);

// The WHOLE current group of a construction (doc/voa-names.md, "The whole group of a construction"; rcft.db schema 8,
// construction.current_group). When the construction is a simple-current extension of the product of the blocks its
// spec lists (a c8 recipe `sce`, a list of modules that the test of the guide decides, a catalogue model or a manual
// theory that lowers to one, a product of such: the product of the groups; a u1_coset_extension and an
// sl3_parafermion_extension over their base), `group` is the group of ALL the currents, in standard form (invariant
// factors: "Z6", "Z2xZ12"). The name cannot give it: it splits the group over the parts and writes a part as an atom
// (U1(4) for Ex(U1(16); Z2), M(p,q)_D). nullopt: not such an extension (also a commutant or an orbifold OF one), a
// trivial group, or a group that is not decided. `blocks`: the block keys of the base when every part of the base is a
// block of charlib or a holomorphic VOA, so that |G|^2 D^2(V) = prod D^2(block) can be checked (voa-admin rcft groups).
struct CurrentGroup {
    std::string group;
    std::optional<std::vector<std::string>> blocks;
};
std::optional<CurrentGroup> current_group_of(const json& spec);
// The same with the reason when there is no group, so that "no group" is never an accident:
//   group       the construction is such an extension, with this group;
//   undecided   non-empty: the group is NOT DECIDED, and this says why (the naming code refuses the construction, so
//               it has no name either; a ref block whose modules the charges do not separate; a catalogue model or a
//               manual theory without a lowering). The column is NULL and the tools list the construction
//               (`voa-admin charlib names`: "current_group_undecided"; `rcft names`, `rcft groups`);
//   neither     the construction is not a simple-current extension of blocks (decided: NULL is the answer).
// Every kind of spec and of c8 recipe is handled by name (whole_of_spec, whole_of_recipe): a kind the code does not
// list throws std::logic_error instead of giving NULL. current_group_of is `group` of this.
struct CurrentGroupStatus {
    std::optional<CurrentGroup> group;
    std::string undecided;
};
CurrentGroupStatus current_group_status(const json& spec);

// The TeX form of a plain name; nullopt when the name does not parse by the grammar.
std::optional<std::string> tex_of(const std::string& plain);

// "" when `text` is a valid description (pure text: no backslash, $, braces; one line of at most 80 characters; no
// key of another database or name of a code path), else the rule it breaks.
std::string description_problem(const std::string& text);

// The construction kinds that must never appear in a name (code paths: vl_plus, calG_11, nrw:...).
bool has_forbidden_token(const std::string& name);

}  // namespace voa::charlib
