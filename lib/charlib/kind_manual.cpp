// charlib kind "manual": the 100 manual theories (after manual_constructions.RECIPES of an
// earlier Python implementation).
//   {"kind": "manual", "source": "isolated"|"family", "id": int|null, "family": str|null, "c": "p/q", "n1": int,
//    "theory": str}
// The spec is a lookup key; data/charlib/manual-recipes.json holds each
// recipe lowered to a native spec, keyed by the manual spec's id: c8/coset (the commutants), c8/sce, explicit, affine,
// product. Modules come in the recipe's order with their index as label, as build_manual of the Python original returns them.
#include <map>
#include <mutex>
#include <stdexcept>

#include "charlib/charlib.hpp"
#include "charlib_data.hpp"

namespace voa::charlib {

namespace {

const json& lowered_recipes() {
    static const json j = json::parse(data::manual_recipes).at("recipes");
    return j;
}

CharTable build_manual(const json& spec, int n) {
    const std::string id = spec_id(spec);
    const auto& r = lowered_recipes();
    if (!r.contains(id)) throw std::invalid_argument("manual: no lowered recipe for " + spec.value("theory", std::string("?")));
    CharTable t = build_in_kind_order(r.at(id).at("lowered"), n);
    const Fmpq c(spec.at("c").get<std::string>());
    if (t.c != c) throw std::logic_error("manual: the recipe of " + spec.value("theory", std::string("?")) + " has c = " + t.c.str());
    for (size_t i = 0; i < t.modules.size(); ++i) t.modules[i].label = static_cast<int>(i);
    return t;
}

}  // namespace

void register_manual_kind() { register_kind("manual", build_manual); }

}  // namespace voa::charlib
