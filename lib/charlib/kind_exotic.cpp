// charlib kind "exotic": a VOA known by theorem, without a construction charlib evaluates.
//   {"kind": "exotic", "id": "ex300"}
// The spec names one entry of data/charlib/exotic.json: the theorem, the Atlas datum, c,
// the vector, the name, the reference and the characters, Xi P(a) of the vector to depth 30, one module per primary
// of the datum in canonical order (label {"primary": p}). The characters are the VOA's by the theorem.
// An entry with "family" is a VOA of that standard family whose construction charlib does not evaluate yet (the S3
// inner orbifold no374; a1a4, the fixed points of A1,1 under the tetrahedral group, c = 1); the family of every other
// entry is exotic (lib/charlib/naming.cpp). "paper" is the candidate number of Part II, null for a1a4.
#include <stdexcept>

#include "charlib/charlib.hpp"
#include "charlib_data.hpp"

namespace voa::charlib {

const json& exotic_entries() {
    static const json all = json::parse(data::exotic).at("entries");
    return all;
}

const json& exotic_entry(const std::string& id) {
    for (const auto& e : exotic_entries())
        if (e.at("id").get<std::string>() == id) return e;
    throw std::invalid_argument("exotic: no entry " + id + " in data/charlib/exotic.json");
}

namespace {

CharTable build_exotic(const json& spec, int n) {
    const std::string id = spec.at("id").get<std::string>();
    const json& e = exotic_entry(id);
    if (n > e.at("depth").get<int>()) throw std::invalid_argument("exotic: the characters of " + e.at("id").get<std::string>() +
                                                                   " are known to depth " + std::to_string(e.at("depth").get<int>()));
    CharTable t;
    t.c = Fmpq(e.at("c").get<std::string>());
    for (const auto& m : e.at("modules")) {
        Module mod;
        mod.h = Fmpq(m.at("h").get<std::string>());
        for (int k = 0; k < n; ++k) {
            const json& x = m.at("series").at(static_cast<size_t>(k));
            mod.coeffs.emplace_back(x.is_string() ? Fmpz(x.get<std::string>()) : Fmpz(x.get<long>()));
        }
        mod.label = {{"primary", m.at("primary")}};
        t.modules.push_back(std::move(mod));
    }
    return t;
}

}  // namespace

void register_exotic_kind() { register_kind("exotic", build_exotic); }

}  // namespace voa::charlib
