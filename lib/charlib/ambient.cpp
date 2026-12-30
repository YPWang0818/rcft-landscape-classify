// Commutants in the named holomorphic ambients reached by branching rules, after an earlier Python implementation:
// the kind ambient_commutant of charlib/kinds/commutant.py (with _work_rule) and diagonal_coset.py (diagonal_rule
// for any simple g).
//   diagonal_rule(a, b): L_ka(mu) (x) L_kb(nu) = sum_lambda L_(ka+kb)(lambda) (x) W^{mu nu}_lambda, the multiplicity
//   spaces registered as the block "W(<g>;ka,kb)" with labels (mu, nu, lambda) (identified triples are separate labels
//   with equal characters, as in the Python original); computed for the label pairs the expression needs, by branch::coset
//   directly (the Python original computes one representative per field-identification orbit and shifts it: the same series).
#include <algorithm>
#include <memory>
#include <set>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/branching.hpp"
#include "charlib/work.hpp"

namespace voa::charlib {

using namespace branch;

namespace {

Factor parse_key(const std::string& key) {
    const auto comma = key.find(',');
    const std::string name = key.substr(0, comma);
    const long k = std::stol(key.substr(comma + 1));
    if (name == "G2" || name == "F4" || name == "E6" || name == "E7" || name == "E8") return bare_factor(name, json(), k);
    return bare_factor(name.substr(0, 1), json(std::stol(name.substr(1))), k);
}

IV iv(const json& j) {
    IV o;
    for (const auto& x : j) o.push_back(x.get<long>());
    return o;
}

std::unique_ptr<Rule> diagonal_rule(const std::string& key_a, const std::string& key_b, int check, const std::set<std::string>& pairs_dump,
                                    const std::vector<json>& pairs) {
    const Factor fa = parse_key(key_a), fb = parse_key(key_b);
    if (fa.name() != fb.name()) throw std::invalid_argument("diagonal rule: two levels of one algebra are needed");
    const std::string name = key_a.substr(0, key_a.find(','));
    const long ka = fa.level, kb = fb.level;
    const std::string key_c = name + "," + std::to_string(ka + kb);
    const std::string wkey = "W(" + name + ";" + std::to_string(ka) + "," + std::to_string(kb) + ")";
    const Block& Ba = block(key_a);
    const Block& Bb = block(key_b);
    const Block& Bc = block(key_c);
    Fmpq hcmax;
    for (const auto& l : Bc.labels())
        if (hcmax < Bc.h(l)) hcmax = Bc.h(l);
    Fmpz fl;
    fmpz_fdiv_q(fl.get(), fmpq_numref(hcmax.get()), fmpq_denref(hcmax.get()));
    const long probe = check + fmpz_get_si(fl.get()) + 4;
    std::vector<json> sorted_pairs = pairs;
    std::sort(sorted_pairs.begin(), sorted_pairs.end(), [](const json& x, const json& y) { return py_str(x) < py_str(y); });
    (void)pairs_dump;
    std::vector<std::pair<json, std::pair<Fmpq, TableBlock::SeriesFn>>> entries;
    std::set<std::string> have;
    auto r = std::make_unique<Rule>();
    r->name = key_a + "x" + key_b + ">" + key_c;
    r->parent = {key_a, key_b};
    r->children = {key_c, wkey};
    for (const auto& pr : sorted_pairs) {
        const json mu = pr[0], nu = pr[1];
        const auto br = coset(fa, ka, iv(mu), kb, iv(nu), probe);
        std::vector<std::pair<json, Fmpz>> rhs;
        for (const auto& [lam, ser] : br) {
            long t0 = -1;
            for (size_t t = 0; t < ser.size() && t0 < 0; ++t)
                if (!fmpz_is_zero(ser[t].get())) t0 = static_cast<long>(t);
            if (t0 < 0) continue;
            const json jl(lam);
            const json w = json::array({mu, nu, jl});
            if (have.insert(w.dump()).second) {
                TableBlock::SeriesFn fn = [fa, ka, kb, mu, nu, lam = lam, t0](int m) {
                    const auto b = coset(fa, ka, iv(mu), kb, iv(nu), t0 + m + 1);
                    const Series& s = b.at(lam);
                    return Series(s.begin() + t0, s.begin() + t0 + m);
                };
                entries.push_back({w, {Ba.h(mu) + Bb.h(nu) - Bc.h(jl) + Fmpq(t0), fn}});
            }
            rhs.push_back({json::array({jl, w}), Fmpz(1)});
        }
        r->table.push_back({json::array({mu, nu}), rhs});
    }
    register_block(std::make_unique<TableBlock>(wkey, Ba.c + Bb.c - Bc.c, std::move(entries)));
    r->verify(check);
    return r;
}

// as _work_rule of the Python original
std::unique_ptr<Rule> step_rule(const json& r, int n, const Work& w, const std::vector<std::string>& ins, const Rule** named) {
    *named = nullptr;
    if (r.is_string()) {
        *named = &rule(r.get<std::string>(), n);
        return nullptr;
    }
    if (r.contains("diagonal")) {
        std::vector<size_t> idx;
        for (const auto& nm : ins) {
            size_t i = 0;
            while (i < w.expr.slots.size() && w.expr.slots[i].first != nm) ++i;
            if (i == w.expr.slots.size()) throw std::invalid_argument("ambient_commutant: no slot " + nm);
            idx.push_back(i);
        }
        std::set<std::string> seen;
        std::vector<json> pairs;
        for (const auto& [labs, c] : w.expr.terms) {
            json p = json::array();
            for (size_t i : idx) p.push_back(labs[i]);
            if (seen.insert(p.dump()).second) pairs.push_back(p);
        }
        return diagonal_rule(r.at("diagonal").at(0).get<std::string>(), r.at("diagonal").at(1).get<std::string>(), n, seen, pairs);
    }
    if (r.contains("solve")) {
        const json& s = r.at("solve");
        std::vector<std::pair<json, json>> currents;
        if (s.contains("currents"))
            for (const auto& c : s.at("currents")) currents.push_back({json::array({c.at(0)}), c.at(1)});
        const auto children = s.at("children").get<std::vector<std::string>>();
        std::string name = s.at("parent").get<std::string>() + ">";
        for (size_t t = 0; t < children.size(); ++t) name += (t ? "x" : "") + children[t];
        auto rr = make_solved_rule(name, {s.at("parent").get<std::string>()}, children, currents);
        rr->verify(n);
        return rr;
    }
    throw std::invalid_argument("ambient_commutant: unknown rule " + r.dump());
}

CharTable build_ambient_commutant(const json& spec, int n) {
    const auto blocks = spec.at("blocks").get<std::vector<std::string>>();
    std::vector<json> gens;
    if (spec.contains("generators"))
        for (const auto& g : spec.at("generators")) gens.push_back(g);
    const std::string amb = spec.at("ambient").get<std::string>();
    const int m = std::max(n, 8);
    Work w = ambient(amb, m);
    std::vector<std::unique_ptr<Rule>> keep;
    for (const auto& st : spec.at("steps")) {
        const auto ins = st.at(1).get<std::vector<std::string>>();
        const auto outs = st.at(2).get<std::vector<std::string>>();
        const Rule* named = nullptr;
        auto own = step_rule(st.at(0), m, w, ins, &named);
        const Rule& R = own ? *own : *named;
        w = w.substitute(ins, R, outs);
        if (own) keep.push_back(std::move(own));
    }
    const auto sub = spec.at("sub").get<std::vector<std::string>>();
    for (size_t i = 0; i < sub.size(); ++i)
        if (block(w.key_of(sub[i])).key != block(blocks.at(i)).key)
            throw std::invalid_argument("ambient_commutant: the slot " + sub[i] + " holds " + w.key_of(sub[i]) + ", not " + blocks[i]);
    const auto X = w.collect(sub);
    std::vector<MSpace> mods;
    std::vector<int> ranks;
    for (const auto& [alpha, expr] : X) {
        IV lam;
        for (const auto& l : alpha) {
            if (!l.is_array()) throw std::invalid_argument("ambient_commutant: the blocks must be affine");
            for (const auto& x : l) lam.push_back(x.get<long>());
        }
        if (ranks.empty())
            for (const auto& l : alpha) ranks.push_back(static_cast<int>(l.size()));
        auto [h, ser] = expr.evaluate(n);
        mods.push_back({h, ser, lam, 0});
    }
    Fmpq c = ambient_c(amb);
    for (const auto& k : blocks) c = c - block(k).c;
    try {
        return assemble_commutant(mods, ranks, blocks, gens, c);
    } catch (const Retry& e) {
        throw std::invalid_argument(std::string("ambient_commutant (not buildable): ") + e.what());
    }
}

}  // namespace

void register_ambient_commutant_kind() { register_kind("ambient_commutant", build_ambient_commutant); }

}  // namespace voa::charlib
