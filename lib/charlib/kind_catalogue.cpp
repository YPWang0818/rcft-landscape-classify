// charlib kind "catalogue": a product of the catalogue models of an earlier Python implementation (after its
// kinds/catalogue.py).
//   {"kind": "catalogue", "models": [name, ...]}       modules in product order, label = primary indices
// The model table (data/charlib/catalogue-models.json, exported from sdp_postanalysis.catalogue of the earlier
// implementation) gives per model c and the weights in its primary order. Leaf models
// are blocks (rows matched by weight; equal weights must have equal characters, as in _leaf_rows of the Python original).
// Composite models carry their exact rows to the stored depth (40); a lowered composite model also carries a native
// "spec": it is built at any depth and its modules put in the
// model's primary order by weight and the stored rows, which every build checks through min(n, 40) terms.
#include <algorithm>
#include <functional>
#include <map>
#include <mutex>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"
#include "charlib_data.hpp"

namespace voa::charlib {

namespace {

const json& model_table() {
    static const json t = [] {
        json j = json::parse(data::catalogue_models);
        json by = json::object();
        for (auto& m : j.at("models")) by[m.at("name").get<std::string>()] = m;
        by["__depth__"] = j.at("depth");
        return by;
    }();
    return t;
}

struct Part {
    Fmpq c;
    std::vector<Fmpq> h;
    std::vector<Series> rows;
};

// the built module of every primary: equal weight and the first L stored terms; a perfect matching, unique up to
// modules of equal character (as charlib.assign of the Python original)
std::vector<size_t> match_model(const CharTable& t, const std::vector<Fmpq>& h, const json& rows, int L) {
    if (t.modules.size() != h.size())
        throw std::invalid_argument("catalogue: the spec builds " + std::to_string(t.modules.size()) + " modules, the model has " + std::to_string(h.size()));
    auto row_ok = [&](size_t m, size_t i) {
        const auto& r = rows.at(i);
        for (int q = 0; q < L; ++q) {
            const auto& x = r.at(static_cast<size_t>(q));
            if (t.modules[m].coeffs[static_cast<size_t>(q)] != (x.is_string() ? Fmpz(x.get<std::string>()) : Fmpz(x.get<long>()))) return false;
        }
        return true;
    };
    std::vector<std::vector<size_t>> cands(h.size());
    for (size_t i = 0; i < h.size(); ++i) {
        for (size_t m = 0; m < t.modules.size(); ++m)
            if (t.modules[m].h == h[i] && row_ok(m, i)) cands[i].push_back(m);
        if (cands[i].empty()) throw std::invalid_argument("catalogue: no built module for the primary " + std::to_string(i) + " (h = " + h[i].str() + ")");
    }
    std::vector<size_t> order(h.size()), out(h.size());
    for (size_t i = 0; i < h.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cands[a].size() < cands[b].size(); });
    std::vector<char> used(t.modules.size(), 0);
    std::function<bool(size_t)> rec = [&](size_t k) {
        if (k == order.size()) return true;
        for (size_t m : cands[order[k]])
            if (!used[m]) {
                used[m] = 1;
                out[order[k]] = m;
                if (rec(k + 1)) return true;
                used[m] = 0;
            }
        return false;
    };
    if (!rec(0)) throw std::invalid_argument("catalogue: the built modules do not match the primaries one to one");
    for (size_t i = 0; i < h.size(); ++i)
        for (size_t m : cands[i])
            if (t.modules[m].coeffs != t.modules[out[i]].coeffs) throw std::invalid_argument("catalogue: the primary " + std::to_string(i) + " is ambiguous");
    return out;
}

Part model_part(const std::string& name, int n) {
    const json& tab = model_table();
    if (!tab.contains(name)) throw std::invalid_argument("catalogue model '" + name + "' not found");
    const json& e = tab.at(name);
    Part p;
    p.c = Fmpq(e.at("c").get<std::string>());
    for (const auto& h : e.at("h")) p.h.emplace_back(h.get<std::string>());
    if (!e.at("leaf").is_null()) {
        const std::string key = e.at("leaf").get<std::string>();
        const Block& b = block(key);
        if (b.c != p.c) throw std::logic_error("catalogue: leaf block c differs for " + name);
        std::map<std::string, std::vector<json>> by_h;
        for (const auto& l : b.labels()) by_h[b.h(l).str()].push_back(l);
        for (const auto& h : p.h) {
            const auto it = by_h.find(h.str());
            if (it == by_h.end()) throw std::logic_error("catalogue: no module of weight " + h.str() + " in " + name);
            Series s = b.series(it->second[0], n);
            for (size_t i = 1; i < it->second.size(); ++i)
                if (b.series(it->second[i], n) != s) throw std::logic_error("catalogue: ambiguous weight " + h.str() + " in " + name);
            p.rows.push_back(std::move(s));
        }
        return p;
    }
    const int depth = tab.at("__depth__").get<int>();
    if (e.contains("spec") && !e.at("spec").is_null()) {
        const CharTable t = build_in_kind_order(e.at("spec"), n);
        if (t.c != p.c) throw std::logic_error("catalogue: the spec of " + name + " has another central charge");
        const auto order = match_model(t, p.h, e.at("rows"), std::min(n, depth));
        for (size_t m : order) p.rows.push_back(t.modules[m].coeffs);
        return p;
    }
    if (e.at("rows").is_null())
        throw std::invalid_argument("catalogue model '" + name + "' is not buildable (" + e.value("error", std::string("?")) + ")");
    if (n > depth)
        throw std::invalid_argument("catalogue model '" + name + "' is stored to depth " + std::to_string(depth) + " (no native spec)");
    for (const auto& r : e.at("rows")) {
        Series s;
        for (int i = 0; i < n; ++i) {
            const auto& x = r.at(static_cast<size_t>(i));
            s.push_back(x.is_string() ? Fmpz(x.get<std::string>()) : Fmpz(x.get<long>()));
        }
        p.rows.push_back(std::move(s));
    }
    return p;
}

CharTable build_catalogue(const json& spec, int n) {
    CharTable t;
    t.c = Fmpq(0);
    Module vac;
    vac.h = Fmpq(0);
    vac.coeffs = Series(static_cast<size_t>(n));
    if (n > 0) fmpz_one(vac.coeffs[0].get());
    vac.label = json::array();
    t.modules.push_back(vac);
    for (const auto& name : spec.at("models")) {
        const Part p = model_part(name.get<std::string>(), n);
        t.c = t.c + p.c;
        std::vector<Module> nw;
        for (const auto& a : t.modules)
            for (size_t i = 0; i < p.h.size(); ++i) {
                Module m;
                m.h = a.h + p.h[i];
                m.coeffs = series_mul(a.coeffs, p.rows[i], n);
                m.label = a.label;
                m.label.push_back(static_cast<long>(i));
                nw.push_back(std::move(m));
            }
        t.modules = std::move(nw);
    }
    return t;
}

}  // namespace

// voa-admin charlib model-check: does `spec` reproduce the stored model `name` through `depth` terms? ("" = yes)
std::string check_catalogue_model(const std::string& name, const json& spec, int depth) {
    try {
        const json& tab = model_table();
        if (!tab.contains(name)) return "no such model";
        const json& e = tab.at(name);
        if (e.at("rows").is_null()) return "the model has no stored rows";
        depth = std::min(depth, tab.at("__depth__").get<int>());
        std::vector<Fmpq> h;
        for (const auto& x : e.at("h")) h.emplace_back(x.get<std::string>());
        const CharTable t = build_in_kind_order(spec, depth);
        if (t.c != Fmpq(e.at("c").get<std::string>())) return "central charge " + t.c.str();
        match_model(t, h, e.at("rows"), depth);
        return "";
    } catch (const std::exception& ex) {
        return ex.what();
    }
}

std::vector<std::string> catalogue_model_names() {
    std::vector<std::string> o;
    for (auto it = model_table().begin(); it != model_table().end(); ++it)
        if (it.key() != "__depth__") o.push_back(it.key());
    return o;
}

void register_catalogue_kind() { register_kind("catalogue", build_catalogue); }

}  // namespace voa::charlib
