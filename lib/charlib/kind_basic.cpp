// charlib basic kinds.
//   {"kind": "explicit", "blocks": [block key, ...], "modules": [[[[label per block], multiplicity], ...], ...]}
//        as kinds/explicit.py of an earlier Python implementation: every module a sum of products of block characters (label {"index": a}).
//        A ref block {"kind": "ref", "table": sha1, "datum": key} is an identified table of the c <= 8 ledger: its spec
//        is built and its modules put in the datum's primary order as by charlib.assign of the Python original (weights mod 1, the stored
//        rows to tell equal weights apart), from data/charlib/ledger-refs.json.
//   {"kind": "series", "c": "p/q", "modules": [{"h": "p/q", "coeffs": [..], "label": ..}, ...]}
//        a literal table (for tables of kinds that are not native yet, loaded from reference fixtures).
//   {"kind": "product", "factors": [spec, spec, ...]}   modules = all tuples, h additive, series multiplied
#include <algorithm>
#include <functional>
#include <set>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"
#include "charlib_data.hpp"

namespace voa::charlib {

namespace {

// as charlib.assign of the Python original: the built module of every primary (weights mod 1; equal weights by the first `levels` terms
// of the stored rows, h-mod-1 convention); a unique perfect matching up to modules of equal character
std::vector<size_t> assign(const CharTable& t, const json& h_full, const json& row_of, const json& rows, size_t levels = 18) {
    const size_t P = h_full.size();
    std::vector<std::pair<Fmpq, Series>> built;
    for (const auto& m : t.modules) {
        const Fmpq hb = m.h.mod(Fmpq(1));
        const long sh = fmpz_get_si(fmpq_numref((m.h - hb).get()));
        Series r(static_cast<size_t>(sh));
        r.insert(r.end(), m.coeffs.begin(), m.coeffs.end());
        built.push_back({hb, r});
    }
    std::vector<std::vector<size_t>> cands(P);
    for (size_t i = 0; i < P; ++i) {
        const Fmpq h = Fmpq(h_full[i].get<std::string>()).mod(Fmpq(1));
        const json& row = rows.at(row_of.at(i).get<size_t>());
        for (size_t m = 0; m < built.size(); ++m) {
            if (built[m].first != h) continue;
            const size_t L = std::min({levels, built[m].second.size(), row.size()});
            bool ok = true;
            for (size_t q = 0; q < L && ok; ++q) ok = built[m].second[q] == Fmpz(row[q].get<long>());
            if (ok) cands[i].push_back(m);
        }
        if (cands[i].empty()) throw std::invalid_argument("ref: no built module for the primary " + std::to_string(i));
    }
    std::vector<size_t> order(P);
    for (size_t i = 0; i < P; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cands[a].size() < cands[b].size(); });
    std::vector<size_t> out(P);
    std::set<size_t> used;
    std::function<bool(size_t)> rec = [&](size_t k) {
        if (k == P) return true;
        const size_t i = order[k];
        for (size_t m : cands[i])
            if (!used.count(m)) {
                used.insert(m);
                out[i] = m;
                if (rec(k + 1)) return true;
                used.erase(m);
            }
        return false;
    };
    if (!rec(0)) throw std::invalid_argument("ref: the built modules do not match the primaries one to one");
    for (size_t i = 0; i < P; ++i)
        for (size_t m : cands[i])
            if (t.modules[m].h != t.modules[out[i]].h || t.modules[m].coeffs != t.modules[out[i]].coeffs)
                throw std::invalid_argument("ref: the assignment of the primary " + std::to_string(i) + " is ambiguous");
    return out;
}

using Getter = std::function<std::pair<Fmpq, Series>(const json&)>;

Getter ref_block(const json& b, int n, Fmpq& c) {
    static const json refs = json::parse(data::ledger_refs).at("refs");
    const std::string table = b.at("table").get<std::string>();
    auto it = refs.find(table);
    if (it == refs.end()) throw std::invalid_argument("explicit: the ref table " + table.substr(0, 8) + " is not in data/charlib/ledger-refs.json");
    const json& e = *it;
    if (b.contains("datum") && b.at("datum") != e.at("datum")) throw std::invalid_argument("explicit: the ref block's datum differs from the ledger's");
    const CharTable t = build_in_kind_order(e.at("spec"), std::max(n, 12));
    if (t.modules.size() != e.at("h_full").size())
        throw std::invalid_argument("explicit: the ref table builds " + std::to_string(t.modules.size()) + " modules, its datum has " +
                                    std::to_string(e.at("h_full").size()) + " primaries");
    const auto order = assign(t, e.at("h_full"), e.at("row_of"), e.at("rows"));
    c = t.c;
    auto mods = std::make_shared<std::vector<std::pair<Fmpq, Series>>>();
    for (size_t m : order) mods->push_back({t.modules[m].h, Series(t.modules[m].coeffs.begin(), t.modules[m].coeffs.begin() + n)});
    return [mods](const json& lab) { return mods->at(lab.get<size_t>()); };
}

CharTable build_explicit(const json& spec, int n) {
    CharTable t;
    std::vector<Getter> bl;
    for (const auto& b : spec.at("blocks")) {
        if (b.is_string()) {
            const Block* blk = &block(b.get<std::string>());
            bl.push_back([blk, n](const json& lab) { return std::make_pair(blk->h(lab), blk->series(lab, n)); });
            t.c = t.c + blk->c;
        } else {
            Fmpq c;
            bl.push_back(ref_block(b, n, c));
            t.c = t.c + c;
        }
    }
    int a = 0;
    for (const auto& terms : spec.at("modules")) {
        struct Piece { Fmpq h; Fmpz cf; Series s; };
        std::vector<Piece> pieces;
        for (const auto& term : terms) {
            const auto& labs = term.at(0);
            Piece p;
            p.cf = term.at(1).is_string() ? Fmpz(term.at(1).get<std::string>()) : Fmpz(term.at(1).get<long>());
            p.s = Series(static_cast<size_t>(n));
            if (n > 0) fmpz_one(p.s[0].get());
            for (size_t i = 0; i < bl.size(); ++i) {
                const auto [h, ser] = bl[i](labs.at(i));
                p.h = p.h + h;
                p.s = series_mul(p.s, ser, n);
            }
            pieces.push_back(std::move(p));
        }
        if (pieces.empty()) throw std::invalid_argument("explicit: an empty module");
        Fmpq h0 = pieces[0].h;
        for (const auto& p : pieces)
            if (p.h < h0) h0 = p.h;
        Module mod;
        mod.h = h0;
        mod.coeffs = Series(static_cast<size_t>(n));
        for (const auto& p : pieces) {
            const Fmpq sh = p.h - h0;
            if (!fmpz_is_one(fmpq_denref(sh.get())))
                throw std::invalid_argument("explicit: the terms of module " + std::to_string(a) + " differ by non-integer weights");
            const long k = fmpz_get_si(fmpq_numref(sh.get()));
            for (long i = 0; i + k < n; ++i) fmpz_addmul(mod.coeffs[static_cast<size_t>(i + k)].get(), p.cf.get(), p.s[static_cast<size_t>(i)].get());
        }
        mod.label = json{{"index", a}};
        t.modules.push_back(std::move(mod));
        ++a;
    }
    return t;
}

CharTable build_series(const json& spec, int n) {
    CharTable t;
    t.c = Fmpq(spec.at("c").is_string() ? spec.at("c").get<std::string>() : std::to_string(spec.at("c").get<long>()));
    for (const auto& m : spec.at("modules")) {
        Module mod;
        mod.h = Fmpq(m.at("h").is_string() ? m.at("h").get<std::string>() : std::to_string(m.at("h").get<long>()));
        const auto& c = m.at("coeffs");
        if (static_cast<int>(c.size()) < n)
            throw std::invalid_argument("series: " + std::to_string(c.size()) + " coefficients stored, " + std::to_string(n) + " requested");
        for (int i = 0; i < n; ++i)
            mod.coeffs.push_back(c[static_cast<size_t>(i)].is_string() ? Fmpz(c[static_cast<size_t>(i)].get<std::string>())
                                                                        : Fmpz(c[static_cast<size_t>(i)].get<long>()));
        mod.label = m.value("label", json());
        t.modules.push_back(std::move(mod));
    }
    return t;
}

CharTable build_product(const json& spec, int n) {
    CharTable t;
    t.c = Fmpq(0);
    t.modules.push_back(Module{Fmpq(0), Series{}, json::array(), -1});
    {
        Series one(static_cast<size_t>(n));
        if (n > 0) fmpz_one(one[0].get());
        t.modules[0].coeffs = one;
    }
    for (const auto& f : spec.at("factors")) {
        const CharTable ft = build_in_kind_order(f, n);
        t.c = t.c + ft.c;
        std::vector<Module> next;
        for (const auto& a : t.modules)
            for (const auto& b : ft.modules) {
                Module m;
                m.h = a.h + b.h;
                m.coeffs = series_mul(a.coeffs, b.coeffs, n);
                m.label = a.label;
                m.label.push_back(b.label);
                next.push_back(std::move(m));
            }
        t.modules = std::move(next);
    }
    return t;
}

}  // namespace

void register_basic_kinds() {
    register_kind("explicit", build_explicit);
    register_kind("series", build_series);
    register_kind("product", build_product);
}

}  // namespace voa::charlib
