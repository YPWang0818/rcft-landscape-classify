// charlib kind "c8": a recipe of the c <= 8 ledger (after c8_constructions and build_c8 of an earlier Python
// implementation).
//   {"kind": "c8", "recipe": {"kind": "sce", "blocks": [key, ...], "generators": [[label, ...], ...]}}
//   {"kind": "c8", "recipe": {"kind": "product", "factors": [recipe, ...]}}
// Native recipe kinds: sce, product, explicit (c8_gluing._explicit_modules: as the explicit kind, but terms are
// merged and zero terms dropped before the minimal weight is taken, as the Python original's Expr does). The other
// recipe kinds (vl_plus, coset, lattice orbifolds, e8 commutants, ...) are dispatched below; tables of kinds not
// native yet come in as explicit series.
#include <algorithm>
#include <tuple>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"
#include "charlib/lattice.hpp"
#include "vvmf/series.hpp"
#include "charlib/work.hpp"

namespace voa::charlib {

std::vector<std::tuple<Fmpq, Series, json>> e8_commutant_recipe(const json& recipe, int n, Fmpq& c);  // branching.cpp
std::vector<std::tuple<Fmpq, Series, std::string>> e8_s3_modules(const std::string& sigma, const std::string& tau, int n_terms);  // e8orb.cpp

namespace {

struct Triple {
    Fmpq h;
    Series s;
    json label;
};

std::vector<Triple> recipe_modules(const json& r, int n, Fmpq& c) {
    const std::string kind = r.at("kind").get<std::string>();
    std::vector<Triple> out;
    if (kind == "sce") {
        std::vector<std::string> keys;
        c = Fmpq(0);
        for (const auto& b : r.at("blocks")) {
            if (!b.is_string()) throw std::invalid_argument("c8/sce: block objects are not supported natively");
            keys.push_back(b.get<std::string>());
            c = c + block(keys.back()).c;
        }
        std::vector<json> gens;
        if (r.contains("generators"))
            for (const auto& g : r.at("generators")) gens.push_back(g);
        for (auto& m : simple_current_extension(keys, gens, n))
            out.push_back({m.h, std::move(m.coeffs), json{{"orbit", m.orbit}, {"copy", m.copy}}});
        return out;
    }
    if (kind == "product") {
        Series one(static_cast<size_t>(n));
        if (n > 0) fmpz_one(one[0].get());
        out.push_back({Fmpq(0), one, json::array()});
        c = Fmpq(0);
        for (const auto& f : r.at("factors")) {
            Fmpq cf;
            const auto part = recipe_modules(f, n, cf);
            c = c + cf;
            std::vector<Triple> nw;
            for (const auto& a : out)
                for (const auto& b : part) {
                    json l = a.label;
                    l.push_back(b.label);
                    nw.push_back({a.h + b.h, series_mul(a.s, b.s, n), l});
                }
            out = std::move(nw);
        }
        return out;
    }
    if (kind == "explicit") {
        json mods = json::array();
        for (const auto& terms : r.at("modules")) {
            std::vector<std::pair<json, long>> acc;  // insertion order, as a Python dict
            for (const auto& t : terms) {
                const long cf = t.at(1).get<long>();
                auto it = std::find_if(acc.begin(), acc.end(), [&](const auto& p) { return p.first == t.at(0); });
                if (it == acc.end()) acc.emplace_back(t.at(0), cf);
                else it->second += cf;
            }
            json m = json::array();
            for (const auto& [labs, cf] : acc)
                if (cf != 0) m.push_back(json::array({labs, cf}));
            mods.push_back(m);
        }
        const CharTable t = build_in_kind_order({{"kind", "explicit"}, {"blocks", r.at("blocks")}, {"modules", mods}}, n);
        c = t.c;
        for (const auto& m : t.modules) out.push_back({m.h, m.coeffs, m.label});
        return out;
    }
    if (kind == "vl_plus" || kind == "lattice" || kind == "lattice_orbifold" || kind == "lattice_s3") {  // lib/charlib/lattice
        auto imat = [](const json& j) { return j.get<lattice::IMat>(); };
        const auto G = imat(r.at("gram"));
        const size_t rk = G.size();
        auto vecof = [&](const char* key) {
            lattice::QVec v(rk);
            if (r.contains(key) && r.at(key).is_array())
                for (size_t i = 0; i < rk && i < r.at(key).size(); ++i) {
                    const json& x = r.at(key)[i];
                    v[i] = x.is_string() ? (x.get<std::string>().empty() ? Fmpq(0) : Fmpq(x.get<std::string>())) : Fmpq(x.get<long>());
                }
            return v;
        };
        std::vector<lattice::Mod> mods;
        if (kind == "vl_plus") mods = lattice::vl_plus_modules(G, n);
        else if (kind == "lattice") mods = lattice::lattice_voa_modules(G, n);
        else if (kind == "lattice_orbifold") mods = lattice::involution_orbifold_modules(G, imat(r.at("g0")), vecof("beta"), n);
        else mods = lattice::s3_orbifold_modules(G, imat(r.at("tau")), imat(r.at("sigma")), vecof("beta_tau"), n, vecof("beta_sigma"));
        c = Fmpq(static_cast<long>(rk));
        for (auto& m : mods) out.push_back({m.h, std::move(m.s), json(m.label)});
        return out;
    }
    if (kind == "e8_commutant") {  // multiplicity spaces of V_E8 (lib/charlib/branching.cpp)
        for (auto& [h, ser, lab] : e8_commutant_recipe(r, n, c)) out.push_back({h, std::move(ser), std::move(lab)});
        return out;
    }
    if (kind == "e8_s3") {  // V_E8^{S3} (lib/charlib/e8orb.cpp)
        c = Fmpq(8);
        for (auto& [h, ser, lab] : e8_s3_modules(r.at("sigma").get<std::string>(), r.at("tau").get<std::string>(), n))
            out.push_back({h, std::move(ser), json(lab)});
        return out;
    }
    if (kind == "haagerup") {  // the Haagerup double at c = 8 (Evans-Gannon data)
        static const char* names[] = {"0", "b", "a", "c0", "c1", "c2", "d1", "d2", "d3", "d4", "d5", "d6"};
        static const long lam_num[] = {2, 2, 2, 2, 0, 1, 5, 20, 32, 2, 8, 11}, lam_den[] = {3, 3, 3, 3, 1, 3, 39, 39, 39, 39, 39, 39};
        static const long chi[12][12] = {
            {6, 80, 81, 81, 8748, 1215, 3549, 273, 13, 5538, 2275, 1378}, {80, 6, 81, 81, 8748, 1215, -3549, -273, -13, -5538, -2275, -1378},
            {81, 81, 167, -81, -8748, -1215, 0, 0, 0, 0, 0, 0},          {81, 81, -81, 167, -8748, -1215, 0, 0, 0, 0, 0, 0},
            {3, 3, -3, -3, -12, 18, 0, 0, 0, 0, 0, 0},                    {27, 27, -27, -27, 1458, -152, 0, 0, 0, 0, 0, 0},
            {7, -7, 0, 0, 0, 0, -88, -14, -1, 50, 63, 64},               {42, -42, 0, 0, 0, 0, -1484, 92, 16, 2940, -192, -1041},
            {119, -119, 0, 0, 0, 0, -2142, 987, 11, -24990, -6035, 4641}, {5, -5, 0, 0, 0, 0, 17, 13, -3, -2, 35, -14},
            {13, -13, 0, 0, 0, 0, 174, -1, -5, 294, -147, 51},           {14, -14, 0, 0, 0, 0, 448, -77, 7, -343, 125, -24}};
        const long gamma = r.at("gamma").get<long>();
        const int d3 = 8, depth = n + 2;
        vvmf::QVec Lam;
        vvmf::QMat X(12, vvmf::QVec(12));
        for (int i = 0; i < 12; ++i) {
            Lam.push_back(Fmpq(lam_num[i], lam_den[i]) - Fmpq(1));  // the series start at q^{lambda - 1}
            for (int j = 0; j < 12; ++j) X[static_cast<size_t>(i)][static_cast<size_t>(j)] = Fmpq(chi[i][j]);
        }
        const auto xs = vvmf::xi_series(Lam, X, depth);
        if (!xs.ok) throw std::logic_error("haagerup: " + xs.error);
        c = Fmpq(8);
        for (int i = 0; i < 12; ++i) {
            Series v;
            for (int m = 0; m <= depth; ++m) {
                const Fmpq x = xs.Xi[static_cast<size_t>(m)][static_cast<size_t>(i)][0] + Fmpq(gamma) * xs.Xi[static_cast<size_t>(m)][static_cast<size_t>(i)][d3];
                if (!fmpz_is_one(fmpq_denref(x.get()))) throw std::logic_error(std::string("haagerup: non-integral coefficient in component ") + names[i]);
                v.emplace_back(fmpq_numref(x.get()));
            }
            int k0 = 0;
            while (k0 < static_cast<int>(v.size()) && fmpz_is_zero(v[static_cast<size_t>(k0)].get())) ++k0;
            if (k0 + n > static_cast<int>(v.size())) throw std::logic_error("haagerup: a component starts too deep");
            out.push_back({Fmpq(lam_num[i], lam_den[i]) + Fmpq(k0 - 1) + Fmpq(1, 3), Series(v.begin() + k0, v.begin() + k0 + n),
                           json{{"component", names[i]}}});
        }
        return out;
    }
    if (kind == "product_manual") {  // a manual theory times the plain product of blocks (Python original: c8_gluing._manual_modules)
        const json& k = r.at("manual");  // [source, id or family, c, n1, theory] (strings)
        const std::string src = k.at(0).get<std::string>();
        json ms = {{"kind", "manual"}, {"source", src}, {"c", k.at(2).get<std::string>()}, {"n1", std::stol(k.at(3).get<std::string>())},
                   {"theory", k.at(4).get<std::string>()}};
        if (src == "isolated") {
            ms["id"] = std::stol(k.at(1).get<std::string>());
            ms["family"] = nullptr;
        } else {
            ms["id"] = nullptr;
            ms["family"] = k.at(1).get<std::string>();
        }
        const CharTable base = build_in_kind_order(ms, n);
        std::vector<std::pair<Fmpq, Series>> mods;
        for (const auto& m : base.modules) mods.push_back({m.h, m.coeffs});
        c = base.c;
        if (r.contains("blocks"))
            for (const auto& bk : r.at("blocks")) {
                const std::string bkey = bk.get<std::string>();
                const Block& b = block(bkey);
                c = c + b.c;
                std::vector<std::pair<Fmpq, Series>> nx;
                for (const auto& [h, ser] : mods)
                    for (const auto& l : b.labels()) nx.push_back({h + b.h(l), series_mul(ser, b.series(l, n), n)});
                mods = std::move(nx);
            }
        for (size_t a = 0; a < mods.size(); ++a) out.push_back({mods[a].first, mods[a].second, json{{"index", static_cast<int>(a)}}});
        return out;
    }
    if (kind == "coset") {  // Com_V(A) in a holomorphic ambient (lib/charlib/work)
        const CosetResult res = coset_modules(r, n);
        c = res.c;
        for (size_t i = 0; i < res.modules.size(); ++i)
            out.push_back({res.modules[i].h, res.modules[i].series, json{{"index", static_cast<int>(i)}}});
        return out;
    }
    throw std::invalid_argument("charlib: c8 recipe kind '" + kind + "' is not native yet");
}

CharTable build_c8(const json& spec, int n) {
    CharTable t;
    for (auto& m : recipe_modules(spec.at("recipe"), n, t.c)) {
        Module mod;
        mod.h = m.h;
        mod.coeffs = std::move(m.s);
        mod.label = std::move(m.label);
        t.modules.push_back(std::move(mod));
    }
    return t;
}

}  // namespace

void register_c8_kind() { register_kind("c8", build_c8); }

}  // namespace voa::charlib
