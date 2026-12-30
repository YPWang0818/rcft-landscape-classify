// Commutants of an affine subalgebra in an inner orbifold of an affine VOA, after an earlier
// Python implementation: orbifold_commutant.py (refined_orbifold, commutant_modules) and the kind orbifold_commutant
// of charlib/kinds/orbifold.py.
//   W = L_g(k) // exp(2 pi i h(0)): a state of weight mu and grade t of L(lambda) gives in the j-th sector a state of
//   L0 = h_lambda + t + j (h, mu) + j^2 k |h|^2 / 2 and weight mu + j k h; kept when (h, mu) = j c mod 1, c = -K/2.
//   H (Cartan in t, coroots as forms on the Dynkin labels of g) branches the t-refined characters (peel_levels).
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/branching.hpp"
#include "charlib/lattice.hpp"

namespace voa::charlib {

using namespace branch;

namespace {

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }
Fmpq parse_q(const json& e) { return e.is_string() ? Fmpq(e.get<std::string>()) : Fmpq(e.get<long>()); }

Factor parse_key(const std::string& key) {
    const auto comma = key.find(',');
    const std::string name = key.substr(0, comma);
    const long k = std::stol(key.substr(comma + 1));
    if (name == "G2" || name == "F4" || name == "E6" || name == "E7" || name == "E8") return bare_factor(name, json(), k);
    return bare_factor(name.substr(0, 1), json(std::stol(name.substr(1))), k);
}

std::string key_of(const Factor& f) { return f.name() + "," + std::to_string(f.level); }

struct OrbMod {
    Fmpq w0;
    WChar levels;
};

// as refined_orbifold of the Python original: {lambda: (w0, levels)}, exact for L0 <= w0 + depth
std::map<IV, OrbMod> refined_orbifold(const std::string& key, const IV& s, long n_ord, long depth) {
    const Factor f = parse_key(key);
    const auto& rd = *f.rd;
    const int r = rd.rank;
    const long k = f.level;
    QV hw;
    for (int i = 0; i < r; ++i) {
        Fmpq x;
        for (int j = 0; j < r; ++j) x = x + Fmpq(s[static_cast<size_t>(j)], n_ord) * rd.fund[static_cast<size_t>(i)][static_cast<size_t>(j)];
        hw.push_back(x);
    }
    const auto Gi = lattice::qinverse(rd.gram);
    Fmpq h2;
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) h2 = h2 + Gi[static_cast<size_t>(i)][static_cast<size_t>(j)] * Fmpq(s[static_cast<size_t>(i)] * s[static_cast<size_t>(j)]);
    h2 = h2 / Fmpq(n_ord * n_ord);
    const Fmpq K = Fmpq(k) * h2;
    if (!is_int(K / Fmpq(2) * Fmpq(n_ord * n_ord)) && !is_int(K * Fmpq(n_ord))) throw std::invalid_argument("orbifold_commutant: the automorphism is not of type 0");
    const Fmpq cK = (Fmpq(0) - K / Fmpq(2)).mod(Fmpq(1));
    QV shift;
    for (int i = 0; i < r; ++i) shift.push_back(Fmpq(k * s[static_cast<size_t>(i)], n_ord) * Fmpq(2) / rd.gram[static_cast<size_t>(i)][static_cast<size_t>(i)]);
    long order = 1;
    for (int i = 0; i < r; ++i) order = std::lcm(order, fmpz_get_si(fmpq_denref(Fmpq(s[static_cast<size_t>(i)], n_ord).get())));
    std::vector<long> js;
    long jmax = 0;
    for (long j = 0; j < order; ++j) {
        js.push_back(j > order / 2 ? j - order : j);
        jmax = std::max(jmax, std::labs(js.back()));
    }
    for (long j : js)
        for (const auto& x : shift)
            if (!is_int(Fmpq(j) * x)) throw std::invalid_argument("orbifold_commutant: the spectral flow does not preserve the weight lattice");
    const Block& b = block(key);
    double hmax = 0;
    for (const auto& l : b.labels()) hmax = std::max(hmax, fmpq_get_d(b.h(l).get()));
    const double sK = std::sqrt(fmpq_get_d(K.get()) / 2);
    const long N = static_cast<long>(std::ceil(std::pow(static_cast<double>(jmax) * sK + std::sqrt(hmax + static_cast<double>(depth) + 2), 2))) + 1;
    std::map<IV, OrbMod> out;
    for (const auto& lab : b.labels()) {
        IV lam;
        for (const auto& x : lab) lam.push_back(x.get<long>());
        const auto chi = refined_character(f, lam, N);
        const Fmpq hM = b.h(lab);
        std::map<std::pair<Fmpq, IV>, Fmpz> tot;
        for (long j : js) {
            const Fmpq jc = Fmpq(j) * cK, jjK = Fmpq(j * j) * K / Fmpq(2);
            for (long t = 0; t <= N; ++t)
                for (const auto& [mu, c] : (*chi)[static_cast<size_t>(t)]) {
                    Fmpq e;
                    for (int i = 0; i < r; ++i) e = e + Fmpq(mu[static_cast<size_t>(i)]) * hw[static_cast<size_t>(i)];
                    if (!(e - jc).mod(Fmpq(1)).is_zero()) continue;
                    IV m2(mu);
                    for (int i = 0; i < r; ++i) m2[static_cast<size_t>(i)] += fmpz_get_si(fmpq_numref((Fmpq(j) * shift[static_cast<size_t>(i)]).get()));
                    auto& v = tot[{hM + Fmpq(t) + Fmpq(j) * e + jjK, m2}];
                    fmpz_add(v.get(), v.get(), c.get());
                }
        }
        if (tot.empty()) throw std::logic_error("orbifold_commutant: a module has no state in the class 0");
        const Fmpq w0 = tot.begin()->first.first;
        const double rel = std::pow(std::sqrt(static_cast<double>(N + 1)) - static_cast<double>(jmax) * sK, 2);
        if (rel < fmpq_get_d(w0.get()) + static_cast<double>(depth) + 0.5) throw std::logic_error("orbifold_commutant: internal depth too small");
        OrbMod om{w0, WChar(static_cast<size_t>(depth) + 1)};
        for (const auto& [kw, c] : tot) {
            const Fmpq d = kw.first - w0;
            if (!is_int(d)) throw std::logic_error("orbifold_commutant: weights of one orbifold module differ by non-integers");
            const long t = fmpz_get_si(fmpq_numref(d.get()));
            if (t <= depth) fmpz_add(om.levels[static_cast<size_t>(t)][kw.second].get(), om.levels[static_cast<size_t>(t)][kw.second].get(), c.get());
        }
        out[lam] = std::move(om);
    }
    return out;
}

CharTable build_orbifold_commutant(const json& spec, int n) {
    const std::string base = spec.at("base").get<std::string>();
    IV s;
    for (const auto& x : spec.at("h").at(0)) s.push_back(x.get<long>());
    const long n_ord = spec.at("h").at(1).get<long>();
    std::vector<Factor> sub;
    std::vector<QV> forms;
    for (const auto& f : spec.at("sub")) {
        const long lev = f.at("level").is_string() ? std::stol(f.at("level").get<std::string>()) : f.at("level").get<long>();
        sub.push_back(bare_factor(f.at("series").get<std::string>(), f.contains("n") ? f.at("n") : json(), lev));
        for (const auto& c : f.at("coroots")) {
            QV v;
            for (const auto& x : c) v.push_back(parse_q(x));
            forms.push_back(v);
        }
    }
    Fmpq hmax;
    for (const auto& t : integrable(sub)) {
        const Fmpq h = affine_weight(sub, t);
        if (hmax < h) hmax = h;
    }
    Fmpz fl;
    fmpz_fdiv_q(fl.get(), fmpq_numref(hmax.get()), fmpq_denref(hmax.get()));
    const long depth = n + fmpz_get_si(fl.get()) + 2;
    struct M {
        Fmpq h;
        Series s;
        json label;
    };
    std::vector<M> mods;
    for (const auto& [lam, om] : refined_orbifold(base, s, n_ord, depth))
        for (const auto& [eta, acc] : peel_levels(om.levels, sub, forms, depth)) {
            IV flat;
            json je = json::array();
            for (const auto& l : eta) {
                flat.insert(flat.end(), l.begin(), l.end());
                je.push_back(l);
            }
            const long t0 = acc.begin()->first;
            if (t0 + n - 1 > depth) throw std::logic_error("orbifold_commutant: depth not reached");
            Series ser;
            for (int i = 0; i < n; ++i) {
                auto it = acc.find(t0 + i);
                ser.push_back(it == acc.end() ? Fmpz(0) : it->second);
            }
            mods.push_back({om.w0 + Fmpq(t0) - affine_weight(sub, flat), ser, json{{"lambda", lam}, {"eta", je}}});
        }
    size_t expect = block(base).labels().size();
    Fmpq c = block(base).c;
    for (const auto& f : sub) {
        expect *= block(key_of(f)).labels().size();
        c = c - block(key_of(f)).c;
    }
    if (mods.size() != expect)
        throw std::invalid_argument("orbifold_commutant: " + std::to_string(mods.size()) + " modules, expected " + std::to_string(expect) + " (every pair)");
    std::stable_sort(mods.begin(), mods.end(), [](const M& a, const M& b) {
        if (a.h != b.h) return a.h < b.h;
        return std::lexicographical_compare(a.s.begin(), a.s.end(), b.s.begin(), b.s.end(), [](const Fmpz& x, const Fmpz& y) { return x < y; });
    });
    CharTable t;
    t.c = c;
    for (auto& m : mods) t.modules.push_back(Module{m.h, std::move(m.s), std::move(m.label), -1});
    return t;
}

}  // namespace

void register_orbifold_commutant_kind() { register_kind("orbifold_commutant", build_orbifold_commutant); }

}  // namespace voa::charlib
