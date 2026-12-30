// Orbifolds by non-toral finite subgroups G of SO(3) acting by simultaneous rotations on su(2) blocks,
// after the kind so3_orbifold of charlib/kinds/orbifold.py of an earlier Python implementation (build_so3, _so3_fixed,
// _klein_constant, with fixedpoint.equal_split).
//   chi_G(M) = (sum_m coef_m N_m(M) - chi_M) / 2, N_m(M) the module of the toral Z_m orbifold (kind inner_orbifold);
//   K: (3 N_2 - chi_M) / 2, A4: N_2 + 2 N_3, S4: N_2 + N_3 + N_4, A5: N_2 + N_3 + N_5, D_n: N_n + 2 N_2.
// A module with a J_S-fixed component is a fixed point of the extension: its copies are known through their sum
// (|Stab| x the formula), resolved by the equal split when the exponent is positive, or for the Klein group at
// exponent 0 by the order-3 symmetry (Python original: _klein_constant); otherwise the build fails (they are left open).
#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"

namespace voa::charlib {

namespace {

long a1_level(const std::string& key) {
    if (key.rfind("A1,", 0) != 0) throw std::invalid_argument("so3_orbifold: the blocks S must be su(2)");
    return std::stol(key.substr(3));
}

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }

struct Out {
    Fmpq h;
    Series s;  // empty: open (a fixed-point copy known through its sum)
    json label;
    int group = -1;
};

struct SumGroup {
    Fmpq h;
    Series coeffs;  // the sum over the copies, n terms
    long stab;
    bool has_last = false;
    Fmpz last;      // the spare term n of the sum
    Fmpq h_mod;     // the weight of the extension module
};

CharTable build_so3(const json& spec, int n) {
    const auto blocks = spec.at("blocks").get<std::vector<std::string>>();
    std::vector<json> gens;
    if (spec.contains("generators"))
        for (const auto& g : spec.at("generators")) gens.push_back(g);
    std::vector<size_t> S;
    for (const auto& b : spec.at("S")) S.push_back(b.get<size_t>());
    const std::string name = spec.at("group").get<std::string>();
    std::map<long, long> coef;  // order m -> coefficient
    if (name == "K") coef = {{2, 3}};
    else if (name == "A4") coef = {{2, 1}, {3, 2}};
    else if (name == "S4") coef = {{2, 1}, {3, 1}, {4, 1}};
    else if (name == "A5") coef = {{2, 1}, {3, 1}, {5, 1}};
    else if (name.size() > 1 && name[0] == 'D' && std::all_of(name.begin() + 1, name.end(), ::isdigit)) {
        coef[std::stol(name.substr(1))] = 1;
        coef[2] = 2;  // Python original: {n: 1, 2: 2}
    } else
        throw std::invalid_argument("so3_orbifold: unknown group " + name);
    long ksum = 0;
    for (size_t b : S) ksum += a1_level(blocks.at(b));
    for (const auto& [m, cf] : coef)
        if (ksum % (4 * m)) throw std::invalid_argument("so3_orbifold: the rotation of order " + std::to_string(m) + " is not of type 0");
    Fmpq c;
    for (const auto& b : blocks) c = c + block(b).c;
    int ni = n + 4;
    std::vector<Out> out;
    std::map<int, SumGroup> sums;
    bool short_ = true;
    for (int pass = 0; pass < 4 && short_; ++pass, ni += 6) {
        short_ = false;
        out.clear();
        sums.clear();
        const auto mods = simple_current_extension(blocks, gens, ni);
        // _so3_fixed: is the module J_S-fixed componentwise (J_S in the group)?
        std::vector<bool> fixed;
        for (const auto& M : mods) {
            std::set<std::string> orb;
            for (const auto& o : M.orbit) orb.insert(o.dump());
            bool fx = false;
            for (const auto& o : M.orbit) {
                json f = o;
                for (size_t b : S) f[b] = json::array({a1_level(blocks[b]) - o[b][0].get<long>()});
                if (!orb.count(f.dump())) throw std::invalid_argument("so3_orbifold: the current J_S is not in the extension group (G does not act)");
                fx = fx || f == o;
            }
            fixed.push_back(fx);
        }
        // the toral Z_m orbifolds
        std::map<long, std::map<long, Module>> N;
        for (const auto& [m, cf] : coef) {
            json h = json::object();
            for (size_t b : S) h[blocks[b]] = json::array({json::array({1}), m});
            const CharTable t = build_in_kind_order(json{{"kind", "inner_orbifold"}, {"blocks", blocks}, {"generators", gens}, {"h", h}}, ni);
            for (const auto& mod : t.modules) {
                const long i = mod.label.at(0).get<long>();
                if (!N[m].emplace(i, mod).second) throw std::invalid_argument("so3_orbifold: two sectors for one module of the Z_" + std::to_string(m) + " orbifold");
            }
        }
        std::map<std::string, int> groups;
        for (size_t i = 0; i < mods.size() && !short_; ++i) {
            const auto& M = mods[i];
            std::map<Fmpq, Fmpz> tot;
            for (int q = 0; q < ni; ++q) fmpz_sub(tot[M.h + Fmpq(q)].get(), tot[M.h + Fmpq(q)].get(), M.coeffs[static_cast<size_t>(q)].get());
            Fmpq rel = M.h + Fmpq(ni - 1);
            for (const auto& [m, cf] : coef) {
                auto it = N[m].find(static_cast<long>(i));
                if (it == N[m].end()) throw std::invalid_argument("so3_orbifold: the Z_" + std::to_string(m) + " orbifold has no module for a module");
                const Module& nm = it->second;
                if (nm.h + Fmpq(ni - 1) < rel) rel = nm.h + Fmpq(ni - 1);
                for (size_t q = 0; q < nm.coeffs.size(); ++q)
                    fmpz_addmul_si(tot[nm.h + Fmpq(static_cast<long>(q))].get(), nm.coeffs[q].get(), cf);
            }
            for (auto it = tot.begin(); it != tot.end();) it = (rel < it->first || fmpz_is_zero(it->second.get())) ? tot.erase(it) : std::next(it);
            for (const auto& [w, x] : tot)
                if (fmpz_sgn(x.get()) < 0 || (!fixed[i] && !fmpz_is_even(x.get())))
                    throw std::invalid_argument("so3_orbifold: the formula does not give a character (no anomaly-free orbifold by " + name + " here)");
            if (tot.empty()) throw std::invalid_argument("so3_orbifold: an empty module");
            const Fmpq w0 = tot.begin()->first;
            for (const auto& [w, x] : tot)
                if (!is_int(w - w0)) throw std::invalid_argument("so3_orbifold: weights of one module differ by non-integers");
            if (rel < w0 + Fmpq(n - 1)) {
                short_ = true;
                break;
            }
            const json lab{{"module", i}, {"copy", M.copy}, {"fixed_component", static_cast<bool>(fixed[i])}};
            Series twice;
            for (int q = 0; q <= n; ++q) {
                auto it = tot.find(w0 + Fmpq(q));
                twice.push_back(it == tot.end() ? Fmpz(0) : it->second);
            }
            if (!fixed[i]) {
                Series s;
                for (int q = 0; q < n; ++q) {
                    Fmpz h;
                    fmpz_divexact_ui(h.get(), twice[static_cast<size_t>(q)].get(), 2);
                    s.push_back(h);
                }
                out.push_back({w0, s, lab, -1});
                continue;
            }
            json orb = json::array();
            for (const auto& o : M.orbit) orb.push_back(o);
            auto [git, fresh] = groups.emplace(orb.dump(), static_cast<int>(groups.size()));
            const int g = git->second;
            if (fresh) {
                SumGroup sg;
                sg.h = w0;
                sg.stab = M.stab;
                sg.h_mod = M.h;
                Series st;
                for (const auto& x : twice) {
                    Fmpz y;
                    fmpz_mul_si(y.get(), x.get(), M.stab);
                    if (!fmpz_is_even(y.get())) throw std::invalid_argument("so3_orbifold: the sum over the copies is not integral");
                    fmpz_divexact_ui(y.get(), y.get(), 2);
                    st.push_back(y);
                }
                sg.coeffs = Series(st.begin(), st.begin() + n);
                if (!(rel < w0 + Fmpq(n))) {
                    sg.has_last = true;
                    sg.last = st[static_cast<size_t>(n)];
                }
                sums[g] = sg;
            }
            out.push_back({w0, Series{}, lab, g});
        }
    }
    if (short_) throw std::invalid_argument("so3_orbifold: depth not reached");
    // _klein_constant: two copies at exponent exactly 0, leading coefficients multiples of 3
    if (name == "K") {
        std::map<int, std::vector<std::pair<Fmpq, Series>>> done;
        for (const auto& [g, s] : sums) {
            if (s.stab != 2 || !(s.h - c / Fmpq(24)).is_zero() || !(s.h < s.h_mod) || !s.has_last) continue;
            const long tot = fmpz_get_si(s.coeffs[0].get());
            std::set<std::pair<long, long>> pairs;
            for (long x = 0; x <= tot; x += 3)
                if ((tot - x) % 3 == 0) pairs.insert({std::min(x, tot - x), std::max(x, tot - x)});
            bool odd = !fmpz_is_even(s.last.get());
            for (size_t q = 1; q < s.coeffs.size(); ++q) odd = odd || !fmpz_is_even(s.coeffs[q].get());
            if (pairs.size() != 1 || odd) continue;
            const auto [lo, hi] = *pairs.begin();
            Series rest;
            for (size_t q = 1; q < s.coeffs.size(); ++q) {
                Fmpz y;
                fmpz_divexact_ui(y.get(), s.coeffs[q].get(), 2);
                rest.push_back(y);
            }
            Fmpz y;
            fmpz_divexact_ui(y.get(), s.last.get(), 2);
            rest.push_back(y);
            for (long top : {hi, lo}) {
                if (top) {
                    Series ser{Fmpz(top)};
                    ser.insert(ser.end(), rest.begin(), rest.begin() + (n - 1));
                    done[g].push_back({s.h, ser});
                } else {
                    done[g].push_back({s.h + Fmpq(1), Series(rest.begin(), rest.begin() + n)});
                }
            }
        }
        std::map<int, size_t> used;
        for (auto& m : out) {
            if (m.group < 0 || !done.count(m.group)) continue;
            const auto& [h, ser] = done[m.group][used[m.group]++];
            m.h = h;
            m.s = ser;
            m.group = -1;
        }
        for (const auto& [g, v] : done) sums.erase(g);
    }
    // fixedpoint.equal_split
    for (const auto& [g, s] : sums)
        if (fmpq_sgn((s.h - c / Fmpq(24)).get()) <= 0)
            throw std::invalid_argument("so3_orbifold: a fixed point with exponent h - c/24 <= 0 stays open");
    for (auto& m : out) {
        if (m.group < 0) continue;
        const SumGroup& s = sums.at(m.group);
        for (const auto& x : s.coeffs) {
            if (!fmpz_divisible_si(x.get(), s.stab)) throw std::logic_error("so3_orbifold: a fixed-point sum is not divisible by its stabilizer");
            Fmpz y;
            fmpz_divexact_si(y.get(), x.get(), s.stab);
            m.s.push_back(y);
        }
        m.h = s.h;
    }
    std::stable_sort(out.begin(), out.end(), [](const Out& a, const Out& b) {
        if (a.h != b.h) return a.h < b.h;
        return std::lexicographical_compare(a.s.begin(), a.s.end(), b.s.begin(), b.s.end(), [](const Fmpz& x, const Fmpz& y) { return x < y; });
    });
    CharTable t;
    t.c = c;
    for (auto& m : out) t.modules.push_back(Module{m.h, std::move(m.s), std::move(m.label), -1});
    return t;
}

}  // namespace

void register_so3_kind() { register_kind("so3_orbifold", build_so3); }

}  // namespace voa::charlib
