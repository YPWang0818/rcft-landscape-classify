// Simple-current extensions of the sl3 parafermions K(sl3, k), after an earlier Python implementation:
// sl3_parafermion.py (modules_full) and the kind sl3_parafermion_extension of charlib/kinds/commutant.py.
//   L_k(Lambda) = sum_{lambda in (Lambda + Q)/kQ} V_{sqrt(k) Q + lambda/sqrt(k)} (x) M^{Lambda, lambda},
//   chi(M^{Lambda, lambda}) = eta^2 c^Lambda_lambda (string functions from the weight-refined characters);
//   V = Ex_<beta>(K(sl3, k)): the <beta>-orbits of the classes with (lambda, beta) = 0 mod k, the field
//   identification (Lambda, lambda) ~ (J Lambda, lambda + k omega_1) checked on the characters.
#include <map>
#include <set>
#include <stdexcept>

#include "charlib/branching.hpp"

namespace voa::charlib {

using namespace branch;

namespace {

using P2 = std::pair<long, long>;

Fmpq norm(const P2& l) { return Fmpq(2 * (l.first * l.first + l.first * l.second + l.second * l.second), 3); }
P2 add(const P2& a, const P2& b, long m = 1) { return {a.first + m * b.first, a.second + m * b.second}; }
long md(long x, long m) { return ((x % m) + m) % m; }
P2 cls3(const P2& l, long k) { return {md(2 * l.first + l.second, 3 * k), md(l.first + 2 * l.second, 3 * k)}; }

const P2 A1{2, -1}, A2{-1, 2};

// prod (1 - q^m)^2 applied to {x: c}, factors to q^top (Python original: _eta2)
std::map<long, Fmpz> eta2(const std::map<long, Fmpz>& ser, long top) {
    Series e(static_cast<size_t>(top) + 1);
    e[0] = Fmpz(1);
    for (long m = 1; m <= top; ++m)
        for (int rep = 0; rep < 2; ++rep)
            for (long j = top; j >= m; --j) fmpz_sub(e[static_cast<size_t>(j)].get(), e[static_cast<size_t>(j)].get(), e[static_cast<size_t>(j - m)].get());
    std::map<long, Fmpz> out;
    for (const auto& [x, c] : ser)
        for (long j = 0; j <= top; ++j)
            if (!fmpz_is_zero(e[static_cast<size_t>(j)].get())) fmpz_addmul(out[x + j].get(), c.get(), e[static_cast<size_t>(j)].get());
    return out;
}

CharTable build_sl3_parafermion(const json& spec, int N) {
    const long k = spec.at("k").get<long>();
    const long a = spec.at("beta").at(0).get<long>(), b = spec.at("beta").at(1).get<long>();
    if ((a * a - a * b + b * b) % k) throw std::invalid_argument("sl3_parafermion_extension: beta is not isotropic mod k");
    if (k % 3 == 0) throw std::invalid_argument("sl3_parafermion_extension: k divisible by 3 (the field identification has fixed points)");
    const P2 bw{a * A1.first + b * A2.first, a * A1.second + b * A2.second};
    const long margin = 6, depth = N + margin + 4;
    const Factor f = bare_factor("A", json(2), k);
    using Key = std::pair<P2, P2>;  // (Lambda, class of lambda)
    std::map<Key, std::map<Fmpq, Fmpz>> raw;
    std::map<Key, P2> rep;
    for (long x0 = 0; x0 <= k; ++x0)
        for (long y0 = 0; x0 + y0 <= k; ++y0) {
            const P2 L{x0, y0};
            const auto chi = refined_character(f, {x0, y0}, depth);
            const Fmpq hL = Fmpq(x0 * x0 + x0 * y0 + y0 * y0 + 3 * x0 + 3 * y0, 3) / Fmpq(k + 3);
            for (long x = 0; x < k; ++x)
                for (long y = 0; y < k; ++y) {
                    const P2 lam = add(add(L, A1, x), A2, y);
                    if (md(lam.first * a + lam.second * b, k)) continue;
                    P2 best{0, 0};
                    bool any = false;
                    for (long u = -3; u <= 3; ++u)
                        for (long v = -3; v <= 3; ++v) {
                            const P2 m2 = add(add(lam, A1, k * u), A2, k * v);
                            if (!any || norm(m2) < norm(best)) {
                                best = m2;
                                any = true;
                            }
                        }
                    std::map<Fmpq, Fmpz> ser;
                    for (long nn = 0; nn <= depth; ++nn) {
                        auto it = (*chi)[static_cast<size_t>(nn)].find(IV{best.first, best.second});
                        if (it != (*chi)[static_cast<size_t>(nn)].end() && !fmpz_is_zero(it->second.get()))
                            ser[hL + Fmpq(nn) - norm(best) / Fmpq(2 * k)] = it->second;
                    }
                    raw[{L, cls3(lam, k)}] = ser;
                    rep[{L, cls3(lam, k)}] = lam;
                }
        }
    auto J = [k](const P2& L) { return P2{k - L.first - L.second, L.first}; };
    std::map<Key, size_t> seen;
    struct M {
        Fmpq h;
        Series s;
        P2 L, lam;
    };
    std::vector<M> mods;
    for (const auto& [key, unused] : raw) {
        if (seen.count(key)) continue;
        const P2 L = key.first, lam = rep.at(key);
        std::set<Key> members;
        std::vector<std::vector<Key>> orbit_keys;
        for (int s = 0; s < 3; ++s) {
            P2 Ls = L, ls = lam;
            for (int t = 0; t < s; ++t) {
                Ls = J(Ls);
                ls = {ls.first + k, ls.second};
            }
            std::vector<Key> orb;
            std::set<Key> os;
            for (long j = 0; j < k; ++j) {
                orb.push_back({Ls, cls3(add(ls, bw, j), k)});
                os.insert(orb.back());
            }
            if (static_cast<long>(os.size()) != k) throw std::invalid_argument("sl3_parafermion_extension: <beta> does not act freely");
            members.insert(orb.begin(), orb.end());
            orbit_keys.push_back(orb);
        }
        if (static_cast<long>(members.size()) != 3 * k) throw std::invalid_argument("sl3_parafermion_extension: the field identification does not act freely");
        std::vector<std::map<Fmpq, Fmpz>> tots;
        for (const auto& orb : orbit_keys) {
            std::map<Fmpq, Fmpz> tot;
            for (const auto& o : orb) {
                auto it = raw.find(o);
                if (it == raw.end()) throw std::logic_error("sl3_parafermion_extension: a module is missing");
                for (const auto& [e, cf] : it->second) fmpz_add(tot[e].get(), tot[e].get(), cf.get());
            }
            tots.push_back(tot);
        }
        const Fmpq e0 = tots[0].begin()->first;
        auto cut = [&](const std::map<Fmpq, Fmpz>& t) {
            std::map<Fmpq, Fmpz> o;
            for (const auto& [e, cf] : t)
                if (e < e0 + Fmpq(N + margin)) o[e] = cf;
            return o;
        };
        if (cut(tots[1]) != cut(tots[0]) || cut(tots[2]) != cut(tots[0]))
            throw std::logic_error("sl3_parafermion_extension: the field identification fails on the characters");
        std::map<long, Fmpz> si;
        for (const auto& [e, cf] : tots[0]) {
            const Fmpq d = e - e0;
            if (fmpz_cmp_ui(fmpq_denref(d.get()), 1) != 0) throw std::logic_error("sl3_parafermion_extension: exponents of one module differ by non-integers");
            si[fmpz_get_si(fmpq_numref(d.get()))] = cf;
        }
        const auto ser = eta2(si, N + margin);
        long lead = 0;
        bool found = false;
        for (const auto& [e, cf] : ser)
            if (!fmpz_is_zero(cf.get())) {
                lead = e;
                found = true;
                break;
            }
        if (!found) throw std::logic_error("sl3_parafermion_extension: an empty module");
        Series s;
        for (int i = 0; i < N; ++i) {
            auto it = ser.find(lead + i);
            s.push_back(it == ser.end() ? Fmpz(0) : it->second);
        }
        for (const auto& m : members) seen[m] = mods.size();
        mods.push_back({e0 + Fmpq(lead), s, L, lam});
    }
    CharTable t;
    t.c = Fmpq(8 * k, k + 3) - Fmpq(2);
    for (const auto& m : mods) {
        const Key ck{{m.L.second, m.L.first}, cls3({-m.lam.first, -m.lam.second}, k)};
        auto it = seen.find(ck);
        if (it == seen.end()) throw std::logic_error("sl3_parafermion_extension: no conjugate module");
        t.modules.push_back(Module{m.h, m.s, json{{"Lambda", {m.L.first, m.L.second}}, {"lambda", {m.lam.first, m.lam.second}}}, static_cast<int>(it->second)});
    }
    return t;
}

}  // namespace

void register_sl3_parafermion_kind() { register_kind("sl3_parafermion_extension", build_sl3_parafermion); }

}  // namespace voa::charlib
