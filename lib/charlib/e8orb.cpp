// Orbifolds of the E8 lattice VOA by inner automorphisms of order 2 and 3 and by S3, after e8_orbifold.py of an
// earlier Python implementation. g = exp(2 pi i x(0)), x = lambda/m for a lattice vector lambda;
// Z(1, g) = sum_{alpha in E8} e^{2 pi i (x, alpha)} q^{alpha^2/2}/eta^8, Z(g, 1) = sum_{alpha in E8 + x} q^{alpha^2/2}/eta^8
// (E8 unimodular). The E8 sums are exact: E8 = D8 u (D8 + s), D8 sums = half the Z^8 sum plus half the signed one.
#include <algorithm>
#include <cmath>
#include <string>
#include <tuple>
#include <vector>
#include <map>
#include <stdexcept>

#include "charlib/charlib.hpp"

namespace voa::charlib {

namespace {

using V8 = std::vector<Fmpq>;
struct Key {
    Fmpq n, p;  // norm (alpha^2) or alpha^2/2, and (y, alpha) mod 1
    bool operator<(const Key& o) const { return n != o.n ? n < o.n : p < o.p; }
};
using Sum = std::map<Key, Fmpz>;

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }
Fmpq frac(const Fmpq& x) { return x.mod(Fmpq(1)); }

std::vector<V8> e8_roots() {
    std::vector<V8> out;
    for (int i = 0; i < 8; ++i)
        for (int j = i + 1; j < 8; ++j)
            for (int a : {1, -1})
                for (int b : {1, -1}) {
                    V8 v(8);
                    v[static_cast<size_t>(i)] = Fmpq(a);
                    v[static_cast<size_t>(j)] = Fmpq(b);
                    out.push_back(v);
                }
    for (int m = 0; m < 256; ++m) {  // itertools.product((1, -1), repeat=8): first coordinate slowest
        int neg = 0;
        V8 v;
        for (int i = 0; i < 8; ++i) {
            const int s = ((m >> (7 - i)) & 1) ? -1 : 1;
            neg += s < 0;
            v.push_back(Fmpq(s, 2));
        }
        if (neg % 2 == 0) out.push_back(v);
    }
    return out;
}

bool in_e8(const V8& v) {
    const bool ints = std::all_of(v.begin(), v.end(), [](const Fmpq& x) { return is_int(x); });
    const bool halves = std::all_of(v.begin(), v.end(), [](const Fmpq& x) { return fmpz_cmp_ui(fmpq_denref(x.get()), 2) == 0; });
    if (!ints && !halves) return false;
    Fmpq s;
    for (const auto& x : v) s = s + x;
    return is_int(s) && fmpz_is_even(fmpq_numref(s.get()));
}

std::string element_class(const V8& x) {
    static const std::vector<V8> roots = e8_roots();
    long d = 8;
    for (const auto& b : roots) {
        Fmpq s;
        for (size_t i = 0; i < 8; ++i) s = s + x[i] * b[i];
        d += is_int(s);
    }
    long order = 1;
    for (;;) {
        V8 y;
        for (const auto& a : x) y.push_back(Fmpq(order) * a);
        if (in_e8(y)) break;
        ++order;
    }
    static const std::map<std::pair<long, long>, std::string> names = {{{1, 248}, "1A"}, {{2, 136}, "2A"}, {{2, 120}, "2B"}, {{3, 80}, "3A"},
                                                                       {{3, 86}, "3B"},  {{3, 134}, "3C"}, {{3, 92}, "3D"}};
    auto it = names.find({order, d});
    return it != names.end() ? it->second : std::to_string(order) + "?" + std::to_string(d);
}

const std::map<std::string, V8>& class_representatives() {
    static const std::map<std::string, V8> reps = [] {
        std::map<std::string, V8> r;
        const std::vector<std::vector<long>> cands = {{1, 1, 0, 0, 0, 0, 0, 0}, {2, 0, 0, 0, 0, 0, 0, 0}, {1, 1, 1, 1, 0, 0, 0, 0}, {2, 1, 1, 0, 0, 0, 0, 0},
                                                      {1, 1, 1, 1, 1, 1, 0, 0}, {2, 2, 0, 0, 0, 0, 0, 0}, {1, 1, 1, 1, 1, 1, 1, 1}, {2, 1, 1, 1, 1, 0, 0, 0},
                                                      {3, 1, 0, 0, 0, 0, 0, 0}, {2, 2, 1, 1, 0, 0, 0, 0}, {3, 1, 1, 1, 0, 0, 0, 0}, {2, 2, 2, 0, 0, 0, 0, 0}};
        for (long n : {2L, 3L})
            for (const auto& lam : cands) {
                V8 x;
                for (long a : lam) x.push_back(Fmpq(a, n));
                if (in_e8(x)) continue;
                r.emplace(element_class(x), x);  // setdefault: the first representative of a class
            }
        return r;
    }();
    return reps;
}

// sum over m in Z (+1/2) of sign^m e^{2 pi i y v} q^{v^2/2}, v = m (+1/2) + shift: {(v^2, y v mod 1): coefficient}
Sum coordinate_sum(const Fmpq& shift, const Fmpq& y, const Fmpq& depth2, bool half, int sign) {
    Sum out;
    Fmpz fl;
    fmpz_tdiv_q(fl.get(), fmpq_numref(shift.get()), fmpq_denref(shift.get()));
    long lim = static_cast<long>(std::sqrt(fmpq_get_d(depth2.get()))) + std::labs(fmpz_get_si(fl.get())) + 3;
    for (long m = -lim; m <= lim; ++m) {
        const Fmpq v = Fmpq(m) + (half ? Fmpq(1, 2) : Fmpq(0)) + shift;
        const Fmpq nrm = v * v;
        if (depth2 < nrm) continue;
        const Key k{nrm, frac(y * v)};
        const long c = (sign == -1 && (((m % 2) + 2) % 2)) ? -1 : 1;
        fmpz_add_si(out[k].get(), out[k].get(), c);
    }
    return out;
}

Sum convolve(const Sum& a, const Sum& b, const Fmpq& depth2) {
    Sum out;
    for (const auto& [ka, ca] : a)
        for (const auto& [kb, cb] : b) {
            const Fmpq nn = ka.n + kb.n;
            if (depth2 < nn) continue;
            const Key k{nn, frac(ka.p + kb.p)};
            fmpz_addmul(out[k].get(), ca.get(), cb.get());
        }
    for (auto it = out.begin(); it != out.end();) it = fmpz_is_zero(it->second.get()) ? out.erase(it) : std::next(it);
    return out;
}

// {(alpha^2/2, (y, alpha) mod 1): count of alpha in E8 + shift}, alpha^2/2 <= depth
Sum lattice_sum(const V8& shift, const V8& y, long depth) {
    const Fmpq depth2(2 * depth);
    Sum total;
    for (bool half : {false, true})
        for (int sign : {1, -1}) {
            Sum acc;
            acc[{Fmpq(0), Fmpq(0)}] = Fmpz(1);
            for (size_t i = 0; i < 8; ++i) acc = convolve(acc, coordinate_sum(shift[i], y[i], depth2, half, sign), depth2);
            for (const auto& [k, v] : acc) fmpz_add(total[k].get(), total[k].get(), v.get());
        }
    Sum out;
    for (const auto& [k, v] : total) {
        if (!fmpz_is_even(v.get())) throw std::logic_error("odd count in the D8 projection");
        if (fmpz_is_zero(v.get())) continue;
        Fmpz h;
        fmpz_divexact_ui(h.get(), v.get(), 2);
        out[{k.n / Fmpq(2), k.p}] = h;
    }
    return out;
}

Series vacuum_series(int n) {
    Series num(static_cast<size_t>(n));
    for (const auto& [k, c] : lattice_sum(V8(8), V8(8), n - 1)) {
        const long i = fmpz_get_si(fmpq_numref(k.n.get()));
        fmpz_add(num[static_cast<size_t>(i)].get(), num[static_cast<size_t>(i)].get(), c.get());
    }
    return series_mul(num, inv_eta_power(8, n), n);
}

Series twining_series(const V8& x, int n) {
    Series num(static_cast<size_t>(n));
    for (const auto& [k, c] : lattice_sum(V8(8), x, n - 1)) {
        if (!is_int(k.n)) throw std::logic_error("non-integral norm in E8");
        long w2;
        if (k.p.is_zero()) w2 = 2;
        else if (k.p == Fmpq(1, 2)) w2 = -2;
        else if (k.p == Fmpq(1, 3) || k.p == Fmpq(2, 3)) w2 = -1;
        else throw std::invalid_argument("e8 orbifold: only orders 2 and 3");
        fmpz_addmul_si(num[static_cast<size_t>(fmpz_get_si(fmpq_numref(k.n.get())))].get(), c.get(), w2);
    }
    for (auto& v : num) {
        if (!fmpz_is_even(v.get())) throw std::logic_error("twining character is not integral");
        fmpz_divexact_ui(v.get(), v.get(), 2);
    }
    return series_mul(num, inv_eta_power(8, n), n);
}

// {h mod 1: (h, series)} of the L0 classes of the g-twisted module (sorted by h mod 1)
std::map<Fmpq, std::pair<Fmpq, Series>, bool (*)(const Fmpq&, const Fmpq&)> twisted_classes(const V8& x, int n) {
    std::map<Fmpq, std::map<Fmpq, Fmpz, bool (*)(const Fmpq&, const Fmpq&)>, bool (*)(const Fmpq&, const Fmpq&)> classes(
        [](const Fmpq& a, const Fmpq& b) { return a < b; });
    for (const auto& [k, c] : lattice_sum(x, V8(8), n + 1)) {
        auto it = classes.find(frac(k.n));
        if (it == classes.end()) it = classes.emplace(frac(k.n), std::map<Fmpq, Fmpz, bool (*)(const Fmpq&, const Fmpq&)>([](const Fmpq& a, const Fmpq& b) { return a < b; })).first;
        fmpz_add(it->second[k.n].get(), it->second[k.n].get(), c.get());
    }
    std::map<Fmpq, std::pair<Fmpq, Series>, bool (*)(const Fmpq&, const Fmpq&)> out([](const Fmpq& a, const Fmpq& b) { return a < b; });
    for (const auto& [r, terms] : classes) {
        const Fmpq h = terms.begin()->first;
        Series num(static_cast<size_t>(n));
        for (const auto& [nn, c] : terms) {
            const Fmpq kk = nn - h;
            const long ki = fmpz_get_si(fmpq_numref(kk.get()));
            if (ki < n) fmpz_add(num[static_cast<size_t>(ki)].get(), num[static_cast<size_t>(ki)].get(), c.get());
        }
        out.emplace(r, std::make_pair(h, series_mul(num, inv_eta_power(8, n), n)));
    }
    return out;
}

}  // namespace

// The 8 modules of V_E8^{S3} (Python original: e8_orbifold.s3_orbifold): (h, series, label), c = 8.
std::vector<std::tuple<Fmpq, Series, std::string>> e8_s3_modules(const std::string& sigma, const std::string& tau, int n_terms) {
    const auto& reps = class_representatives();
    const V8& xs = reps.at(sigma);
    const V8& xt = reps.at(tau);
    const int n = n_terms + 2;
    const Series Z = vacuum_series(n), Zs = twining_series(xs, n), Zt = twining_series(xt, n);
    std::vector<std::tuple<Fmpq, Series, std::string>> mods;
    auto module = [&](const Series& s, const std::string& lab) {
        int k = 0;
        while (k < static_cast<int>(s.size()) && fmpz_is_zero(s[static_cast<size_t>(k)].get())) ++k;
        if (k + n_terms > static_cast<int>(s.size())) throw std::logic_error("e8_s3: a module starts too deep");
        mods.emplace_back(Fmpq(k), Series(s.begin() + k, s.begin() + k + n_terms), lab);
    };
    Series triv, sign, two;
    for (int i = 0; i < n; ++i) {
        Fmpz a, b, d, t3, s2;
        fmpz_mul_ui(t3.get(), Zt[static_cast<size_t>(i)].get(), 3);
        fmpz_mul_ui(s2.get(), Zs[static_cast<size_t>(i)].get(), 2);
        fmpz_add(a.get(), Z[static_cast<size_t>(i)].get(), t3.get());
        fmpz_add(a.get(), a.get(), s2.get());
        fmpz_sub(b.get(), Z[static_cast<size_t>(i)].get(), t3.get());
        fmpz_add(b.get(), b.get(), s2.get());
        fmpz_sub(d.get(), Z[static_cast<size_t>(i)].get(), Zs[static_cast<size_t>(i)].get());
        if (!fmpz_divisible_si(a.get(), 6) || !fmpz_divisible_si(b.get(), 6) || !fmpz_divisible_si(d.get(), 3))
            throw std::logic_error("S3 projections are not integral");
        fmpz_divexact_si(a.get(), a.get(), 6);
        fmpz_divexact_si(b.get(), b.get(), 6);
        fmpz_divexact_si(d.get(), d.get(), 3);
        triv.push_back(a);
        sign.push_back(b);
        two.push_back(d);
    }
    module(triv, "1,triv");
    module(sign, "1,sign");
    module(two, "1,std");
    for (const auto& [r, hs] : twisted_classes(xs, n)) mods.emplace_back(hs.first, Series(hs.second.begin(), hs.second.begin() + n_terms), "sigma," + r.str());
    for (const auto& [r, hs] : twisted_classes(xt, n)) mods.emplace_back(hs.first, Series(hs.second.begin(), hs.second.begin() + n_terms), "tau," + r.str());
    return mods;
}

}  // namespace voa::charlib
