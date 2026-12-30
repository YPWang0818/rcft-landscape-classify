// The blocks of character_constructions.py and the Potts blocks of c8_constructions.py of an earlier Python
// implementation. Every formula and every ordering follows the Python original, so tables (module order, labels)
// agree with the earlier (Python) charlib; tests/golden/charlib checks it.
#include "charlib/blocks.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <set>
#include <stdexcept>

#include "charlib/lie.hpp"

namespace voa::charlib {

namespace {

long L(const json& j) { return j.get<long>(); }
bool is_int(const Fmpq& q) { return fmpz_is_one(fmpq_denref(q.get())) != 0; }
long as_long(const Fmpq& q) {
    if (!is_int(q)) throw std::logic_error("charlib: expected an integer, got " + q.str());
    return fmpz_get_si(fmpq_numref(q.get()));
}
long isqrt(long x) {
    long r = static_cast<long>(std::sqrt(static_cast<double>(x)));
    while (r * r > x) --r;
    while ((r + 1) * (r + 1) <= x) ++r;
    return r;
}
long pmod(long a, long m) { return ((a % m) + m) % m; }
Series zeros(int n) { return Series(static_cast<size_t>(n)); }
Series partitions(int n) { return inv_eta_power(1, n); }
Series euler_phi(int n) {  // Π (1 - q^k), pentagonal
    Series out = zeros(n);
    if (n > 0) fmpz_one(out[0].get());
    for (long k = 1; (k * (3 * k - 1)) / 2 < n; ++k)
        for (long m : {(k * (3 * k - 1)) / 2, (k * (3 * k + 1)) / 2})
            if (m < n) fmpz_add_si(out[static_cast<size_t>(m)].get(), out[static_cast<size_t>(m)].get(), (k % 2) ? -1 : 1);
    return out;
}
json tup(long a, long b) { return json::array({a, b}); }

// prod_x 2 sin(2 pi x) / prod_y 2 sin(2 pi y) for equally many rationals, exact: 2i sin(2 pi x) = e(x) - e(-x) in the
// cyclotomic field of the denominators (the quantum dimensions of Block::qdim)
core::Cyclo sine_ratio(const std::vector<Fmpq>& xs, const std::vector<Fmpq>& ys) {
    if (xs.size() != ys.size()) throw std::logic_error("charlib: a sine ratio with unequal numbers of factors");
    ulong N = 1;
    for (const auto* v : {&xs, &ys})
        for (const auto& q : *v) N = std::lcm(N, fmpz_get_ui(fmpq_denref(q.get())));
    const auto K = core::CycloField::get(N);
    auto prod = [&](const std::vector<Fmpq>& v) {
        core::Cyclo p(K, 1L);
        for (const auto& q : v) p *= core::Cyclo::root_of_unity(K, q) - core::Cyclo::root_of_unity(K, Fmpq(0) - q);
        return p;
    };
    return prod(xs) / prod(ys);
}
core::Cyclo cyclo_one() { return core::Cyclo(core::CycloField::get(1), 1L); }

// ---------------------------------------------------------------- affine
std::vector<std::vector<long>> ext_auts(const std::string& family, int r) {
    std::vector<long> ident(static_cast<size_t>(r + 1));
    std::iota(ident.begin(), ident.end(), 0);
    std::vector<std::vector<long>> gens;
    if (family == "A") {
        std::vector<long> g(static_cast<size_t>(r + 1));
        for (int i = 0; i <= r; ++i) g[static_cast<size_t>(i)] = (i + 1) % (r + 1);
        gens.push_back(g);
    } else if (family == "B") {
        auto g = ident;
        g[0] = 1;
        g[1] = 0;
        gens.push_back(g);
    } else if (family == "C") {
        std::vector<long> g(static_cast<size_t>(r + 1));
        for (int i = 0; i <= r; ++i) g[static_cast<size_t>(i)] = r - i;
        gens.push_back(g);
    } else if (family == "D") {
        auto v = ident;
        v[0] = 1; v[1] = 0; v[static_cast<size_t>(r - 1)] = r; v[static_cast<size_t>(r)] = r - 1;
        gens.push_back(v);
        auto s = ident;
        for (int i = 2; i < r - 1; ++i) s[static_cast<size_t>(i)] = r - i;
        if (r % 2 == 0) {
            s[0] = r; s[static_cast<size_t>(r)] = 0; s[1] = r - 1; s[static_cast<size_t>(r - 1)] = 1;
        } else {
            s[0] = r; s[static_cast<size_t>(r)] = 1; s[1] = r - 1; s[static_cast<size_t>(r - 1)] = 0;
        }
        gens.push_back(s);
    } else if (family == "E6") {
        auto g = ident;
        for (auto [a, b] : std::vector<std::pair<int, int>>{{1, 6}, {6, 0}, {0, 1}, {3, 5}, {5, 2}, {2, 3}}) g[static_cast<size_t>(a)] = b;
        gens.push_back(g);
    } else if (family == "E7") {
        auto g = ident;
        for (auto [a, b] : std::vector<std::pair<int, int>>{{0, 7}, {7, 0}, {1, 6}, {6, 1}, {3, 5}, {5, 3}}) g[static_cast<size_t>(a)] = b;
        gens.push_back(g);
    }
    std::set<std::vector<long>> group{ident};
    std::vector<std::vector<long>> frontier{ident};
    while (!frontier.empty()) {
        std::vector<std::vector<long>> nxt;
        for (const auto& x : frontier)
            for (const auto& g : gens) {
                std::vector<long> y(static_cast<size_t>(r + 1));
                for (int i = 0; i <= r; ++i) y[static_cast<size_t>(i)] = g[static_cast<size_t>(x[static_cast<size_t>(i)])];
                if (group.insert(y).second) nxt.push_back(y);
            }
        frontier = std::move(nxt);
    }
    return {group.begin(), group.end()};  // sorted
}

class Affine : public Block {
public:
    Affine(std::string g, long k) : g_(std::move(g)), k_(k), rd_(root_data(g_)) {
        key = g_ + "," + std::to_string(k);
        c = central_charge(rd_, k);
        for (const auto& lam : level_weights(rd_, k)) labels_.push_back(lam);
        const std::string fam = (g_ == "G2" || g_ == "F4" || g_[0] == 'E') ? g_ : g_.substr(0, 1);
        if (fam == "A" || fam == "B" || fam == "C" || fam == "D" || fam == "E6" || fam == "E7") auts_ = ext_auts(fam, rd_.rank);
        else {
            std::vector<long> id(static_cast<size_t>(rd_.rank + 1));
            std::iota(id.begin(), id.end(), 0);
            auts_ = {id};
        }
        series_name_ = fam.size() == 1 ? fam : "";
    }
    std::vector<json> labels() const override {
        std::vector<json> o;
        for (const auto& l : labels_) o.emplace_back(l);
        return o;
    }
    Fmpq h(const json& lab) const override { return conformal_weight(rd_, lab.get<std::vector<long>>(), k_); }
    json act(const json& J, const json& lab) const override {
        const json vac = json(std::vector<long>(static_cast<size_t>(rd_.rank), 0));
        for (const auto& s : auts_)
            if (apply(s, vac) == J) return apply(s, lab);
        throw std::invalid_argument(key + ": " + J.dump() + " is not a simple current");
    }
    // Kac-Peterson: S_{lam,0} / S_{0,0} = prod_{alpha > 0} sin(pi (lam + rho, alpha) / (k + h^v)) / sin(pi (rho, alpha) / (k + h^v))
    std::optional<core::Cyclo> qdim(const json& lab) const override {
        const auto lam = rd_.weight(lab.get<std::vector<long>>());
        std::vector<Fmpq> lr(lam.size());
        for (size_t i = 0; i < lam.size(); ++i) lr[i] = lam[i] + rd_.rho[i];
        const Fmpq den(2 * (k_ + rd_.h_dual));
        std::vector<Fmpq> xs, ys;
        for (const auto& a : rd_.pos_roots) {
            std::vector<Fmpq> av;
            for (long x : a) av.emplace_back(x);
            xs.push_back(rd_.inner(lr, av) / den);
            ys.push_back(rd_.inner(rd_.rho, av) / den);
        }
        return sine_ratio(xs, ys);
    }
    json conj(const json& lab) const override {
        auto l = lab.get<std::vector<long>>();
        if (series_name_ == "A") std::reverse(l.begin(), l.end());
        else if (series_name_ == "D" && rd_.rank % 2 == 1) std::swap(l[l.size() - 1], l[l.size() - 2]);
        else if (g_ == "E6") l = {l[5], l[1], l[4], l[3], l[2], l[0]};
        return l;
    }

protected:
    Series series_impl(const json& lab, int n) const override { return affine_series(g_, lab.get<std::vector<long>>(), k_, n); }

private:
    json apply(const std::vector<long>& sigma, const json& lab) const {
        const auto l = lab.get<std::vector<long>>();
        std::vector<long> ext{k_};
        for (size_t i = 0; i < l.size(); ++i) ext[0] -= rd_.comarks[i] * l[i];
        ext.insert(ext.end(), l.begin(), l.end());
        std::vector<long> nw(ext.size());
        for (size_t i = 0; i < ext.size(); ++i) nw[static_cast<size_t>(sigma[i])] = ext[i];
        return std::vector<long>(nw.begin() + 1, nw.end());
    }
    std::string g_, series_name_;
    long k_;
    const RootData& rd_;
    std::vector<std::vector<long>> labels_;
    std::vector<std::vector<long>> auts_;
};

// ---------------------------------------------------------------- minimal models
class Minimal : public Block {
public:
    Minimal(long p, long pp) : p_(p), pp_(pp) {
        if (!(p > pp) || std::gcd(p, pp) != 1) throw std::invalid_argument("M(p,p'): need p > p' coprime");
        key = "M(" + std::to_string(p) + "," + std::to_string(pp) + ")";
        c = Fmpq(1) - Fmpq(6 * (p - pp) * (p - pp), p * pp);
        std::set<std::pair<long, long>> s;
        for (long r = 1; r < pp; ++r)
            for (long t = 1; t < p; ++t) s.insert(canon(r, t));
        for (auto [r, t] : s) labels_.push_back(tup(r, t));
    }
    std::pair<long, long> canon(long r, long s) const { return std::min(std::make_pair(r, s), std::make_pair(pp_ - r, p_ - s)); }
    std::vector<json> labels() const override { return labels_; }
    Fmpq h(const json& lab) const override {
        const auto [r, s] = canon(L(lab[0]), L(lab[1]));
        const long a = p_ * r - pp_ * s;
        return Fmpq(a * a - (p_ - pp_) * (p_ - pp_), 4 * p_ * pp_);
    }
    json act(const json& J, const json& lab) const override {
        const auto j = canon(L(J[0]), L(J[1]));
        const auto [r, s] = canon(L(lab[0]), L(lab[1]));
        if (j == canon(1, 1)) return tup(r, s);
        if (j != canon(pp_ - 1, 1)) throw std::invalid_argument(key + ": " + J.dump() + " is not a simple current");
        const auto o = canon(pp_ - r, s);
        return tup(o.first, o.second);
    }
    // the unitary models (p = p' + 1): S_{(r,s),(1,1)} / S_{(1,1),(1,1)} =
    //   (-1)^{r+s} sin(pi p r / p') sin(pi p' s / p) / (sin(pi p / p') sin(pi p' / p)),   1 <= r < p', 1 <= s < p
    std::optional<core::Cyclo> qdim(const json& lab) const override {
        if (p_ - pp_ != 1) return std::nullopt;
        const long r = L(lab[0]), s = L(lab[1]);
        Fmpq x1(p_ * r, 2 * pp_);
        if ((r + s) % 2) x1 = Fmpq(0) - x1;
        return sine_ratio({x1, Fmpq(pp_ * s, 2 * p_)}, {Fmpq(p_, 2 * pp_), Fmpq(pp_, 2 * p_)});
    }

protected:
    Series series_impl(const json& lab, int n) const override {
        const auto [r, s] = canon(L(lab[0]), L(lab[1]));
        const Fmpq h0 = h(lab);
        Series num = zeros(n);
        const long bound = isqrt(4 * p_ * pp_ * (n + 1)) / (2 * p_ * pp_) + 2;
        for (long k = -bound; k <= bound; ++k)
            for (auto [sign, x] : {std::make_pair(1L, 2 * p_ * pp_ * k + p_ * r - pp_ * s), std::make_pair(-1L, 2 * p_ * pp_ * k + p_ * r + pp_ * s)}) {
                const Fmpq e = Fmpq(x * x - (p_ - pp_) * (p_ - pp_), 4 * p_ * pp_) - h0;
                const long ei = as_long(e);
                if (ei >= 0 && ei < n) fmpz_add_si(num[static_cast<size_t>(ei)].get(), num[static_cast<size_t>(ei)].get(), sign);
            }
        return series_mul(num, partitions(n), n);
    }

private:
    long p_, pp_;
    std::vector<json> labels_;
};

// ---------------------------------------------------------------- rank-one lattices
class U1 : public Block {
public:
    explicit U1(long two_N) {
        if (two_N % 2 || two_N <= 0) throw std::invalid_argument("U1(2N) needs an even 2N");
        N_ = two_N / 2;
        key = "U1(" + std::to_string(2 * N_) + ")";
        c = Fmpq(1);
    }
    long rep(long a) const {
        a = pmod(a, 2 * N_);
        return a <= N_ ? a : a - 2 * N_;
    }
    std::vector<json> labels() const override {
        std::vector<json> o;
        for (long a = 0; a < 2 * N_; ++a) o.emplace_back(a);
        return o;
    }
    Fmpq h(const json& lab) const override {
        const long a = rep(L(lab));
        return Fmpq(a * a, 4 * N_);
    }
    json act(const json& J, const json& lab) const override { return pmod(L(lab) + L(J), 2 * N_); }
    json conj(const json& lab) const override { return pmod(-L(lab), 2 * N_); }
    std::optional<core::Cyclo> qdim(const json&) const override { return cyclo_one(); }  // a lattice VOA: every module is a simple current

protected:
    Series series_impl(const json& lab, int n) const override {
        const long a0 = rep(L(lab));
        Series num = zeros(n);
        const long bound = isqrt(4 * N_ * (n + 1)) / (2 * N_) + 2;
        for (long m = -bound; m <= bound; ++m) {
            const long x = a0 + 2 * N_ * m;
            const Fmpq e = Fmpq(x * x - a0 * a0, 4 * N_);
            const long ei = as_long(e);
            if (ei >= 0 && ei < n) fmpz_add_ui(num[static_cast<size_t>(ei)].get(), num[static_cast<size_t>(ei)].get(), 1);
        }
        return series_mul(num, partitions(n), n);
    }

private:
    long N_;
};

class U1Plus : public Block {
public:
    explicit U1Plus(long two_N) : u1_(two_N) {
        if (two_N % 2 || two_N < 4) throw std::invalid_argument("U1+(2N) needs an even 2N >= 4");
        N_ = two_N / 2;
        key = "U1+(" + std::to_string(2 * N_) + ")";
        c = Fmpq(1);
    }
    std::vector<json> labels() const override {
        std::vector<json> o{"0+", "0-"};
        for (long r = 1; r < N_; ++r) o.emplace_back("r" + std::to_string(r));
        for (const char* s : {"N+", "N-", "T1+", "T1-", "T2+", "T2-"}) o.emplace_back(s);
        return o;
    }
    Fmpq h(const json& lab) const override {
        const std::string s = lab.get<std::string>();
        if (s == "0+") return Fmpq(0);
        if (s == "0-") return Fmpq(1);
        if (s[0] == 'r') {
            const long r = std::stol(s.substr(1));
            return Fmpq(r * r, 4 * N_);
        }
        if (s[0] == 'N') return Fmpq(N_, 4);
        return s.back() == '+' ? Fmpq(1, 16) : Fmpq(9, 16);
    }

protected:
    Series series_impl(const json& lab, int n) const override {
        const std::string s = lab.get<std::string>();
        if (s[0] == 'r') return u1_.series(std::stol(s.substr(1)), n);
        if (s[0] == 'N') {
            Series t = u1_.series(N_, n);
            for (auto& x : t) {
                if (!fmpz_is_even(x.get())) throw std::logic_error("U1+: odd N-sector coefficient");
                fmpz_divexact_ui(x.get(), x.get(), 2);
            }
            return t;
        }
        if (s[0] == '0') {
            const int m = n + 1;
            const Series th = u1_.series(0, m);
            std::vector<Fmpz> p(static_cast<size_t>(m));
            fmpz_one(p[0].get());
            for (int k = 1; k < m; ++k) {
                for (int t = m - 1; t >= k; --t) fmpz_sub(p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t - k)].get());
                for (int t = 2 * k; t < m; ++t) fmpz_add(p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t - 2 * k)].get());
            }
            Series half(static_cast<size_t>(m));
            for (int i = 0; i < m; ++i) {
                if (s == "0+") fmpz_add(half[static_cast<size_t>(i)].get(), th[static_cast<size_t>(i)].get(), p[static_cast<size_t>(i)].get());
                else fmpz_sub(half[static_cast<size_t>(i)].get(), th[static_cast<size_t>(i)].get(), p[static_cast<size_t>(i)].get());
                if (!fmpz_is_even(half[static_cast<size_t>(i)].get())) throw std::logic_error("U1+: odd untwisted coefficient");
                fmpz_divexact_ui(half[static_cast<size_t>(i)].get(), half[static_cast<size_t>(i)].get(), 2);
            }
            return s == "0+" ? Series(half.begin(), half.begin() + n) : Series(half.begin() + 1, half.begin() + 1 + n);
        }
        const int m = 2 * n + 2;
        std::vector<Fmpz> t(static_cast<size_t>(m));
        fmpz_one(t[0].get());
        for (int k = 1; k < m; k += 2)
            for (int i = k; i < m; ++i) fmpz_add(t[static_cast<size_t>(i)].get(), t[static_cast<size_t>(i)].get(), t[static_cast<size_t>(i - k)].get());
        Series out;
        for (int i = 0; i < n; ++i) out.push_back(t[static_cast<size_t>(2 * i + (s.back() == '+' ? 0 : 1))]);
        return out;
    }

private:
    U1 u1_;
    long N_;
};

// ---------------------------------------------------------------- free fermions
class FermionSO : public Block {
public:
    explicit FermionSO(long nf) : nf_(nf) {
        key = "SO(" + std::to_string(nf) + ")_1";
        c = Fmpq(nf, 2);
    }
    std::vector<json> labels() const override {
        if (nf_ % 2 == 0) return {"O", "V", "S", "C"};
        return {"O", "V", "S"};
    }
    Fmpq h(const json& lab) const override {
        const std::string s = lab.get<std::string>();
        if (s == "O") return Fmpq(0);
        if (s == "V") return Fmpq(1, 2);
        return Fmpq(nf_, 16);
    }
    json act(const json& J, const json& lab) const override {
        const bool ev = nf_ % 2 == 0;
        std::map<std::string, std::map<std::string, std::string>> t;
        t["O"] = {{"O", "O"}, {"V", "V"}, {"S", "S"}, {"C", "C"}};
        t["V"] = {{"O", "V"}, {"V", "O"}, {"S", ev ? "C" : "S"}, {"C", "S"}};
        if (ev && nf_ % 4 == 0) {
            t["S"] = {{"O", "S"}, {"S", "O"}, {"V", "C"}, {"C", "V"}};
            t["C"] = {{"O", "C"}, {"C", "O"}, {"V", "S"}, {"S", "V"}};
        } else if (ev) {
            t["S"] = {{"O", "S"}, {"S", "V"}, {"V", "C"}, {"C", "O"}};
            t["C"] = {{"O", "C"}, {"C", "V"}, {"V", "S"}, {"S", "O"}};
        }
        const auto it = t.find(J.get<std::string>());
        if (it == t.end()) throw std::invalid_argument(key + ": " + J.dump() + " is not a simple current");
        return it->second.at(lab.get<std::string>());
    }
    json conj(const json& lab) const override {
        const std::string s = lab.get<std::string>();
        if (nf_ % 4 == 2 && (s == "S" || s == "C")) return s == "S" ? "C" : "S";
        return lab;
    }
    // O, V and, for even n, S, C are simple currents (D_r,1 is a lattice VOA). For odd n the spinor is the module of the
    // same name of B_r,1 (n = 2r + 1 >= 5), A1,2 (n = 3) or M(4,3) (n = 1), whose formula is used (lib/charlib/naming.cpp, block_atoms)
    std::optional<core::Cyclo> qdim(const json& lab) const override {
        const std::string s = lab.get<std::string>();
        if (s == "O" || s == "V" || nf_ % 2 == 0) return cyclo_one();
        if (nf_ == 1) return block("M(4,3)").qdim(tup(1, 2));
        if (nf_ == 3) return block("A1,2").qdim(json::array({1}));
        std::vector<long> w(static_cast<size_t>(nf_ / 2), 0);
        w.back() = 1;
        return block("B" + std::to_string(nf_ / 2) + ",1").qdim(json(w));
    }

protected:
    Series series_impl(const json& lab, int n) const override {
        const std::string s = lab.get<std::string>();
        auto binom = [](long a, long b) {
            Fmpz r;
            fmpz_bin_uiui(r.get(), static_cast<ulong>(a), static_cast<ulong>(b));
            return r;
        };
        if (s == "O" || s == "V") {
            const int m = 2 * n + 2;
            Series ns = zeros(m), nst = zeros(m);
            fmpz_one(ns[0].get());
            fmpz_one(nst[0].get());
            for (int r2 = 1; r2 < m; r2 += 2) {
                Series f = zeros(m), g = zeros(m);
                for (long k = 0; k <= nf_; ++k)
                    if (k * r2 < m) {
                        f[static_cast<size_t>(k * r2)] = binom(nf_, k);
                        g[static_cast<size_t>(k * r2)] = binom(nf_, k);
                        if (k % 2) fmpz_neg(g[static_cast<size_t>(k * r2)].get(), g[static_cast<size_t>(k * r2)].get());
                    }
                ns = series_mul(ns, f, m);
                nst = series_mul(nst, g, m);
            }
            const int off = s == "O" ? 0 : 1;
            Series out;
            for (int i = 0; i < n; ++i) {
                Fmpz v;
                if (s == "O") fmpz_add(v.get(), ns[static_cast<size_t>(2 * i + off)].get(), nst[static_cast<size_t>(2 * i + off)].get());
                else fmpz_sub(v.get(), ns[static_cast<size_t>(2 * i + off)].get(), nst[static_cast<size_t>(2 * i + off)].get());
                fmpz_fdiv_q_2exp(v.get(), v.get(), 1);
                out.push_back(v);
            }
            return out;
        }
        Series r = zeros(n);
        if (n > 0) fmpz_one(r[0].get());
        for (int k = 1; k < n; ++k) {
            Series f = zeros(n);
            for (long j = 0; j <= nf_; ++j)
                if (j * k < n) f[static_cast<size_t>(j * k)] = binom(nf_, j);
            r = series_mul(r, f, n);
        }
        long e = nf_ / 2;
        if (nf_ % 2 == 0) e -= 1;
        for (auto& x : r) fmpz_mul_2exp(x.get(), x.get(), static_cast<ulong>(e));
        return r;
    }

private:
    long nf_;
};

// ---------------------------------------------------------------- parafermions

std::map<long, Fmpz> poly_mul(const std::map<long, Fmpz>& a, const std::map<long, Fmpz>& b) {
    std::map<long, Fmpz> out;
    for (const auto& [i, x] : a)
        for (const auto& [j, y] : b) fmpz_addmul(out[i + j].get(), x.get(), y.get());
    for (auto it = out.begin(); it != out.end();) it = fmpz_is_zero(it->second.get()) ? out.erase(it) : std::next(it);
    return out;
}

std::map<long, std::map<long, Fmpz>> theta_diff(long mu, long K, int n, const Fmpq& base) {
    std::map<long, std::map<long, Fmpz>> out;
    const long bound = isqrt(4 * K * (n + 4)) / (2 * K) + 2;
    for (long m = -bound; m <= bound; ++m)
        for (auto [sign, mm] : {std::make_pair(1L, mu), std::make_pair(-1L, -mu)}) {
            const long x = 2 * K * m + mm;
            const long e = as_long(Fmpq(x * x, 4 * K) - base);
            if (e >= 0 && e < n) fmpz_add_si(out[e][x].get(), out[e][x].get(), sign);
        }
    return out;
}

Refined su2_refined_impl(long k, long j2, int n) {
    const long K = k + 2;
    auto num = theta_diff(j2 + 1, K, n, Fmpq((j2 + 1) * (j2 + 1), 4 * K));
    auto den = theta_diff(1, 2, n, Fmpq(1, 8));
    Refined chi;
    for (int i = 0; i < n; ++i) {
        std::map<long, Fmpz> rest = num[i];
        for (int j = 1; j <= i; ++j) {
            if (den[j].empty() || chi[static_cast<size_t>(i - j)].empty()) continue;
            for (const auto& [kk, v] : poly_mul(den[j], chi[static_cast<size_t>(i - j)])) fmpz_sub(rest[kk].get(), rest[kk].get(), v.get());
        }
        for (auto it = rest.begin(); it != rest.end();) it = fmpz_is_zero(it->second.get()) ? rest.erase(it) : std::next(it);
        std::map<long, Fmpz> c;
        while (!rest.empty()) {  // divide by y - 1/y
            auto top = std::prev(rest.end());
            const long t = top->first;
            Fmpz v = top->second;
            rest.erase(top);
            c[t - 1] = v;
            fmpz_add(rest[t - 2].get(), rest[t - 2].get(), v.get());
            if (fmpz_is_zero(rest[t - 2].get())) rest.erase(t - 2);
            if (!rest.empty() && rest.begin()->first < -(4 * K * (n + 4))) throw std::logic_error("refined division did not terminate");
        }
        chi.push_back(std::move(c));
    }
    if (n > 0) {
        bool ok = static_cast<long>(chi[0].size()) == j2 + 1;
        for (long m = -j2; m <= j2 && ok; m += 2) ok = chi[0].count(m) && fmpz_is_one(chi[0].at(m).get());
        if (!ok) throw std::logic_error("SU(2)_k refined character: wrong top space");
    }
    return chi;
}

class Parafermion : public Block {
public:
    explicit Parafermion(long k) : k_(k) {
        key = "PF" + std::to_string(k);
        c = Fmpq(2 * (k - 1), k + 2);
        std::set<std::pair<long, long>> labs;
        for (long j2 = 0; j2 <= k; ++j2)
            for (long m = 0; m < 2 * k; ++m)
                if ((m - j2) % 2 == 0) labs.insert(canon(j2, m));
        for (auto [a, b] : labs) labels_.push_back(tup(a, b));
    }
    std::pair<long, long> canon(long j2, long m) const {
        return std::min(std::make_pair(j2, pmod(m, 2 * k_)), std::make_pair(k_ - j2, pmod(m + k_, 2 * k_)));
    }
    std::pair<long, long> rep(const json& lab) const {
        const auto [j2, m] = canon(L(lab[0]), L(lab[1]));
        for (auto [a, b] : {std::make_pair(j2, m), std::make_pair(k_ - j2, m + k_)})
            for (long t = -2; t <= 2; ++t) {
                const long mm = b + 2 * k_ * t;
                if (std::labs(mm) <= a) return {a, mm};
            }
        throw std::invalid_argument(key + ": no representative for " + lab.dump());
    }
    std::vector<json> labels() const override { return labels_; }
    Fmpq h(const json& lab) const override {
        const auto [j2, m] = rep(lab);
        return Fmpq(j2 * (j2 + 2), 4 * (k_ + 2)) - Fmpq(m * m, 4 * k_);
    }
    json act(const json& J, const json& lab) const override {
        const auto j = canon(L(J[0]), L(J[1]));
        long shift;
        if (j.first == 0) shift = j.second;
        else if (j.first == k_) shift = j.second - k_;
        else throw std::invalid_argument(key + ": " + J.dump() + " is not a simple current");
        const auto [j2, m] = canon(L(lab[0]), L(lab[1]));
        const auto o = canon(j2, m + shift);
        return tup(o.first, o.second);
    }
    json conj(const json& lab) const override {
        const auto [j2, m] = canon(L(lab[0]), L(lab[1]));
        const auto o = canon(j2, -m);
        return tup(o.first, o.second);
    }
    // the quantum dimension of the su(2)_k module of spin j2/2: sin(pi (j2 + 1) / (k + 2)) / sin(pi / (k + 2))
    std::optional<core::Cyclo> qdim(const json& lab) const override {
        const long j2 = canon(L(lab[0]), L(lab[1])).first;
        return sine_ratio({Fmpq(j2 + 1, 2 * (k_ + 2))}, {Fmpq(1, 2 * (k_ + 2))});
    }

protected:
    Series series_impl(const json& lab, int n) const override {
        const auto [j2, m] = rep(lab);
        const Refined ref = su2_refined_impl(k_, j2, n);
        Series a = zeros(n);
        for (int i = 0; i < n; ++i) {
            const auto it = ref[static_cast<size_t>(i)].find(m);
            if (it != ref[static_cast<size_t>(i)].end()) a[static_cast<size_t>(i)] = it->second;
        }
        Series out = series_mul(a, euler_phi(n), n);
        if (n > 0 && !fmpz_is_one(out[0].get())) throw std::logic_error(key + ": leading coefficient is not 1");
        return out;
    }

private:
    long k_;
    std::vector<json> labels_;
};

// ---------------------------------------------------------------- Potts-type D extensions
class Potts : public Block {
public:
    explicit Potts(long p) : min_(p, p - 1) {
        key = p == 6 ? "Potts3" : "TriPotts3";
        c = min_.c;
        if (p == 6) orbits_ = {{{tup(1, 1), tup(4, 1)}, tup(1, 3)}, {{tup(2, 1), tup(3, 1)}, tup(2, 3)}};
        else orbits_ = {{{tup(1, 1), tup(5, 1)}, tup(3, 1)}, {{tup(1, 2), tup(5, 2)}, tup(3, 2)}, {{tup(1, 3), tup(5, 3)}, tup(3, 3)}};
    }
    std::vector<json> labels() const override {
        std::vector<json> o;
        for (long a = 0; a < static_cast<long>(orbits_.size()); ++a)
            for (long j = 0; j < 3; ++j) o.push_back(tup(a, j));
        return o;
    }
    Fmpq h(const json& lab) const override {
        const auto& [pair, fixed] = orbits_[static_cast<size_t>(L(lab[0]))];
        if (L(lab[1]) != 0) return min_.h(fixed);
        return std::min(min_.h(pair[0]), min_.h(pair[1]));
    }
    json act(const json& J, const json& lab) const override {
        if (L(J[0]) != 0) throw std::invalid_argument(key + ": " + J.dump() + " is not a simple current");
        return tup(L(lab[0]), pmod(L(lab[1]) + L(J[1]), 3));
    }
    json conj(const json& lab) const override { return tup(L(lab[0]), pmod(-L(lab[1]), 3)); }
    // an orbit of the current of the minimal model has the dimension of its members; a fixed point splits in two halves
    std::optional<core::Cyclo> qdim(const json& lab) const override {
        const auto& [pair, fixed] = orbits_[static_cast<size_t>(L(lab[0]))];
        if (L(lab[1]) == 0) return min_.qdim(pair[0]);
        const auto d = min_.qdim(fixed);
        return *d / core::Cyclo(d->field(), 2L);
    }

protected:
    Series series_impl(const json& lab, int n) const override {
        const auto& [pair, fixed] = orbits_[static_cast<size_t>(L(lab[0]))];
        if (L(lab[1]) != 0) return min_.series(fixed, n);
        const Fmpq h0 = h(lab);
        Series out = zeros(n);
        for (const auto& x : pair) {
            const long k = as_long(min_.h(x) - h0);
            const Series s = min_.series(x, n);
            for (int i = 0; i + k < n; ++i) fmpz_add(out[static_cast<size_t>(i + k)].get(), out[static_cast<size_t>(i + k)].get(), s[static_cast<size_t>(i)].get());
        }
        return out;
    }

private:
    Minimal min_;
    std::vector<std::pair<std::vector<json>, json>> orbits_;
};

std::unique_ptr<Block> make_block(const std::string& key) {
    std::string s;
    for (char ch : key)
        if (ch != ' ') s += ch;
    auto inner = [&](size_t a, size_t b) { return s.substr(a, s.size() - a - b); };
    if (s == "Ising") return std::make_unique<Minimal>(4, 3);
    if (s == "Potts3") return std::make_unique<Potts>(6);
    if (s == "TriPotts3") return std::make_unique<Potts>(7);
    if (s.rfind("M(", 0) == 0) {
        const std::string in = inner(2, 1);
        const size_t comma = in.find(',');
        return std::make_unique<Minimal>(std::stol(in.substr(0, comma)), std::stol(in.substr(comma + 1)));
    }
    if (s.rfind("U1+(", 0) == 0) return std::make_unique<U1Plus>(std::stol(inner(4, 1)));
    if (s.rfind("U1(", 0) == 0) return std::make_unique<U1>(std::stol(inner(3, 1)));
    if (s.rfind("SO(", 0) == 0 && s.size() > 3 && s.substr(s.size() - 3) == ")_1") return std::make_unique<FermionSO>(std::stol(inner(3, 3)));
    if (s.rfind("PF", 0) == 0) return std::make_unique<Parafermion>(std::stol(s.substr(2)));
    const size_t comma = s.find(',');
    if (comma == std::string::npos) throw std::invalid_argument("charlib: unknown block key '" + key + "'");
    return std::make_unique<Affine>(s.substr(0, comma), std::stol(s.substr(comma + 1)));
}

}  // namespace

// ---------------------------------------------------------------- Block
json Block::act(const json& J, const json&) const {
    throw std::invalid_argument(key + ": no simple-current action (" + J.dump() + ")");
}

std::optional<core::Cyclo> Block::qdim(const json&) const { return std::nullopt; }

int Block::invertible(const json& lab) const {
    const auto d = qdim(lab);
    return d ? (d->is_one() ? 1 : 0) : -1;
}

std::optional<core::Cyclo> global_dimension2(const Block& b) {
    std::optional<core::Cyclo> sum;
    for (const auto& lab : b.labels()) {
        const auto d = b.qdim(lab);
        if (!d) return std::nullopt;
        const core::Cyclo d2 = *d * *d;
        if (!sum) {
            sum = d2;
            continue;
        }
        const auto K = core::common_field(sum->field(), d2.field());
        sum = sum->lift(K) + d2.lift(K);
    }
    return sum;
}

json Block::vacuum() const {
    const auto labs = labels();
    const json* best = nullptr;
    Fmpq bh;
    std::string bs;
    for (const auto& l : labs) {
        const Fmpq hl = h(l);
        const std::string sl = py_str(l);
        if (!best || hl < bh || (hl == bh && sl < bs)) {
            best = &l;
            bh = hl;
            bs = sl;
        }
    }
    return *best;
}

Series Block::series(const json& lab, int n) const {
    const std::string k = lab.dump();
    {
        std::lock_guard<std::mutex> lk(mu_);
        const auto it = cache_.find(k);
        if (it != cache_.end() && static_cast<int>(it->second.size()) >= n) return Series(it->second.begin(), it->second.begin() + n);
    }
    const int m = std::max(n, 8);
    Series s = series_impl(lab, m);
    if (static_cast<int>(s.size()) != m) throw std::logic_error(key + ": series of the wrong length");
    std::lock_guard<std::mutex> lk(mu_);
    cache_[k] = s;
    return Series(s.begin(), s.begin() + n);
}

namespace {
std::mutex& registry_mu() {
    static std::mutex mu;
    return mu;
}
std::map<std::string, std::unique_ptr<Block>>& registry_blocks() {
    static std::map<std::string, std::unique_ptr<Block>> reg;
    return reg;
}
}  // namespace

const Block& block(const std::string& key) {
    std::lock_guard<std::mutex> lk(registry_mu());
    auto& reg = registry_blocks();
    auto it = reg.find(key);
    if (it == reg.end()) it = reg.emplace(key, make_block(key)).first;
    return *it->second;
}

const Block& register_block(std::unique_ptr<Block> b) {
    std::lock_guard<std::mutex> lk(registry_mu());
    auto& reg = registry_blocks();
    const std::string k = b->key;
    auto it = reg.find(k);
    if (it == reg.end()) it = reg.emplace(k, std::move(b)).first;
    return *it->second;
}

Refined su2_refined(long k, long j2, int n) { return su2_refined_impl(k, j2, n); }

std::string py_str(const json& x) {
    if (x.is_array()) {
        std::string s = "(";
        for (size_t i = 0; i < x.size(); ++i) {
            if (i) s += ", ";
            s += py_str(x[i]);
        }
        if (x.size() == 1) s += ",";
        return s + ")";
    }
    if (x.is_string()) return "'" + x.get<std::string>() + "'";
    if (x.is_number_integer()) return std::to_string(x.get<long>());
    if (x.is_null()) return "None";
    throw std::invalid_argument("py_str: unsupported label " + x.dump());
}

// ---------------------------------------------------------------- simple-current extensions
std::vector<ExtModule> simple_current_extension(const std::vector<std::string>& keys, const std::vector<json>& generators, int n) {
    std::vector<const Block*> bl;
    for (const auto& k : keys) bl.push_back(&block(k));
    const size_t S = bl.size();
    auto act_t = [&](const json& J, const json& labs) {
        json o = json::array();
        for (size_t i = 0; i < S; ++i) o.push_back(bl[i]->act(J[i], labs[i]));
        return o;
    };
    auto h_t = [&](const json& labs) {
        Fmpq h;
        for (size_t i = 0; i < S; ++i) h = h + bl[i]->h(labs[i]);
        return h;
    };
    auto by_str = [](std::vector<json>& v) {
        std::sort(v.begin(), v.end(), [](const json& a, const json& b) { return py_str(a) < py_str(b); });
    };
    json vac = json::array();
    for (auto* b : bl) vac.push_back(b->vacuum());
    std::vector<json> gens = generators;
    if (gens.empty()) gens.push_back(vac);
    // the current group
    std::set<std::string> gseen{vac.dump()};
    std::vector<json> G{vac}, frontier{vac};
    while (!frontier.empty()) {
        std::vector<json> nxt;
        for (const auto& g : frontier)
            for (const auto& J : gens) {
                json x = act_t(J, g);
                if (gseen.insert(x.dump()).second) {
                    G.push_back(x);
                    nxt.push_back(x);
                }
            }
        frontier = std::move(nxt);
    }
    by_str(G);
    for (const auto& J : G)
        if (!is_int(h_t(J))) throw std::invalid_argument("simple current " + J.dump() + " has non-integer weight");
    // the pool: itertools.product of the block labels (first slot slowest)
    std::vector<std::vector<json>> L(S);
    for (size_t i = 0; i < S; ++i) L[i] = bl[i]->labels();
    std::set<std::string> seen;
    std::vector<ExtModule> out;
    std::vector<size_t> idx(S, 0);
    bool done = false;
    for (size_t i = 0; i < S; ++i) done = done || L[i].empty();
    while (!done) {
        json labs = json::array();
        for (size_t i = 0; i < S; ++i) labs.push_back(L[i][idx[i]]);
        if (!seen.count(labs.dump())) {
            std::set<std::string> os;
            std::vector<json> orbit;
            for (const auto& J : G) {
                json x = act_t(J, labs);
                if (os.insert(x.dump()).second) orbit.push_back(x);
            }
            by_str(orbit);
            for (const auto& o : orbit) seen.insert(o.dump());
            const Fmpq hM = h_t(labs);
            bool local = true;
            for (const auto& J : G) local = local && is_int(h_t(J) + hM - h_t(act_t(J, labs)));
            if (local) {
                ExtModule m;
                m.orbit = orbit;
                m.stab = static_cast<int>(G.size() / orbit.size());
                std::vector<Fmpq> hs;
                for (const auto& o : orbit) hs.push_back(h_t(o));
                m.h = *std::min_element(hs.begin(), hs.end(), [](const Fmpq& a, const Fmpq& b) { return a < b; });
                m.coeffs = zeros(n);
                for (size_t t = 0; t < orbit.size(); ++t) {
                    const Fmpq sh = hs[t] - m.h;
                    const long k = as_long(sh);
                    if (k >= n) continue;
                    Series prod = zeros(n);
                    if (n > 0) fmpz_one(prod[0].get());
                    for (size_t i = 0; i < S; ++i) prod = series_mul(prod, bl[i]->series(orbit[t][i], n), n);
                    for (int q = 0; q + k < n; ++q) fmpz_add(m.coeffs[static_cast<size_t>(q + k)].get(), m.coeffs[static_cast<size_t>(q + k)].get(), prod[static_cast<size_t>(q)].get());
                }
                for (int copy = 0; copy < m.stab; ++copy) {
                    ExtModule mc = m;
                    mc.copy = copy;
                    out.push_back(std::move(mc));
                }
            }
        }
        size_t i = S;  // odometer, last slot fastest
        while (i > 0) {
            --i;
            if (++idx[i] < L[i].size()) break;
            idx[i] = 0;
            if (i == 0) done = true;
        }
        if (S == 0) done = true;
    }
    std::vector<std::string> keystr(out.size());
    for (size_t i = 0; i < out.size(); ++i) {  // str() of a Python list of tuples
        keystr[i] = "[";
        for (size_t t = 0; t < out[i].orbit.size(); ++t) keystr[i] += (t ? ", " : "") + py_str(out[i].orbit[t]);
        keystr[i] += "]";
    }
    std::vector<size_t> perm(out.size());
    std::iota(perm.begin(), perm.end(), 0);
    std::stable_sort(perm.begin(), perm.end(), [&](size_t a, size_t b) {
        if (out[a].h != out[b].h) return out[a].h < out[b].h;
        if (keystr[a] != keystr[b]) return keystr[a] < keystr[b];
        return out[a].copy < out[b].copy;
    });
    std::vector<ExtModule> sorted;
    for (size_t p : perm) sorted.push_back(std::move(out[p]));
    return sorted;
}

}  // namespace voa::charlib
