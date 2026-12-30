// Cyclic orbifolds of simple-current extensions of affine VOAs by inner automorphisms g = exp(2 pi i h(0)), after
// an earlier Python implementation: inner_orbifold.py (h_of, the h-refined affine characters _h_refined with
// _terms, _loop_sym and the finite h-distributions through the W-orbit of h, module_refined, orbifold_sectors,
// true_modules) and the kind inner_orbifold of charlib/kinds/orbifold.py (build_inner: the internal depth, the
// depth loop, the fixed-point copies).
//   Li's Delta(jh) turns a V-module M into a g^j-twisted module, L0 -> L0 + j (h, mu) + j^2 K / 2 (K = sum_b k_b |h_b|^2);
//   the V^orb-module N(M) = sum_j (Delta(jh) M) restricted to (h, mu) = j c mod 1, c = -K/2 mod 1, split by L0 mod 1.
// Exact throughout: h-refined characters as fmpz polynomials in y^{D (h, mu)}, the finite h-distributions by
// Freudenthal multiplicities (integer form) and sum_{mu' in W mu} y^{(h, mu')} = |W mu| / |W h| sum_{h' in W h} y^{(h', mu)}.
// The floating-point reliability bound of the Python original (a state of grade > N has weight >= (sqrt(N + 1) - j_max sqrt(K/2))^2)
// only decides the internal depth, never a coefficient.
#include <flint/fmpz_poly.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "charlib/blocks.hpp"
#include "charlib/branching.hpp"
#include "charlib/lattice.hpp"
#include "charlib/work.hpp"

namespace voa::charlib {

using namespace branch;

namespace {

bool is_int_q(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }

// ---- polynomials in y with an offset (exponent lo + i)

struct FPoly {
    long lo = 0;
    fmpz_poly_t p;
    FPoly() { fmpz_poly_init(p); }
    FPoly(const FPoly& o) : lo(o.lo) {
        fmpz_poly_init(p);
        fmpz_poly_set(p, o.p);
    }
    FPoly& operator=(const FPoly& o) {
        if (this != &o) {
            lo = o.lo;
            fmpz_poly_set(p, o.p);
        }
        return *this;
    }
    FPoly(FPoly&& o) noexcept : lo(o.lo) {
        fmpz_poly_init(p);
        fmpz_poly_swap(p, o.p);
    }
    FPoly& operator=(FPoly&& o) noexcept {
        lo = o.lo;
        fmpz_poly_swap(p, o.p);
        return *this;
    }
    ~FPoly() { fmpz_poly_clear(p); }
    bool zero() const { return fmpz_poly_is_zero(p) != 0; }
    long len() const { return fmpz_poly_length(p); }
};

void add_to(FPoly& acc, const FPoly& x, int sign = 1) {
    if (x.zero()) return;
    if (acc.zero()) {
        acc.lo = x.lo;
        if (sign > 0) fmpz_poly_set(acc.p, x.p);
        else fmpz_poly_neg(acc.p, x.p);
        return;
    }
    if (x.lo < acc.lo) {
        fmpz_poly_shift_left(acc.p, acc.p, acc.lo - x.lo);
        acc.lo = x.lo;
    }
    FPoly t;
    fmpz_poly_shift_left(t.p, x.p, x.lo - acc.lo);
    if (sign > 0) fmpz_poly_add(acc.p, acc.p, t.p);
    else fmpz_poly_sub(acc.p, acc.p, t.p);
}

FPoly mul(const FPoly& a, const FPoly& b) {
    FPoly o;
    if (a.zero() || b.zero()) return o;
    o.lo = a.lo + b.lo;
    fmpz_poly_mul(o.p, a.p, b.p);
    return o;
}

FPoly inflate(const FPoly& a, long f) {  // y -> y^f
    FPoly o;
    o.lo = a.lo * f;
    if (!a.zero()) fmpz_poly_inflate(o.p, a.p, static_cast<ulong>(f));
    return o;
}

FPoly constant(const Fmpz& c) {
    FPoly o;
    fmpz_poly_set_fmpz(o.p, c.get());
    return o;
}

// ---- integer Lie data

struct IVHash {
    size_t operator()(const IV& v) const {
        size_t h = 1469598103934665603ULL;
        for (long x : v) h = (h ^ static_cast<size_t>(x + 0x9e3779b9)) * 1099511628211ULL;
        return h;
    }
};

struct Lie {
    Factor f;
    int r = 0;
    std::vector<IV> FmI;  // DF (omega_i, omega_k)
    long DF = 1;
    long Wsize = 1;
    mutable std::map<unsigned, long> wpar;  // |W_J| by bitmask
};

long w_parabolic_raw(const Lie& L, unsigned J);

const Lie& lie(const std::string& series, const json& n) {
    static std::mutex mu;
    static std::map<std::string, std::unique_ptr<Lie>> cache;
    const std::string name = n.is_null() ? series : series + std::to_string(n.get<long>());
    std::lock_guard<std::mutex> g(mu);
    auto it = cache.find(name);
    if (it != cache.end()) return *it->second;
    auto L = std::make_unique<Lie>();
    L->f = bare_factor(series, n, 1);
    L->r = L->f.rank();
    for (const auto& row : L->f.W)
        for (const auto& x : row) L->DF = std::lcm(L->DF, fmpz_get_si(fmpq_denref(x.get())));
    for (const auto& row : L->f.W) {
        IV o;
        for (const auto& x : row) o.push_back(fmpz_get_si(fmpq_numref((x * Fmpq(L->DF)).get())));
        L->FmI.push_back(o);
    }
    L->Wsize = w_parabolic_raw(*L, (1u << L->r) - 1);
    return *cache.emplace(name, std::move(L)).first->second;
}

long ipI(const Lie& L, const IV& a, const IV& b) {
    long s = 0;
    for (int i = 0; i < L.r; ++i) {
        if (!a[static_cast<size_t>(i)]) continue;
        for (int k = 0; k < L.r; ++k)
            if (b[static_cast<size_t>(k)]) s += a[static_cast<size_t>(i)] * L.FmI[static_cast<size_t>(i)][static_cast<size_t>(k)] * b[static_cast<size_t>(k)];
    }
    return s;
}

// |W_J| = prod over the positive roots supported in J of (ht + 1) / ht (Python original: _w_order_parabolic)
long w_parabolic_raw(const Lie& L, unsigned J) {
    auto it = L.wpar.find(J);
    if (it != L.wpar.end()) return it->second;
    Fmpq out(1);
    for (const auto& b : L.f.rd->pos_roots) {
        bool in = true;
        long ht = 0;
        for (int i = 0; i < L.r; ++i) {
            if (b[static_cast<size_t>(i)] && !(J & (1u << i))) in = false;
            ht += b[static_cast<size_t>(i)];
        }
        if (in) out = out * Fmpq(ht + 1, ht);
    }
    if (fmpz_cmp_ui(fmpq_denref(out.get()), 1) != 0) throw std::logic_error("inner_orbifold: |W_J| is not an integer");
    return L.wpar[J] = fmpz_get_si(fmpq_numref(out.get()));
}

long w_parabolic(const Lie& L, unsigned J) {
    static std::mutex mu;
    std::lock_guard<std::mutex> g(mu);
    return w_parabolic_raw(L, J);
}

IV reflect(const Lie& L, const IV& x, int i) {
    IV y(x);
    for (int j = 0; j < L.r; ++j) y[static_cast<size_t>(j)] -= x[static_cast<size_t>(i)] * L.f.cartan[static_cast<size_t>(i)][static_cast<size_t>(j)];
    return y;
}

IV dominant(const Lie& L, IV x) {
    for (;;) {
        int i = -1;
        for (int a = 0; a < L.r; ++a)
            if (x[static_cast<size_t>(a)] < 0) {
                i = a;
                break;
            }
        if (i < 0) return x;
        x = reflect(L, x, i);
    }
}

// Freudenthal in the integer form (Python original: _dominant_mults / irrep_dominant): {dominant mu: multiplicity}
const std::vector<std::pair<IV, __int128>>& dominant_mults(const Lie& L, const IV& nu) {
    static std::mutex mu;
    static std::map<std::pair<std::string, IV>, std::vector<std::pair<IV, __int128>>> cache;
    const auto key = std::make_pair(L.f.name(), nu);
    {
        std::lock_guard<std::mutex> g(mu);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    const IV rho(static_cast<size_t>(L.r), 1);
    auto sq = [&](const IV& x) {
        IV y(x);
        for (auto& v : y) v += 1;
        return ipI(L, y, y);
    };
    std::vector<IV> S{nu};
    std::unordered_map<IV, size_t, IVHash> idx{{nu, 0}};
    for (size_t q = 0; q < S.size(); ++q)
        for (const auto& a : L.f.pos_roots) {
            IV y(S[q]);
            bool ok = true;
            for (int i = 0; i < L.r; ++i) ok = ok && (y[static_cast<size_t>(i)] -= a[static_cast<size_t>(i)]) >= 0;
            if (ok && !idx.count(y)) {
                idx.emplace(y, S.size());
                S.push_back(y);
            }
        }
    std::vector<size_t> order(S.size());
    std::iota(order.begin(), order.end(), 0);
    std::vector<long> nrm(S.size());
    for (size_t i = 0; i < S.size(); ++i) nrm[i] = sq(S[i]);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return nrm[a] > nrm[b]; });
    std::vector<__int128> m(S.size(), 0);
    std::vector<char> done(S.size(), 0);
    m[0] = 1;
    done[0] = 1;
    const long n0 = nrm[0];
    for (size_t oi : order) {
        if (oi == 0) continue;
        const IV& x = S[oi];
        __int128 s = 0;
        for (const auto& a : L.f.pos_roots) {
            IV y(x);
            for (;;) {
                for (int i = 0; i < L.r; ++i) y[static_cast<size_t>(i)] += a[static_cast<size_t>(i)];
                auto it = idx.find(dominant(L, y));
                if (it == idx.end()) break;
                if (!done[it->second]) throw std::logic_error("Freudenthal: a dominant weight out of order");
                s += static_cast<__int128>(2 * ipI(L, y, a)) * m[it->second];
            }
        }
        const long den = n0 - nrm[oi];
        if (den <= 0 || s % den) throw std::logic_error("Freudenthal: a non-integral multiplicity");
        m[oi] = s / den;
        done[oi] = 1;
    }
    std::vector<std::pair<IV, __int128>> out;
    for (size_t i = 0; i < S.size(); ++i) out.push_back({S[i], m[i]});
    std::lock_guard<std::mutex> g(mu);
    return cache.emplace(key, std::move(out)).first->second;
}

// the W-orbit of h as the vectors (D (h', omega_i))_i (Python original: _h_orbit)
const std::vector<IV>& h_orbit(const Lie& L, const IV& hwI) {
    static std::mutex mu;
    static std::map<std::pair<std::string, IV>, std::vector<IV>> cache;
    const auto key = std::make_pair(L.f.name(), hwI);
    {
        std::lock_guard<std::mutex> g(mu);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    std::vector<IV> out{hwI};
    std::unordered_map<IV, char, IVHash> seen{{hwI, 1}};
    for (size_t q = 0; q < out.size(); ++q)
        for (int k = 0; k < L.r; ++k) {
            const IV x = out[q];
            long pk = 0;
            for (int i = 0; i < L.r; ++i) pk += L.f.cartan[static_cast<size_t>(k)][static_cast<size_t>(i)] * x[static_cast<size_t>(i)];
            if (!pk) continue;
            IV y(x);
            y[static_cast<size_t>(k)] -= pk;
            if (seen.emplace(y, 1).second) out.push_back(y);
        }
    std::lock_guard<std::mutex> g(mu);
    return cache.emplace(key, std::move(out)).first->second;
}

// the distribution of D (h, mu) over the weights of the finite irrep nu (Python original: finite_hdist_arr / _hdist_by_h_orbit)
FPoly finite_hdist(const Lie& L, const IV& nu, const IV& hwI) {
    const auto& H = h_orbit(L, hwI);
    const auto& dm = dominant_mults(L, nu);
    long hmax = 0, mmax = 0;
    for (const auto& h : H) {
        long s = 0;
        for (long x : h) s += std::labs(x);
        hmax = std::max(hmax, s);
    }
    for (const auto& [m_, c] : dm)
        for (long x : m_) mmax = std::max(mmax, x);
    const long B = hmax * mmax;
    std::vector<__int128> hist(static_cast<size_t>(2 * B + 1), 0);
    for (const auto& [m_, c] : dm) {
        unsigned J = 0;
        for (int i = 0; i < L.r; ++i)
            if (m_[static_cast<size_t>(i)] == 0) J |= 1u << i;
        const __int128 wt = c * static_cast<__int128>(L.Wsize / w_parabolic(L, J));
        for (const auto& h : H) {
            long e = 0;
            for (int i = 0; i < L.r; ++i) e += h[static_cast<size_t>(i)] * m_[static_cast<size_t>(i)];
            hist[static_cast<size_t>(e + B)] += wt;
        }
    }
    FPoly out;
    out.lo = -B;
    const __int128 nH = static_cast<__int128>(H.size());
    for (size_t i = 0; i < hist.size(); ++i) {
        if (!hist[i]) continue;
        if (hist[i] % nH) throw std::logic_error("inner_orbifold: the h-orbit scaling is not integral");
        const __int128 v = hist[i] / nH;
        Fmpz z;
        const unsigned long lo64 = static_cast<unsigned long>(v & 0xffffffffffffffffULL);
        const long hi64 = static_cast<long>(v >> 64);
        fmpz_set_si(z.get(), hi64);
        fmpz_mul_2exp(z.get(), z.get(), 64);
        fmpz_add_ui(z.get(), z.get(), lo64);
        fmpz_poly_set_coeff_fmpz(out.p, static_cast<long>(i), z.get());
    }
    return out;
}

// Sym(sum_{m >= 1} g q^m) graded by y^{D (h, alpha)} for the grades 0..N (Python original: _loop_sym)
std::vector<FPoly> loop_sym(const Lie& L, const IV& hwI, long N) {
    std::vector<long> weights(static_cast<size_t>(L.r), 0);
    long emax = 0;
    for (const auto& a : L.f.pos_roots) {
        long e = 0;
        for (int i = 0; i < L.r; ++i) e += a[static_cast<size_t>(i)] * hwI[static_cast<size_t>(i)];
        weights.push_back(e);
        weights.push_back(-e);
        emax = std::max(emax, std::labs(e));
    }
    const long OFF = N * emax, W = 2 * OFF + 1;
    std::vector<std::vector<Fmpz>> ser(static_cast<size_t>(N) + 1, std::vector<Fmpz>(static_cast<size_t>(W)));
    ser[0][static_cast<size_t>(OFF)] = Fmpz(1);
    for (long m = 1; m <= N; ++m)
        for (long e : weights)  // divide by (1 - q^m y^e)
            for (long t = m; t <= N; ++t) {
                const auto& src = ser[static_cast<size_t>(t - m)];
                auto& dst = ser[static_cast<size_t>(t)];
                const long span = (t - m) * emax;
                for (long x = OFF - span; x <= OFF + span; ++x)
                    if (!fmpz_is_zero(src[static_cast<size_t>(x)].get())) fmpz_add(dst[static_cast<size_t>(x + e)].get(), dst[static_cast<size_t>(x + e)].get(), src[static_cast<size_t>(x)].get());
            }
    std::vector<FPoly> out(static_cast<size_t>(N) + 1);
    for (long t = 0; t <= N; ++t) {
        out[static_cast<size_t>(t)].lo = -OFF;
        for (long x = 0; x < W; ++x)
            if (!fmpz_is_zero(ser[static_cast<size_t>(t)][static_cast<size_t>(x)].get()))
                fmpz_poly_set_coeff_fmpz(out[static_cast<size_t>(t)].p, x, ser[static_cast<size_t>(t)][static_cast<size_t>(x)].get());
    }
    return out;
}

struct HData {
    std::string series;
    json n;
    long k = 0;
    IV hwI;   // D (h, omega_i)
    long D = 1;
    Fmpq h2;  // |h|^2
};

// as h_of of the Python original: hw_i = (h, omega_i) = sum_j (s_j / n) (omega_i in root coordinates)_j, |h|^2 = s^T G^-1 s / n^2
HData h_of(const std::string& key, const IV& s, long n_ord) {
    const auto comma = key.find(',');
    if (comma == std::string::npos) throw std::invalid_argument("inner_orbifold: an h on the non-affine block " + key);
    const std::string name = key.substr(0, comma);
    HData d;
    d.k = std::stol(key.substr(comma + 1));
    if (name == "G2" || name == "F4" || name == "E6" || name == "E7" || name == "E8") d.series = name;
    else {
        d.series = name.substr(0, 1);
        d.n = json(std::stol(name.substr(1)));
    }
    const Lie& L = lie(d.series, d.n);
    const auto& rd = *L.f.rd;
    QV hw;
    for (int i = 0; i < L.r; ++i) {
        Fmpq x;
        for (int j = 0; j < L.r; ++j) x = x + Fmpq(s[static_cast<size_t>(j)], n_ord) * rd.fund[static_cast<size_t>(i)][static_cast<size_t>(j)];
        hw.push_back(x);
        d.D = std::lcm(d.D, fmpz_get_si(fmpq_denref(x.get())));
    }
    for (const auto& x : hw) d.hwI.push_back(fmpz_get_si(fmpq_numref((x * Fmpq(d.D)).get())));
    const auto Gi = lattice::qinverse(rd.gram);
    for (int i = 0; i < L.r; ++i)
        for (int j = 0; j < L.r; ++j) d.h2 = d.h2 + Gi[static_cast<size_t>(i)][static_cast<size_t>(j)] * Fmpq(s[static_cast<size_t>(i)] * s[static_cast<size_t>(j)]);
    d.h2 = d.h2 / Fmpq(n_ord * n_ord);
    return d;
}

// [y^{D (h, mu)} polynomials] for the grades 0..N of L_k(lam) (Python original: _h_refined), exponent unit 1/D
const std::vector<FPoly>& h_refined(const HData& hd, const IV& lam, long N) {
    static std::mutex mu;
    static std::map<std::tuple<std::string, long, IV, IV, long>, std::vector<FPoly>> cache;
    const Lie& L = lie(hd.series, hd.n);
    const auto key = std::make_tuple(L.f.name(), hd.k, lam, hd.hwI, N);
    {
        std::lock_guard<std::mutex> g(mu);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    const auto terms = weyl_kac_terms(L.f, hd.k, lam, N);
    const auto S = loop_sym(L, hd.hwI, N);
    std::map<IV, FPoly> fin;
    for (const auto& t : terms)
        if (!fin.count(t.nu)) fin.emplace(t.nu, finite_hdist(L, t.nu, hd.hwI));
    std::vector<FPoly> out(static_cast<size_t>(N) + 1);
    for (const auto& t : terms) {
        const FPoly& fd = fin.at(t.nu);
        for (long g = t.j; g <= N; ++g)
            if (!S[static_cast<size_t>(g - t.j)].zero()) add_to(out[static_cast<size_t>(g)], mul(fd, S[static_cast<size_t>(g - t.j)]), t.sign);
    }
    Fmpz c;
    for (const auto& p : out)
        for (long i = 0; i < p.len(); ++i) {
            fmpz_poly_get_coeff_fmpz(c.get(), p.p, i);
            if (fmpz_sgn(c.get()) < 0) throw std::logic_error("inner_orbifold: a negative multiplicity (the Weyl-Kac sum did not cancel)");
        }
    std::lock_guard<std::mutex> g(mu);
    return cache.emplace(key, std::move(out)).first->second;
}

IV labels_iv(const json& lab) {
    IV o;
    for (const auto& x : lab) o.push_back(x.get<long>());
    return o;
}

struct Refined {
    Fmpq hM;
    long D = 1;  // exponents in units of 1/D
    std::vector<FPoly> acc;
};

// as module_refined of the Python original: the orbit sum of the products of the block characters, grades from the module's weight
Refined module_refined(const std::vector<std::string>& blocks, const std::vector<json>& orbit, const std::map<std::string, HData>& hdata, long N) {
    std::map<std::pair<std::string, std::string>, std::pair<long, std::vector<FPoly>>> per;
    for (const auto& labs : orbit)
        for (size_t b = 0; b < blocks.size(); ++b) {
            const auto key = std::make_pair(blocks[b], labs[b].dump());
            if (per.count(key)) continue;
            auto it = hdata.find(blocks[b]);
            if (it != hdata.end()) {
                per[key] = {it->second.D, h_refined(it->second, labels_iv(labs[b]), N)};
            } else {
                const Series s = block(blocks[b]).series(labs[b], static_cast<int>(N) + 1);
                std::vector<FPoly> ps;
                for (const auto& x : s) ps.push_back(fmpz_is_zero(x.get()) ? FPoly() : constant(x));
                per[key] = {1, std::move(ps)};
            }
        }
    Refined R;
    for (const auto& [k, v] : per) R.D = std::lcm(R.D, v.first);
    for (auto& [k, v] : per)
        if (v.first != R.D)
            for (auto& p : v.second) p = inflate(p, R.D / v.first);
    std::vector<Fmpq> hs;
    for (const auto& labs : orbit) {
        Fmpq h;
        for (size_t b = 0; b < blocks.size(); ++b) h = h + block(blocks[b]).h(labs[b]);
        hs.push_back(h);
    }
    R.hM = *std::min_element(hs.begin(), hs.end());
    R.acc.assign(static_cast<size_t>(N) + 1, FPoly());
    for (size_t o = 0; o < orbit.size(); ++o) {
        const Fmpq dq = hs[o] - R.hM;
        if (fmpz_cmp_ui(fmpq_denref(dq.get()), 1) != 0) throw std::logic_error("inner_orbifold: non-integral weight offsets in an orbit");
        const long off = fmpz_get_si(fmpq_numref(dq.get()));
        std::vector<FPoly> prod(static_cast<size_t>(N) + 1);
        prod[0] = constant(Fmpz(1));
        for (size_t b = 0; b < blocks.size(); ++b) {
            const auto& f = per.at({blocks[b], orbit[o][b].dump()}).second;
            std::vector<FPoly> nw(static_cast<size_t>(N) + 1);
            for (long i = 0; i <= N; ++i) {
                if (prod[static_cast<size_t>(i)].zero()) continue;
                for (long j = 0; i + j <= N; ++j)
                    if (!f[static_cast<size_t>(j)].zero()) add_to(nw[static_cast<size_t>(i + j)], mul(prod[static_cast<size_t>(i)], f[static_cast<size_t>(j)]));
            }
            prod = std::move(nw);
        }
        for (long i = 0; i + off <= N; ++i) add_to(R.acc[static_cast<size_t>(i + off)], prod[static_cast<size_t>(i)]);
    }
    return R;
}

struct Sector {
    Fmpq w0;
    Series s;
    long lev;
};

// as orbifold_sectors + true_modules of the Python original: {(module index, str(w mod 1)): sector} of the class a = 0
std::map<std::pair<size_t, std::string>, Sector> true_sectors(const std::vector<std::string>& blocks, const std::vector<ExtModule>& mods,
                                                              const std::map<std::string, HData>& hdata, long N, int n_out) {
    Fmpq K;
    for (const auto& b : blocks) {
        auto it = hdata.find(b);
        if (it != hdata.end()) K = K + Fmpq(it->second.k) * it->second.h2;
    }
    std::vector<std::unique_ptr<Refined>> refined;
    for (const auto& m : mods) refined.push_back(m.copy ? nullptr : std::make_unique<Refined>(module_refined(blocks, m.orbit, hdata, N)));
    // the order of g on V: the denominators of (h, mu) on the vacuum module
    long order = 1;
    {
        const Refined& v = *refined.at(0);
        Fmpz c, g;
        for (const auto& p : v.acc)
            for (long i = 0; i < p.len(); ++i) {
                fmpz_poly_get_coeff_fmpz(c.get(), p.p, i);
                if (fmpz_is_zero(c.get())) continue;
                const long x = p.lo + i;
                order = std::lcm(order, v.D / std::gcd(std::labs(x), v.D));
            }
    }
    std::vector<long> js;
    for (long j = 0; j < order; ++j) js.push_back(j > order / 2 ? j - order : j);
    long jmax = 0;
    for (long j : js) jmax = std::max(jmax, std::labs(j));
    const Fmpq cK = (Fmpq(0) - K / Fmpq(2)).mod(Fmpq(1));
    const double sK = std::sqrt(fmpq_get_d(K.get()) / 2), sN = std::sqrt(static_cast<double>(N + 1));
    const double rel = sN > static_cast<double>(jmax) * sK ? std::pow(sN - static_cast<double>(jmax) * sK, 2) : 0;
    std::map<std::pair<size_t, std::string>, Sector> out;
    for (size_t i = 0; i < refined.size(); ++i) {
        if (!refined[i]) continue;
        const Refined& R = *refined[i];
        std::map<Fmpq, Fmpz> tot;
        Fmpz c;
        for (long j : js) {
            const Fmpq jc = Fmpq(j) * cK, jjK = Fmpq(j * j) * K / Fmpq(2);
            for (long t = 0; t <= N; ++t) {
                const FPoly& p = R.acc[static_cast<size_t>(t)];
                for (long q = 0; q < p.len(); ++q) {
                    fmpz_poly_get_coeff_fmpz(c.get(), p.p, q);
                    if (fmpz_is_zero(c.get())) continue;
                    const Fmpq e(p.lo + q, R.D);
                    if (!(e - jc).mod(Fmpq(1)).is_zero()) continue;
                    const Fmpq w = R.hM + Fmpq(t) + Fmpq(j) * e + jjK;
                    fmpz_add(tot[w].get(), tot[w].get(), c.get());
                }
            }
        }
        std::map<Fmpq, std::map<Fmpq, Fmpz>> by;
        for (const auto& [w, v] : tot) by[w.mod(Fmpq(1))][w] = v;
        for (const auto& [r, d] : by) {
            const Fmpq w0 = d.begin()->first;
            const long lev = std::max(0L, static_cast<long>(std::floor(rel - fmpq_get_d(w0.get()) - 1e-9)));
            Series s;
            for (long q = 0; q < std::min<long>(n_out, lev + 1); ++q) {
                auto it = d.find(w0 + Fmpq(q));
                s.push_back(it == d.end() ? Fmpz(0) : it->second);
            }
            out[{i, r.str()}] = {w0, s, lev};
        }
    }
    return out;
}

// the kind inner_orbifold (Python original: charlib/kinds/orbifold.py build_inner)
CharTable build_inner_orbifold(const json& spec, int n) {
    const auto blocks = spec.at("blocks").get<std::vector<std::string>>();
    std::vector<json> gens;
    if (spec.contains("generators"))
        for (const auto& g : spec.at("generators")) gens.push_back(g);
    std::map<std::string, HData> hdata;
    long jmax = 0;
    for (const auto& [k, v] : spec.at("h").items()) {
        hdata[k] = h_of(k, labels_iv(v.at(0)), v.at(1).get<long>());
        jmax = std::max(jmax, v.at(1).get<long>() / 2);
    }
    const auto mods = simple_current_extension(blocks, gens, 2);
    double K = 0, hmax = 0;
    for (const auto& b : blocks) {
        auto it = hdata.find(b);
        if (it != hdata.end()) K += static_cast<double>(it->second.k) * fmpq_get_d(it->second.h2.get());
    }
    for (const auto& m : mods) hmax = std::max(hmax, fmpq_get_d(m.h.get()));
    long N = std::max<long>(n + 6, static_cast<long>(std::ceil(std::pow(std::sqrt(hmax + n + 1) + static_cast<double>(jmax) * std::sqrt(K / 2), 2))));
    std::map<std::pair<size_t, std::string>, Sector> sec;
    bool ok = false;
    for (int pass = 0; pass < 12 && !ok; ++pass) {
        sec = true_sectors(blocks, mods, hdata, N, n);
        ok = !sec.empty();
        for (const auto& [k, s] : sec) ok = ok && s.lev + 1 >= n;
        if (!ok) N = static_cast<long>(static_cast<double>(N) * 1.5) + 4;
    }
    if (!ok) throw std::invalid_argument("inner_orbifold: depth " + std::to_string(n) + " not reached (internal depth " + std::to_string(N) + ")");
    Fmpq c;
    for (const auto& b : blocks) c = c + block(b).c;
    CharTable t;
    t.c = c;
    auto pad = [n](Series s) {
        s.resize(static_cast<size_t>(n));
        return s;
    };
    // sorted by (module index, str(w mod 1)): the map order
    for (const auto& [k, s] : sec) t.modules.push_back(Module{s.w0, pad(s.s), json::array({k.first, k.second}), -1});
    // a fixed point of the extension: every copy has the character computed from the orbit
    std::map<std::string, size_t> first;
    for (size_t i = 0; i < mods.size(); ++i) {
        json o = json::array();
        for (const auto& x : mods[i].orbit) o.push_back(x);
        first.emplace(o.dump(), i);
    }
    for (size_t i = 0; i < mods.size(); ++i) {
        if (!mods[i].copy) continue;
        json o = json::array();
        for (const auto& x : mods[i].orbit) o.push_back(x);
        const size_t src = first.at(o.dump());
        bool any = false;
        for (const auto& [k, s] : sec)
            if (k.first == src) {
                t.modules.push_back(Module{s.w0, pad(s.s), json::array({i, k.second}), -1});
                any = true;
            }
        if (!any) throw std::invalid_argument("inner_orbifold: a fixed point has no module");
    }
    return t;
}

// ---- fixed-point subalgebras U^g, U = Ex_G(U1(2N) x affine blocks), g = theta x inner involutions
// (after fixed_point_subalgebra.py of the Python original and the kind fixed_point_subalgebra of charlib/kinds/orbifold.py)

Series theta_trace(int n) {  // prod 1 / (1 + q^k)
    Series p(static_cast<size_t>(n));
    p[0] = Fmpz(1);
    for (int k = 1; k < n; ++k) {
        for (int t = n - 1; t >= k; --t) fmpz_sub(p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t - k)].get());
        for (int t = 2 * k; t < n; ++t) fmpz_add(p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t - 2 * k)].get());
    }
    return p;
}

Series twisted_heisenberg(int m) {  // prod_{n >= 1} 1 / (1 - q^{n - 1/2}) in powers of q^{1/2}
    Series p(static_cast<size_t>(m));
    p[0] = Fmpz(1);
    for (int odd = 1; odd < m; odd += 2)
        for (int t = odd; t < m; ++t) fmpz_add(p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t)].get(), p[static_cast<size_t>(t - odd)].get());
    return p;
}

// Tr_{L(lam)} exp(2 pi i h(0)) q^{L0 - h_lam}, (h, alpha_j) = s_j / 2, +1 on the first state (the lowest charge of grade 0)
Series inner_trace(const std::string& key, const IV& lam, const IV& s, int n) {
    const HData hd = h_of(key, s, 2);
    const auto& R = h_refined(hd, lam, n - 1);
    if (R[0].zero()) throw std::logic_error("fixed_point_subalgebra: an empty top space");
    long x0 = -1;
    Fmpz c;
    for (long i = 0; i < R[0].len() && x0 < 0; ++i) {
        fmpz_poly_get_coeff_fmpz(c.get(), R[0].p, i);
        if (!fmpz_is_zero(c.get())) x0 = i;
    }
    const long e0 = R[0].lo + x0;
    Series out;
    for (const auto& p : R) {
        Fmpz tot;
        for (long i = 0; i < p.len(); ++i) {
            fmpz_poly_get_coeff_fmpz(c.get(), p.p, i);
            if (fmpz_is_zero(c.get())) continue;
            const Fmpq x = Fmpq(2 * (p.lo + i - e0), hd.D);
            if (!is_int_q(x)) throw std::invalid_argument("fixed_point_subalgebra: exp(2 pi i h(0)) is not an involution on a module");
            if (fmpz_is_even(fmpq_numref(x.get()))) fmpz_add(tot.get(), tot.get(), c.get());
            else fmpz_sub(tot.get(), tot.get(), c.get());
        }
        out.push_back(tot);
    }
    return out;
}

// {L0: multiplicity} of Delta(h) L(lam), (h, alpha_j) = s_j / 2, exact for L0 <= top
std::map<Fmpq, Fmpz> flowed(const std::string& key, const IV& lam, const IV& s, const Fmpq& top) {
    const HData hd = h_of(key, s, 2);
    const Fmpq K = Fmpq(hd.k) * hd.h2;
    const long M = static_cast<long>(std::ceil(std::pow(std::sqrt(fmpq_get_d(top.get()) + 2) + std::sqrt(fmpq_get_d(K.get()) / 2), 2))) + 1;
    const auto& R = h_refined(hd, lam, M);
    json jl = json::array();
    for (long x : lam) jl.push_back(x);
    const Fmpq base = block(key).h(jl) + K / Fmpq(2);
    std::map<Fmpq, Fmpz> out;
    Fmpz c;
    for (size_t t = 0; t < R.size(); ++t)
        for (long i = 0; i < R[t].len(); ++i) {
            fmpz_poly_get_coeff_fmpz(c.get(), R[t].p, i);
            if (fmpz_is_zero(c.get())) continue;
            const Fmpq w = base + Fmpq(static_cast<long>(t)) + Fmpq(R[t].lo + i, hd.D);
            if (!(top < w)) fmpz_add(out[w].get(), out[w].get(), c.get());
        }
    return out;
}

CharTable build_fixed_point_subalgebra(const json& spec, int n) {
    const auto blocks = spec.at("blocks").get<std::vector<std::string>>();
    std::vector<json> gens;
    if (spec.contains("generators"))
        for (const auto& g : spec.at("generators")) gens.push_back(g);
    std::vector<size_t> iu_list, aff;
    for (size_t i = 0; i < blocks.size(); ++i) (blocks[i].rfind("U1(", 0) == 0 ? iu_list : aff).push_back(i);
    if (iu_list.size() != 1) throw std::invalid_argument("fixed_point_subalgebra: exactly one U1 block is needed");
    const size_t iu = iu_list[0];
    const long twoN = std::stol(blocks[iu].substr(3, blocks[iu].size() - 4)), N = twoN / 2;
    std::map<std::string, IV> inv;
    for (const auto& [k, v] : spec.at("involution").items()) {
        if (v.is_string() || k == blocks[iu]) continue;
        if (v.at(1).get<long>() != 2) throw std::invalid_argument("fixed_point_subalgebra: the inner automorphisms must be involutions");
        inv[k] = labels_iv(v.at(0));
    }
    json vac = json::array();
    for (const auto& k : blocks) vac.push_back(block(k).vacuum());
    const auto group = gens.empty() ? std::vector<json>{vac} : current_group(blocks, gens);
    for (const auto& J : group) {
        if (J[iu].get<long>() % N) throw std::invalid_argument("fixed_point_subalgebra: a current with U(1) charge outside {0, N}");
        bool lattice_only = J != vac;
        for (size_t b : aff) lattice_only = lattice_only && J[b] == vac[b];
        if (lattice_only) throw std::invalid_argument("fixed_point_subalgebra: a current acting on the lattice only");
    }
    const int ni = n + 6;
    const auto mods = simple_current_extension(blocks, gens, ni);
    for (const auto& m : mods)
        if (m.stab != 1) throw std::invalid_argument("fixed_point_subalgebra: the extension U has fixed points");
    auto orbit_key = [](const std::vector<json>& orb) {
        std::set<std::string> s;
        for (const auto& o : orb) s.insert(o.dump());
        std::string k;
        for (const auto& x : s) k += x + ";";
        return k;
    };
    std::vector<std::string> okeys;
    for (const auto& m : mods) okeys.push_back(orbit_key(m.orbit));
    struct M {
        Fmpq h;
        Series s;
        json label;
    };
    std::vector<M> out;
    const Series th = theta_trace(ni);
    std::set<size_t> done;
    int n_fixed = 0;
    for (size_t i = 0; i < mods.size(); ++i) {
        if (done.count(i)) continue;
        const auto& m = mods[i];
        std::vector<json> fl;
        for (const auto& o : m.orbit) {
            json f = o;
            f[iu] = ((-o[iu].get<long>()) % twoN + twoN) % twoN;
            fl.push_back(f);
        }
        const size_t j = static_cast<size_t>(std::find(okeys.begin(), okeys.end(), orbit_key(fl)) - okeys.begin());
        if (j == okeys.size()) throw std::logic_error("fixed_point_subalgebra: g M is not a module of U");
        json lab = json::array();
        for (const auto& o : m.orbit) lab.push_back(o);
        if (j != i) {
            done.insert(i);
            done.insert(j);
            out.push_back({m.h, Series(m.coeffs.begin(), m.coeffs.begin() + n), json{{"sector", "untwisted pair"}, {"orbit", lab}}});
            continue;
        }
        ++n_fixed;
        std::vector<json> zero;
        for (const auto& o : m.orbit)
            if (o[iu].get<long>() % twoN == 0) zero.push_back(o);
        if (zero.size() > 1) throw std::invalid_argument("fixed_point_subalgebra: several components of lattice class 0 in one module");
        Series tr(static_cast<size_t>(ni));
        for (const auto& o : zero) {
            Series part = th;
            Fmpq hh;
            for (size_t b : aff) {
                const std::string& k = blocks[b];
                hh = hh + block(k).h(o[b]);
                const Series f = inv.count(k) ? inner_trace(k, labels_iv(o[b]), inv.at(k), ni) : block(k).series(o[b], ni);
                part = series_mul(part, f, ni);
            }
            const Fmpq off = hh - m.h;
            if (!is_int_q(off) || fmpq_sgn(off.get()) < 0) throw std::logic_error("fixed_point_subalgebra: a component below the weight of its module");
            const long of = fmpz_get_si(fmpq_numref(off.get()));
            for (long q = 0; q + of < ni; ++q) fmpz_add(tr[static_cast<size_t>(q + of)].get(), tr[static_cast<size_t>(q + of)].get(), part[static_cast<size_t>(q)].get());
        }
        for (int sign : {1, -1}) {
            Series s;
            for (int q = 0; q < ni; ++q) {
                Fmpz x;
                if (sign > 0) fmpz_add(x.get(), m.coeffs[static_cast<size_t>(q)].get(), tr[static_cast<size_t>(q)].get());
                else fmpz_sub(x.get(), m.coeffs[static_cast<size_t>(q)].get(), tr[static_cast<size_t>(q)].get());
                if (!fmpz_is_even(x.get()) || fmpz_sgn(x.get()) < 0) throw std::logic_error("fixed_point_subalgebra: the trace of g does not split a module");
                fmpz_divexact_ui(x.get(), x.get(), 2);
                s.push_back(x);
            }
            int k0 = 0;
            while (k0 < ni && fmpz_is_zero(s[static_cast<size_t>(k0)].get())) ++k0;
            if (k0 + n > ni) throw std::logic_error("fixed_point_subalgebra: an eigenspace of g starts too far above the top");
            out.push_back({m.h + Fmpq(k0), Series(s.begin() + k0, s.begin() + k0 + n), json{{"sector", "untwisted fixed"}, {"orbit", lab}, {"sign", sign}}});
        }
    }
    // twisted sectors: orbits of the affine labels under the currents
    int n_tw = 0;
    const Series tw = twisted_heisenberg(2 * n + 12);
    const Fmpq top(n + 5);
    std::set<std::string> seen;
    std::vector<std::vector<json>> combos{{}};
    for (size_t b : aff) {
        std::vector<std::vector<json>> nx;
        for (const auto& c0 : combos)
            for (const auto& l : block(blocks[b]).labels()) {
                auto c1 = c0;
                c1.push_back(l);
                nx.push_back(c1);
            }
        combos = std::move(nx);
    }
    for (const auto& combo : combos) {
        if (seen.count(json(combo).dump())) continue;
        std::map<std::string, json> orbm;  // by py_str, as the Python original's sorted(key=str)
        for (const auto& J : group) {
            json t = json::array();
            for (size_t a = 0; a < aff.size(); ++a) t.push_back(block(blocks[aff[a]]).act(J[aff[a]], combo[a]));
            orbm.emplace(py_str(t), t);
        }
        for (const auto& [k, t] : orbm) seen.insert(t.dump());
        std::map<Fmpq, Fmpz> tot;
        for (const auto& [ks, labs] : orbm) {
            std::map<Fmpq, Fmpz> part{{Fmpq(1, 16), Fmpz(1)}};
            for (size_t a = 0; a < aff.size(); ++a) {
                const std::string& k = blocks[aff[a]];
                std::map<Fmpq, Fmpz> f;
                if (inv.count(k)) f = flowed(k, labels_iv(labs[a]), inv.at(k), top);
                else {
                    const Series s = block(k).series(labs[a], n + 6);
                    const Fmpq h = block(k).h(labs[a]);
                    for (size_t t = 0; t < s.size(); ++t)
                        if (!fmpz_is_zero(s[t].get())) f[h + Fmpq(static_cast<long>(t))] = s[t];
                }
                std::map<Fmpq, Fmpz> nw;
                for (const auto& [w1, c1] : part)
                    for (const auto& [w2, c2] : f) {
                        const Fmpq w = w1 + w2;
                        if (!(top < w)) fmpz_addmul(nw[w].get(), c1.get(), c2.get());
                    }
                part = std::move(nw);
            }
            for (const auto& [w, c] : part)
                for (size_t t = 0; t < tw.size(); ++t) {
                    const Fmpq ww = w + Fmpq(static_cast<long>(t), 2);
                    if (!fmpz_is_zero(tw[t].get()) && !(top < ww)) fmpz_addmul(tot[ww].get(), c.get(), tw[t].get());
                }
        }
        for (auto it = tot.begin(); it != tot.end();) it = fmpz_is_zero(it->second.get()) ? tot.erase(it) : std::next(it);
        if (tot.empty()) continue;
        const Fmpq w0 = tot.begin()->first;
        bool one_class = true;
        for (const auto& [w, c] : tot) one_class = one_class && is_int_q(Fmpq(2) * (w - w0));
        if (!one_class) continue;  // no g-twisted module here
        ++n_tw;
        json olab = json::array();
        for (const auto& [ks, labs] : orbm) olab.push_back(labs);
        for (int half : {0, 1}) {
            std::map<Fmpq, Fmpz> cls;
            for (const auto& [w, c] : tot)
                if (is_int_q(w - w0 - Fmpq(half, 2))) cls[w] = c;
            if (cls.empty()) throw std::logic_error("fixed_point_subalgebra: an empty twisted class");
            const Fmpq h0 = cls.begin()->first;
            if (top < h0 + Fmpq(n - 1)) throw std::logic_error("fixed_point_subalgebra: twisted depth not reached");
            Series s;
            for (int t = 0; t < n; ++t) {
                auto it = cls.find(h0 + Fmpq(t));
                s.push_back(it == cls.end() ? Fmpz(0) : it->second);
            }
            out.push_back({h0, s, json{{"sector", "twisted"}, {"orbit", olab}, {"half", half}}});
        }
    }
    if (n_tw != n_fixed)
        throw std::invalid_argument("fixed_point_subalgebra: " + std::to_string(n_tw) + " twisted modules for " + std::to_string(n_fixed) +
                                    " g-stable ones (the twisted sector is not determined by characters)");
    std::stable_sort(out.begin(), out.end(), [](const M& a, const M& b) {
        if (a.h != b.h) return a.h < b.h;
        return std::lexicographical_compare(a.s.begin(), a.s.end(), b.s.begin(), b.s.end(), [](const Fmpz& x, const Fmpz& y) { return x < y; });
    });
    CharTable t;
    for (const auto& b : blocks) t.c = t.c + block(b).c;
    for (auto& m : out) t.modules.push_back(Module{m.h, std::move(m.s), std::move(m.label), -1});
    return t;
}

// ---- extensions of the U(1) coset of an affine VOA (after u1_coset.py of the Python original and the kind u1_coset_extension)
//   L_g(k, lambda) = sum_{a in Z/K} V_{L + a/sqrt(K)} (x) M^lambda_a, chi(M^lambda_a) = phi(q) q^{h_lambda - F^2/2K} c^lambda_F(q)

Series eta_series(int n) {  // prod (1 - q^m), n terms (Euler's pentagonal numbers)
    Series p(static_cast<size_t>(n));
    for (long m = 0;; ++m) {
        bool any = false;
        for (long mm : (m ? std::vector<long>{m, -m} : std::vector<long>{0})) {
            const long e = mm * (3 * mm - 1) / 2;
            if (e < n) {
                fmpz_add_si(p[static_cast<size_t>(e)].get(), p[static_cast<size_t>(e)].get(), (mm % 2) ? -1 : 1);
                any = true;
            }
        }
        if (!any && m) break;
    }
    return p;
}

using CosetComps = std::map<std::pair<IV, long>, std::pair<Fmpq, Series>>;

CosetComps u1_coset_modules(const std::string& key, const IV& s, long n_ord, int n, long& K) {
    const HData hd = h_of(key, s, n_ord);
    const Fmpq Kq = Fmpq(hd.k) * hd.h2;
    if (!is_int_q(Kq) || fmpq_sgn(Kq.get()) <= 0 || !fmpz_is_even(fmpq_numref(Kq.get())))
        throw std::invalid_argument("u1_coset_extension: k |h|^2 = " + Kq.str() + " is not a positive even integer");
    K = fmpz_get_si(fmpq_numref(Kq.get()));
    const Block& b = block(key);
    CosetComps comps;
    for (const auto& lab : b.labels()) {
        const IV lam = labels_iv(lab);
        long M = n + 4;
        bool done = false;
        for (int pass = 0; pass < 8 && !done; ++pass) {
            const auto& gr = h_refined(hd, lam, M);
            std::set<long> charges;
            Fmpz c;
            for (const auto& p : gr)
                for (long i = 0; i < p.len(); ++i) {
                    fmpz_poly_get_coeff_fmpz(c.get(), p.p, i);
                    if (fmpz_is_zero(c.get())) continue;
                    const long x = p.lo + i;
                    if (x % hd.D) throw std::invalid_argument("u1_coset_extension: non-integral charges (V_L is not inside L_g(k))");
                    charges.insert(x / hd.D);
                }
            const Series phi = eta_series(static_cast<int>(M) + 1);
            auto charge_series = [&](long F) {
                Series cf;
                Fmpz v;
                for (const auto& p : gr) {
                    const long idx = F * hd.D - p.lo;
                    if (idx >= 0 && idx < p.len()) fmpz_poly_get_coeff_fmpz(v.get(), p.p, idx);
                    else fmpz_zero(v.get());
                    cf.push_back(v);
                }
                return series_mul(cf, phi, static_cast<int>(cf.size()));
            };
            CosetComps got;
            bool short_ = false;
            std::set<long> classes;
            for (long x : charges) classes.insert(((x % K) + K) % K);
            for (long a : classes) {
                long best = 0;
                bool any = false;
                for (long x : charges)
                    if (((x % K) + K) % K == a && (!any || std::labs(x) < std::labs(best))) {
                        best = x;
                        any = true;
                    }
                const Series ser = charge_series(best);
                if (charges.count(-best) && -best != best && ((-best % K) + K) % K == a && charge_series(-best) != ser)
                    throw std::logic_error("u1_coset_extension: two representatives of least |F| with different series");
                int n0 = 0;
                while (n0 < static_cast<int>(ser.size()) && fmpz_is_zero(ser[static_cast<size_t>(n0)].get())) ++n0;
                if (n0 == static_cast<int>(ser.size()) || n0 + n > M + 1 || std::labs(best) > K / 2) {
                    short_ = true;
                    break;
                }
                got[{lam, a}] = {b.h(lab) + Fmpq(n0) - Fmpq(best * best, 2 * K), Series(ser.begin() + n0, ser.begin() + n0 + n)};
            }
            if (!short_) {
                comps.insert(got.begin(), got.end());
                done = true;
            } else
                M += n / 2 + 6;
        }
        if (!done) throw std::logic_error("u1_coset_extension: depth not reached");
    }
    return comps;
}

CharTable build_u1_coset(const json& spec, int n) {
    const std::string key = spec.at("block").get<std::string>();
    const IV s = labels_iv(spec.at("h").at(0));
    const long n_ord = spec.at("h").at(1).get<long>();
    long K = 0;
    u1_coset_modules(key, s, n_ord, 2, K);
    if (spec.contains("lattice") && spec.at("lattice").get<long>() != K)
        throw std::invalid_argument("u1_coset_extension: the lattice is sqrt(" + std::to_string(K) + ") Z, not the spec's");
    const CosetComps comps = u1_coset_modules(key, s, n_ord, n, K);
    const Block& b = block(key);
    const json vac = b.vacuum();
    std::set<long> E;
    for (const auto& e : spec.at("extension")) E.insert(((e.get<long>() % K) + K) % K);
    if (!E.count(0)) throw std::invalid_argument("u1_coset_extension: the extension is not a subgroup");
    for (long x : E)
        for (long y : E)
            if (!E.count((x + y) % K)) throw std::invalid_argument("u1_coset_extension: the extension is not a subgroup");
    for (long e : E) {
        auto it = comps.find({labels_iv(vac), e});
        if (it == comps.end() || !is_int_q(it->second.first)) throw std::invalid_argument("u1_coset_extension: M^0_e is not a simple current of integral weight");
    }
    // the field identification: one map per simple current J = k omega_node, the sign fixed by the characters
    const auto labels = b.labels();
    using Map = std::function<std::pair<IV, long>(const IV&, long)>;
    std::vector<Map> maps;
    const auto& rd = *lie(h_of(key, s, n_ord).series, h_of(key, s, n_ord).n).f.rd;
    const auto Gi = lattice::qinverse(rd.gram);
    const long k = h_of(key, s, n_ord).k;
    for (const auto& J : labels) {
        if (J == vac) continue;
        std::set<std::string> img;
        bool cur = true;
        try {
            for (const auto& l : labels) img.insert(b.act(J, l).dump());
        } catch (const std::exception&) {
            cur = false;
        }
        if (!cur || img.size() != labels.size()) continue;
        const IV Jv = labels_iv(J);
        std::vector<size_t> node;
        for (size_t i = 0; i < Jv.size(); ++i)
            if (Jv[i]) node.push_back(i);
        if (node.size() != 1) throw std::invalid_argument("u1_coset_extension: a simple current that is not k times a fundamental weight");
        Fmpq sh;
        for (size_t j = 0; j < s.size(); ++j) sh = sh + Fmpq(s[j], n_ord) * Gi[node[0]][j];
        sh = Fmpq(k) * sh;
        if (!is_int_q(sh)) throw std::invalid_argument("u1_coset_extension: non-integral charge shift of a simple current");
        const long shi = fmpz_get_si(fmpq_numref(sh.get()));
        bool found = false;
        for (long sign : {1L, -1L}) {
            Map f = [&b, J, sign, shi, K](const IV& la, long a) {
                json jl = json::array();
                for (long x : la) jl.push_back(x);
                return std::make_pair(labels_iv(b.act(J, jl)), (((a + sign * shi) % K) + K) % K);
            };
            bool ok = true;
            for (const auto& [x, v] : comps) {
                auto it = comps.find(f(x.first, x.second));
                if (it == comps.end() || it->second.first != v.first || it->second.second != v.second) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                maps.push_back(f);
                found = true;
                break;
            }
        }
        if (!found) throw std::logic_error("u1_coset_extension: the field identification of a current fails on the characters");
    }
    for (long e : E)
        if (e) maps.push_back([e, K](const IV& la, long a) { return std::make_pair(la, (a + e) % K); });
    struct M {
        Fmpq h;
        Series s;
        json label;
    };
    std::vector<M> out;
    std::set<std::pair<IV, long>> seen;
    size_t full = 0;
    for (const auto& [start, v] : comps) {
        if (seen.count(start)) continue;
        std::set<std::pair<IV, long>> orbit{start};
        std::vector<std::pair<IV, long>> fr{start};
        while (!fr.empty()) {
            std::vector<std::pair<IV, long>> nx;
            for (const auto& x : fr)
                for (const auto& f : maps) {
                    const auto y = f(x.first, x.second);
                    if (!comps.count(y)) throw std::logic_error("u1_coset_extension: a module is missing");
                    if (orbit.insert(y).second) nx.push_back(y);
                }
            fr = std::move(nx);
        }
        seen.insert(orbit.begin(), orbit.end());
        if (!full) full = orbit.size();
        if (orbit.size() != full) throw std::invalid_argument("u1_coset_extension: the extension or the field identification has fixed points");
        std::vector<std::pair<IV, long>> mine;
        for (long e : E) mine.push_back({start.first, (start.second + e) % K});
        bool local = true;
        Fmpq h0 = comps.at(mine[0]).first;
        for (const auto& m : mine) {
            local = local && is_int_q(comps.at(m).first - comps.at(mine[0]).first);
            if (comps.at(m).first < h0) h0 = comps.at(m).first;
        }
        if (!local) continue;
        Series tot(static_cast<size_t>(n));
        for (const auto& m : mine) {
            const auto& [hx, sx] = comps.at(m);
            const long sh = fmpz_get_si(fmpq_numref((hx - h0).get()));
            for (long t = 0; t + sh < n; ++t) fmpz_add(tot[static_cast<size_t>(t + sh)].get(), tot[static_cast<size_t>(t + sh)].get(), sx[static_cast<size_t>(t)].get());
        }
        out.push_back({h0, tot, json{{"lambda", start.first}, {"a", start.second}}});
    }
    std::stable_sort(out.begin(), out.end(), [](const M& p, const M& q) {
        if (p.h != q.h) return p.h < q.h;
        return std::lexicographical_compare(p.s.begin(), p.s.end(), q.s.begin(), q.s.end(), [](const Fmpz& x, const Fmpz& y) { return x < y; });
    });
    CharTable t;
    t.c = b.c - Fmpq(1);
    for (auto& m : out) t.modules.push_back(Module{m.h, std::move(m.s), std::move(m.label), -1});
    return t;
}

}  // namespace

void register_inner_orbifold_kind() {
    register_kind("u1_coset_extension", build_u1_coset);
    register_kind("inner_orbifold", build_inner_orbifold);
    register_kind("fixed_point_subalgebra", build_fixed_point_subalgebra);
}

}  // namespace voa::charlib
