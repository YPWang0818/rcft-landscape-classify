// Branching under embedded affine algebras, after an earlier Python implementation: lattice_branching.py
// (SimpleFactor, the Macdonald denominator, refined theta, branching from theta, unflavoured), affine_coset.py
// (numerator, refined_character, coset), mirror_extension.peel_levels and the E8 commutants of
// c8_constructions.py (e8_commutant_modules, extended_commutant) and charlib/kinds/commutant.py (build_e8,
// e16_commutant.extend, _check_counts, _assemble, fixedpoint.equal_split).
//   ch V_L(q, x) = sum_beta q^{beta^2/2} x^{pi(beta)} / phi(q)^r, pi(beta)_j = (coroot_j, beta)_G;
//   B_lambda = [x^lambda] of (affine Weyl-Kac denominator) x ch V_L, lambda integrable (Macdonald's identity).
// Deviation from the Python original (same results): the coset multiplicities [x^mu] D ch_a ch_b are computed as [x^mu] Num_a ch_b
// (D ch_a = Num_a, the denominator does not depend on the level), not by multiplying the two refined characters.
#include "charlib/branching.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <mutex>
#include <numeric>
#include <set>
#include <tuple>
#include <unordered_map>

#include "charlib/blocks.hpp"
#include "charlib/lattice.hpp"
#include "charlib/native.hpp"
#include "charlib/work.hpp"

namespace voa::charlib::branch {

namespace {

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }
long to_long(const Fmpq& x) { return fmpz_get_si(fmpq_numref(x.get())); }
long int_of(const Fmpq& x, const char* what) {
    if (!is_int(x)) throw std::logic_error(std::string("branching: ") + what + " is not an integer");
    return to_long(x);
}
Fmpq parse_q(const json& e) { return e.is_string() ? Fmpq(e.get<std::string>()) : Fmpq(e.get<long>()); }

void drop_zeros(Denom& d) {
    for (auto it = d.begin(); it != d.end();) it = fmpz_is_zero(it->second.get()) ? d.erase(it) : std::next(it);
}

IV add(const IV& a, const IV& b) {
    IV o(a);
    for (size_t i = 0; i < o.size(); ++i) o[i] += b[i];
    return o;
}
IV sub(const IV& a, const IV& b) {
    IV o(a);
    for (size_t i = 0; i < o.size(); ++i) o[i] -= b[i];
    return o;
}

// packed weights (rank <= 4, |entries| < 2^15) as hash keys
constexpr long PACK_OFF = 1L << 15;
bool packable(const IV& w) {
    if (w.size() > 4) return false;
    for (long x : w)
        if (std::labs(x) >= PACK_OFF) return false;
    return true;
}
uint64_t pack(const IV& w) {
    uint64_t k = 0;
    for (long x : w) k = (k << 16) | static_cast<uint64_t>(x + PACK_OFF);
    return k;
}

}  // namespace

// ---- factors

std::string Factor::name() const { return n.is_null() ? series : series + std::to_string(n.get<long>()); }
std::vector<IV> Factor::integrable() const { return level_weights(*rd, level); }
Fmpq Factor::h(const IV& lab) const { return conformal_weight(*rd, lab, level); }
Fmpq Factor::c() const { return Fmpq(level * rd->dim, level + rd->h_dual); }

Factor bare_factor(const std::string& series, const json& n, long level, std::vector<QV> coroots) {
    Factor x;
    x.series = series;
    x.n = n;
    x.level = level;
    x.coroots = std::move(coroots);
    x.rd = &root_data(x.name());
    const int r = x.rd->rank;
    if (!x.coroots.empty() && static_cast<int>(x.coroots.size()) != r)
        throw std::invalid_argument(x.name() + ": " + std::to_string(r) + " coroots needed");
    const auto& g = x.rd->gram;
    x.cartan.assign(static_cast<size_t>(r), IV(static_cast<size_t>(r)));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j)
            x.cartan[static_cast<size_t>(i)][static_cast<size_t>(j)] =
                int_of(Fmpq(2) * g[static_cast<size_t>(i)][static_cast<size_t>(j)] / g[static_cast<size_t>(j)][static_cast<size_t>(j)], "a Cartan entry");
    for (const auto& nr : x.rd->pos_roots) {
        IV d(static_cast<size_t>(r));
        for (int j = 0; j < r; ++j)
            for (int i = 0; i < r; ++i) d[static_cast<size_t>(j)] += nr[static_cast<size_t>(i)] * x.cartan[static_cast<size_t>(i)][static_cast<size_t>(j)];
        x.pos_roots.push_back(d);
    }
    x.W.assign(static_cast<size_t>(r), QV(static_cast<size_t>(r)));
    for (int a = 0; a < r; ++a)
        for (int b = 0; b < r; ++b) x.W[static_cast<size_t>(a)][static_cast<size_t>(b)] = x.rd->inner(x.rd->fund[static_cast<size_t>(a)], x.rd->fund[static_cast<size_t>(b)]);
    return x;
}

Factor make_factor(const json& f) {
    const json n = f.contains("n") ? f.at("n") : json();
    const long level = f.at("level").is_string() ? std::stol(f.at("level").get<std::string>()) : f.at("level").get<long>();
    std::vector<QV> crs;
    for (const auto& cr : f.at("coroots")) {
        QV v;
        for (const auto& e : cr) v.push_back(parse_q(e));
        crs.push_back(v);
    }
    Factor x = bare_factor(f.at("series").get<std::string>(), n, level, std::move(crs));
    if (static_cast<int>(x.coroots.size()) != x.rank()) throw std::invalid_argument(x.name() + ": wrong number of coroots");
    return x;
}

namespace {

// integer c with h c^T Gm c / 2 + lin . c <= bound (Python original: lattice_vectors_shifted_quadratic; float box, exact filter)
std::vector<IV> shifted_quadratic(const std::vector<QV>& Gm, const QV& lin, long h, const Fmpq& bound) {
    const int r = static_cast<int>(Gm.size());
    const lattice::QMat Gi = lattice::qinverse(Gm);
    std::vector<long double> c0(static_cast<size_t>(r), 0);
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j)
            c0[static_cast<size_t>(i)] += static_cast<long double>(fmpq_get_d(Gi[static_cast<size_t>(i)][static_cast<size_t>(j)].get())) *
                                          static_cast<long double>(fmpq_get_d(lin[static_cast<size_t>(j)].get())) / static_cast<long double>(h);
    long double cst = 0;
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j)
            cst += c0[static_cast<size_t>(i)] * static_cast<long double>(fmpq_get_d(Gm[static_cast<size_t>(i)][static_cast<size_t>(j)].get())) * c0[static_cast<size_t>(j)];
    cst *= static_cast<long double>(h) / 2;
    const long double R2 = 2 * (static_cast<long double>(fmpq_get_d(bound.get())) + cst) / static_cast<long double>(h) + 1e-9L;
    std::vector<long> rad(static_cast<size_t>(r));
    for (int i = 0; i < r; ++i) {
        const long double gii = static_cast<long double>(fmpq_get_d(Gi[static_cast<size_t>(i)][static_cast<size_t>(i)].get()));
        rad[static_cast<size_t>(i)] = static_cast<long>(std::floor(std::sqrt(std::max<long double>(0, R2 * gii)) + std::fabs(c0[static_cast<size_t>(i)]))) + 1;
    }
    std::vector<IV> out;
    IV c(static_cast<size_t>(r));
    std::function<void(int)> rec = [&](int i) {
        if (i == r) {
            Fmpq v;
            for (int a = 0; a < r; ++a) {
                if (!c[static_cast<size_t>(a)]) continue;
                for (int b = 0; b < r; ++b)
                    if (c[static_cast<size_t>(b)]) v = v + Fmpq(c[static_cast<size_t>(a)] * c[static_cast<size_t>(b)]) * Gm[static_cast<size_t>(a)][static_cast<size_t>(b)];
            }
            v = Fmpq(h) * v / Fmpq(2);
            for (int a = 0; a < r; ++a) v = v + lin[static_cast<size_t>(a)] * Fmpq(c[static_cast<size_t>(a)]);
            if (!(bound < v)) out.push_back(c);
            return;
        }
        for (long x = -rad[static_cast<size_t>(i)]; x <= rad[static_cast<size_t>(i)]; ++x) {
            c[static_cast<size_t>(i)] = x;
            rec(i + 1);
        }
    };
    rec(0);
    return out;
}

IV reflect(const Factor& f, const IV& mu, int i) {
    IV nu(mu);
    for (size_t j = 0; j < mu.size(); ++j) nu[j] -= mu[static_cast<size_t>(i)] * f.cartan[static_cast<size_t>(i)][j];
    return nu;
}

IV dominant_of(const Factor& f, IV mu) {
    for (;;) {
        int i = -1;
        for (size_t j = 0; j < mu.size(); ++j)
            if (mu[j] < 0) {
                i = static_cast<int>(j);
                break;
            }
        if (i < 0) return mu;
        mu = reflect(f, mu, i);
    }
}

Fmpq winner(const Factor& f, const IV& x, const IV& y) {
    Fmpq s;
    for (size_t a = 0; a < x.size(); ++a) {
        if (!x[a]) continue;
        for (size_t b = 0; b < y.size(); ++b)
            if (y[b]) s = s + Fmpq(x[a] * y[b]) * f.W[a][b];
    }
    return s;
}

std::vector<IV> weyl_orbit(const Factor& f, const IV& dom) {
    std::set<IV> seen{dom};
    std::vector<IV> fr{dom}, out{dom};
    while (!fr.empty()) {
        std::vector<IV> nx;
        for (const auto& mu : fr)
            for (int i = 0; i < f.rank(); ++i) {
                IV nu = reflect(f, mu, i);
                if (seen.insert(nu).second) {
                    nx.push_back(nu);
                    out.push_back(nu);
                }
            }
        fr = std::move(nx);
    }
    return out;
}

// Freudenthal: the dominant weight multiplicities of the finite irrep lam
std::map<IV, Fmpz> dominant_mults(const Factor& f, const IV& lam) {
    std::set<IV> S{lam};
    std::vector<IV> fr{lam};
    while (!fr.empty()) {
        std::vector<IV> nx;
        for (const auto& mu : fr)
            for (const auto& a : f.pos_roots) {
                IV nu = sub(mu, a);
                if (std::all_of(nu.begin(), nu.end(), [](long x) { return x >= 0; }) && S.insert(nu).second) nx.push_back(nu);
            }
        fr = std::move(nx);
    }
    const IV rho(lam.size(), 1);
    const IV lr = add(lam, rho);
    const Fmpq nl = winner(f, lr, lr);
    // by decreasing |mu + rho|^2: a dominant nu > mu has |nu + rho| > |mu + rho|
    std::vector<std::pair<Fmpq, IV>> order;
    for (const auto& mu : S) {
        const IV m = add(mu, rho);
        order.push_back({winner(f, m, m), mu});
    }
    std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return b.first < a.first; });
    std::map<IV, Fmpz> m;
    m[lam] = Fmpz(1);
    for (const auto& [nm, mu] : order) {
        if (mu == lam) continue;
        Fmpq s;
        for (const auto& a : f.pos_roots) {
            IV nu = mu;
            for (;;) {
                nu = add(nu, a);
                const IV d = dominant_of(f, nu);
                if (!S.count(d)) break;
                auto it = m.find(d);
                if (it == m.end()) throw std::logic_error("Freudenthal: a dominant weight out of order");
                Fmpq mq;
                fmpq_set_fmpz_frac(mq.get(), it->second.get(), Fmpz(1).get());
                s = s + Fmpq(2) * winner(f, nu, a) * mq;
            }
        }
        m[mu] = Fmpz(int_of(s / (nl - nm), "a Freudenthal multiplicity"));
    }
    return m;
}

const std::map<IV, Fmpz>& finite_character(const Factor& f, const IV& w) {
    static std::mutex mu;
    static std::map<std::pair<std::string, IV>, std::map<IV, Fmpz>> cache;
    const auto key = std::make_pair(f.name(), w);
    {
        std::lock_guard<std::mutex> g(mu);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    std::map<IV, Fmpz> out;
    for (const auto& [dom, mlt] : dominant_mults(f, w))
        for (const auto& x : weyl_orbit(f, dom)) fmpz_add(out[x].get(), out[x].get(), mlt.get());
    std::lock_guard<std::mutex> g(mu);
    return cache.emplace(key, std::move(out)).first->second;
}

}  // namespace

namespace {

// the points gamma in nu(Q^vee) with grade (k + h)|gamma|^2/2 + (lam + rho, gamma) <= N: (lam + rho + (k + h) gamma in
// Dynkin labels, grade), the enumeration shared by numerator() and weyl_kac_terms()
std::vector<std::pair<IV, long>> affine_points(const Factor& f, long k, const IV& lam, long N);

}  // namespace

std::vector<WKTerm> weyl_kac_terms(const Factor& f, long k, const IV& lam, long N) {
    std::vector<WKTerm> out;
    for (auto& [x, j] : affine_points(f, k, lam, N)) {
        int sign = 1;
        for (;;) {
            int i = -1;
            for (size_t a = 0; a < x.size(); ++a)
                if (x[a] < 0) {
                    i = static_cast<int>(a);
                    break;
                }
            if (i < 0) break;
            x = reflect(f, x, i);
            sign = -sign;
        }
        if (std::any_of(x.begin(), x.end(), [](long v) { return v == 0; })) continue;
        for (auto& v : x) v -= 1;
        out.push_back({j, sign, x});
    }
    return out;
}

std::map<IV, Fmpz> finite_weights(const Factor& f, const IV& hw) { return finite_character(f, hw); }

// as affine_coset.numerator of the Python original (and lattice_branching._factor_macdonald for k = 0, lam = 0)
Denom numerator(const Factor& f, long k, const IV& lam, long N) {
    Denom out;
    for (const auto& [mu0, grade] : affine_points(f, k, lam, N)) {
        if (std::any_of(mu0.begin(), mu0.end(), [](long x) { return x == 0; })) continue;
        const int r = f.rank();
        std::map<IV, long> seen{{mu0, 1}};
        std::vector<IV> fr{mu0};
        bool singular = false;
        while (!fr.empty() && !singular) {
            std::vector<IV> nx;
            for (const auto& mu : fr) {
                for (int i = 0; i < r; ++i) {
                    if (mu[static_cast<size_t>(i)] == 0) {
                        singular = true;
                        break;
                    }
                    IV nu = reflect(f, mu, i);
                    if (!seen.count(nu)) {
                        seen[nu] = -seen[mu];
                        nx.push_back(nu);
                    }
                }
                if (singular) break;
            }
            fr = std::move(nx);
        }
        if (singular) continue;
        for (const auto& [mu, e] : seen) {
            IV w(mu);
            for (auto& x : w) x -= 1;
            fmpz_add_si(out[{grade, w}].get(), out[{grade, w}].get(), e);
        }
    }
    drop_zeros(out);
    return out;
}

namespace {

std::vector<std::pair<IV, long>> affine_points(const Factor& f, long k, const IV& lam, long N) {
    const auto& rd = *f.rd;
    const int r = rd.rank;
    const auto& g = rd.gram;
    const long h = rd.h_dual, K = k + h;
    QV scale;
    for (int i = 0; i < r; ++i) scale.push_back(Fmpq(2) / g[static_cast<size_t>(i)][static_cast<size_t>(i)]);
    lattice::QMat M(static_cast<size_t>(r), QV(static_cast<size_t>(r)));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) M[static_cast<size_t>(i)][static_cast<size_t>(j)] = Fmpq(f.cartan[static_cast<size_t>(i)][static_cast<size_t>(j)]);
    const lattice::QMat cinv = lattice::qinverse(M);
    QV lrr(static_cast<size_t>(r));  // lam + rho in root coordinates
    for (int j = 0; j < r; ++j)
        for (int i = 0; i < r; ++i) lrr[static_cast<size_t>(j)] = lrr[static_cast<size_t>(j)] + Fmpq(lam[static_cast<size_t>(i)] + 1) * cinv[static_cast<size_t>(i)][static_cast<size_t>(j)];
    auto inner = [&](const QV& x, const QV& y) {
        Fmpq s;
        for (int i = 0; i < r; ++i)
            if (!x[static_cast<size_t>(i)].is_zero())
                for (int j = 0; j < r; ++j)
                    if (!y[static_cast<size_t>(j)].is_zero()) s = s + x[static_cast<size_t>(i)] * g[static_cast<size_t>(i)][static_cast<size_t>(j)] * y[static_cast<size_t>(j)];
        return s;
    };
    std::vector<QV> Gm(static_cast<size_t>(r), QV(static_cast<size_t>(r)));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) Gm[static_cast<size_t>(i)][static_cast<size_t>(j)] = scale[static_cast<size_t>(i)] * scale[static_cast<size_t>(j)] * g[static_cast<size_t>(i)][static_cast<size_t>(j)];
    QV lin;
    for (int i = 0; i < r; ++i) {
        QV e(static_cast<size_t>(r));
        e[static_cast<size_t>(i)] = scale[static_cast<size_t>(i)];
        lin.push_back(inner(lrr, e));
    }
    std::vector<std::pair<IV, long>> out;
    for (const auto& c : shifted_quadratic(Gm, lin, K, Fmpq(N))) {
        IV mu0(static_cast<size_t>(r));
        QV gam(static_cast<size_t>(r));
        for (int i = 0; i < r; ++i) gam[static_cast<size_t>(i)] = Fmpq(c[static_cast<size_t>(i)]) * scale[static_cast<size_t>(i)];
        for (int j = 0; j < r; ++j) {
            Fmpq gl;
            for (int i = 0; i < r; ++i) gl = gl + gam[static_cast<size_t>(i)] * Fmpq(f.cartan[static_cast<size_t>(i)][static_cast<size_t>(j)]);
            mu0[static_cast<size_t>(j)] = lam[static_cast<size_t>(j)] + 1 + int_of(Fmpq(K) * gl, "a numerator weight");
        }
        out.push_back({mu0, int_of(Fmpq(K) * inner(gam, gam) / Fmpq(2) + inner(lrr, gam), "a numerator grade")});
    }
    return out;
}

}  // namespace

Denom denominator(const std::vector<Factor>& fs, long N) {
    static std::mutex mu;
    static std::map<std::pair<std::string, long>, Denom> cache;
    std::string key;
    for (const auto& f : fs) key += f.name() + ";";
    {
        std::lock_guard<std::mutex> g(mu);
        auto it = cache.find({key, N});
        if (it != cache.end()) return it->second;
    }
    Denom D{{{0, IV{}}, Fmpz(1)}};
    for (const auto& f : fs) {
        const Denom Df = numerator(f, 0, IV(static_cast<size_t>(f.rank()), 0), N);
        Denom nw;
        for (const auto& [k1, c1] : D)
            for (const auto& [k2, c2] : Df) {
                if (k1.first + k2.first > N) continue;
                IV w = k1.second;
                w.insert(w.end(), k2.second.begin(), k2.second.end());
                fmpz_addmul(nw[{k1.first + k2.first, w}].get(), c1.get(), c2.get());
            }
        drop_zeros(nw);
        D = std::move(nw);
    }
    std::lock_guard<std::mutex> g(mu);
    cache[{key, N}] = D;
    return D;
}

std::vector<IV> integrable(const std::vector<Factor>& fs) {
    std::vector<IV> out{IV{}};
    for (const auto& f : fs) {
        std::vector<IV> nx;
        for (const auto& t : out)
            for (const auto& l : f.integrable()) {
                IV u = t;
                u.insert(u.end(), l.begin(), l.end());
                nx.push_back(u);
            }
        out = std::move(nx);
    }
    return out;
}

Fmpq affine_weight(const std::vector<Factor>& fs, const IV& lam) {
    Fmpq h;
    size_t pos = 0;
    for (const auto& f : fs) {
        h = h + f.h(IV(lam.begin() + static_cast<long>(pos), lam.begin() + static_cast<long>(pos + static_cast<size_t>(f.rank()))));
        pos += static_cast<size_t>(f.rank());
    }
    return h;
}

// ---- lattice branching

namespace {

struct Shifted {
    native::ShiftedLattice L;
    long D = 1;         // common denominator of the shift
    __int128 qlow = 0;  // D^2 x the least norm of L + shift
};

Shifted shifted(const std::vector<IV>& G, const QV& shift) {
    Shifted s;
    const int r = static_cast<int>(G.size());
    s.L.r = r;
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) s.L.G.push_back(G[static_cast<size_t>(i)][static_cast<size_t>(j)]);
    for (const auto& x : shift) s.D = std::lcm(s.D, fmpz_get_si(fmpq_denref(x.get())));
    bool zero = true;
    for (int i = 0; i < r; ++i) {
        const long a = shift.empty() ? 0 : to_long(shift[static_cast<size_t>(i)] * Fmpq(s.D));
        zero = zero && a == 0;
        s.L.A.push_back(a);
        s.L.B.push_back(s.D);
    }
    if (!zero) {  // the least norm (as _min_norm of the Python original: bound 2, doubled until a vector is found)
        __int128 bound = 2 * static_cast<__int128>(s.D) * s.D;
        for (;;) {
            bool any = false;
            __int128 lo = 0;
            native::enumerate(s.L, bound, [&](const std::vector<int64_t>&, __int128 q) {
                if (!any || q < lo) lo = q;
                any = true;
            });
            if (any) {
                s.qlow = lo;
                break;
            }
            bound *= 2;
        }
    }
    return s;
}

Fmpq q_to_grade(__int128 q, long D) {
    if (q > static_cast<__int128>(INT64_MAX)) throw std::overflow_error("branching: norm out of range");
    return Fmpq(static_cast<long>(q)) / Fmpq(2 * D * D);
}

}  // namespace

Branching branching_functions(const std::vector<IV>& G, const std::vector<Factor>& fs, long N, const QV& shift) {
    const int r = static_cast<int>(G.size());
    const Shifted S = shifted(G, shift);
    const long D = S.D;
    const __int128 unit = 2 * static_cast<__int128>(D) * D;  // q per unit of grade
    Branching out;
    out.low = q_to_grade(S.qlow, D);
    // pairing forms w_k = coroot_k^T G, scaled to integers; mu_k = w_k . (A + B n) / (den_k D)
    std::vector<IV> rows;
    std::vector<long> dens;
    std::vector<double> bounds;  // |mu_k| <= sqrt(|coroot_k|^2 x norm)
    for (const auto& f : fs)
        for (const auto& cr : f.coroots) {
            QV w(static_cast<size_t>(r));
            for (int j = 0; j < r; ++j)
                for (int i = 0; i < r; ++i) w[static_cast<size_t>(j)] = w[static_cast<size_t>(j)] + cr[static_cast<size_t>(i)] * Fmpq(G[static_cast<size_t>(i)][static_cast<size_t>(j)]);
            long den = 1;
            for (const auto& x : w) den = std::lcm(den, fmpz_get_si(fmpq_denref(x.get())));
            IV row;
            for (const auto& x : w) row.push_back(to_long(x * Fmpq(den)));
            rows.push_back(row);
            dens.push_back(den * D);
            Fmpq nrm;
            for (int i = 0; i < r; ++i) nrm = nrm + cr[static_cast<size_t>(i)] * w[static_cast<size_t>(i)];
            bounds.push_back(std::sqrt(fmpq_get_d(nrm.get()) * (2 * fmpq_get_d(out.low.get()) + 2.0 * static_cast<double>(N))) + 2);
        }
    const size_t nm = rows.size();
    int bits = nm ? static_cast<int>(64 / nm) : 64;
    if (bits > 21) bits = 21;
    bool can_pack = nm > 0;
    for (double b : bounds) can_pack = can_pack && b < std::ldexp(1.0, bits - 1);
    const long off = 1L << (bits - 1);
    const uint64_t mask = (1ULL << bits) - 1;
    std::vector<std::unordered_map<uint64_t, long long>> packed(static_cast<size_t>(N) + 1);
    std::vector<std::map<IV, long long>> theta(static_cast<size_t>(N) + 1);
    IV mu(nm);
    native::enumerate(S.L, S.qlow + unit * N, [&](const std::vector<int64_t>& v, __int128 q) {
        const __int128 dq = q - S.qlow;
        if (dq % unit) throw std::logic_error("branching: grades of one lattice module differ by non-integers");
        const long t = static_cast<long>(dq / unit);
        for (size_t k = 0; k < nm; ++k) {
            long s = 0;
            for (int i = 0; i < r; ++i) s += rows[k][static_cast<size_t>(i)] * (S.L.A[static_cast<size_t>(i)] + D * v[static_cast<size_t>(i)]);
            if (s % dens[k]) throw std::logic_error("a coroot pairing is not an integer: the embedding is inconsistent");
            mu[k] = s / dens[k];
        }
        if (can_pack) {
            uint64_t key = 0;
            for (size_t k = 0; k < nm; ++k) key = (key << bits) | static_cast<uint64_t>(mu[k] + off);
            packed[static_cast<size_t>(t)][key] += 1;
        } else {
            theta[static_cast<size_t>(t)][mu] += 1;
        }
    });
    if (can_pack)
        for (long t = 0; t <= N; ++t)
            for (const auto& [key, cnt] : packed[static_cast<size_t>(t)]) {
                IV m(nm);
                uint64_t k = key;
                for (size_t i = nm; i-- > 0;) {
                    m[i] = static_cast<long>(k & mask) - off;
                    k >>= bits;
                }
                theta[static_cast<size_t>(t)][m] += cnt;
            }
    // chi = theta / phi^r, then B_lambda = sum_{(n2, nu) in D} D * chi[t - n2, lambda - nu]
    const Series P = inv_eta_power(r, static_cast<int>(N) + 1);
    std::map<IV, std::vector<Fmpz>> chi;
    for (long t = 0; t <= N; ++t)
        for (const auto& [m, cnt] : theta[static_cast<size_t>(t)]) {
            auto& row = chi[m];
            if (row.empty()) row.resize(static_cast<size_t>(N) + 1);
            for (long k = 0; t + k <= N; ++k) fmpz_addmul_si(row[static_cast<size_t>(t + k)].get(), P[static_cast<size_t>(k)].get(), static_cast<long>(cnt));
        }
    const Denom Dn = denominator(fs, N);
    for (const auto& lam : integrable(fs)) {
        std::vector<Fmpz> acc(static_cast<size_t>(N) + 1);
        bool hit = false;
        for (const auto& [k, dc] : Dn) {
            auto it = chi.find(sub(lam, k.second));
            if (it == chi.end()) continue;
            hit = true;
            for (long t = 0; t + k.first <= N; ++t) fmpz_addmul(acc[static_cast<size_t>(t + k.first)].get(), dc.get(), it->second[static_cast<size_t>(t)].get());
        }
        if (!hit) continue;
        std::map<long, Fmpz> c;
        for (long t = 0; t <= N; ++t) {
            const Fmpz& v = acc[static_cast<size_t>(t)];
            if (fmpz_is_zero(v.get())) continue;
            if (fmpz_sgn(v.get()) < 0) throw std::logic_error("negative branching multiplicity: the embedding is inconsistent");
            c[t] = v;
        }
        if (!c.empty()) out.B[lam] = std::move(c);
    }
    return out;
}

std::pair<Fmpq, Series> unflavoured(const std::vector<IV>& G, long N, const QV& shift) {
    const int r = static_cast<int>(G.size());
    const Shifted S = shifted(G, shift);
    const __int128 unit = 2 * static_cast<__int128>(S.D) * S.D;
    Series num(static_cast<size_t>(N) + 1);
    native::enumerate(S.L, S.qlow + unit * N, [&](const std::vector<int64_t>&, __int128 q) {
        const __int128 dq = q - S.qlow;
        if (dq % unit) throw std::logic_error("unflavoured: non-integral grade differences");
        fmpz_add_ui(num[static_cast<size_t>(dq / unit)].get(), num[static_cast<size_t>(dq / unit)].get(), 1);
    });
    return {q_to_grade(S.qlow, S.D), series_mul(num, inv_eta_power(r, static_cast<int>(N) + 1), static_cast<int>(N) + 1)};
}

// ---- refined characters and cosets (Python original: affine_coset)

std::shared_ptr<const WChar> refined_character(const Factor& f, const IV& lam, long N) {
    static std::mutex mu;
    static std::map<std::tuple<std::string, long, IV, long>, std::shared_ptr<const WChar>> cache;
    const auto key = std::make_tuple(f.name(), f.level, lam, N);
    {
        std::lock_guard<std::mutex> g(mu);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    const int r = f.rank();
    const long k = f.level, K = k + f.rd->h_dual;
    std::vector<std::vector<std::pair<IV, Fmpz>>> Dg(static_cast<size_t>(N) + 1);
    for (const auto& [kk, c] : denominator({f}, N))
        if (kk.first >= 1) Dg[static_cast<size_t>(kk.first)].push_back({kk.second, c});
    std::vector<std::map<IV, Fmpz>> Ng(static_cast<size_t>(N) + 1);
    for (const auto& [kk, c] : numerator(f, k, lam, N)) Ng[static_cast<size_t>(kk.first)][kk.second] = c;
    // dominant weights with |w + rho|^2 <= |lam + rho|^2 + 2 K N, sorted by that norm (all (omega_a, omega_b) > 0)
    const IV rho(static_cast<size_t>(r), 1);
    const Fmpq lr = winner(f, add(lam, rho), add(lam, rho));
    const Fmpq top = lr + Fmpq(2 * K * N);
    std::vector<std::pair<Fmpq, IV>> doms;
    {
        std::vector<long> lim(static_cast<size_t>(r));
        for (int a = 0; a < r; ++a)
            lim[static_cast<size_t>(a)] = static_cast<long>(std::sqrt(fmpq_get_d(top.get()) / fmpq_get_d(f.W[static_cast<size_t>(a)][static_cast<size_t>(a)].get()))) + 1;
        IV cur(static_cast<size_t>(r));
        std::function<void(int)> rec = [&](int a) {
            if (a == r) {
                const IV x = add(cur, rho);
                const Fmpq nv = winner(f, x, x);
                if (!(top < nv)) doms.push_back({nv, cur});
                return;
            }
            for (long v = 0; v <= lim[static_cast<size_t>(a)]; ++v) {
                cur[static_cast<size_t>(a)] = v;
                rec(a + 1);
            }
            cur[static_cast<size_t>(a)] = 0;
        };
        rec(0);
        std::sort(doms.begin(), doms.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    }
    auto ch = std::make_shared<WChar>();
    std::vector<std::unordered_map<uint64_t, Fmpz>> hashed;
    for (long t = 0; t <= N; ++t) {
        const Fmpq bt = lr + Fmpq(2 * K * t);
        std::map<IV, Fmpz> res;
        for (const auto& [nv, w] : doms) {
            if (bt < nv) break;
            Fmpz c;
            auto itn = Ng[static_cast<size_t>(t)].find(w);
            if (itn != Ng[static_cast<size_t>(t)].end()) c = itn->second;
            for (long m = 1; m <= t; ++m) {
                const auto& prev = hashed[static_cast<size_t>(t - m)];
                if (prev.empty()) continue;
                for (const auto& [w1, c1] : Dg[static_cast<size_t>(m)]) {
                    const IV x = sub(w, w1);
                    if (!packable(x)) continue;  // beyond every stored weight
                    auto it = prev.find(pack(x));
                    if (it != prev.end()) fmpz_submul(c.get(), c1.get(), it->second.get());
                }
            }
            if (fmpz_is_zero(c.get())) continue;
            for (const auto& [ww, mm] : finite_character(f, w)) fmpz_addmul(res[ww].get(), c.get(), mm.get());
        }
        std::unordered_map<uint64_t, Fmpz> hm;
        for (auto it = res.begin(); it != res.end();) {
            if (fmpz_is_zero(it->second.get())) {
                it = res.erase(it);
                continue;
            }
            if (!packable(it->first)) throw std::logic_error("refined character: a weight out of the packing range");
            hm[pack(it->first)] = it->second;
            ++it;
        }
        hashed.push_back(std::move(hm));
        ch->push_back(std::move(res));
    }
    std::lock_guard<std::mutex> g(mu);
    return cache.emplace(key, ch).first->second;
}

std::map<IV, Series> coset(const Factor& f, long ka, const IV& la, long kb, const IV& lb, long N) {
    static std::mutex mu;
    static std::map<std::tuple<std::string, long, IV, long, IV, long>, std::map<IV, Series>> cache;
    const auto key = std::make_tuple(f.name(), ka, la, kb, lb, N);
    {
        std::lock_guard<std::mutex> g(mu);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    const Factor fa = bare_factor(f.series, f.n, ka), fb = bare_factor(f.series, f.n, kb), fk = bare_factor(f.series, f.n, ka + kb);
    const Denom Na = numerator(fa, ka, la, N);  // = D ch_a
    const auto cb = refined_character(fb, lb, N);
    std::map<IV, Series> out;
    for (const auto& mu_ : fk.integrable()) {
        Series s(static_cast<size_t>(N) + 1);
        for (const auto& [kk, e] : Na) {
            const IV x = sub(mu_, kk.second);
            for (long T = kk.first; T <= N; ++T) {
                const auto& row = (*cb)[static_cast<size_t>(T - kk.first)];
                auto it = row.find(x);
                if (it != row.end()) fmpz_addmul(s[static_cast<size_t>(T)].get(), e.get(), it->second.get());
            }
        }
        bool any = false;
        for (const auto& v : s) {
            if (fmpz_sgn(v.get()) < 0) throw std::logic_error("negative coset multiplicity");
            any = any || !fmpz_is_zero(v.get());
        }
        if (any) out[mu_] = std::move(s);
    }
    std::lock_guard<std::mutex> g(mu);
    cache[key] = out;
    return out;
}

std::map<std::vector<IV>, std::map<long, Fmpz>> peel_levels(const WChar& levels, const std::vector<Factor>& sub_, const std::vector<QV>& forms, long depth) {
    const Denom D = denominator(sub_, depth + 1);
    std::map<IV, std::vector<std::pair<long, Fmpz>>> by_nu;
    for (const auto& [k, dc] : D) by_nu[k.second].push_back({k.first, dc});
    const auto targets = integrable(sub_);
    std::map<IV, std::map<long, Fmpz>> out;
    for (long t = 0; t <= depth && t < static_cast<long>(levels.size()); ++t) {
        std::map<IV, Fmpz> proj;
        for (const auto& [w, m] : levels[static_cast<size_t>(t)]) {
            IV mu_;
            for (const auto& c : forms) {
                Fmpq s;
                for (size_t i = 0; i < w.size(); ++i) s = s + c[i] * Fmpq(w[i]);
                mu_.push_back(int_of(s, "a pairing with the subalgebra"));
            }
            fmpz_add(proj[mu_].get(), proj[mu_].get(), m.get());
        }
        for (const auto& [mu_, cnt] : proj)
            for (const auto& tg : targets) {
                auto it = by_nu.find(sub(tg, mu_));
                if (it == by_nu.end()) continue;
                for (const auto& [n2, dc] : it->second)
                    if (t + n2 <= depth) fmpz_addmul(out[tg][t + n2].get(), dc.get(), cnt.get());
            }
    }
    std::map<std::vector<IV>, std::map<long, Fmpz>> res;
    for (auto& [tg, acc] : out) {
        std::map<long, Fmpz> c;
        for (auto& [g, v] : acc) {
            if (fmpz_is_zero(v.get())) continue;
            if (fmpz_sgn(v.get()) < 0) throw std::logic_error("negative branching multiplicity (peel_levels)");
            c[g] = v;
        }
        if (c.empty()) continue;
        std::vector<IV> labs;
        size_t o = 0;
        for (const auto& f : sub_) {
            labs.push_back(IV(tg.begin() + static_cast<long>(o), tg.begin() + static_cast<long>(o + static_cast<size_t>(f.rank()))));
            o += static_cast<size_t>(f.rank());
        }
        res[labs] = std::move(c);
    }
    return res;
}

std::vector<IV> e8_gram() {
    std::vector<IV> G;
    for (const auto& row : root_data("E8").gram) {
        IV r;
        for (const auto& x : row) r.push_back(int_of(x, "an E8 Gram entry"));
        G.push_back(r);
    }
    return G;
}

// ---- commutant assembly

CharTable assemble_commutant(const std::vector<MSpace>& mods, const std::vector<int>& ranks, const std::vector<std::string>& blocks,
                             const std::vector<json>& gens, const Fmpq& c) {
    json vac = json::array();
    for (const auto& k : blocks) vac.push_back(block(k).vacuum());
    const auto group = gens.empty() ? std::vector<json>{vac} : current_group(blocks, gens);
    auto split = [&](const IV& lam) {
        json parts = json::array();
        size_t o = 0;
        for (int r : ranks) {
            parts.push_back(IV(lam.begin() + static_cast<long>(o), lam.begin() + static_cast<long>(o + static_cast<size_t>(r))));
            o += static_cast<size_t>(r);
        }
        return parts;
    };
    auto join = [](const json& parts) {
        IV o;
        for (const auto& p : parts)
            for (const auto& x : p) o.push_back(x.get<long>());
        return o;
    };
    std::map<IV, const MSpace*> by;
    for (const auto& m : mods) by[m.lam] = &m;
    struct Out {
        Fmpq h;
        Series s;
        json label;
        long stab;
    };
    std::vector<Out> plain, fixed;
    std::set<IV> seen;
    for (const auto& [lam, m] : by) {
        if (seen.count(lam)) continue;
        const json parts = split(lam);
        std::set<IV> orbit;
        for (const auto& J : group) {
            json acted = json::array();
            for (size_t i = 0; i < blocks.size(); ++i) acted.push_back(block(blocks[i]).act(J[i], parts[i]));
            orbit.insert(join(acted));
        }
        seen.insert(orbit.begin(), orbit.end());
        for (const auto& mu : orbit) {
            auto it = by.find(mu);
            if (it == by.end() || !(it->second->h == m->h && it->second->s == m->s)) throw Retry("B_mu and B_lambda differ: W is not the double commutant");
        }
        json orb = json::array();
        for (const auto& o : orbit) orb.push_back(o);
        const long stab = static_cast<long>(group.size() / orbit.size());
        (stab == 1 ? plain : fixed).push_back({m->h, m->s, json{{"orbit", orb}}, stab});
    }
    // _check_counts against the modules of W = Ex_H(blocks)
    const auto wm = simple_current_extension(blocks, gens, 2);
    size_t nfree = 0;
    std::vector<long> fx, got;
    for (const auto& w : wm) {
        if (w.stab == 1) ++nfree;
        else if (w.copy == 0) fx.push_back(w.stab);
    }
    for (const auto& f : fixed) got.push_back(f.stab);
    std::sort(fx.begin(), fx.end());
    std::sort(got.begin(), got.end());
    if (plain.size() != nfree || got != fx)
        throw Retry("modules " + std::to_string(plain.size()) + " + " + std::to_string(got.size()) + " fixed, expected " + std::to_string(nfree) + " + " +
                    std::to_string(fx.size()));
    CharTable t;
    t.c = c;
    auto by_h_series = [](const Out& a, const Out& b) {
        if (a.h != b.h) return a.h < b.h;
        return std::lexicographical_compare(a.s.begin(), a.s.end(), b.s.begin(), b.s.end(), [](const Fmpz& x, const Fmpz& y) { return x < y; });
    };
    std::stable_sort(plain.begin(), plain.end(), by_h_series);
    std::stable_sort(fixed.begin(), fixed.end(), by_h_series);
    for (const auto& p : plain) t.modules.push_back(Module{p.h, p.s, p.label, -1});
    // fixedpoint.equal_split: each copy = sum / stab when every fixed point has h - c/24 > 0 (else they are left open)
    for (const auto& f : fixed)
        if (fmpq_sgn((f.h - c / Fmpq(24)).get()) <= 0)
            throw std::invalid_argument("commutant: a fixed point with h - c/24 <= 0 (open: the split is not determined by the sum)");
    for (const auto& f : fixed) {
        Series s;
        for (const auto& x : f.s) {
            if (!fmpz_divisible_si(x.get(), f.stab)) throw std::logic_error("commutant: a fixed-point sum is not divisible by its stabilizer");
            Fmpz q;
            fmpz_divexact_si(q.get(), x.get(), f.stab);
            s.push_back(q);
        }
        for (long cp = 0; cp < f.stab; ++cp) t.modules.push_back(Module{f.h, s, f.label, -1});
    }
    return t;
}

}  // namespace voa::charlib::branch

// ---- E8 commutants

namespace voa::charlib {

using namespace branch;

namespace {

// the multiplicity spaces of V_E8 under the embedded algebra, each series with n terms (Python original: e8_commutant_modules)
std::vector<MSpace> e8_multiplicity_spaces(const std::vector<Factor>& fs, int n) {
    const auto G = e8_gram();
    long depth = n + 2;
    Branching B;
    for (;;) {
        B = branching_functions(G, fs, depth);
        long short_ = 0;
        for (const auto& [lam, byg] : B.B) short_ = std::max(short_, byg.begin()->first + n - 1);
        if (short_ <= depth) break;
        depth = short_ + 1;
    }
    std::vector<MSpace> out;
    for (const auto& [lam, byg] : B.B) {
        const long g0 = byg.begin()->first;
        Series ser;
        for (int i = 0; i < n; ++i) {
            auto it = byg.find(g0 + i);
            ser.push_back(it == byg.end() ? Fmpz(0) : it->second);
        }
        out.push_back({Fmpq(g0) - affine_weight(fs, lam), ser, lam, g0});
    }
    return out;
}

std::vector<Factor> factors_of(const json& spec) {
    std::vector<Factor> fs;
    for (const auto& f : spec.at("factors")) fs.push_back(make_factor(f));
    return fs;
}

std::vector<json> generators_of(const json& spec) {
    std::vector<json> gens;
    if (spec.contains("generators"))
        for (const auto& g : spec.at("generators")) gens.push_back(g);
    return gens;
}

Fmpq blocks_c(const std::vector<std::string>& blocks) {
    Fmpq cb;
    for (const auto& k : blocks) cb = cb + block(k).c;
    return cb;
}

// the native kind e8_commutant: Com_{V_E8}(Ex_H(blocks)) with fixed points (Python original: charlib/kinds/commutant.py build_e8)
CharTable build_e8_commutant(const json& spec, int n) {
    const auto fs = factors_of(spec);
    const auto blocks = spec.at("blocks").get<std::vector<std::string>>();
    std::vector<int> ranks;
    for (const auto& f : fs) ranks.push_back(f.rank());
    try {
        return assemble_commutant(e8_multiplicity_spaces(fs, n), ranks, blocks, generators_of(spec), Fmpq(8) - blocks_c(blocks));
    } catch (const Retry& e) {
        throw std::invalid_argument(std::string("e8_commutant (not buildable): ") + e.what());
    }
}

}  // namespace

// c8 recipe e8_commutant (with optional A1 currents): (h, series, label), c
std::vector<std::tuple<Fmpq, Series, json>> e8_commutant_recipe(const json& recipe, int n, Fmpq& c) {
    const auto fs = factors_of(recipe);
    Fmpq csub;
    for (const auto& f : fs) csub = csub + f.c();
    c = Fmpq(8) - csub;
    const auto mods = e8_multiplicity_spaces(fs, n);
    std::vector<std::tuple<Fmpq, Series, json>> out;
    if (!recipe.contains("currents") || recipe.at("currents").is_null() || recipe.at("currents").empty()) {
        for (const auto& m : mods) out.emplace_back(m.h, m.s, json{{"weight", m.lam}});
        return out;
    }
    // extended_commutant: Z_2 per A1 factor, lambda_i -> k_i - lambda_i
    std::vector<long> k_of;
    for (const auto& f : fs) {
        if (f.series != "A" || f.rank() != 1) throw std::invalid_argument("currents: A1 factors only");
        k_of.push_back(f.level);
    }
    std::vector<IV> gens;
    for (const auto& J : recipe.at("currents")) gens.push_back(J.get<IV>());
    const IV vac(fs.size(), 0);
    std::set<IV> group{vac};
    std::vector<IV> frontier{vac};
    while (!frontier.empty()) {
        std::vector<IV> nx;
        for (const auto& g : frontier)
            for (const auto& J : gens) {
                IV x(fs.size());
                for (size_t i = 0; i < fs.size(); ++i) x[i] = ((J[i] != 0) == (g[i] != 0)) ? 0 : k_of[i];
                if (group.insert(x).second) nx.push_back(x);
            }
        frontier = std::move(nx);
    }
    auto act = [&](const IV& J, const IV& lam) {
        IV o;
        for (size_t i = 0; i < fs.size(); ++i) {
            if (J[i] != 0 && J[i] != k_of[i]) throw std::invalid_argument("currents: not a simple current of A1");
            o.push_back(J[i] ? k_of[i] - lam[i] : lam[i]);
        }
        return o;
    };
    std::map<IV, const MSpace*> by;
    for (const auto& m : mods) by[m.lam] = &m;
    std::set<IV> seen;
    for (const auto& [lam, m] : by) {
        if (seen.count(lam)) continue;
        std::set<IV> orbit;
        for (const auto& J : group) orbit.insert(act(J, lam));
        seen.insert(orbit.begin(), orbit.end());
        if (orbit.size() < group.size()) throw std::invalid_argument("e8_commutant: a fixed point of the current group (not implemented)");
        for (const auto& mu : orbit) {
            auto it = by.find(mu);
            if (it == by.end() || !(it->second->h == m->h && it->second->s == m->s))
                throw std::logic_error("e8_commutant: B_mu and B_lambda differ: W is not the double commutant");
        }
        json orb = json::array();
        for (const auto& o : orbit) orb.push_back(o);
        out.emplace_back(m->h, m->s, json{{"orbit", orb}});
    }
    return out;
}

void register_e8_commutant_kind() { register_kind("e8_commutant", build_e8_commutant); }

}  // namespace voa::charlib
