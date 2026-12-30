// Lattice VOAs and orbifolds (lib/charlib/lattice.hpp): a line-by-line port of the lattice_genus.py and
// lattice_orbifold.py builders of an earlier Python implementation, on exact arithmetic.
#include "charlib/lattice.hpp"

#include <flint/fmpq_mat.h>
#include <flint/fmpz_mat.h>

#include <algorithm>
#include <cmath>
#include <tuple>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

#include "charlib/native.hpp"

namespace voa::charlib::lattice {

namespace {

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }
long to_long(const Fmpq& x) { return fmpz_get_si(fmpq_numref(x.get())); }
long den_of(const Fmpq& x) { return fmpz_get_si(fmpq_denref(x.get())); }
Fmpq frac(const Fmpq& x) { return x.mod(Fmpq(1)); }

Fmpq from128(__int128 v) {
    const bool neg = v < 0;
    unsigned __int128 u = neg ? static_cast<unsigned __int128>(-v) : static_cast<unsigned __int128>(v);
    Fmpz z;
    fmpz_set_uiui(z.get(), static_cast<ulong>(u >> 64), static_cast<ulong>(u));
    if (neg) fmpz_neg(z.get(), z.get());
    Fmpq q;
    fmpq_set_fmpz_frac(q.get(), z.get(), Fmpz(1).get());
    return q;
}

__int128 floor128(const Fmpq& x) {
    Fmpz f;
    fmpz_fdiv_q(f.get(), fmpq_numref(x.get()), fmpq_denref(x.get()));
    if (!fmpz_fits_si(f.get())) throw std::overflow_error("lattice: bound too large");
    return static_cast<__int128>(fmpz_get_si(f.get()));
}

QMat qmat(const IMat& m) {
    QMat q;
    for (const auto& row : m) {
        QVec r;
        for (long x : row) r.emplace_back(x);
        q.push_back(r);
    }
    return q;
}

QMat mul(const QMat& A, const QMat& B) {
    QMat C(A.size(), QVec(B.empty() ? 0 : B[0].size()));
    for (size_t i = 0; i < A.size(); ++i)
        for (size_t t = 0; t < B.size(); ++t)
            if (!A[i][t].is_zero())
                for (size_t j = 0; j < B[0].size(); ++j) C[i][j] = C[i][j] + A[i][t] * B[t][j];
    return C;
}

QMat transpose(const QMat& A) {
    if (A.empty()) return {};
    QMat T(A[0].size(), QVec(A.size()));
    for (size_t i = 0; i < A.size(); ++i)
        for (size_t j = 0; j < A[0].size(); ++j) T[j][i] = A[i][j];
    return T;
}

QVec vec(const QMat& A, const QVec& v) {
    QVec o(A.size());
    for (size_t i = 0; i < A.size(); ++i)
        for (size_t j = 0; j < v.size(); ++j) o[i] = o[i] + A[i][j] * v[j];
    return o;
}

Fmpq ip(const QMat& G, const QVec& a, const QVec& b) {
    Fmpq s;
    for (size_t i = 0; i < a.size(); ++i)
        if (!a[i].is_zero())
            for (size_t j = 0; j < b.size(); ++j) s = s + a[i] * G[i][j] * b[j];
    return s;
}

struct FmpqMat {
    fmpq_mat_t m;
    FmpqMat(const QMat& A) {
        fmpq_mat_init(m, static_cast<slong>(A.size()), A.empty() ? 0 : static_cast<slong>(A[0].size()));
        for (size_t i = 0; i < A.size(); ++i)
            for (size_t j = 0; j < A[i].size(); ++j) fmpq_set(fmpq_mat_entry(m, i, j), A[i][j].get());
    }
    ~FmpqMat() { fmpq_mat_clear(m); }
};

QMat inverse(const QMat& A) {
    FmpqMat M(A), I(A);
    if (!fmpq_mat_inv(I.m, M.m)) throw std::invalid_argument("lattice: singular matrix");
    QMat out(A.size(), QVec(A.size()));
    for (size_t i = 0; i < A.size(); ++i)
        for (size_t j = 0; j < A.size(); ++j) fmpq_set(out[i][j].get(), fmpq_mat_entry(I.m, i, j));
    return out;
}

Fmpq det_q(const QMat& A) {
    if (A.empty()) return Fmpq(1);
    FmpqMat M(A);
    Fmpq d;
    fmpq_mat_det(d.get(), M.m);
    return d;
}

// HNF rows (FLINT fmpz_mat_hnf) of an integer matrix
std::vector<std::vector<Fmpz>> hnf(const std::vector<std::vector<Fmpz>>& rows) {
    const slong r = static_cast<slong>(rows.size()), c = rows.empty() ? 0 : static_cast<slong>(rows[0].size());
    fmpz_mat_t M, H;
    fmpz_mat_init(M, r, c);
    fmpz_mat_init(H, r, c);
    for (slong i = 0; i < r; ++i)
        for (slong j = 0; j < c; ++j) fmpz_set(fmpz_mat_entry(M, i, j), rows[static_cast<size_t>(i)][static_cast<size_t>(j)].get());
    fmpz_mat_hnf(H, M);
    std::vector<std::vector<Fmpz>> out(static_cast<size_t>(r), std::vector<Fmpz>(static_cast<size_t>(c)));
    for (slong i = 0; i < r; ++i)
        for (slong j = 0; j < c; ++j) fmpz_set(out[static_cast<size_t>(i)][static_cast<size_t>(j)].get(), fmpz_mat_entry(H, i, j));
    fmpz_mat_clear(M);
    fmpz_mat_clear(H);
    return out;
}

// an integer basis (rows) of Z^r cap ker A (A rational rows of length r): the rows of the HNF of [A^T | I] whose
// first block vanishes
QMat saturated_kernel(const QMat& A) {
    const size_t r = A[0].size(), p = A.size();
    long den = 1;
    for (const auto& row : A)
        for (const auto& x : row) den = std::lcm(den, den_of(x));
    std::vector<std::vector<Fmpz>> M;
    for (size_t i = 0; i < r; ++i) {
        std::vector<Fmpz> row;
        for (size_t j = 0; j < p; ++j) {
            const Fmpq v = A[j][i] * Fmpq(den);
            row.emplace_back(fmpq_numref(v.get()));
        }
        for (size_t t = 0; t < r; ++t) row.emplace_back(static_cast<long>(i == t));
        M.push_back(row);
    }
    const auto H = hnf(M);
    QMat out;
    for (const auto& row : H) {
        bool z = true;
        for (size_t j = 0; j < p; ++j) z = z && fmpz_is_zero(row[j].get());
        if (!z) continue;
        QVec v;
        bool any = false;
        for (size_t t = 0; t < r; ++t) {
            Fmpq q;
            fmpq_set_fmpz_frac(q.get(), row[p + t].get(), Fmpz(1).get());
            any = any || !q.is_zero();
            v.push_back(q);
        }
        if (any) out.push_back(v);
    }
    return out;
}

QMat hnf_rows(const QMat& vectors, size_t k) {
    std::vector<std::vector<Fmpz>> M;
    for (const auto& v : vectors) {
        std::vector<Fmpz> row;
        for (size_t j = 0; j < k; ++j) row.emplace_back(fmpq_numref(v[j].get()));
        M.push_back(row);
    }
    QMat out;
    for (const auto& row : hnf(M)) {
        QVec v;
        bool any = false;
        for (const auto& x : row) {
            Fmpq q;
            fmpq_set_fmpz_frac(q.get(), x.get(), Fmpz(1).get());
            any = any || !q.is_zero();
            v.push_back(q);
        }
        if (any) out.push_back(v);
    }
    return out;
}

// representatives of Z^k / span(basis) (Python original: _smith_classes, a depth-first walk, frontier.pop())
std::vector<QVec> smith_classes(const QMat& basis, size_t k) {
    const Fmpq det = det_q(basis);
    const long d = std::labs(to_long(det));
    const QMat Bi = inverse(basis);
    auto key = [&](const QVec& v) {
        std::string s;
        for (size_t j = 0; j < k; ++j) {
            Fmpq c;
            for (size_t i = 0; i < k; ++i) c = c + v[i] * Bi[i][j];
            s += frac(c).str() + ",";
        }
        return s;
    };
    std::vector<QVec> reps, frontier{QVec(k)};
    std::set<std::string> seen{key(frontier[0])};
    while (!frontier.empty()) {
        QVec v = frontier.back();
        frontier.pop_back();
        reps.push_back(v);
        for (size_t j = 0; j < k; ++j) {
            QVec w = v;
            w[j] = w[j] + Fmpq(1);
            if (seen.insert(key(w)).second) frontier.push_back(w);
        }
    }
    if (static_cast<long>(reps.size()) != d) throw std::logic_error("lattice: coset enumeration failed");
    return reps;
}

Series one(int n) {
    Series s(static_cast<size_t>(n));
    if (n) fmpz_one(s[0].get());
    return s;
}

// prod_{j>=1} (1 - sign q^{j-1/2})^{-r} in powers of q^{1/2}, 2n terms (Python original: _half_series)
Series half_series(long r, int n, long sign) {
    const int m = 2 * n;
    Series out = one(m);
    for (int k = 1; k < m; k += 2)
        for (long t = 0; t < r; ++t)
            for (int i = k; i < m; ++i) {
                if (sign > 0) fmpz_add(out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i - k)].get());
                else fmpz_sub(out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i - k)].get());
            }
    return out;
}

// prod (1 + q^j)^{-m}, n terms (Python original: _plus_series / the theta twining trace)
Series plus_series(long m, int n) {
    Series out = one(n);
    for (int j = 1; j < n; ++j)
        for (long t = 0; t < m; ++t)
            for (int i = j; i < n; ++i) fmpz_sub(out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i - j)].get());
    return out;
}

Series slice(const Series& s, int j, int n) {
    if (j + n > static_cast<int>(s.size())) throw std::logic_error("lattice: a module starts too far above its coset (depth)");
    return Series(s.begin() + j, s.begin() + j + n);
}

int first_nonzero(const Series& s) {
    for (size_t i = 0; i < s.size(); ++i)
        if (!fmpz_is_zero(s[i].get())) return static_cast<int>(i);
    return -1;
}

Series halve(const Series& s, const std::string& what) {
    Series o;
    for (const auto& x : s) {
        if (!fmpz_is_even(x.get())) throw std::logic_error(what);
        Fmpz h;
        fmpz_divexact_ui(h.get(), x.get(), 2);
        o.push_back(h);
    }
    return o;
}

}  // namespace

QMat kernel_basis(const QMat& A) { return saturated_kernel(A); }
std::vector<QVec> coset_reps(const QMat& basis, size_t k) { return smith_classes(basis, k); }
QMat qinverse(const QMat& A) { return inverse(A); }

// ------------------------------------------------------------------ theta
std::pair<Fmpq, Series> theta(const QMat& gram, const QVec& shift, int n, const std::vector<long>* signs, int step) {
    const size_t k = gram.size();
    long den = 1;
    for (const auto& row : gram)
        for (const auto& x : row) den = std::lcm(den, den_of(x));
    long D = 1;
    for (const auto& x : shift) D = std::lcm(D, den_of(x));
    native::ShiftedLattice L;
    L.r = static_cast<int>(k);
    for (size_t i = 0; i < k; ++i)
        for (size_t j = 0; j < k; ++j) L.G.push_back(to_long(gram[i][j] * Fmpq(den)));
    for (size_t i = 0; i < k; ++i) {
        L.A.push_back(to_long(shift[i] * Fmpq(D)));
        L.B.push_back(D);
    }
    const Fmpq D2(D * D);
    // {scaled norm x^T (den gram) x: signed count} with scaled norm <= bound; counted by the exact integer Q = D^2 x scaled
    // norm (one map entry per distinct norm, rationals made once per norm)
    auto counts = [&](const Fmpq& bound, bool use_signs) {
        std::map<__int128, long long> byq;
        native::enumerate(L, floor128(bound * D2), [&](const std::vector<int64_t>& pt, __int128 q) {
            long sgn = 1;
            if (use_signs) {
                long t = 0;
                for (size_t i = 0; i < k; ++i) t += (*signs)[i] * pt[i];
                sgn = (t % 2 == 0) ? 1 : -1;
            }
            byq[q] += sgn;
        });
        std::map<std::string, std::pair<Fmpq, Fmpz>> out;
        for (const auto& [q, cnt] : byq) {
            if (!cnt) continue;
            const Fmpq nrm = from128(q) / D2;
            auto& e = out[nrm.str()];
            e.first = nrm;
            fmpz_add_si(e.second.get(), e.second.get(), static_cast<long>(cnt));
        }
        for (auto it = out.begin(); it != out.end();) it = fmpz_is_zero(it->second.second.get()) ? out.erase(it) : std::next(it);
        return out;
    };
    Fmpq bound(4);
    std::map<std::string, std::pair<Fmpq, Fmpz>> c0;
    for (;;) {
        c0 = counts(bound * Fmpq(den), false);
        if (!c0.empty()) break;
        bound = bound * Fmpq(2);
    }
    Fmpq n0 = c0.begin()->second.first;
    for (const auto& [s, e] : c0)
        if (e.first < n0) n0 = e.first;
    const bool use = signs != nullptr && std::any_of(signs->begin(), signs->end(), [](long w) { return w != 0; });
    const auto cs = counts(n0 + Fmpq(2 * den * (n - 1), step), use);
    const Fmpq h0 = n0 / Fmpq(den) / Fmpq(2);
    Series ser(static_cast<size_t>(n));
    for (const auto& [s, e] : cs) {
        const Fmpq x = (e.first / Fmpq(den) / Fmpq(2) - h0) * Fmpq(step);
        if (!is_int(x)) throw std::logic_error("theta: norms differ by a non-multiple of 1/step");
        const long xi = to_long(x);
        if (xi < n) fmpz_add(ser[static_cast<size_t>(xi)].get(), ser[static_cast<size_t>(xi)].get(), e.second.get());
    }
    return {h0, ser};
}

// ------------------------------------------------------------------ Lattice
Lattice::Lattice(const IMat& gram) : r_(static_cast<int>(gram.size())), G_(qmat(gram)) {
    for (int i = 0; i < r_; ++i) {
        if (gram[static_cast<size_t>(i)][static_cast<size_t>(i)] % 2 || gram[static_cast<size_t>(i)][static_cast<size_t>(i)] <= 0)
            throw std::invalid_argument("not an even positive lattice");
        for (int j = 0; j < r_; ++j)
            if (gram[static_cast<size_t>(i)][static_cast<size_t>(j)] != gram[static_cast<size_t>(j)][static_cast<size_t>(i)])
                throw std::invalid_argument("Gram matrix is not symmetric");
    }
    const Fmpq d = det_q(G_);
    if (fmpq_sgn(d.get()) <= 0) throw std::invalid_argument("Gram matrix is not positive definite");
    det_ = Fmpz(fmpq_numref(d.get()));
}

std::vector<QVec> Lattice::cosets() const {
    const QMat Gi = inverse(G_);
    std::vector<QVec> gens;
    for (int j = 0; j < r_; ++j) {
        QVec g;
        for (int i = 0; i < r_; ++i) g.push_back(frac(Gi[static_cast<size_t>(i)][static_cast<size_t>(j)]));
        gens.push_back(g);
    }
    auto key = [](const QVec& v) {
        std::string s;
        for (const auto& x : v) s += x.str() + ",";
        return s;
    };
    std::vector<QVec> out, frontier{QVec(static_cast<size_t>(r_))};
    std::set<std::string> seen{key(frontier[0])};
    while (!frontier.empty()) {
        QVec v = frontier.back();
        frontier.pop_back();
        out.push_back(v);
        for (const auto& g : gens) {
            QVec w;
            for (size_t i = 0; i < v.size(); ++i) w.push_back(frac(v[i] + g[i]));
            if (seen.insert(key(w)).second) frontier.push_back(w);
        }
    }
    if (Fmpz(static_cast<long>(out.size())) != det_) throw std::logic_error("discriminant group has the wrong order");
    std::sort(out.begin(), out.end(), [](const QVec& a, const QVec& b) {
        for (size_t i = 0; i < a.size(); ++i)
            if (a[i] != b[i]) return a[i] < b[i];
        return false;
    });
    return out;
}

std::vector<QVec> Lattice::two_torsion() const {
    std::vector<QVec> out;
    for (const auto& a : cosets())
        if (std::all_of(a.begin(), a.end(), [](const Fmpq& x) { return is_int(Fmpq(2) * x); })) out.push_back(a);
    return out;
}

std::string coset_label(const QVec& a) {
    std::string s = "a=";
    for (size_t i = 0; i < a.size(); ++i) s += (i ? "," : "") + a[i].str();
    return s;
}

// ------------------------------------------------------------------ V_L and V_L^+
std::vector<Mod> lattice_voa_modules(const IMat& gram, int n) {
    const Lattice L(gram);
    const Series eta = inv_eta_power(L.r(), n);
    std::vector<Mod> out;
    for (const auto& a : L.cosets()) {
        auto [h, th] = L.coset_theta(a, n);
        out.push_back({h, series_mul(th, eta, n), coset_label(a)});
    }
    return out;
}

std::vector<Mod> vl_plus_modules(const IMat& gram, int n_terms) {
    const Lattice L(gram);
    const int r = L.r();
    const auto R = L.two_torsion();
    int t = 0;
    while ((1UL << t) < R.size()) ++t;
    if ((1UL << t) != R.size() || (r - t) % 2) throw std::logic_error("V_L^+: the 2-torsion of the discriminant group has an impossible order");
    const int n = n_terms + 2;
    const Series eta = inv_eta_power(r, n);
    const Series tw = plus_series(r, n);  // tr theta on V_L
    const QVec zero(static_cast<size_t>(r));
    const Series full = series_mul(L.coset_theta(zero, n).second, eta, n);
    Series plus, minus;
    for (int i = 0; i < n; ++i) {
        Fmpz a, b;
        fmpz_add(a.get(), full[static_cast<size_t>(i)].get(), tw[static_cast<size_t>(i)].get());
        fmpz_sub(b.get(), full[static_cast<size_t>(i)].get(), tw[static_cast<size_t>(i)].get());
        fmpz_fdiv_q_ui(a.get(), a.get(), 2);  // floor division, as Python's //
        fmpz_fdiv_q_ui(b.get(), b.get(), 2);
        plus.push_back(a);
        minus.push_back(b);
    }
    const int k = first_nonzero(minus);
    std::vector<Mod> mods{{Fmpq(0), slice(plus, 0, n_terms), "V+"}, {Fmpq(k), slice(minus, k, n_terms), "V-"}};
    std::set<std::string> seen;
    auto key = [](const QVec& v) {
        std::string s;
        for (const auto& x : v) s += x.str() + ",";
        return s;
    };
    for (const auto& a : L.cosets()) {
        QVec neg;
        for (const auto& x : a) neg.push_back(frac(Fmpq(0) - x));
        if (a == zero || seen.count(key(a))) continue;
        seen.insert(key(a));
        seen.insert(key(neg));
        auto [h, th] = L.coset_theta(a, n);
        const Series ser = slice(series_mul(th, eta, n), 0, n_terms);
        const std::string lab = coset_label(a);
        if (a == neg) {
            const Series hf = halve(ser, "V_{a+L} with 2a in L has an odd coefficient");
            mods.push_back({h, hf, lab + ",+"});
            mods.push_back({h, hf, lab + ",-"});
        } else {
            mods.push_back({h, ser, lab});
        }
    }
    const Series A = half_series(r, n, 1), B = half_series(r, n, -1);
    const long dT = 1L << ((r - t) / 2);
    Series tp, tm;
    for (size_t i = 0; i < A.size(); ++i) {
        Fmpz s, d;
        fmpz_add(s.get(), A[i].get(), B[i].get());
        fmpz_sub(d.get(), A[i].get(), B[i].get());
        fmpz_mul_si(s.get(), s.get(), dT);
        fmpz_mul_si(d.get(), d.get(), dT);
        if (!fmpz_is_even(s.get()) || !fmpz_is_even(d.get())) throw std::logic_error("twisted characters are not integral");
        fmpz_divexact_ui(s.get(), s.get(), 2);
        fmpz_divexact_ui(d.get(), d.get(), 2);
        tp.push_back(s);
        tm.push_back(d);
    }
    for (size_t c = 0; c < R.size(); ++c) {
        const std::string tag = R.size() == 1 ? "" : std::to_string(c);
        Series sp, sm;
        for (int i = 0; i < n_terms; ++i) {
            sp.push_back(tp[static_cast<size_t>(2 * i)]);
            sm.push_back(tm[static_cast<size_t>(2 * i + 1)]);
        }
        mods.push_back({Fmpq(r, 16), sp, "T" + tag + "+"});
        mods.push_back({Fmpq(r, 16) + Fmpq(1, 2), sm, "T" + tag + "-"});
    }
    Fmpz expect;
    fmpz_add_si(expect.get(), L.det().get(), 7 * static_cast<long>(R.size()));
    fmpz_fdiv_q_ui(expect.get(), expect.get(), 2);
    if (Fmpz(static_cast<long>(mods.size())) != expect) throw std::logic_error("V_L^+: wrong number of modules");
    return mods;
}

// ------------------------------------------------------------------ V_L^g, g an involution
namespace {

struct Involution {
    Lattice L;
    QMat G, g, N, M, GN;
    int r, k, m;
    QVec beta;
    Fmpq detN = Fmpq(1);

    Involution(const IMat& gram, const IMat& g0, const QVec& b) : L(gram), G(qmat(gram)), g(qmat(g0)), r(static_cast<int>(gram.size())) {
        QMat one(static_cast<size_t>(r), QVec(static_cast<size_t>(r)));
        for (int i = 0; i < r; ++i) one[static_cast<size_t>(i)][static_cast<size_t>(i)] = Fmpq(1);
        if (mul(mul(transpose(g), G), g) != G) throw std::invalid_argument("g0 is not an isometry of L");
        if (mul(g, g) != one) throw std::invalid_argument("g0 is not an involution");
        QMat gm1 = g, gp1 = g;
        for (int i = 0; i < r; ++i) {
            gm1[static_cast<size_t>(i)][static_cast<size_t>(i)] = gm1[static_cast<size_t>(i)][static_cast<size_t>(i)] - Fmpq(1);
            gp1[static_cast<size_t>(i)][static_cast<size_t>(i)] = gp1[static_cast<size_t>(i)][static_cast<size_t>(i)] + Fmpq(1);
        }
        N = saturated_kernel(gm1);
        M = saturated_kernel(gp1);
        k = static_cast<int>(N.size());
        m = static_cast<int>(M.size());
        beta = b.empty() ? QVec(static_cast<size_t>(r)) : b;
        if (vec(g, beta) != beta) throw std::invalid_argument("beta is not fixed by g0");
        for (const auto& x : one) {
            const Fmpq t = Fmpq(2) * ip(G, beta, x) + ip(G, x, vec(g, x)) / Fmpq(2);
            if (!is_int(t)) throw std::invalid_argument("g = exp(2 pi i beta) g0^ does not have order 2");
        }
        if (k) {
            GN = mul(mul(N, G), transpose(N));
            detN = det_q(GN);
        }
    }
    QVec gx(const QVec& x) const { return vec(g, x); }
    std::optional<QVec> fixed_vector(const QVec& lam) const {
        for (long mask = 0; mask < (1L << r); ++mask) {  // itertools.product((0, 1), repeat=r): first coordinate slowest
            QVec x;
            for (int i = 0; i < r; ++i) x.push_back(lam[static_cast<size_t>(i)] + Fmpq((mask >> (r - 1 - i)) & 1));
            const QVec gxv = gx(x);
            QVec p;
            bool ok = true;
            for (int i = 0; i < r; ++i) {
                p.push_back((x[static_cast<size_t>(i)] + gxv[static_cast<size_t>(i)]) / Fmpq(2));
                ok = ok && is_int(p.back() - lam[static_cast<size_t>(i)]);
            }
            if (ok) return p;
        }
        return std::nullopt;
    }
    QVec to_N(const QVec& x) const {
        QMat rhs;
        for (const auto& nj : N) rhs.push_back({ip(G, nj, x)});
        const QMat z = mul(inverse(GN), rhs);
        QVec out;
        for (const auto& row : z) out.push_back(row[0]);
        QVec back(static_cast<size_t>(r));
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < r; ++j) back[static_cast<size_t>(j)] = back[static_cast<size_t>(j)] + out[static_cast<size_t>(i)] * N[static_cast<size_t>(i)][static_cast<size_t>(j)];
        if (back != x) throw std::logic_error("vector not in N_R");
        return out;
    }
    std::optional<std::pair<Fmpq, Series>> twining(const QVec& lam, int n) const {
        const auto mu = fixed_vector(lam);
        if (!mu) return std::nullopt;
        if (k == 0) return std::make_pair(Fmpq(0), one(n));
        const QVec z = to_N(*mu);
        std::vector<long> w;
        for (const auto& nj : N) {
            const Fmpq x = Fmpq(2) * ip(G, beta, nj);
            if (!is_int(x)) throw std::logic_error("2 <beta, N> not integral");
            w.push_back(((to_long(x) % 2) + 2) % 2);
        }
        return theta(GN, z, n, &w);
    }
};

}  // namespace

std::vector<Mod> involution_orbifold_modules(const IMat& gram, const IMat& g0, const QVec& beta, int n_terms) {
    const Involution inv(gram, g0, beta);
    const Lattice& L = inv.L;
    const int r = inv.r, m = inv.m, k = inv.k;
    const int n = n_terms + 2;
    const Series eta = inv_eta_power(r, n);
    const Series tw_fac = series_mul(plus_series(m, n), inv_eta_power(k, n), n);
    std::vector<Mod> mods;
    std::set<std::string> seen;
    auto key = [](const QVec& v) {
        std::string s;
        for (const auto& x : v) s += x.str() + ",";
        return s;
    };
    long s = 0;
    for (const auto& lam : L.cosets()) {
        if (seen.count(key(lam))) continue;
        QVec glam;
        for (const auto& x : inv.gx(lam)) glam.push_back(frac(x));
        seen.insert(key(lam));
        seen.insert(key(glam));
        auto [h, th] = L.coset_theta(lam, n);
        const Series full = series_mul(th, eta, n);
        const std::string lab = coset_label(lam);
        if (glam != lam) {
            mods.push_back({h, slice(full, 0, n_terms), lab});
            continue;
        }
        ++s;
        const auto tw = inv.twining(lam, n);
        if (!tw) {
            const Series hf = halve(full, "stable coset without fixed vectors has odd character");
            mods.push_back({h, slice(hf, 0, n_terms), lab + ",+"});
            mods.push_back({h, slice(hf, 0, n_terms), lab + ",-"});
            continue;
        }
        const Series twc0 = series_mul(tw->second, tw_fac, n);
        const Fmpq off = tw->first - h;
        if (!is_int(off) || fmpq_sgn(off.get()) < 0) throw std::logic_error("twining character starts below the module");
        Series twc(static_cast<size_t>(n));
        for (int i = 0; i + to_long(off) < n; ++i) twc[static_cast<size_t>(i + to_long(off))] = twc0[static_cast<size_t>(i)];
        Series plus, minus;
        for (int i = 0; i < n; ++i) {
            Fmpz a, b;
            fmpz_add(a.get(), full[static_cast<size_t>(i)].get(), twc[static_cast<size_t>(i)].get());
            fmpz_sub(b.get(), full[static_cast<size_t>(i)].get(), twc[static_cast<size_t>(i)].get());
            plus.push_back(a);
            minus.push_back(b);
        }
        for (const auto& [sign, ser0] : {std::make_pair(std::string("+"), plus), std::make_pair(std::string("-"), minus)}) {
            const Series ser = halve(ser0, "eigenspace characters of " + lab + " are not integral");
            const int j = first_nonzero(ser);
            if (j < 0) throw std::logic_error("empty eigenspace in " + lab);
            for (const auto& x : ser)
                if (fmpz_sgn(x.get()) < 0) throw std::logic_error("negative eigenspace character in " + lab);
            mods.push_back({h + Fmpq(j), slice(ser, j, n_terms), lab + "," + sign});
        }
    }
    // the twisted sector
    long c = 1;
    std::vector<std::pair<Fmpq, Series>> thetas;
    if (k) {
        const QMat GNinv = inverse(inv.GN);
        QMat proj;  // pi_N(e_i) in dual-basis coordinates: <e_i, N_j>
        for (int i = 0; i < r; ++i) {
            QVec ei(static_cast<size_t>(r));
            ei[static_cast<size_t>(i)] = Fmpq(1);
            QVec row;
            for (const auto& nj : inv.N) row.push_back(ip(inv.G, ei, nj));
            proj.push_back(row);
        }
        const QMat basis = hnf_rows(proj, static_cast<size_t>(k));
        const auto reps = smith_classes(basis, static_cast<size_t>(k));
        QVec bN;
        for (const auto& nj : inv.N) bN.push_back(ip(inv.G, inv.beta, nj));
        const QMat Gp = mul(mul(basis, GNinv), transpose(basis));
        const QMat Bi = inverse(basis);
        c = static_cast<long>(reps.size());
        for (const auto& rep : reps) {
            QVec nu;
            for (int i = 0; i < k; ++i) nu.push_back(rep[static_cast<size_t>(i)] + bN[static_cast<size_t>(i)]);
            QVec shift(static_cast<size_t>(k));
            for (int j = 0; j < k; ++j)
                for (int i = 0; i < k; ++i) shift[static_cast<size_t>(j)] = shift[static_cast<size_t>(j)] + nu[static_cast<size_t>(i)] * Bi[static_cast<size_t>(i)][static_cast<size_t>(j)];
            thetas.push_back(theta(Gp, shift, 2 * n, nullptr, 2));
        }
    } else {
        thetas.push_back({Fmpq(0), one(2 * n)});
    }
    if (s % c) throw std::logic_error("twisted modules do not distribute over the classes");
    const Fmpq d2 = Fmpq((1L << m) * c * c) / (Fmpq(s) * inv.detN);
    if (!is_int(d2)) throw std::logic_error("twisted ground-state multiplicity^2 is not an integer");
    Fmpz d, rem;
    fmpz_sqrtrem(d.get(), rem.get(), fmpq_numref(d2.get()));
    if (!fmpz_is_zero(rem.get())) throw std::logic_error("twisted ground-state multiplicity^2 is not a square");
    const Series A = half_series(m, n, 1);
    const Series Bk = inv_eta_power(k, 2 * n);
    Series Bh(static_cast<size_t>(2 * n));
    for (int i = 0; i < n; ++i) Bh[static_cast<size_t>(2 * i)] = Bk[static_cast<size_t>(i)];
    const Series common = series_mul(A, Bh, 2 * n);
    for (size_t ci = 0; ci < thetas.size(); ++ci) {
        const Series tot = series_mul(Series(thetas[ci].second.begin(), thetas[ci].second.begin() + 2 * n), common, 2 * n);
        const Fmpq base = Fmpq(m, 16) + thetas[ci].first;
        for (int parity = 0; parity < 2; ++parity) {
            Series ser;
            for (int i = 0; i < n; ++i) {
                Fmpz v;
                fmpz_mul(v.get(), d.get(), tot[static_cast<size_t>(2 * i + parity)].get());
                ser.push_back(v);
            }
            const int j = first_nonzero(ser);
            if (j < 0) continue;
            for (long copy = 0; copy < s / c; ++copy)
                mods.push_back({base + Fmpq(parity, 2) + Fmpq(j), slice(ser, j, n_terms),
                                "T" + std::to_string(ci) + "." + std::to_string(copy) + (parity == 0 ? "+" : "-")});
        }
    }
    Fmpz tot;
    fmpz_add_si(tot.get(), L.det().get(), 7 * s);
    if (!fmpz_is_even(tot.get())) throw std::logic_error("det/2 + 7s/2 is not an integer");
    fmpz_divexact_ui(tot.get(), tot.get(), 2);
    if (Fmpz(static_cast<long>(mods.size())) != tot) throw std::logic_error("V_L^g: wrong number of modules");
    return mods;
}

namespace {

// prod (1 - q^{3j})^{-1}, n terms
Series series_q3(int n) {
    Series out = one(n);
    for (int j = 1; 3 * j < n; ++j)
        for (int i = 3 * j; i < n; ++i) fmpz_add(out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i - 3 * j)].get());
    return out;
}

// prod (1 - q^j)^{e}, n terms, any integer e
Series phi_power(long e, int n) {
    if (e <= 0) return inv_eta_power(-e, n);
    Series num = one(n);
    for (int j = 1; j < n; ++j)
        for (long t = 0; t < e; ++t)
            for (int i = n - 1; i >= j; --i) fmpz_sub(num[static_cast<size_t>(i)].get(), num[static_cast<size_t>(i)].get(), num[static_cast<size_t>(i - j)].get());
    return num;
}

// sum over x in Z^k of weight 2 (w.x = 0 mod 3) or -1 times q^{x^T GN x / 2}, n terms (GN even integral)
Series theta_re3(const QMat& GN, const std::vector<long>& w, int n) {
    const size_t k = GN.size();
    native::ShiftedLattice L;
    L.r = static_cast<int>(k);
    for (size_t i = 0; i < k; ++i)
        for (size_t j = 0; j < k; ++j) L.G.push_back(to_long(GN[i][j]));
    L.A.assign(k, 0);
    L.B.assign(k, 1);
    std::vector<long long> acc(static_cast<size_t>(n), 0);
    native::enumerate(L, static_cast<__int128>(2 * (n - 1)), [&](const std::vector<int64_t>& pt, __int128 q) {
        long t = 0;
        for (size_t i = 0; i < k; ++i) t += w[i] * pt[i];
        acc[static_cast<size_t>(q / 2)] += (((t % 3) + 3) % 3 == 0) ? 2 : -1;
    });
    Series out;
    for (long long v : acc) out.emplace_back(static_cast<long>(v));
    return out;
}

}  // namespace

std::vector<Mod> s3_orbifold_modules(const IMat& gram, const IMat& tau, const IMat& sigma, const QVec& beta_tau, int n_terms,
                                     const QVec& beta_sigma) {
    const Lattice L(gram);
    const int r = L.r();
    const QMat tm = qmat(tau), sm = qmat(sigma), G = qmat(gram);
    if (mul(mul(tm, sm), tm) != mul(sm, sm)) throw std::invalid_argument("tau sigma tau != sigma^{-1}");
    const Involution inv(gram, tau, beta_tau);
    // the order-3 data: fixed lattice N of sigma, its Gram matrix, p = (r - k)/2
    QMat one_m(static_cast<size_t>(r), QVec(static_cast<size_t>(r)));
    for (int i = 0; i < r; ++i) one_m[static_cast<size_t>(i)][static_cast<size_t>(i)] = Fmpq(1);
    if (mul(mul(sm, sm), sm) != one_m || sm == one_m) throw std::invalid_argument("sigma does not have order 3");
    if (mul(mul(transpose(sm), G), sm) != G) throw std::invalid_argument("sigma is not an isometry");
    QMat sm1 = sm;
    for (int i = 0; i < r; ++i) sm1[static_cast<size_t>(i)][static_cast<size_t>(i)] = sm1[static_cast<size_t>(i)][static_cast<size_t>(i)] - Fmpq(1);
    const QMat N3 = saturated_kernel(sm1);
    const long k3 = static_cast<long>(N3.size());
    if ((r - k3) % 2) throw std::logic_error("order 3: the non-fixed part must have even rank");
    const long p3 = (r - k3) / 2;
    const QMat GN3 = k3 ? mul(mul(N3, G), transpose(N3)) : QMat{};
    const int n = n_terms + 2;
    const Series eta = inv_eta_power(r, n);
    auto act = [](const QMat& M, const QVec& lam) {
        QVec o;
        for (const auto& x : vec(M, lam)) o.push_back(frac(x));
        return o;
    };
    auto key = [](const QVec& v) {
        std::string s;
        for (const auto& x : v) s += x.str() + ",";
        return s;
    };
    const QVec zero(static_cast<size_t>(r));
    std::vector<Mod> mods;
    // the vacuum
    const Series Z = series_mul(L.coset_theta(zero, n).second, eta, n);
    const auto tw = inv.twining(zero, n);
    const Series tw_fac = series_mul(plus_series(inv.m, n), inv_eta_power(inv.k, n), n);
    const Series Zt = series_mul(tw->second, tw_fac, n);
    const QVec bs = beta_sigma.empty() ? QVec(static_cast<size_t>(r)) : beta_sigma;
    if (std::any_of(bs.begin(), bs.end(), [](const Fmpq& x) { return !x.is_zero(); })) {
        if (vec(sm, bs) != bs) throw std::invalid_argument("beta_sigma must be fixed by sigma");
        const QVec tb = vec(tm, bs);
        QVec diff;
        for (int i = 0; i < r; ++i) diff.push_back(tb[static_cast<size_t>(i)] + bs[static_cast<size_t>(i)]);
        for (const auto& x : vec(G, diff))
            if (!is_int(x)) throw std::invalid_argument("tau does not invert exp(2 pi i beta_sigma) sigma^");
        for (const auto& x : vec(G, bs))
            if (!is_int(Fmpq(3) * x)) throw std::invalid_argument("3 beta_sigma is not in L^*");
    }
    Series thN;
    if (k3) {
        std::vector<long> w;
        for (const auto& nj : N3) {
            const Fmpq x = Fmpq(3) * ip(G, bs, nj);
            if (!is_int(x)) throw std::logic_error("3 <beta_sigma, N> is not integral");
            w.push_back(((to_long(x) % 3) + 3) % 3);
        }
        thN = theta_re3(GN3, w, n);
    } else {
        thN = Series(static_cast<size_t>(n));
        thN[0] = Fmpz(2);
    }
    Series q3p = one(n);  // prod (1 - q^{3j})^{-p}: the Python original uses one factor when k < p (no tracked spec has k < p)
    for (long t = 0; t < p3; ++t) q3p = series_mul(q3p, series_q3(n), n);
    const Series fac3 = series_mul(phi_power(p3 - k3, n), q3p, n);
    const Series Zs2 = series_mul(thN, fac3, n);  // Z_sigma + Z_sigma^2
    Series triv, sign, stdr;
    for (int i = 0; i < n; ++i) {
        Fmpz a, b, c, t3;
        fmpz_mul_ui(t3.get(), Zt[static_cast<size_t>(i)].get(), 3);
        fmpz_add(a.get(), Z[static_cast<size_t>(i)].get(), t3.get());
        fmpz_add(a.get(), a.get(), Zs2[static_cast<size_t>(i)].get());
        fmpz_sub(b.get(), Z[static_cast<size_t>(i)].get(), t3.get());
        fmpz_add(b.get(), b.get(), Zs2[static_cast<size_t>(i)].get());
        fmpz_mul_ui(c.get(), Z[static_cast<size_t>(i)].get(), 2);
        fmpz_sub(c.get(), c.get(), Zs2[static_cast<size_t>(i)].get());
        for (Fmpz* x : {&a, &b, &c}) {
            if (!fmpz_divisible_si(x->get(), 6)) throw std::logic_error("S3 projections of the vacuum module are not integral");
            fmpz_divexact_si(x->get(), x->get(), 6);
        }
        triv.push_back(a);
        sign.push_back(b);
        stdr.push_back(c);
    }
    for (const auto& [ser, lab] : {std::make_pair(triv, std::string("1,triv")), std::make_pair(sign, std::string("1,sign")), std::make_pair(stdr, std::string("1,std"))}) {
        const int j = first_nonzero(ser);
        for (const auto& x : ser)
            if (fmpz_sgn(x.get()) < 0) throw std::logic_error("negative S3 projection");
        mods.push_back({Fmpq(j), slice(ser, j, n_terms), lab});
    }
    // the other untwisted orbits
    std::set<std::string> seen{key(zero)};
    for (const auto& lam : L.cosets()) {
        if (seen.count(key(lam))) continue;
        std::vector<QVec> orbit{lam}, frontier{lam};
        std::set<std::string> ok{key(lam)};
        while (!frontier.empty()) {
            const QVec x = frontier.back();
            frontier.pop_back();
            for (const QMat* M : {&tm, &sm}) {
                const QVec y = act(*M, x);
                if (ok.insert(key(y)).second) {
                    orbit.push_back(y);
                    frontier.push_back(y);
                }
            }
        }
        for (const auto& o : orbit) seen.insert(key(o));
        if (orbit.size() == 1) throw std::invalid_argument("lattice_s3: an S3-stable coset other than 0 (not implemented)");
        if (orbit.size() == 2) throw std::invalid_argument("lattice_s3: a coset with stabilizer <sigma> (not implemented)");
        if (orbit.size() == 6) {
            auto [h, th] = L.coset_theta(lam, n);
            mods.push_back({h, slice(series_mul(th, eta, n), 0, n_terms), "orbit6"});
            continue;
        }
        std::sort(orbit.begin(), orbit.end(), [](const QVec& a, const QVec& b) {
            for (size_t i = 0; i < a.size(); ++i)
                if (a[i] != b[i]) return a[i] < b[i];
            return false;
        });
        const QVec rep = *std::find_if(orbit.begin(), orbit.end(), [&](const QVec& x) { return act(tm, x) == x; });
        auto [h, th] = L.coset_theta(rep, n);
        const Series full = series_mul(th, eta, n);
        Series twc(static_cast<size_t>(n));
        if (const auto t = inv.twining(rep, n)) {
            const Series t0 = series_mul(t->second, tw_fac, n);
            const long off = to_long(t->first - h);
            for (int i = 0; i + off < n; ++i) twc[static_cast<size_t>(i + off)] = t0[static_cast<size_t>(i)];
        }
        for (long sg : {1L, -1L}) {
            Series ser;
            for (int i = 0; i < n; ++i) {
                Fmpz v;
                if (sg > 0) fmpz_add(v.get(), full[static_cast<size_t>(i)].get(), twc[static_cast<size_t>(i)].get());
                else fmpz_sub(v.get(), full[static_cast<size_t>(i)].get(), twc[static_cast<size_t>(i)].get());
                ser.push_back(v);
            }
            ser = halve(ser, "orbit-3 eigenspaces are not integral");
            const int j = first_nonzero(ser);
            mods.push_back({h + Fmpq(j), slice(ser, j, n_terms), std::string("orbit3") + (sg > 0 ? "+" : "-")});
        }
    }
    // the tau-twisted sector: that of V_L^tau
    for (auto& m : involution_orbifold_modules(gram, tau, beta_tau, n_terms))
        if (!m.label.empty() && m.label[0] == 'T') mods.push_back(m);
    // the sigma-twisted sector (one sigma-stable coset)
    const Fmpq detN = k3 ? det_q(GN3) : Fmpq(1);
    const Fmpq c2 = Fmpq(static_cast<long>(std::pow(3, p3))) / detN;
    if (!is_int(c2)) throw std::logic_error("sigma-twisted multiplicity^2 is not an integer");
    Fmpz d, rem;
    fmpz_sqrtrem(d.get(), rem.get(), fmpq_numref(c2.get()));
    if (!fmpz_is_zero(rem.get())) throw std::logic_error("sigma-twisted multiplicity^2 is not a square");
    Fmpq h0;
    Series th3;
    if (k3) {
        const QMat dual = inverse(GN3);
        QVec bdual;
        for (const auto& nj : N3) bdual.push_back(ip(G, bs, nj));
        std::tie(h0, th3) = theta(dual, bdual, 3 * n, nullptr, 3);
    } else {
        th3 = one(3 * n);
    }
    const Series a = phi_power(p3 - k3, n);
    Series a3(static_cast<size_t>(3 * n));
    for (int i = 0; i < n; ++i) a3[static_cast<size_t>(3 * i)] = a[static_cast<size_t>(i)];
    const Series b3 = inv_eta_power(p3, 3 * n);
    const Series tot = series_mul(series_mul(th3, a3, 3 * n), b3, 3 * n);
    const Fmpq base = h0 + Fmpq(p3, 9);
    for (int cls = 0; cls < 3; ++cls) {
        Series ser;
        for (int i = 0; i < n; ++i) {
            Fmpz v;
            fmpz_mul(v.get(), d.get(), tot[static_cast<size_t>(3 * i + cls)].get());
            ser.push_back(v);
        }
        const int j = first_nonzero(ser);
        if (j < 0) throw std::logic_error("empty sigma-twisted class");
        mods.push_back({base + Fmpq(cls, 3) + Fmpq(j), slice(ser, j, n_terms), "S" + std::to_string(cls)});
    }
    return mods;
}

}  // namespace voa::charlib::lattice
