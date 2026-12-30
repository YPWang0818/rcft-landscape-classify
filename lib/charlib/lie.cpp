#include "charlib/lie.hpp"

#include <flint/fmpq_mat.h>

#include <algorithm>
#include <functional>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>

namespace voa::charlib {

using core::Fmpq;
using core::Fmpz;
using QV = std::vector<Fmpq>;

Fmpq RootData::inner(const QV& x, const QV& y) const {
    Fmpq s;
    for (int i = 0; i < rank; ++i) {
        if (x[static_cast<size_t>(i)].is_zero()) continue;
        for (int j = 0; j < rank; ++j)
            if (!y[static_cast<size_t>(j)].is_zero()) s = s + x[static_cast<size_t>(i)] * gram[static_cast<size_t>(i)][static_cast<size_t>(j)] * y[static_cast<size_t>(j)];
    }
    return s;
}

QV RootData::weight(const std::vector<long>& dynkin) const {
    QV w(static_cast<size_t>(rank));
    for (int i = 0; i < rank; ++i)
        for (int j = 0; j < rank; ++j) w[static_cast<size_t>(j)] = w[static_cast<size_t>(j)] + Fmpq(dynkin[static_cast<size_t>(i)]) * fund[static_cast<size_t>(i)][static_cast<size_t>(j)];
    return w;
}

namespace {

QV e(int i, int d) {
    QV v(static_cast<size_t>(d));
    v[static_cast<size_t>(i)] = Fmpq(1);
    return v;
}
QV sub(const QV& a, const QV& b) {
    QV c(a.size());
    for (size_t i = 0; i < a.size(); ++i) c[i] = a[i] - b[i];
    return c;
}
QV add(const QV& a, const QV& b) {
    QV c(a.size());
    for (size_t i = 0; i < a.size(); ++i) c[i] = a[i] + b[i];
    return c;
}

// Simple roots in Euclidean coordinates, Bourbaki numbering (Python original: _simple_roots).
std::vector<QV> simple_roots(const std::string& g) {
    std::vector<QV> r;
    const std::string s = (g == "G2" || g == "F4" || g[0] == 'E') ? g : g.substr(0, 1);
    const int n = (s.size() == 1) ? std::stoi(g.substr(1)) : 0;
    if (s == "A") {
        for (int i = 0; i < n; ++i) r.push_back(sub(e(i, n + 1), e(i + 1, n + 1)));
    } else if (s == "B") {
        for (int i = 0; i + 1 < n; ++i) r.push_back(sub(e(i, n), e(i + 1, n)));
        r.push_back(e(n - 1, n));
    } else if (s == "C") {
        for (int i = 0; i + 1 < n; ++i) r.push_back(sub(e(i, n), e(i + 1, n)));
        QV t = e(n - 1, n);
        t[static_cast<size_t>(n - 1)] = Fmpq(2);
        r.push_back(t);
    } else if (s == "D") {
        for (int i = 0; i + 1 < n; ++i) r.push_back(sub(e(i, n), e(i + 1, n)));
        r.push_back(add(e(n - 2, n), e(n - 1, n)));
    } else if (s == "G2") {
        r = {{Fmpq(1), Fmpq(-1), Fmpq(0)}, {Fmpq(-2), Fmpq(1), Fmpq(1)}};
    } else if (s == "F4") {
        const Fmpq h(1, 2), mh(-1, 2);
        r = {{Fmpq(0), Fmpq(1), Fmpq(-1), Fmpq(0)}, {Fmpq(0), Fmpq(0), Fmpq(1), Fmpq(-1)},
             {Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(1)}, {h, mh, mh, mh}};
    } else if (s == "E6" || s == "E7" || s == "E8") {
        const Fmpq h(1, 2), mh(-1, 2);
        const std::vector<QV> e8 = {
            {h, mh, mh, mh, mh, mh, mh, h},
            {Fmpq(1), Fmpq(1), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0)},
            {Fmpq(-1), Fmpq(1), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0)},
            {Fmpq(0), Fmpq(-1), Fmpq(1), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0)},
            {Fmpq(0), Fmpq(0), Fmpq(-1), Fmpq(1), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0)},
            {Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(-1), Fmpq(1), Fmpq(0), Fmpq(0), Fmpq(0)},
            {Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(-1), Fmpq(1), Fmpq(0), Fmpq(0)},
            {Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(0), Fmpq(-1), Fmpq(1), Fmpq(0)}};
        r.assign(e8.begin(), e8.begin() + (s[1] - '0'));
    } else {
        throw std::invalid_argument("unknown simple Lie algebra '" + g + "'");
    }
    if (r.empty()) throw std::invalid_argument("unknown simple Lie algebra '" + g + "'");
    return r;
}

RootData compute(const std::string& g) {
    const auto roots = simple_roots(g);
    const int r = static_cast<int>(roots.size());
    std::vector<QV> gram(static_cast<size_t>(r), QV(static_cast<size_t>(r)));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) {
            Fmpq s;
            for (size_t k = 0; k < roots[static_cast<size_t>(i)].size(); ++k) s = s + roots[static_cast<size_t>(i)][k] * roots[static_cast<size_t>(j)][k];
            gram[static_cast<size_t>(i)][static_cast<size_t>(j)] = s;
        }
    // roots by reflections, in coefficient coordinates
    auto reflect = [&](const QV& beta, int j) {
        Fmpq pairing;
        for (int i = 0; i < r; ++i) pairing = pairing + beta[static_cast<size_t>(i)] * gram[static_cast<size_t>(i)][static_cast<size_t>(j)];
        pairing = Fmpq(2) * pairing / gram[static_cast<size_t>(j)][static_cast<size_t>(j)];
        QV out = beta;
        out[static_cast<size_t>(j)] = out[static_cast<size_t>(j)] - pairing;
        return out;
    };
    auto key = [](const QV& v) {
        std::vector<std::string> k;
        for (const auto& x : v) k.push_back(x.str());
        return k;
    };
    std::set<std::vector<std::string>> seen;
    std::vector<QV> all, frontier;
    for (int i = 0; i < r; ++i) {
        QV s = e(i, r);
        seen.insert(key(s));
        all.push_back(s);
        frontier.push_back(s);
    }
    while (!frontier.empty()) {
        std::vector<QV> nxt;
        for (const auto& b : frontier)
            for (int j = 0; j < r; ++j) {
                QV gq = reflect(b, j);
                if (seen.insert(key(gq)).second) {
                    all.push_back(gq);
                    nxt.push_back(gq);
                }
            }
        frontier = std::move(nxt);
    }
    RootData rd;
    rd.name = g;
    rd.rank = r;
    for (const auto& b : all) {
        bool pos = true;
        for (const auto& x : b) pos = pos && fmpq_sgn(x.get()) >= 0;
        if (!pos) continue;
        std::vector<long> v;
        for (const auto& x : b) v.push_back(fmpz_get_si(fmpq_numref(x.get())));
        rd.pos_roots.push_back(v);
    }
    std::sort(rd.pos_roots.begin(), rd.pos_roots.end(), [](const auto& a, const auto& b) {
        long sa = 0, sb = 0;
        for (long x : a) sa += x;
        for (long x : b) sb += x;
        return sa != sb ? sa < sb : a < b;
    });
    if (2 * rd.pos_roots.size() != all.size()) throw std::logic_error("root system generation failed for " + g);
    // normalise: long roots of norm 2
    Fmpq maxn;
    for (const auto& b : rd.pos_roots) {
        Fmpq n;
        for (int i = 0; i < r; ++i)
            for (int j = 0; j < r; ++j) n = n + Fmpq(b[static_cast<size_t>(i)]) * gram[static_cast<size_t>(i)][static_cast<size_t>(j)] * Fmpq(b[static_cast<size_t>(j)]);
        if (maxn < n) maxn = n;
    }
    for (auto& row : gram)
        for (auto& x : row) x = x * Fmpq(2) / maxn;
    rd.gram = gram;
    // fundamental weights: C = N^{-1}, N_kj = 2 (α_k, α_j) / (α_j, α_j)
    fmpq_mat_t N, C;
    fmpq_mat_init(N, r, r);
    fmpq_mat_init(C, r, r);
    for (int k = 0; k < r; ++k)
        for (int j = 0; j < r; ++j) {
            const Fmpq v = Fmpq(2) * gram[static_cast<size_t>(k)][static_cast<size_t>(j)] / gram[static_cast<size_t>(j)][static_cast<size_t>(j)];
            fmpq_set(fmpq_mat_entry(N, k, j), v.get());
        }
    if (!fmpq_mat_inv(C, N)) throw std::logic_error("singular Cartan matrix");
    rd.fund.assign(static_cast<size_t>(r), QV(static_cast<size_t>(r)));
    for (int i = 0; i < r; ++i)
        for (int k = 0; k < r; ++k) rd.fund[static_cast<size_t>(i)][static_cast<size_t>(k)] = Fmpq(fmpq_mat_entry(C, i, k));
    fmpq_mat_clear(C);
    fmpq_mat_clear(N);
    rd.rho.assign(static_cast<size_t>(r), Fmpq());
    for (int i = 0; i < r; ++i)
        for (int k = 0; k < r; ++k) rd.rho[static_cast<size_t>(k)] = rd.rho[static_cast<size_t>(k)] + rd.fund[static_cast<size_t>(i)][static_cast<size_t>(k)];
    rd.dim = r + 2 * static_cast<long>(rd.pos_roots.size());
    // highest root: largest coefficient sum
    const auto& theta_l = *std::max_element(rd.pos_roots.begin(), rd.pos_roots.end(), [](const auto& a, const auto& b) {
        long sa = 0, sb = 0;
        for (long x : a) sa += x;
        for (long x : b) sb += x;
        return sa < sb;
    });
    QV theta;
    for (long x : theta_l) theta.emplace_back(x);
    if (rd.inner(theta, theta) != Fmpq(2)) throw std::logic_error("highest root of " + g + " is not long");
    for (int i = 0; i < r; ++i) {
        const Fmpq a = rd.inner(rd.fund[static_cast<size_t>(i)], theta);
        if (!fmpz_is_one(fmpq_denref(a.get()))) throw std::logic_error("non-integer comark");
        rd.comarks.push_back(fmpz_get_si(fmpq_numref(a.get())));
    }
    const Fmpq hd = Fmpq(12) * rd.inner(rd.rho, rd.rho) / Fmpq(rd.dim);
    if (!fmpz_is_one(fmpq_denref(hd.get()))) throw std::logic_error("Freudenthal-de Vries failed");
    rd.h_dual = fmpz_get_si(fmpq_numref(hd.get()));
    return rd;
}

}  // namespace

const RootData& root_data(const std::string& g) {
    static std::mutex mu;
    static std::map<std::string, RootData> cache;
    std::lock_guard<std::mutex> lk(mu);
    auto it = cache.find(g);
    if (it == cache.end()) it = cache.emplace(g, compute(g)).first;
    return it->second;
}

std::vector<std::vector<long>> level_weights(const RootData& rd, long k) {
    std::vector<std::vector<long>> out;
    std::vector<long> cur(static_cast<size_t>(rd.rank));
    std::function<void(int)> rec = [&](int i) {  // itertools.product order: first coordinate slowest
        if (i == rd.rank) {
            long s = 0;
            for (int j = 0; j < rd.rank; ++j) s += cur[static_cast<size_t>(j)] * rd.comarks[static_cast<size_t>(j)];
            if (s <= k) out.push_back(cur);
            return;
        }
        for (long v = 0; v <= k / rd.comarks[static_cast<size_t>(i)]; ++v) {
            cur[static_cast<size_t>(i)] = v;
            rec(i + 1);
        }
    };
    rec(0);
    return out;
}

Fmpq central_charge(const RootData& rd, long k) { return Fmpq(k * rd.dim, k + rd.h_dual); }

Fmpq conformal_weight(const RootData& rd, const std::vector<long>& dynkin, long k) {
    const QV lam = rd.weight(dynkin);
    QV lr(lam.size());
    for (size_t i = 0; i < lam.size(); ++i) lr[i] = lam[i] + rd.rho[i];
    return (rd.inner(lr, lr) - rd.inner(rd.rho, rd.rho)) / Fmpq(2 * (k + rd.h_dual));
}

Fmpz weyl_dimension(const RootData& rd, const std::vector<long>& dynkin) {
    const QV lam = rd.weight(dynkin);
    QV lr(lam.size());
    for (size_t i = 0; i < lam.size(); ++i) lr[i] = lam[i] + rd.rho[i];
    Fmpq num(1), den(1);
    for (const auto& a : rd.pos_roots) {
        QV av;
        for (long x : a) av.emplace_back(x);
        num = num * rd.inner(lr, av);
        den = den * rd.inner(rd.rho, av);
    }
    const Fmpq d = num / den;
    if (!fmpz_is_one(fmpq_denref(d.get()))) throw std::logic_error("non-integer Weyl dimension");
    return Fmpz(fmpq_numref(d.get()));
}

}  // namespace voa::charlib
