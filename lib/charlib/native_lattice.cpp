// exact enumeration of the points of a shifted lattice in an ellipsoid (Fincke-Pohst on an LDL^T decomposition in
// long double with a relaxed bound; every leaf is re-checked exactly in __int128)
#include <cmath>
#include <stdexcept>
#include "charlib/native.hpp"

namespace voa::charlib::native {

namespace {
struct FP {
    const ShiftedLattice &L;
    int r;
    std::vector<long double> d, mu, v;     // Q = sum_i d_i y_i^2, y_i = (n_i + v_i) + sum_{j > i} mu[j*r+i] (n_j + v_j)
    std::vector<int64_t> n;
    __int128 bound;
    long double fbound;
    std::vector<std::vector<int64_t>> *pts;
    std::vector<__int128> *vals;

    FP(const ShiftedLattice &L_, __int128 bound_) : L(L_), r(L_.r), d(r), mu(r * r, 0), v(r), n(r), bound(bound_) {
        // G' = diag(B) G diag(B), shift v = A / B
        std::vector<long double> Gp(r * r);
        for (int i = 0; i < r; i++)
            for (int j = 0; j < r; j++) Gp[i * r + j] = (long double)L.G[i * r + j] * L.B[i] * L.B[j];
        for (int i = 0; i < r; i++) v[i] = (long double)L.A[i] / (long double)L.B[i];
        // LDL^T with the last coordinate outermost: Q = sum_i d_i (x_i + sum_{j>i} mu_ji x_j)^2
        std::vector<long double> M(Gp);
        for (int i = 0; i < r; i++) {
            d[i] = M[i * r + i];
            if (!(d[i] > 0)) throw std::runtime_error("lattice: Gram matrix is not positive definite");
            for (int j = i + 1; j < r; j++) mu[j * r + i] = M[i * r + j] / d[i];
            for (int j = i + 1; j < r; j++)
                for (int k = i + 1; k < r; k++) M[j * r + k] -= mu[j * r + i] * d[i] * mu[k * r + i];
        }
        fbound = (long double)bound * (1 + 1e-12L) + 1e-6L;
    }

    __int128 exact_value() const {
        __int128 q = 0;
        std::vector<__int128> X(r);
        for (int i = 0; i < r; i++) X[i] = (__int128)L.A[i] + (__int128)L.B[i] * n[i];
        for (int i = 0; i < r; i++)
            for (int j = 0; j < r; j++) q += X[i] * L.G[i * r + j] * X[j];
        return q;
    }

    void rec(int i, long double budget, const Visit &visit) {
        long double s = v[i];
        for (int j = i + 1; j < r; j++) s += mu[j * r + i] * ((long double)n[j] + v[j]);
        long double lim = sqrtl(fmaxl(budget, 0.0L) / d[i]);
        long lo = (long)ceill(-lim - s - 1e-9L), hi = (long)floorl(lim - s + 1e-9L);
        for (long ni = lo; ni <= hi; ni++) {
            n[i] = ni;
            long double y = (long double)ni + s;
            long double b2 = budget - d[i] * y * y;
            if (b2 < -1e-6L * (1 + fabsl(budget))) continue;
            if (i == 0) {
                __int128 q = exact_value();
                if (q <= bound) visit(n, q);
            } else {
                rec(i - 1, b2, visit);
            }
        }
    }
};
}  // namespace

void enumerate(const ShiftedLattice &L, __int128 bound, const Visit &visit) {
    FP fp(L, bound);
    fp.rec(L.r - 1, fp.fbound, visit);
}

void enumerate_points(const ShiftedLattice &L, __int128 bound, std::vector<std::vector<int64_t>> &pts,
                      std::vector<__int128> &vals) {
    enumerate(L, bound, [&](const std::vector<int64_t> &n, __int128 q) { pts.push_back(n); vals.push_back(q); });
}

}  // namespace voa::charlib::native
