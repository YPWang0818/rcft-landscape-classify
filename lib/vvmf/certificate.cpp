#include "vvmf/certificate.hpp"

#include <flint/acb.h>
#include <flint/arb.h>

#include <algorithm>
#include <cmath>

namespace voa::vvmf {

namespace {
struct Arb {
    arb_t x;
    Arb() { arb_init(x); }
    ~Arb() { arb_clear(x); }
    Arb(const Arb&) = delete;
    Arb& operator=(const Arb&) = delete;
};
struct Acb {
    acb_t x;
    Acb() { acb_init(x); }
    ~Acb() { acb_clear(x); }
    Acb(const Acb&) = delete;
    Acb& operator=(const Acb&) = delete;
};
double upper(const arb_t a) {  // an upper bound of |a| as a double
    mag_t m;
    mag_init(m);
    arb_get_mag(m, a);
    const double d = mag_get_d(m);
    mag_clear(m);
    return d;
}
double upper_acb(const acb_t z) {
    Arb a;
    acb_abs(a.x, z, 256);
    return upper(a.x);
}
}  // namespace

nlohmann::json XiCertificate::to_json() const {
    char buf[64];
    auto e = [&](double v) {
        std::snprintf(buf, sizeof buf, "%.3e", v);
        return std::string(buf);
    };
    return {{"kind", "xi-arc-residual"}, {"rigorous", rigorous}, {"pass", pass}, {"N", N}, {"points", points}, {"prec", prec},
            {"max_residual", e(max_residual)}, {"tail_estimate", e(tail_estimate)}, {"worst_theta", e(worst_theta)},
            {"note", "partial sums enclosed rigorously; the tail is an estimate, not a bound"}, {"error", error}};
}

XiCertificate xi_certificate(const ReducedData& R, const FundamentalMatrix& fm, const CertificateOptions& o) {
    XiCertificate c;
    c.N = o.N;
    c.points = o.points;
    c.prec = R.prec;
    if (!fm.ok()) {
        c.error = "no fundamental matrix: " + fm.failure;
        return c;
    }
    const int d = R.d();
    const slong prec = R.prec;
    const XiSeries xs = xi_series(fm.Lam, fm.chi, o.N, fm.resonant);
    if (!xs.ok) {
        c.error = xs.error;
        return c;
    }
    const int N = static_cast<int>(xs.Xi.size());
    // the coefficients as balls
    std::vector<arb_ptr> X(static_cast<size_t>(N));
    for (int n = 0; n < N; ++n) {
        X[static_cast<size_t>(n)] = _arb_vec_init(d * d);
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < d; ++j)
                arb_set_fmpq(X[static_cast<size_t>(n)] + i * d + j, xs.Xi[static_cast<size_t>(n)][static_cast<size_t>(i)][static_cast<size_t>(j)].get(), prec);
    }
    Arb pi, th, lam, tmp;
    arb_const_pi(pi.x, prec);
    Acb tau, z, qn, sum, acc, conjv;
    for (int k = 0; k < o.points; ++k) {
        // θ_k = π/3 + (π/3)(2k+1)/(2 points)
        arb_mul_si(th.x, pi.x, 2 * k + 1, prec);
        arb_div_si(th.x, th.x, 6 * o.points, prec);
        arb_div_ui(tmp.x, pi.x, 3, prec);
        arb_add(th.x, th.x, tmp.x, prec);
        arb_cos(acb_realref(tau.x), th.x, prec);
        arb_sin(acb_imagref(tau.x), th.x, prec);
        // Y[i][j] = Σ_n Ξ[n]_ij q^{Λ_i + n}; tail estimate from the last terms
        std::vector<Acb> Y(static_cast<size_t>(d * d));
        double tail = 0;
        for (int i = 0; i < d; ++i) {
            for (int n = 0; n < N; ++n) {
                arb_set_fmpq(lam.x, fm.Lam[static_cast<size_t>(i)].get(), prec);
                arb_add_si(lam.x, lam.x, n, prec);
                acb_mul_arb(z.x, tau.x, lam.x, prec);
                acb_mul_2exp_si(z.x, z.x, 1);
                acb_exp_pi_i(qn.x, z.x, prec);  // q^{Λ_i + n}
                for (int j = 0; j < d; ++j) {
                    acb_mul_arb(z.x, qn.x, X[static_cast<size_t>(n)] + i * d + j, prec);
                    acb_add(Y[static_cast<size_t>(i * d + j)].x, Y[static_cast<size_t>(i * d + j)].x, z.x, prec);
                    if (n >= N - 4) {
                        // geometric continuation of the last terms: |t_n| r / (1 - r), r from the ratio of the
                        // last two terms of this entry (an estimate)
                        tail = std::max(tail, upper_acb(z.x));
                    }
                }
            }
        }
        // the ratio of consecutive terms near the end, crudely: the largest last-four term times 2 (r <= 1/2)
        tail *= 2.0;
        double resid = 0;
        for (int a = 0; a < d; ++a)
            for (int j = 0; j < d; ++j) {
                acb_zero(acc.x);
                for (int i = 0; i < d; ++i) {
                    acb_mul_arb(z.x, Y[static_cast<size_t>(i * d + j)].x, R.Sp.at(a, i), prec);
                    acb_add(acc.x, acc.x, z.x, prec);
                }
                acb_conj(conjv.x, Y[static_cast<size_t>(a * d + j)].x);
                acb_sub(acc.x, acc.x, conjv.x, prec);
                resid = std::max(resid, upper_acb(acc.x));
            }
        if (resid + tail > c.max_residual + c.tail_estimate) c.worst_theta = arf_get_d(arb_midref(th.x), ARF_RND_NEAR);
        c.max_residual = std::max(c.max_residual, resid);
        c.tail_estimate = std::max(c.tail_estimate, tail);
    }
    for (auto& p : X) _arb_vec_clear(p, d * d);
    c.pass = c.max_residual + c.tail_estimate < o.threshold;
    return c;
}

}  // namespace voa::vvmf
