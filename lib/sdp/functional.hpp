#pragma once
// Internal: the crossing functional shared by the RH windows (rh_window.cpp) and the polar-SDP programs
// (polar_sdp.cpp): derivatives at tau = i in the parity basis (Part I, Sec. 2.5; after char_sdp.py,
// rh_window.py of the Python original). Not part of the public interface.
#include <flint/arb.h>

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "core/flint.hpp"
#include "nlohmann/json.hpp"
#include "sdp/rh_window.hpp"
#include "vvmf/fundamental.hpp"

namespace voa::sdp::detail {

using core::Fmpq;
using core::Fmpz;
using nlohmann::json;

struct Arb {
    arb_t x;
    Arb() { arb_init(x); }
    Arb(const Arb& o) {
        arb_init(x);
        arb_set(x, o.x);
    }
    Arb& operator=(const Arb& o) {
        arb_set(x, o.x);
        return *this;
    }
    ~Arb() { arb_clear(x); }
};

inline std::string dec(const arb_t a, slong prec) {  // the midpoint as a decimal string with every digit of prec bits
    const slong digits = static_cast<slong>(static_cast<double>(prec) * 0.30103) + 2;
    char* s = arb_get_str(a, digits, ARB_STR_NO_RADIUS);
    std::string out(s);
    flint_free(s);
    return out;
}

inline Fmpq parse_decimal(const std::string& s0) {  // an exact rational from a decimal string (with exponent)
    std::string s = s0;
    long exp10 = 0;
    const size_t e = s.find_first_of("eE");
    if (e != std::string::npos) {
        exp10 = std::stol(s.substr(e + 1));
        s = s.substr(0, e);
    }
    bool neg = false;
    if (!s.empty() && (s[0] == '-' || s[0] == '+')) {
        neg = s[0] == '-';
        s = s.substr(1);
    }
    const size_t dot = s.find('.');
    std::string digits = s;
    if (dot != std::string::npos) {
        exp10 -= static_cast<long>(s.size() - dot - 1);
        digits = s.substr(0, dot) + s.substr(dot + 1);
    }
    if (digits.empty()) digits = "0";
    Fmpz num(digits);
    if (neg) fmpz_neg(num.get(), num.get());
    Fmpz p10;
    fmpz_set_ui(p10.get(), 10);
    fmpz_pow_ui(p10.get(), p10.get(), static_cast<ulong>(std::labs(exp10)));
    Fmpq q;
    if (exp10 >= 0) {
        fmpz_mul(num.get(), num.get(), p10.get());
        fmpq_set_fmpz_frac(q.get(), num.get(), Fmpz(1).get());
    } else {
        fmpq_set_fmpz_frac(q.get(), num.get(), p10.get());
    }
    return q;
}

// P_0 = 1, P_{m+1} = (1/4 - y) P_m + y P_m'  (ascending rational coefficients)
inline std::vector<std::vector<Fmpq>> P_polys(int D) {
    std::vector<std::vector<Fmpq>> out{{Fmpq(1)}};
    for (int k = 0; k < D; ++k) {
        const auto& p = out.back();
        std::vector<Fmpq> n(p.size() + 1);
        for (size_t j = 0; j < p.size(); ++j) {
            n[j] = n[j] + p[j] / Fmpq(4);
            n[j + 1] = n[j + 1] - p[j];
            if (j) n[j] = n[j] + Fmpq(static_cast<long>(j)) * p[j];
        }
        out.push_back(std::move(n));
    }
    return out;
}

inline json prefactor(const std::string& constant, const std::string& base) {
    return {{"constant", constant}, {"base", base}, {"poles", json::array()}};
}

inline json block(const json& polys, const json& pref) {
    return {{"dim", 1}, {"polynomials", json::array({json::array({polys})})}, {"prefactor", pref},
            {"reduced_prefactor", nullptr}, {"max_num_poles", nullptr}, {"sample_points", nullptr}, {"sample_scalings", nullptr},
            {"reduced_sample_scalings", nullptr}, {"bilinear_basis", nullptr}};
}

}  // namespace voa::sdp::detail

namespace voa::sdp {

using detail::Arb;
using detail::Fmpq;
using detail::P_polys;
using detail::block;
using detail::dec;
using detail::prefactor;

struct RhProblem {
    const vvmf::ReducedData& R;
    int D, H, d;
    slong prec;
    std::vector<std::vector<Arb>> S;  // S_red balls
    std::vector<Arb> w;               // sqrt(w2)
    std::vector<int> piv[2];
    std::vector<std::pair<int, int>> vars;  // (m, column)
    std::vector<std::vector<Fmpq>> P;
    Arb pi, two_pi;

    RhProblem(const vvmf::ReducedData& R_, int D_, int H_) : R(R_), D(D_), H(H_), d(R_.d()), prec(R_.prec) {
        arb_const_pi(pi.x, prec + 64);
        arb_mul_2exp_si(two_pi.x, pi.x, 1);
        S.assign(static_cast<size_t>(d), std::vector<Arb>(static_cast<size_t>(d)));
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < d; ++j) {  // S_red = W S' W^-1: S'_ij sqrt(w2_i / w2_j)
                Arb r;
                arb_set_si(r.x, R.w2[static_cast<size_t>(i)]);
                arb_div_si(r.x, r.x, R.w2[static_cast<size_t>(j)], prec + 64);
                arb_sqrt(r.x, r.x, prec + 64);
                arb_mul(S[static_cast<size_t>(i)][static_cast<size_t>(j)].x, R.Sp.at(i, j), r.x, prec + 64);
            }
        w.resize(static_cast<size_t>(d));
        for (int i = 0; i < d; ++i) {
            arb_set_si(w[static_cast<size_t>(i)].x, R.w2[static_cast<size_t>(i)]);
            arb_sqrt(w[static_cast<size_t>(i)].x, w[static_cast<size_t>(i)].x, prec + 64);
        }
        for (int par = 0; par < 2; ++par) piv[par] = pivots(par);
        for (int m = 0; m <= D; ++m)
            for (int c : piv[m % 2]) vars.emplace_back(m, c);
        P = P_polys(D);
    }

    // greedy independent columns of I - (-1)^m S_red (Gram-Schmidt on midpoints)
    std::vector<int> pivots(int par) const {
        const double sg = par == 0 ? 1 : -1;
        std::vector<std::vector<Arb>> basis;
        std::vector<int> out;
        Arb t, dot, nv, thr;
        arb_one(thr.x);
        arb_mul_2exp_si(thr.x, thr.x, -(prec / 2));
        for (int c = 0; c < d; ++c) {
            std::vector<Arb> v(static_cast<size_t>(d));
            for (int i = 0; i < d; ++i) {
                arb_set_d(t.x, sg);
                arb_mul(t.x, t.x, S[static_cast<size_t>(i)][static_cast<size_t>(c)].x, prec);
                arb_neg(t.x, t.x);
                if (i == c) arb_add_ui(t.x, t.x, 1, prec);
                arb_set_arf(v[static_cast<size_t>(i)].x, arb_midref(t.x));
            }
            for (const auto& b : basis) {
                arb_zero(dot.x);
                for (int i = 0; i < d; ++i) arb_addmul(dot.x, v[static_cast<size_t>(i)].x, b[static_cast<size_t>(i)].x, prec);
                for (int i = 0; i < d; ++i) arb_submul(v[static_cast<size_t>(i)].x, dot.x, b[static_cast<size_t>(i)].x, prec);
            }
            arb_zero(nv.x);
            for (int i = 0; i < d; ++i) arb_addmul(nv.x, v[static_cast<size_t>(i)].x, v[static_cast<size_t>(i)].x, prec);
            arb_sqrt(nv.x, nv.x, prec);
            if (arf_cmp(arb_midref(nv.x), arb_midref(thr.x)) > 0) {
                for (auto& x : v) arb_div(x.x, x.x, nv.x, prec);
                basis.push_back(v);
                out.push_back(c);
            }
        }
        return out;
    }

    void entry(arb_t out, int m, int i, int c) const {  // [(I - (-1)^m S_red) e_c]_i
        arb_set(out, S[static_cast<size_t>(i)][static_cast<size_t>(c)].x);
        if (m % 2 == 0) arb_neg(out, out);
        if (i == c) arb_add_ui(out, out, 1, prec + 64);
    }

    void y(arb_t out, int i, int n) const {  // 2π (h_i + n - (c - 1)/24)
        const Fmpq v = R.h[static_cast<size_t>(i)] + Fmpq(n) - (R.c - Fmpq(1)) / Fmpq(24);
        arb_set_fmpq(out, v.get(), prec + 64);
        arb_mul(out, out, two_pi.x, prec + 64);
    }

    void Pm(arb_t out, int m, const arb_t yv) const {
        arb_zero(out);
        Arb a;
        for (size_t k = P[static_cast<size_t>(m)].size(); k-- > 0;) {
            arb_mul(out, out, yv, prec + 64);
            arb_set_fmpq(a.x, P[static_cast<size_t>(m)][k].get(), prec + 64);
            arb_add(out, out, a.x, prec + 64);
        }
    }

    std::vector<Arb> blk(int i, const arb_t yv) const {
        std::vector<Arb> out(vars.size());
        Arb e, p;
        for (size_t k = 0; k < vars.size(); ++k) {
            entry(e.x, vars[k].first, i, vars[k].second);
            Pm(p.x, vars[k].first, yv);
            arb_mul(out[k].x, e.x, p.x, prec + 64);
        }
        return out;
    }

    std::vector<Arb> alpha_generic(int i, int n) const {
        Arb yv, ex;
        y(yv.x, i, n);
        auto b = blk(i, yv.x);
        arb_neg(ex.x, yv.x);
        arb_exp(ex.x, ex.x, prec + 64);
        arb_mul(ex.x, ex.x, w[static_cast<size_t>(i)].x, prec + 64);
        for (auto& x : b) arb_mul(x.x, x.x, ex.x, prec + 64);
        return b;
    }

    std::vector<Arb> alpha_vac() const {
        Arb y0, y1, e0, e2;
        y(y0.x, 0, 0);
        arb_add(y1.x, y0.x, two_pi.x, prec + 64);
        auto a = blk(0, y0.x), b = blk(0, y1.x);
        arb_neg(e0.x, y0.x);
        arb_exp(e0.x, e0.x, prec + 64);
        arb_neg(e2.x, two_pi.x);
        arb_exp(e2.x, e2.x, prec + 64);
        for (size_t k = 0; k < a.size(); ++k) {
            arb_mul(b[k].x, b[k].x, e2.x, prec + 64);
            arb_sub(a[k].x, a[k].x, b[k].x, prec + 64);
            arb_mul(a[k].x, a[k].x, e0.x, prec + 64);
        }
        return a;
    }

    // coefficients of p(r + s x) in x
    std::vector<Arb> shift(const std::vector<Arb>& p, const arb_t r, const arb_t s) const {
        std::vector<Arb> out(p.size());
        Arb t, bin;
        for (size_t k = 0; k < p.size(); ++k) {
            if (arb_is_zero(p[k].x)) continue;
            for (size_t j = 0; j <= k; ++j) {
                arb_bin_uiui(bin.x, k, j, prec + 64);
                arb_pow_ui(t.x, r, k - j, prec + 64);
                arb_mul(t.x, t.x, bin.x, prec + 64);
                Arb sj;
                arb_pow_ui(sj.x, s, j, prec + 64);
                arb_mul(t.x, t.x, sj.x, prec + 64);
                arb_mul(t.x, t.x, p[k].x, prec + 64);
                arb_add(out[j].x, out[j].x, t.x, prec + 64);
            }
        }
        return out;
    }

    std::vector<Coord> head(const std::map<Coord, long>& fixed, Coord target) const {
        std::vector<Coord> out;
        for (int i = 0; i < d; ++i)
            for (int n = 0; n < H; ++n) {
                const Coord c{i, n};
                if (c == Coord{0, 0} || fixed.count(c) || c == target) continue;
                out.push_back(c);
            }
        return out;
    }

    json matrices(const std::map<Coord, long>& fixed, Coord target, bool margin, const std::vector<Arb>* bound_row) const {
        json mats = json::array();
        Arb yv, t, ex;
        for (const auto& [i, n] : head(fixed, target)) {
            y(yv.x, i, n);
            json polys = json::array();
            for (const auto& x : blk(i, yv.x)) polys.push_back(json::array({dec(x.x, prec)}));
            if (margin) {  // -(1 + |y|)^D
                arb_abs(t.x, yv.x);
                arb_add_ui(t.x, t.x, 1, prec + 64);
                arb_pow_ui(t.x, t.x, static_cast<ulong>(D), prec + 64);
                arb_neg(t.x, t.x);
                polys.push_back(json::array({dec(t.x, prec)}));
            }
            arb_neg(ex.x, yv.x);
            arb_exp(ex.x, ex.x, prec + 64);
            mats.push_back(block(polys, prefactor(dec(ex.x, prec), "1")));
        }
        Arb base;
        arb_neg(base.x, two_pi.x);
        arb_exp(base.x, base.x, prec + 64);
        for (int i = 0; i < d; ++i) {
            y(yv.x, i, H);
            json polys = json::array();
            for (const auto& [m, c] : vars) {
                Arb e;
                entry(e.x, m, i, c);
                std::vector<Arb> pm(P[static_cast<size_t>(m)].size());
                for (size_t k = 0; k < pm.size(); ++k) arb_set_fmpq(pm[k].x, P[static_cast<size_t>(m)][k].get(), prec + 64);
                auto sh = shift(pm, yv.x, two_pi.x);
                json coeffs = json::array();
                for (size_t k = 0; k <= static_cast<size_t>(D); ++k) {
                    if (k < sh.size()) {
                        arb_mul(t.x, sh[k].x, e.x, prec + 64);
                        coeffs.push_back(dec(t.x, prec));
                    } else {
                        coeffs.push_back("0.0");
                    }
                }
                polys.push_back(coeffs);
            }
            if (margin) {
                Arb mone;
                arb_set_si(mone.x, -1);
                if (arf_cmp_si(arb_midref(yv.x), -1) <= 0) throw std::invalid_argument("tail start below y = -1");
                std::vector<Arb> bin(static_cast<size_t>(D) + 1);
                for (int k = 0; k <= D; ++k) arb_bin_uiui(bin[static_cast<size_t>(k)].x, static_cast<ulong>(D), static_cast<ulong>(k), prec + 64);
                auto sh = shift(bin, yv.x, two_pi.x);
                json coeffs = json::array();
                for (auto& x : sh) {
                    arb_neg(x.x, x.x);
                    coeffs.push_back(dec(x.x, prec));
                }
                polys.push_back(coeffs);
            }
            arb_neg(ex.x, yv.x);
            arb_exp(ex.x, ex.x, prec + 64);
            mats.push_back(block(polys, prefactor(dec(ex.x, prec), dec(base.x, prec))));
        }
        if (bound_row) {
            json polys = json::array();
            for (const auto& x : *bound_row) polys.push_back(json::array({dec(x.x, prec)}));
            mats.push_back(block(polys, prefactor("1", "1")));
        }
        return mats;
    }

    std::vector<Arb> phi(const std::map<Coord, long>& fixed, const std::map<Coord, long>& lower, Coord target) const {
        auto p = alpha_vac();
        auto add = [&](Coord c, long v) {
            if (!v) return;
            const auto a = alpha_generic(c.first, c.second);
            for (size_t k = 0; k < p.size(); ++k) arb_addmul_si(p[k].x, a[k].x, v, prec + 64);
        };
        for (const auto& [c, v] : fixed) add(c, v);
        for (const auto& [c, v] : lower)
            if (c != target && !fixed.count(c)) add(c, v);
        return p;
    }
};

}  // namespace voa::sdp
