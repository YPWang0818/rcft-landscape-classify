// The ball-arithmetic steps of the MLDE extension (Part I, MLDE extension; after an earlier Python implementation:
// mlde.py s_residual_bounds, cardy_floor, s_decision, extend_table and hejhal.py s_step, extend_with_seeds). That code
// runs over the full S in primary order; here the reduced S' acts on the reduced rows and every primary-indexed sum is a
// row sum weighted by w_r^2 (a pair's two primaries give equal terms).
#include <flint/acb.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "mlde/mlde.hpp"

namespace voa::mlde {

namespace {

struct Arb {
    arb_t x;
    Arb() { arb_init(x); }
    Arb(const Arb& o) { arb_init(x); arb_set(x, o.x); }
    Arb& operator=(const Arb& o) { arb_set(x, o.x); return *this; }
    ~Arb() { arb_clear(x); }
};
struct Acb {
    acb_t x;
    Acb() { acb_init(x); }
    Acb(const Acb& o) { acb_init(x); acb_set(x, o.x); }
    Acb& operator=(const Acb& o) { acb_set(x, o.x); return *this; }
    ~Acb() { acb_clear(x); }
};

void set_q(arb_t out, const Fmpq& v, slong prec) { arb_set_fmpq(out, v.get(), prec); }

double to_double(const arb_t x, bool upper) {
    Arb b;
    if (upper) arb_get_ubound_arf(arb_midref(b.x), x, 64);
    else arb_get_lbound_arf(arb_midref(b.x), x, 64);
    return arf_get_d(arb_midref(b.x), ARF_RND_NEAR);
}

// The Cardy coefficient S0 (c / 96 e^3)^(1/4) exp(2 pi sqrt(c e / 6)).
void cardy(arb_t out, const arb_t S0, const arb_t c, const arb_t e, slong prec) {
    Arb t, u, pi;
    arb_pow_ui(t.x, e, 3, prec);
    arb_mul_ui(t.x, t.x, 96, prec);
    arb_div(t.x, c, t.x, prec);
    arb_root_ui(t.x, t.x, 4, prec);
    arb_mul(u.x, c, e, prec);
    arb_div_ui(u.x, u.x, 6, prec);
    arb_sqrt(u.x, u.x, prec);
    arb_const_pi(pi.x, prec);
    arb_mul(u.x, u.x, pi.x, prec);
    arb_mul_2exp_si(u.x, u.x, 1);
    arb_exp(u.x, u.x, prec);
    arb_mul(out, S0, t.x, prec);
    arb_mul(out, out, u.x, prec);
}

// X_r(i y) = sum_m a_{r,m} exp(-2 pi y (h_r + m - c/24)), per reduced row.
std::vector<Arb> evaluate(const std::vector<QVec>& rows, const QVec& hs, const Fmpq& c, const Fmpq& y, slong prec) {
    std::vector<Arb> out(rows.size());
    Arb pi, yy, base, step, w, x, e0;
    arb_const_pi(pi.x, prec);
    set_q(yy.x, y, prec);
    arb_mul(step.x, pi.x, yy.x, prec);
    arb_mul_2exp_si(step.x, step.x, 1);
    arb_neg(step.x, step.x);
    arb_exp(step.x, step.x, prec);  // exp(-2 pi y)
    for (size_t r = 0; r < rows.size(); ++r) {
        set_q(e0.x, hs[r] - c / Fmpq(24), prec);
        arb_mul(base.x, pi.x, yy.x, prec);
        arb_mul(base.x, base.x, e0.x, prec);
        arb_mul_2exp_si(base.x, base.x, 1);
        arb_neg(base.x, base.x);
        arb_exp(w.x, base.x, prec);
        arb_zero(out[r].x);
        for (const auto& a : rows[r]) {
            if (!a.is_zero()) {
                set_q(x.x, a, prec);
                arb_addmul(out[r].x, w.x, x.x, prec);
            }
            arb_mul(w.x, w.x, step.x, prec);
        }
    }
    return out;
}

// (lower, upper) of the weighted norm sqrt(sum w2_r |v_r|^2), as exact points.
std::pair<Arb, Arb> norm_bounds(const std::vector<Arb>& v, const std::vector<int>& w2, slong prec) {
    Arb lo2, hi2, a, lo, hi;
    for (size_t r = 0; r < v.size(); ++r) {
        arb_abs(a.x, v[r].x);
        arb_get_lbound_arf(arb_midref(lo.x), a.x, prec);
        mag_zero(arb_radref(lo.x));
        if (arf_sgn(arb_midref(lo.x)) < 0) arb_zero(lo.x);
        arb_get_ubound_arf(arb_midref(hi.x), a.x, prec);
        mag_zero(arb_radref(hi.x));
        arb_mul(lo.x, lo.x, lo.x, prec);
        arb_mul(hi.x, hi.x, hi.x, prec);
        arb_addmul_si(lo2.x, lo.x, w2[r], prec);
        arb_addmul_si(hi2.x, hi.x, w2[r], prec);
    }
    arb_sqrt(lo2.x, lo2.x, prec);
    arb_sqrt(hi2.x, hi2.x, prec);
    std::pair<Arb, Arb> out;
    arb_get_lbound_arf(arb_midref(out.first.x), lo2.x, prec);
    arb_get_ubound_arf(arb_midref(out.second.x), hi2.x, prec);
    return out;
}

const char* const S_CHECK_YS[] = {"1", "5/4", "4/5", "11/10", "9/10", "59/50", "17/20", "21/20", "19/20", "61/50", "41/50", "23/20", "87/100", "51/50"};

std::vector<Arb> apply(const vvmf::ArbMatrix& Sp, const std::vector<Arb>& v, slong prec) {
    std::vector<Arb> out(v.size());
    for (size_t i = 0; i < v.size(); ++i)
        for (size_t j = 0; j < v.size(); ++j) arb_addmul(out[i].x, Sp.at(static_cast<slong>(i), static_cast<slong>(j)), v[j].x, prec);
    return out;
}

double cardy_floor(const std::vector<QVec>& rows, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp, const std::vector<int>& w2,
                   slong prec, int n_tail = 120) {
    Arb cA, pi, S0, eA, t, ex, yy;
    set_q(cA.x, c, prec);
    arb_const_pi(pi.x, prec);
    auto tail = [&](size_t r, const Fmpq& y) {
        Arb tot;
        const int D = static_cast<int>(rows[r].size()) - 1;
        arb_abs(S0.x, Sp.at(static_cast<slong>(r), 0));
        mag_zero(arb_radref(S0.x));  // Python original: abs(S[i][0]).mid()
        set_q(yy.x, y, prec);
        for (int n = D + 1; n < D + n_tail; ++n) {
            const Fmpq e = hs[r] + Fmpq(n) - c / Fmpq(24);
            if (fmpq_sgn(e.get()) <= 0) continue;
            set_q(eA.x, e, prec);
            cardy(t.x, S0.x, cA.x, eA.x, prec);
            arb_mul(ex.x, pi.x, yy.x, prec);
            arb_mul(ex.x, ex.x, eA.x, prec);
            arb_mul_2exp_si(ex.x, ex.x, 1);
            arb_neg(ex.x, ex.x);
            arb_exp(ex.x, ex.x, prec);
            arb_addmul(tot.x, t.x, ex.x, prec);
        }
        return tot;
    };
    double worst = 0;
    for (const char* ys : S_CHECK_YS) {
        const Fmpq y(ys), yi = Fmpq(1) / y;
        std::vector<Arb> dA, dB;
        for (size_t r = 0; r < rows.size(); ++r) {
            dA.push_back(tail(r, yi));
            dB.push_back(tail(r, y));
        }
        auto SdB = apply(Sp, dB, prec);
        for (size_t r = 0; r < rows.size(); ++r) arb_sub(SdB[r].x, SdB[r].x, dA[r].x, prec);
        const auto num = norm_bounds(SdB, w2, prec).second;
        const auto den = norm_bounds(evaluate(rows, hs, c, yi, prec), w2, prec).first;
        Arb v;
        arb_div(v.x, num.x, den.x, prec);
        const double val = arf_get_d(arb_midref(v.x), ARF_RND_NEAR);
        if (val > worst) worst = val;
    }
    return worst;
}

}  // namespace

SCheck s_check(const std::vector<QVec>& rows, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp, const std::vector<int>& w2,
               slong prec) {
    SCheck out;
    bool have = false;
    for (const char* ys : S_CHECK_YS) {
        const Fmpq y(ys);
        auto a = evaluate(rows, hs, c, Fmpq(1) / y, prec);
        const auto b = evaluate(rows, hs, c, y, prec);
        const auto Sb = apply(Sp, b, prec);
        std::vector<Arb> d(a.size());
        for (size_t r = 0; r < a.size(); ++r) arb_sub(d[r].x, a[r].x, Sb[r].x, prec);
        const auto [n_lo, n_hi] = norm_bounds(d, w2, prec);
        const auto [d_lo, d_hi] = norm_bounds(a, w2, prec);
        Arb lo, hi;
        arb_div(lo.x, n_lo.x, d_hi.x, prec);
        const double lo_d = to_double(lo.x, false);
        double hi_d = INFINITY;
        if (arb_is_positive(d_lo.x)) {
            arb_div(hi.x, n_hi.x, d_lo.x, prec);
            hi_d = to_double(hi.x, true);
        }
        if (!have || hi_d > out.upper) {
            out.lower = lo_d;
            out.upper = hi_d;
            have = true;
        }
    }
    out.floor = cardy_floor(rows, hs, c, Sp, w2, prec);
    const double rho = std::max(out.floor, 1e-300);
    if (out.lower <= 10 * rho) out.decision = "pass";
    else if (out.lower >= 1e6 * rho && out.lower >= 1e-20) out.decision = "fail";
    else out.decision = "inconclusive";
    return out;
}

std::vector<QVec> SStep::forced_rows(const std::vector<QVec>& rows) const {
    std::vector<QVec> out = rows;
    std::vector<std::vector<const SeedUnknown*>> by(rows.size());
    for (const auto& u : unknowns) by[static_cast<size_t>(u.row)].push_back(&u);
    for (size_t r = 0; r < rows.size(); ++r) {
        std::sort(by[r].begin(), by[r].end(), [](auto* a, auto* b) { return a->m < b->m; });
        for (const auto* u : by[r]) {
            if (!u->forced || u->m != static_cast<int>(out[r].size())) break;
            Fmpq q;
            fmpq_set_fmpz_frac(q.get(), u->forced->get(), Fmpz(1).get());
            out[r].push_back(q);
        }
    }
    return out;
}

SStep s_step(const std::vector<QVec>& rows, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp, const std::vector<int>& w2,
             slong prec, double e_cut, double safety, double oversample, double y_scale, const Deadline& dl) {
    const int R = static_cast<int>(rows.size());
    Arb cA, pi, t, u;
    set_q(cA.x, c, prec);
    arb_const_pi(pi.x, prec);
    struct Term {
        int r, m;
        Fmpq e;
    };
    std::vector<Term> unk, tail;
    for (int r = 0; r < R; ++r)
        for (int m = static_cast<int>(rows[static_cast<size_t>(r)].size());; ++m) {
            const Fmpq e = hs[static_cast<size_t>(r)] + Fmpq(m) - c / Fmpq(24);
            const double ed = fmpq_get_d(e.get());
            if (ed > e_cut + 60) break;
            (ed <= e_cut ? unk : tail).push_back({r, m, e});
        }
    const int nu = static_cast<int>(unk.size());
    // the primaries: row r_a, w2 copies per row (equal equations, as the full-S system of the Python original has)
    std::vector<int> prim;
    for (int r = 0; r < R; ++r)
        for (int k = 0; k < w2[static_cast<size_t>(r)]; ++k) prim.push_back(r);
    const int P = static_cast<int>(std::ceil(oversample * nu / R)) + 2;
    std::vector<Arb> eA(static_cast<size_t>(nu)), w(static_cast<size_t>(nu));
    for (int i = 0; i < nu; ++i) {
        set_q(eA[static_cast<size_t>(i)].x, unk[static_cast<size_t>(i)].e, prec);
        arb_mul(t.x, pi.x, eA[static_cast<size_t>(i)].x, prec);
        arb_set_d(u.x, y_scale);
        arb_mul(t.x, t.x, u.x, prec);
        arb_mul_2exp_si(t.x, t.x, 1);
        arb_neg(t.x, t.x);
        arb_exp(w[static_cast<size_t>(i)].x, t.x, prec);
    }
    std::vector<Arb> S0row(static_cast<size_t>(R));
    for (int r = 0; r < R; ++r) arb_abs(S0row[static_cast<size_t>(r)].x, Sp.at(r, 0));
    const slong nrows = 2L * P * static_cast<slong>(prim.size());
    arb_mat_t A, b;
    arb_mat_init(A, nrows, nu);
    arb_mat_init(b, nrows, 1);
    Acb tau, taup, z, qe, qpe, I, coef, rhs, x;
    acb_onei(I.x);
    Arb th, lo, hi, ytau, tb, ce, absS, xr;
    arb_const_pi(lo.x, prec);
    arb_div_ui(lo.x, lo.x, 3, prec);
    arb_const_pi(hi.x, prec);
    arb_mul_2exp_si(hi.x, hi.x, -1);
    // q^e at tau: exp(2 pi i e tau)
    auto qpow = [&](acb_t out, const acb_t tt, const arb_t e) {
        acb_mul_arb(out, tt, e, prec);
        acb_mul_arb(out, out, pi.x, prec);
        acb_mul_2exp_si(out, out, 1);
        acb_mul(out, out, I.x, prec);
        acb_exp(out, out, prec);
    };
    slong row = 0;
    Arb eK;
    for (int k = 0; k < P; ++k) {
        dl.check();
        arb_sub(th.x, hi.x, lo.x, prec);
        arb_mul_si(th.x, th.x, 2 * k + 1, prec);
        arb_div_si(th.x, th.x, 2 * P, prec);
        arb_add(th.x, th.x, lo.x, prec);
        arb_sin_cos(acb_imagref(tau.x), acb_realref(tau.x), th.x, prec);
        acb_inv(taup.x, tau.x, prec);
        acb_neg(taup.x, taup.x);
        arb_sin(ytau.x, th.x, prec);
        // q^e and q'^e of every unknown and known term at this point (shared by the primaries)
        std::vector<Acb> qU(static_cast<size_t>(nu)), qpU(static_cast<size_t>(nu));
        for (int i = 0; i < nu; ++i) {
            qpow(qU[static_cast<size_t>(i)].x, tau.x, eA[static_cast<size_t>(i)].x);
            qpow(qpU[static_cast<size_t>(i)].x, taup.x, eA[static_cast<size_t>(i)].x);
        }
        std::vector<std::vector<Acb>> qK(static_cast<size_t>(R)), qpK(static_cast<size_t>(R));
        for (int r = 0; r < R; ++r) {
            const auto& kn = rows[static_cast<size_t>(r)];
            qK[static_cast<size_t>(r)].resize(kn.size());
            qpK[static_cast<size_t>(r)].resize(kn.size());
            for (int m = 0; m < static_cast<int>(kn.size()); ++m) {
                if (kn[static_cast<size_t>(m)].is_zero()) continue;
                set_q(eK.x, hs[static_cast<size_t>(r)] + Fmpq(m) - c / Fmpq(24), prec);
                qpow(qK[static_cast<size_t>(r)][static_cast<size_t>(m)].x, tau.x, eK.x);
                qpow(qpK[static_cast<size_t>(r)][static_cast<size_t>(m)].x, taup.x, eK.x);
            }
        }
        // the Cardy tail of each primary row at this point (it depends on y = Im tau, not on the primary)
        std::vector<Arb> tailv(tail.size());
        for (size_t i = 0; i < tail.size(); ++i) {
            set_q(eK.x, tail[i].e, prec);
            cardy(ce.x, S0row[static_cast<size_t>(tail[i].r)].x, cA.x, eK.x, prec);
            arb_mul(t.x, pi.x, eK.x, prec);
            arb_mul(t.x, t.x, ytau.x, prec);
            arb_mul_2exp_si(t.x, t.x, 1);
            arb_neg(t.x, t.x);
            arb_exp(t.x, t.x, prec);
            arb_mul(tailv[i].x, ce.x, t.x, prec);
        }
        for (int ra : prim) {
            for (int i = 0; i < nu; ++i) {
                const int r = unk[static_cast<size_t>(i)].r;
                acb_mul_arb(coef.x, qU[static_cast<size_t>(i)].x, Sp.at(ra, r), prec);
                acb_neg(coef.x, coef.x);
                if (r == ra) acb_add(coef.x, coef.x, qpU[static_cast<size_t>(i)].x, prec);
                acb_div_arb(coef.x, coef.x, w[static_cast<size_t>(i)].x, prec);
                arb_set(arb_mat_entry(A, row, i), acb_realref(coef.x));
                arb_set(arb_mat_entry(A, row + 1, i), acb_imagref(coef.x));
            }
            acb_zero(rhs.x);
            for (int r = 0; r < R; ++r) {
                const auto& kn = rows[static_cast<size_t>(r)];
                for (int m = 0; m < static_cast<int>(kn.size()); ++m) {
                    if (kn[static_cast<size_t>(m)].is_zero()) continue;
                    acb_mul_arb(z.x, qK[static_cast<size_t>(r)][static_cast<size_t>(m)].x, Sp.at(ra, r), prec);
                    acb_neg(z.x, z.x);
                    if (r == ra) acb_add(z.x, z.x, qpK[static_cast<size_t>(r)][static_cast<size_t>(m)].x, prec);
                    set_q(xr.x, kn[static_cast<size_t>(m)], prec);
                    acb_mul_arb(z.x, z.x, xr.x, prec);
                    acb_sub(rhs.x, rhs.x, z.x, prec);
                }
            }
            arb_zero(tb.x);
            for (size_t i = 0; i < tail.size(); ++i) {
                arb_abs(absS.x, Sp.at(ra, tail[i].r));
                if (tail[i].r == ra) arb_add_ui(absS.x, absS.x, 1, prec);
                arb_addmul(tb.x, tailv[i].x, absS.x, prec);
            }
            arb_mul_ui(tb.x, tb.x, static_cast<ulong>(safety), prec);  // safety is an integer factor (10)
            for (int part = 0; part < 2; ++part) {
                const arb_struct* v = part ? acb_imagref(rhs.x) : acb_realref(rhs.x);
                arb_ptr e = arb_mat_entry(b, row + part, 0);
                // a ball at v's midpoint with radius rad(v) + tb (Python original: arb(x.mid(), (x.rad() + tb).upper()))
                Arb radb;
                arf_set_mag(arb_midref(radb.x), arb_radref(v));
                arb_add(radb.x, radb.x, tb.x, prec);
                arf_set(arb_midref(e), arb_midref(v));
                mag_zero(arb_radref(e));
                Arb up;
                arb_get_ubound_arf(arb_midref(up.x), radb.x, prec);
                arb_add_error_arf(e, arb_midref(up.x));
            }
            row += 2;
        }
    }
    arb_mat_t At, AtA, Atb, v;
    arb_mat_init(At, nu, nrows);
    arb_mat_init(AtA, nu, nu);
    arb_mat_init(Atb, nu, 1);
    arb_mat_init(v, nu, 1);
    arb_mat_transpose(At, A);
    arb_mat_mul(AtA, At, A, prec);
    arb_mat_mul(Atb, At, b, prec);
    dl.check();
    const int ok = arb_mat_solve_precond(v, AtA, Atb, prec);
    SStep out;
    out.n_unknowns = nu;
    out.n_points = P;
    out.prec = prec;
    out.e_cut = e_cut;
    if (ok) {
        Arb ball;
        fmpz_t f;
        fmpz_init(f);
        for (int i = 0; i < nu; ++i) {
            arb_div(ball.x, arb_mat_entry(v, i, 0), w[static_cast<size_t>(i)].x, prec);
            SeedUnknown s;
            s.row = unk[static_cast<size_t>(i)].r;
            s.m = unk[static_cast<size_t>(i)].m;
            char* str = arb_get_str(ball.x, 10, 0);
            s.ball = str;
            flint_free(str);
            if (arb_get_unique_fmpz(f, ball.x)) s.forced = Fmpz(f);
            out.unknowns.push_back(std::move(s));
        }
        fmpz_clear(f);
    }
    arb_mat_clear(A);
    arb_mat_clear(b);
    arb_mat_clear(At);
    arb_mat_clear(AtA);
    arb_mat_clear(Atb);
    arb_mat_clear(v);
    if (!ok) throw std::domain_error("normal matrix not certified nonsingular");
    return out;
}

// ---- one table ---------------------------------------------------------------------------------------------

nlohmann::json Extension::to_json() const {
    nlohmann::json j = {{"outcome", outcome}, {"reason", reason}, {"n", n}, {"ell", ell}, {"n_unknowns", n_unknowns},
                        {"n_equations", n_equations}, {"dependent", dependent}, {"vanishing", vanishing}, {"seeds", seeds}};
    if (!criterion.empty()) j["criterion"] = criterion;
    if (family_dim) j["family_dim"] = family_dim;
    if (scheck) j["s_check"] = {{"lower", scheck->lower}, {"upper", scheck->upper}, {"floor", scheck->floor}, {"decision", scheck->decision}};
    if (negative_multiplicity) j["negative_multiplicity"] = *negative_multiplicity;
    if (s_step) j["s_step"] = *s_step;
    if (!rows.empty()) {
        nlohmann::json rs = nlohmann::json::array();
        for (const auto& r : rows) {
            nlohmann::json a = nlohmann::json::array();
            for (const auto& x : r) a.push_back(x.str());
            rs.push_back(a);
        }
        j["rows"] = rs;
    }
    return j;
}

Extension extend_table(const std::vector<QVec>& states, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp,
                       const std::vector<int>& w2, const TableOptions& opt, const Deadline& dl) {
    Extension ex;
    const Basis B = row_reduce(states, hs, c);
    ex.dependent = B.dependent;
    ex.vanishing = B.vanishing;
    ex.seeds.assign(states.size(), 0);
    const bool full_rank = !B.dependent && B.vanishing.empty() && !opt.seeded;
    if (!B.vanishing.empty()) {
        ex.outcome = "inconclusive";
        ex.reason = "vanishing row";
        return ex;
    }
    std::vector<Fmpq> alphas;
    for (const auto& cp : B.components) alphas.push_back(cp.alpha);
    const Fmpq ell = valence_ell(alphas);
    ex.ell = ell.str();
    ex.n = B.n();
    if (!ell_valid(ell)) {
        if (full_rank) {
            ex.outcome = "excluded";
            ex.reason = "l = " + ell.str() + " is not in {0, 2, 3, ...}";
            ex.criterion = "invalid_ell";
        } else {
            ex.outcome = "inconclusive";
            ex.reason = "invalid l = " + ell.str() + " with dependent rows" + (opt.seeded ? " or seeds" : "");
        }
        return ex;
    }
    const Solution sol = solve_mlde(B.components, static_cast<int>(fmpz_get_si(fmpq_numref(ell.get()))), dl);
    ex.n_unknowns = sol.n_unknowns;
    ex.n_equations = sol.n_equations;
    if (sol.status == "none") {
        if (full_rank) {
            ex.outcome = "excluded";
            ex.reason = "no MLDE with these exponents fits the table";
            ex.criterion = "no_mlde";
        } else {
            ex.outcome = "inconclusive";
            ex.reason = "no MLDE fits (dependent rows or seeds)";
        }
        return ex;
    }
    if (sol.status == "family") {
        ex.outcome = "inconclusive";
        ex.reason = "MLDE family of dimension " + std::to_string(sol.family_dim);
        ex.family_dim = sol.family_dim;
        return ex;
    }
    std::vector<QVec> rows, deep;
    try {
        rows = extend_rows(B, sol, hs, opt.depth, dl);
        deep = extend_rows(B, sol, hs, opt.check_depth, dl);
    } catch (const LogTerm&) {
        if (full_rank) {
            ex.outcome = "excluded";
            ex.reason = "the unique MLDE has no power-series solution";
            ex.criterion = "log_term";  // the Python original files it under no_mlde
        } else {
            ex.outcome = "inconclusive";
            ex.reason = "log term (dependent rows or seeds)";
        }
        return ex;
    }
    ex.scheck = s_check(deep, hs, c, Sp, w2, opt.scheck_prec);
    ex.rows = rows;
    if (ex.scheck->decision == "fail") {
        // never an exclusion here: the flag s_check_failed is set by the caller
        ex.outcome = "inconclusive";
        ex.reason = std::string("S check fails") + (full_rank ? "" : " (dependent rows or seeds)");
        return ex;
    }
    if (ex.scheck->decision == "inconclusive") {
        ex.outcome = "inconclusive";
        ex.reason = "S check in the middle band";
        return ex;
    }
    for (const auto& r : rows)
        for (const auto& x : r)
            if (!fmpz_is_one(fmpq_denref(x.get()))) {
                ex.outcome = "inconclusive";
                ex.reason = "certified extension has non-integer coefficients";
                return ex;
            }
    for (size_t r = 0; r < rows.size() && !ex.negative_multiplicity; ++r) {
        const QVec m = multiplicities(rows[r], r == 0 && hs[r].is_zero());
        for (size_t k = 0; k < m.size(); ++k)
            if (fmpq_sgn(m[k].get()) < 0) {
                ex.negative_multiplicity = std::vector<long>{static_cast<long>(r), static_cast<long>(k)};
                break;
            }
    }
    ex.outcome = "certified";
    ex.reason = "unique MLDE, S check passed";
    return ex;
}

Extension extend_with_seeds(const std::vector<QVec>& states, const QVec& hs, const Fmpq& c, const vvmf::ArbMatrix& Sp,
                            const std::vector<int>& w2, const TableOptions& opt, const std::vector<double>& ladder, const Deadline& dl) {
    Extension ex = extend_table(states, hs, c, Sp, w2, opt, dl);
    if (ex.outcome != "inconclusive") return ex;
    nlohmann::json last;
    for (const double e_cut : ladder) {
        SStep st;
        try {
            st = s_step(states, hs, c, Sp, w2, 1024, e_cut, 10, 1.5, 0.9, dl);
        } catch (const std::domain_error&) {
            last = {{"prec", 1024}, {"e_cut", e_cut}, {"error", "normal matrix not certified nonsingular"}};
            continue;
        }
        last = {{"n_unknowns", st.n_unknowns}, {"n_points", st.n_points}, {"prec", st.prec}, {"e_cut", st.e_cut}};
        const auto seeded = equalize_groups(st.forced_rows(states), hs);
        std::vector<int> added;
        bool any = false;
        for (size_t r = 0; r < states.size(); ++r) {
            added.push_back(static_cast<int>(seeded[r].size()) - static_cast<int>(states[r].size()));
            any = any || added.back() != 0;
        }
        if (!any) {
            Extension e2;
            e2.outcome = "inconclusive";
            char buf[64];
            std::snprintf(buf, sizeof buf, "S step forced no seed (cutoff %g)", e_cut);
            e2.reason = buf;
            e2.dependent = ex.dependent;
            e2.vanishing = ex.vanishing;
            e2.seeds.assign(states.size(), 0);
            ex = e2;
            ex.s_step = last;
            continue;
        }
        TableOptions o2 = opt;
        o2.seeded = true;
        Extension e2 = extend_table(seeded, hs, c, Sp, w2, o2, dl);
        if (e2.outcome == "certified") {
            for (const auto& u : st.unknowns)
                if (u.forced && u.m < static_cast<int>(e2.rows[static_cast<size_t>(u.row)].size()) &&
                    !fmpq_equal_fmpz(const_cast<fmpq*>(e2.rows[static_cast<size_t>(u.row)][static_cast<size_t>(u.m)].get()), const_cast<fmpz*>(u.forced->get()))) {
                    Extension bad;
                    bad.outcome = "inconclusive";
                    bad.reason = "certified extension contradicts a forced seed (" + std::to_string(u.row) + ", " + std::to_string(u.m) + ")";
                    bad.seeds.assign(states.size(), 0);
                    bad.s_step = last;
                    return bad;
                }
            e2.seeds = added;
            e2.s_step = last;
            return e2;
        }
        ex = e2;
        ex.seeds.assign(states.size(), 0);
        ex.s_step = last;
    }
    return ex;
}

}  // namespace voa::mlde
