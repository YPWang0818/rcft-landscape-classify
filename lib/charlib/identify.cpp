#include "charlib/identify.hpp"

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>

#include "core/cyclotomic.hpp"

namespace voa::charlib {

namespace {

Fmpq mod1(const Fmpq& h) {
    Fmpz fl;
    fmpz_fdiv_q(fl.get(), fmpq_numref(h.get()), fmpq_denref(h.get()));
    Fmpq f;
    fmpq_set_fmpz_frac(f.get(), fl.get(), Fmpz(1).get());
    return h - f;
}

Fmpq mod8(const Fmpq& c) {
    Fmpq q = c / Fmpq(8);
    Fmpz fl;
    fmpz_fdiv_q(fl.get(), fmpq_numref(q.get()), fmpq_denref(q.get()));
    Fmpq f;
    fmpq_set_fmpz_frac(f.get(), fl.get(), Fmpz(1).get());
    return c - Fmpq(8) * f;
}

std::string key_of(size_t rank, std::vector<std::string> hs, const Fmpq& c8) {
    std::sort(hs.begin(), hs.end());
    std::string k = std::to_string(rank) + "|";
    for (const auto& h : hs) k += h + ",";
    return k + "|" + c8.str();
}

double absd(const acb_t z) {
    arb_t a;
    arb_init(a);
    acb_abs(a, z, 64);
    const double d = arf_get_d(arb_midref(a), ARF_RND_UP) + mag_get_d(arb_radref(a));
    arb_clear(a);
    return d;
}

}  // namespace

std::string md_lookup_key(const CharTable& t) {
    std::vector<std::string> hs;
    for (const auto& m : t.modules) hs.push_back(mod1(m.h).str());
    return key_of(t.modules.size(), hs, mod8(t.c));
}

std::string md_lookup_key(const json& r) {
    std::vector<std::string> hs;
    for (const auto& h : r.at("h")) hs.push_back(Fmpq(h.get<std::string>()).str());
    return key_of(r.at("h").size(), hs, Fmpq(r.at("c_mod8").get<std::string>()));
}

IdentifyResult identify_modular_data(const CharTable& t, const std::vector<const json*>& candidates, long prec) {
    IdentifyResult res;
    const size_t d = t.modules.size();
    // classes of identical (h, series)
    std::vector<int> cls(d, -1);
    std::vector<std::vector<int>> members;
    for (size_t i = 0; i < d; ++i) {
        for (size_t k = 0; k < members.size() && cls[i] < 0; ++k) {
            const auto& r = t.modules[static_cast<size_t>(members[k][0])];
            if (r.h == t.modules[i].h && r.coeffs == t.modules[i].coeffs) {
                cls[i] = static_cast<int>(k);
                members[k].push_back(static_cast<int>(i));
            }
        }
        if (cls[i] < 0) {
            cls[i] = static_cast<int>(members.size());
            members.push_back({static_cast<int>(i)});
        }
    }
    const slong m = static_cast<slong>(members.size());
    const slong P = 2 * m + 6;
    // Y[p][k] = χ_k(τ_p), τ_p = e^{iθ_p}, θ_p in (π/3, 2π/3)
    acb_mat_t Y, Yc, YH, A, B, X;
    acb_mat_init(Y, P, m);
    acb_mat_init(Yc, P, m);
    arb_t pi, th;
    arb_init(pi);
    arb_init(th);
    arb_const_pi(pi, prec);
    acb_t tau, z, q, acc;
    acb_init(tau);
    acb_init(z);
    acb_init(q);
    acb_init(acc);
    arb_t e;
    arb_init(e);
    for (slong p = 0; p < P; ++p) {
        arb_mul_si(th, pi, 2 * p + 1, prec);
        arb_div_si(th, th, 6 * P, prec);
        arb_div_ui(e, pi, 3, prec);
        arb_add(th, th, e, prec);
        arb_cos(acb_realref(tau), th, prec);
        arb_sin(acb_imagref(tau), th, prec);
        for (slong k = 0; k < m; ++k) {
            const Module& mod = t.modules[static_cast<size_t>(members[static_cast<size_t>(k)][0])];
            acb_zero(acc);
            for (size_t n = 0; n < mod.coeffs.size(); ++n) {
                const Fmpq ex = mod.h - t.c / Fmpq(24) + Fmpq(static_cast<long>(n));
                arb_set_fmpq(e, ex.get(), prec);
                acb_mul_arb(z, tau, e, prec);
                acb_mul_2exp_si(z, z, 1);
                acb_exp_pi_i(q, z, prec);
                arb_set_fmpz(e, mod.coeffs[n].get());
                acb_mul_arb(q, q, e, prec);
                acb_add(acc, acc, q, prec);
            }
            acb_set(acb_mat_entry(Y, p, k), acc);
            acb_conj(acb_mat_entry(Yc, p, k), acc);
        }
    }
    // conj(Y) = Y M^T  (least squares): (Y^H Y) M^T = Y^H conj(Y)
    acb_mat_init(YH, m, P);
    acb_mat_conjugate_transpose(YH, Y);
    acb_mat_init(A, m, m);
    acb_mat_init(B, m, m);
    acb_mat_init(X, m, m);
    acb_mat_approx_mul(A, YH, Y, prec);
    acb_mat_approx_mul(B, YH, Yc, prec);
    const bool solved = acb_mat_approx_solve(X, A, B, prec) != 0;
    // Are the distinct characters linearly independent functions? Hadamard ratio |det A| / Π A_kk of the Gram
    // matrix (1 for orthogonal columns, ~0 for dependent ones). If not, M is not unique (B4,2 at c = 8) and only
    // the direct test of the S relation below is used.
    bool independent = false;
    {
        acb_t det;
        acb_init(det);
        acb_mat_det(det, A, prec);
        arb_t num, den, tmp2;
        arb_init(num);
        arb_init(den);
        arb_init(tmp2);
        acb_abs(num, det, prec);
        arb_one(den);
        for (slong k = 0; k < m; ++k) {
            acb_abs(tmp2, acb_mat_entry(A, k, k), prec);
            arb_mul(den, den, tmp2, prec);
        }
        arb_div(num, num, den, prec);
        independent = arf_cmp_d(arb_midref(num), 1e-10) > 0;  // well conditioned: M accurate enough to prune with
        arb_clear(tmp2);
        arb_clear(den);
        arb_clear(num);
        acb_clear(det);
    }
    acb_mat_t Mx;
    acb_mat_init(Mx, m, m);
    if (solved) {
        acb_mat_transpose(Mx, X);
        // fit residual: max |conj(Y) - Y M^T| relative to max |Y|
        acb_mat_t R;
        acb_mat_init(R, P, m);
        acb_mat_approx_mul(R, Y, X, prec);
        double rmax = 0, ymax = 0;
        for (slong p = 0; p < P; ++p)
            for (slong k = 0; k < m; ++k) {
                acb_sub(z, acb_mat_entry(R, p, k), acb_mat_entry(Yc, p, k), prec);
                rmax = std::max(rmax, absd(z));
                ymax = std::max(ymax, absd(acb_mat_entry(Y, p, k)));
            }
        acb_mat_clear(R);
        res.fit_residual = ymax > 0 ? rmax / ymax : rmax;
    }
    if (!solved || !(res.fit_residual < 1e-25)) {
        res.error = solved ? "the characters do not fit a modular S (residual " + std::to_string(res.fit_residual) + ")"
                           : "the class S-matrix fit is singular (linearly dependent characters)";
    } else {
        // candidates
        for (const json* rec : candidates) {
            const auto& Sj = rec->at("S");
            const size_t r = Sj.size();
            if (r != d) continue;
            acb_mat_t S;
            acb_mat_init(S, static_cast<slong>(r), static_cast<slong>(r));
            for (size_t i = 0; i < r; ++i)
                for (size_t j = 0; j < r; ++j) core::Cyclo::from_json(Sj[i][j]).to_acb(acb_mat_entry(S, static_cast<slong>(i), static_cast<slong>(j)), prec);
            // normalise: S / D, D = sqrt(Σ d_a^2) > 0
            acb_zero(acc);
            for (size_t a = 0; a < r; ++a) {
                acb_sqr(z, acb_mat_entry(S, 0, static_cast<slong>(a)), prec);
                acb_add(acc, acc, z, prec);
            }
            acb_sqrt(acc, acc, prec);
            acb_mat_scalar_div_acb(S, S, acc, prec);
            std::vector<Fmpq> ch;
            for (const auto& h : rec->at("h")) ch.emplace_back(h.get<std::string>());
            // backtracking: classes in order, vacuum class first; σ(k) = sorted list of primaries
            std::vector<std::vector<int>> sigma(static_cast<size_t>(m));
            std::vector<bool> used(r, false);
            std::vector<int> order(static_cast<size_t>(m));
            for (slong k = 0; k < m; ++k) order[static_cast<size_t>(k)] = static_cast<int>(k);
            // the vacuum: the module of least h (unique in a unitary table; not always module 0, e.g. manual series)
            size_t vac_mod = 0;
            for (size_t i = 1; i < d; ++i)
                if (t.modules[i].h < t.modules[vac_mod].h) vac_mod = i;
            const int vac = cls[vac_mod];
            std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return (a == vac) > (b == vac); });
            double worst = 0;
            long leaves = 0;
            // conj(Y_{p,k}) = Σ_l (Σ_{j in σ(l)} S_{ij}) Y_{p,l} for every member i of σ(k) and every point p
            auto direct_ok = [&]() {
                double ymax = 0, rmax = 0;
                for (slong p = 0; p < P; ++p)
                    for (slong k = 0; k < m; ++k) {
                        ymax = std::max(ymax, absd(acb_mat_entry(Y, p, k)));
                        for (int i : sigma[static_cast<size_t>(k)]) {
                            acb_zero(acc);
                            for (slong l = 0; l < m; ++l) {
                                acb_zero(z);
                                for (int j : sigma[static_cast<size_t>(l)]) acb_add(z, z, acb_mat_entry(S, i, j), prec);
                                acb_mul(z, z, acb_mat_entry(Y, p, l), prec);
                                acb_add(acc, acc, z, prec);
                            }
                            acb_sub(acc, acc, acb_mat_entry(Yc, p, k), prec);
                            rmax = std::max(rmax, absd(acc));
                        }
                    }
                const double rel = ymax > 0 ? rmax / ymax : rmax;
                if (!(rel < 1e-25)) return false;
                worst = std::max(worst, rel);
                return true;
            };
            auto entry_ok = [&](int k, int l) {  // rows of σ(k) against the class sums over σ(l)
                if (!independent) return true;  // M not unique: only the direct test at the leaf decides
                for (int i : sigma[static_cast<size_t>(k)]) {
                    acb_zero(acc);
                    for (int j : sigma[static_cast<size_t>(l)]) acb_add(acc, acc, acb_mat_entry(S, i, j), prec);
                    acb_sub(z, acc, acb_mat_entry(Mx, k, l), prec);
                    const double dv = absd(z);
                    if (!(dv < 1e-20)) return false;
                    worst = std::max(worst, dv);
                }
                return true;
            };
            std::function<bool(size_t)> rec_assign = [&](size_t pos) -> bool {
                if (pos == order.size()) return true;
                const int k = order[pos];
                const auto& mem = members[static_cast<size_t>(k)];
                const Fmpq hk = mod1(t.modules[static_cast<size_t>(mem[0])].h);
                std::vector<int> avail;
                for (size_t a = 0; a < r; ++a)
                    if (!used[a] && ch[a] == hk && (k != vac || a == 0) && (k == vac || a != 0)) avail.push_back(static_cast<int>(a));
                const size_t need = mem.size();
                if (avail.size() < need) return false;
                // combinations of `need` from avail
                std::vector<int> pick;
                std::function<bool(size_t)> comb = [&](size_t start) -> bool {
                    if (pick.size() == need) {
                        sigma[static_cast<size_t>(k)] = pick;
                        for (int a : pick) used[static_cast<size_t>(a)] = true;
                        bool ok = true;
                        for (size_t q2 = 0; q2 <= pos && ok; ++q2) {
                            const int l = order[q2];
                            ok = entry_ok(k, l) && entry_ok(l, k);
                        }
                        if (ok && pos + 1 == order.size()) ok = direct_ok();
                        if (++leaves > 200000) return false;  // search cap (reported as no match)
                        if (ok && rec_assign(pos + 1)) return true;
                        for (int a : pick) used[static_cast<size_t>(a)] = false;
                        return false;
                    }
                    for (size_t s = start; s < avail.size(); ++s) {
                        pick.push_back(avail[s]);
                        if (comb(s + 1)) return true;
                        pick.pop_back();
                    }
                    return false;
                };
                return comb(0);
            };
            if (rec_assign(0)) {
                MdMatch mm;
                mm.content_key = rec->at("content_key").get<std::string>();
                mm.atlas_id = rec->value("atlas_id", std::string());
                mm.row_map.assign(d, -1);
                for (slong k = 0; k < m; ++k)
                    for (size_t s = 0; s < members[static_cast<size_t>(k)].size(); ++s)
                        mm.row_map[static_cast<size_t>(members[static_cast<size_t>(k)][s])] = sigma[static_cast<size_t>(k)][s];
                mm.fit_residual = res.fit_residual;
                mm.match_residual = worst;
                res.matches.push_back(std::move(mm));
            }
            acb_mat_clear(S);
        }
    }
    acb_mat_clear(Mx);
    acb_mat_clear(X);
    acb_mat_clear(B);
    acb_mat_clear(A);
    acb_mat_clear(YH);
    acb_mat_clear(Yc);
    acb_mat_clear(Y);
    arb_clear(e);
    acb_clear(acc);
    acb_clear(q);
    acb_clear(z);
    acb_clear(tau);
    arb_clear(th);
    arb_clear(pi);
    return res;
}

}  // namespace voa::charlib
