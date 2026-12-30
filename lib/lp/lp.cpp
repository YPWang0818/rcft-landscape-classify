#include "lp/lp.hpp"

#include <flint/arf.h>
#include <flint/fmpq.h>

#include <cmath>
#include <limits>
#include <stdexcept>

#include "Highs.h"

namespace voa::lp {

namespace {

Fmpq limit_den(const Fmpq& x, long max_den) {
    if (fmpz_cmp_si(fmpq_denref(x.get()), max_den) <= 0) return x;
    core::Fmpz p0(0), q0(1), p1(1), q1(0), n(fmpq_numref(x.get())), d(fmpq_denref(x.get())), a, t;
    for (;;) {
        fmpz_fdiv_q(a.get(), n.get(), d.get());
        core::Fmpz q2;
        fmpz_mul(q2.get(), a.get(), q1.get());
        fmpz_add(q2.get(), q2.get(), q0.get());
        if (fmpz_cmp_si(q2.get(), max_den) > 0) break;
        core::Fmpz p2;
        fmpz_mul(p2.get(), a.get(), p1.get());
        fmpz_add(p2.get(), p2.get(), p0.get());
        p0 = p1; q0 = q1; p1 = p2; q1 = q2;
        fmpz_mul(t.get(), a.get(), d.get());
        fmpz_sub(t.get(), n.get(), t.get());
        n = d;
        d = t;
        if (fmpz_is_zero(d.get())) break;
    }
    if (fmpz_is_zero(q1.get())) return x;
    Fmpq r;
    fmpq_set_fmpz_frac(r.get(), p1.get(), q1.get());
    return r;
}

Fmpq dot(const QVec& a, const QVec& b) {
    Fmpq s;
    for (size_t i = 0; i < a.size(); ++i)
        if (!a[i].is_zero() && !b[i].is_zero()) s = s + a[i] * b[i];
    return s;
}

// Column-wise sparse matrix from dense rows (HiGHS trims row-wise input passed this way).
void set_matrix(HighsLp& lp, const std::vector<std::vector<double>>& rows, size_t ncol) {
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.num_col_ = static_cast<HighsInt>(ncol);
    lp.a_matrix_.num_row_ = static_cast<HighsInt>(rows.size());
    lp.a_matrix_.start_.assign(1, 0);
    lp.a_matrix_.index_.clear();
    lp.a_matrix_.value_.clear();
    for (size_t j = 0; j < ncol; ++j) {
        for (size_t r = 0; r < rows.size(); ++r)
            if (j < rows[r].size() && rows[r][j] != 0) {
                lp.a_matrix_.index_.push_back(static_cast<HighsInt>(r));
                lp.a_matrix_.value_.push_back(rows[r][j]);
            }
        lp.a_matrix_.start_.push_back(static_cast<HighsInt>(lp.a_matrix_.index_.size()));
    }
}

}  // namespace

Fmpq rationalize(double v, long max_den) {
    Fmpq x;
    arf_t a;
    arf_init(a);
    arf_set_d(a, v);  // the exact binary value
    arf_get_fmpq(x.get(), a);
    arf_clear(a);
    return limit_den(x, max_den);
}

// ---------------------------------------------------------------- float LP
FloatLpResult solve_float(const std::vector<std::vector<double>>& A, const std::vector<double>& row_lo,
                          const std::vector<double>& row_hi, const std::vector<double>& col_lo,
                          const std::vector<double>& col_hi, const std::vector<double>& c, bool maximize) {
    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("threads", 1);
    HighsLp lp;
    lp.num_col_ = static_cast<HighsInt>(col_lo.size());
    lp.num_row_ = static_cast<HighsInt>(row_lo.size());
    lp.col_cost_ = c;
    lp.col_lower_ = col_lo;
    lp.col_upper_ = col_hi;
    lp.row_lower_ = row_lo;
    lp.row_upper_ = row_hi;
    lp.sense_ = maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
    set_matrix(lp, A, col_lo.size());
    FloatLpResult out;
    if (h.passModel(lp) == HighsStatus::kError || h.run() == HighsStatus::kError) return out;  // warnings are fine
    const auto ms = h.getModelStatus();
    if (ms == HighsModelStatus::kOptimal) {
        out.status = FloatLpResult::Status::optimal;
        out.value = h.getInfo().objective_function_value;
        out.x = h.getSolution().col_value;
    } else if (ms == HighsModelStatus::kInfeasible) {
        out.status = FloatLpResult::Status::infeasible;
    } else if (ms == HighsModelStatus::kUnbounded) {
        out.status = FloatLpResult::Status::unbounded;
    }
    return out;
}

struct FloatLp::Impl {
    Highs h;
    size_t n = 0;
    bool ok = false;
};

FloatLp::FloatLp(const std::vector<std::vector<double>>& A, const std::vector<double>& row_lo, const std::vector<double>& row_hi,
                 size_t ncols)
    : impl_(new Impl) {
    Highs& h = impl_->h;
    impl_->n = ncols;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("threads", 1);
    h.setOptionValue("presolve", "off");  // presolve would discard the basis
    HighsLp lp;
    lp.num_col_ = static_cast<HighsInt>(ncols);
    lp.num_row_ = static_cast<HighsInt>(row_lo.size());
    lp.col_cost_.assign(ncols, 0.0);
    lp.col_lower_.assign(ncols, 0.0);
    lp.col_upper_.assign(ncols, 0.0);
    lp.row_lower_ = row_lo;
    lp.row_upper_ = row_hi;
    set_matrix(lp, A, ncols);
    impl_->ok = h.passModel(lp) != HighsStatus::kError;
}

FloatLp::~FloatLp() { delete impl_; }

FloatLpResult FloatLp::solve(const std::vector<double>& col_lo, const std::vector<double>& col_hi, const std::vector<double>& c,
                             bool maximize) {
    FloatLpResult out;
    if (!impl_->ok) return out;
    Highs& h = impl_->h;
    const HighsInt n = static_cast<HighsInt>(impl_->n);
    if (h.changeColsBounds(0, n - 1, col_lo.data(), col_hi.data()) == HighsStatus::kError) return out;
    if (h.changeColsCost(0, n - 1, c.data()) == HighsStatus::kError) return out;
    if (h.changeObjectiveSense(maximize ? ObjSense::kMaximize : ObjSense::kMinimize) == HighsStatus::kError) return out;
    if (h.run() == HighsStatus::kError) {  // a failed warm start: once more from scratch
        h.clearSolver();
        if (h.run() == HighsStatus::kError) return out;
    }
    const auto ms = h.getModelStatus();
    if (ms == HighsModelStatus::kOptimal) {
        out.status = FloatLpResult::Status::optimal;
        out.value = h.getInfo().objective_function_value;
        out.x = h.getSolution().col_value;
    } else if (ms == HighsModelStatus::kInfeasible) {
        out.status = FloatLpResult::Status::infeasible;
    } else if (ms == HighsModelStatus::kUnbounded) {
        out.status = FloatLpResult::Status::unbounded;
    }
    return out;
}

// ---------------------------------------------------------------- verification
bool verify_point(const QMat& G, const QVec& g, const QVec& lo, const QVec& hi, const QVec& x) {
    if (x.size() != lo.size()) return false;
    for (size_t i = 0; i < x.size(); ++i)
        if (x[i] < lo[i] || hi[i] < x[i]) return false;
    for (size_t r = 0; r < G.size(); ++r)
        if (dot(G[r], x) != g[r]) return false;
    return true;
}

bool verify_farkas(const QMat& G, const QVec& g, const QVec& lo, const QVec& hi, const QVec& y) {
    const size_t n = lo.size();
    QVec r(n);
    for (size_t k = 0; k < G.size(); ++k)
        if (!y[k].is_zero())
            for (size_t i = 0; i < n; ++i)
                if (!G[k][i].is_zero()) r[i] = r[i] + y[k] * G[k][i];
    Fmpq mx, mn;
    for (size_t i = 0; i < n; ++i) {
        if (fmpq_sgn(r[i].get()) > 0) {
            mx = mx + r[i] * hi[i];
            mn = mn + r[i] * lo[i];
        } else if (fmpq_sgn(r[i].get()) < 0) {
            mx = mx + r[i] * lo[i];
            mn = mn + r[i] * hi[i];
        }
    }
    const Fmpq yg = dot(y, g);
    return mx < yg || yg < mn;  // y·(Gx) ranges over [mn, mx] on the box but must equal y·g
}

// ---------------------------------------------------------------- exact simplex (fallback)
Feasibility exact_simplex_feasibility(const QMat& G, const QVec& g, const QVec& lo, const QVec& hi) {
    // z = x - lo in [0, u]; rows: G z = g - G lo; extra rows z_i + w_i = u_i. Standard form A v = b, v >= 0
    // with v = (z, w). Phase I: artificials, minimise their sum, Bland's rule.
    const size_t m0 = G.size(), n = lo.size();
    const size_t m = m0 + n, nv = 2 * n;
    QMat T(m, QVec(nv + m + 1));  // [A | I_art | b]
    for (size_t r = 0; r < m0; ++r) {
        Fmpq b = g[r] - dot(G[r], lo);
        for (size_t i = 0; i < n; ++i) T[r][i] = G[r][i];
        if (fmpq_sgn(b.get()) < 0) {
            for (size_t i = 0; i < n; ++i) T[r][i] = Fmpq(0) - T[r][i];
            b = Fmpq(0) - b;
        }
        T[r][nv + m] = b;
    }
    for (size_t i = 0; i < n; ++i) {
        const size_t r = m0 + i;
        T[r][i] = Fmpq(1);
        T[r][n + i] = Fmpq(1);
        T[r][nv + m] = hi[i] - lo[i];
        if (fmpq_sgn(T[r][nv + m].get()) < 0) {  // empty box
            Feasibility f;
            f.status = Feasibility::Status::infeasible;
            f.method = "exact-simplex (empty box)";
            return f;
        }
    }
    for (size_t r = 0; r < m; ++r) T[r][nv + r] = Fmpq(1);
    std::vector<size_t> basis(m);
    for (size_t r = 0; r < m; ++r) basis[r] = nv + r;
    const size_t ncol = nv + m;
    // reduced costs of the phase-I objective (sum of artificials)
    for (int iter = 0; iter < 100000; ++iter) {
        // cost row: c_j - c_B B^-1 A_j with c = 1 on artificials
        size_t enter = ncol;
        for (size_t j = 0; j < ncol; ++j) {
            Fmpq rc = (j >= nv) ? Fmpq(1) : Fmpq(0);
            for (size_t r = 0; r < m; ++r)
                if (basis[r] >= nv && !T[r][j].is_zero()) rc = rc - T[r][j];
            if (fmpq_sgn(rc.get()) < 0) { enter = j; break; }  // Bland: first improving column
        }
        if (enter == ncol) break;
        size_t leave = m;
        Fmpq best;
        for (size_t r = 0; r < m; ++r)
            if (fmpq_sgn(T[r][enter].get()) > 0) {
                const Fmpq ratio = T[r][ncol] / T[r][enter];
                if (leave == m || ratio < best || (ratio == best && basis[r] < basis[leave])) {
                    best = ratio;
                    leave = r;
                }
            }
        if (leave == m) throw std::logic_error("exact simplex: phase I unbounded (impossible)");
        const Fmpq piv = T[leave][enter];
        for (auto& x : T[leave]) x = x / piv;
        for (size_t r = 0; r < m; ++r) {
            if (r == leave || T[r][enter].is_zero()) continue;
            const Fmpq f = T[r][enter];
            for (size_t k = 0; k <= ncol; ++k)
                if (!T[leave][k].is_zero()) T[r][k] = T[r][k] - f * T[leave][k];
        }
        basis[leave] = enter;
    }
    Fmpq art;
    for (size_t r = 0; r < m; ++r)
        if (basis[r] >= nv) art = art + T[r][ncol];
    Feasibility f;
    f.method = "exact-simplex";
    if (!art.is_zero()) {
        f.status = Feasibility::Status::infeasible;
        return f;
    }
    QVec v(nv);
    for (size_t r = 0; r < m; ++r)
        if (basis[r] < nv) v[basis[r]] = T[r][ncol];
    f.status = Feasibility::Status::feasible;
    for (size_t i = 0; i < n; ++i) f.point.push_back(lo[i] + v[i]);
    if (!verify_point(G, g, lo, hi, f.point)) throw std::logic_error("exact simplex produced an infeasible point");
    return f;
}

// ---------------------------------------------------------------- exact feasibility
Feasibility exact_feasibility(const QMat& G, const QVec& g, const QVec& lo, const QVec& hi) {
    const size_t m = G.size(), n = lo.size();
    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("threads", 1);
    HighsLp lp;
    lp.num_col_ = static_cast<HighsInt>(n);
    lp.num_row_ = static_cast<HighsInt>(m);
    lp.col_cost_.assign(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        lp.col_lower_.push_back(fmpq_get_d(lo[i].get()));
        lp.col_upper_.push_back(fmpq_get_d(hi[i].get()));
    }
    for (size_t r = 0; r < m; ++r) {
        lp.row_lower_.push_back(fmpq_get_d(g[r].get()));
        lp.row_upper_.push_back(fmpq_get_d(g[r].get()));
    }
    std::vector<std::vector<double>> Gd(m, std::vector<double>(n));
    for (size_t r = 0; r < m; ++r)
        for (size_t j = 0; j < n; ++j) Gd[r][j] = fmpq_get_d(G[r][j].get());
    set_matrix(lp, Gd, n);
    if (h.passModel(lp) != HighsStatus::kError && h.run() != HighsStatus::kError) {
        const auto ms = h.getModelStatus();
        if (ms == HighsModelStatus::kOptimal) {
            // Exact point from the basis: nonbasic columns at their bounds, basic ones solved exactly.
            const auto& basis = h.getBasis();
            const auto& sol = h.getSolution();
            QVec x(n);
            std::vector<size_t> basic;
            for (size_t j = 0; j < n; ++j) {
                if (basis.col_status[j] == HighsBasisStatus::kBasic) basic.push_back(j);
                else if (basis.col_status[j] == HighsBasisStatus::kUpper) x[j] = hi[j];
                else if (basis.col_status[j] == HighsBasisStatus::kLower) x[j] = lo[j];
                else x[j] = rationalize(sol.col_value[j], 1000000);
            }
            // G_B x_B = g - G_N x_N by exact Gauss-Jordan (rows may be redundant).
            QMat A(m, QVec(basic.size() + 1));
            for (size_t r = 0; r < m; ++r) {
                Fmpq rhs = g[r];
                for (size_t j = 0; j < n; ++j)
                    if (!x[j].is_zero()) rhs = rhs - G[r][j] * x[j];
                for (size_t k = 0; k < basic.size(); ++k) A[r][k] = G[r][basic[k]];
                A[r][basic.size()] = rhs;
            }
            size_t rr = 0;
            std::vector<long> piv_col(m, -1);
            for (size_t c = 0; c < basic.size() && rr < m; ++c) {
                size_t p = rr;
                while (p < m && A[p][c].is_zero()) ++p;
                if (p == m) continue;
                std::swap(A[p], A[rr]);
                const Fmpq iv = Fmpq(1) / A[rr][c];
                for (auto& v : A[rr]) v = v * iv;
                for (size_t q = 0; q < m; ++q)
                    if (q != rr && !A[q][c].is_zero()) {
                        const Fmpq f = A[q][c];
                        for (size_t k = 0; k <= basic.size(); ++k) A[q][k] = A[q][k] - f * A[rr][k];
                    }
                piv_col[rr] = static_cast<long>(c);
                ++rr;
            }
            bool consistent = true;
            for (size_t q = rr; q < m; ++q)
                if (!A[q][basic.size()].is_zero()) consistent = false;
            if (consistent) {
                for (size_t q = 0; q < rr; ++q) x[basic[static_cast<size_t>(piv_col[q])]] = A[q][basic.size()];
                if (verify_point(G, g, lo, hi, x)) {
                    Feasibility f;
                    f.status = Feasibility::Status::feasible;
                    f.point = std::move(x);
                    f.method = "highs-basis";
                    return f;
                }
            }
        } else if (ms == HighsModelStatus::kInfeasible) {
            bool has = false;
            std::vector<double> ray(m);
            if (h.getDualRay(has, ray.data()) == HighsStatus::kOk && has) {
                for (long den : {1000L, 1000000L, 1000000000L, 1000000000000L}) {
                    QVec y;
                    for (double v : ray) y.push_back(rationalize(v, den));
                    if (verify_farkas(G, g, lo, hi, y)) {
                        Feasibility f;
                        f.status = Feasibility::Status::infeasible;
                        f.certificate = std::move(y);
                        f.method = "highs-farkas";
                        return f;
                    }
                }
            }
        }
    }
    return exact_simplex_feasibility(G, g, lo, hi);
}

}  // namespace voa::lp

// ---------------------------------------------------------------- exact LP bounds (current_trace.exact_lp)
#include <flint/fmpq_mat.h>

#include <algorithm>
#include <numeric>
#include <set>

namespace voa::lp {

std::optional<std::pair<QVec, QMat>> solve_affine(const QMat& rows, size_t dim) {
    if (rows.empty()) {
        QMat null;
        for (size_t f = 0; f < dim; ++f) {
            QVec v(dim);
            v[f] = Fmpq(1);
            null.push_back(v);
        }
        return std::make_pair(QVec(dim), null);
    }
    const slong r = static_cast<slong>(rows.size()), c = static_cast<slong>(dim) + 1;
    fmpq_mat_t M;
    fmpq_mat_init(M, r, c);
    for (slong i = 0; i < r; ++i)
        for (slong j = 0; j < c; ++j) fmpq_set(fmpq_mat_entry(M, i, j), rows[static_cast<size_t>(i)][static_cast<size_t>(j)].get());
    const slong rank = fmpq_mat_rref(M, M);
    std::vector<size_t> piv;
    bool bad = false;
    for (slong i = 0; i < rank; ++i) {
        slong p = -1;
        for (slong j = 0; j < c; ++j)
            if (!fmpq_is_zero(fmpq_mat_entry(M, i, j))) { p = j; break; }
        if (p == static_cast<slong>(dim)) bad = true;
        piv.push_back(static_cast<size_t>(p));
    }
    std::optional<std::pair<QVec, QMat>> out;
    if (!bad) {
        QVec part(dim);
        for (size_t i = 0; i < piv.size(); ++i) fmpq_set(part[piv[i]].get(), fmpq_mat_entry(M, static_cast<slong>(i), static_cast<slong>(dim)));
        QMat null;
        std::set<size_t> ps(piv.begin(), piv.end());
        for (size_t f = 0; f < dim; ++f) {
            if (ps.count(f)) continue;
            QVec v(dim);
            v[f] = Fmpq(1);
            for (size_t i = 0; i < piv.size(); ++i) {
                Fmpq e;
                fmpq_set(e.get(), fmpq_mat_entry(M, static_cast<slong>(i), static_cast<slong>(f)));
                v[piv[i]] = Fmpq(0) - e;
            }
            null.push_back(v);
        }
        out = std::make_pair(part, null);
    }
    fmpq_mat_clear(M);
    return out;
}

namespace {

// A power of two within a factor 2 of |x| (1 for x = 0): an exact row scale.
Fmpq pow2_of(const Fmpq& x) {
    if (x.is_zero()) return Fmpq(1);
    const long e = static_cast<long>(fmpz_bits(fmpq_numref(x.get()))) - static_cast<long>(fmpz_bits(fmpq_denref(x.get())));
    Fmpq r(1);
    fmpz_t t;
    fmpz_init(t);
    fmpz_one(t);
    fmpz_mul_2exp(t, t, static_cast<ulong>(std::labs(e)));
    if (e >= 0) fmpq_set_fmpz_frac(r.get(), t, core::Fmpz(1).get());
    else fmpq_set_fmpz_frac(r.get(), core::Fmpz(1).get(), t);
    fmpz_clear(t);
    return r;
}

Fmpq qabs(const Fmpq& x) { return fmpq_sgn(x.get()) < 0 ? Fmpq(0) - x : x; }

struct Solved {
    HighsModelStatus status = HighsModelStatus::kNotset;
    double value = 0;
    std::vector<double> x, row_dual;
};

Solved highs_solve(const std::vector<double>& cost, const std::vector<std::vector<double>>& rows, const std::vector<double>& rlo,
                   const std::vector<double>& rhi, const std::vector<double>& clo, const std::vector<double>& chi) {
    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("threads", 1);
    h.setOptionValue("presolve", "off");  // duals of the original rows
    HighsLp lp;
    lp.num_col_ = static_cast<HighsInt>(cost.size());
    lp.num_row_ = static_cast<HighsInt>(rows.size());
    lp.col_cost_ = cost;
    lp.col_lower_ = clo;
    lp.col_upper_ = chi;
    lp.row_lower_ = rlo;
    lp.row_upper_ = rhi;
    set_matrix(lp, rows, cost.size());
    Solved s;
    if (h.passModel(lp) == HighsStatus::kError || h.run() == HighsStatus::kError) return s;
    s.status = h.getModelStatus();
    const auto& sol = h.getSolution();
    s.x = sol.col_value;
    s.row_dual = sol.row_dual;
    s.value = h.getInfo().objective_function_value;
    return s;
}

}  // namespace

ExactLp exact_lp(const QVec& cost, const QMat& A, const QVec& b, const QMat& Aeq, const QVec& beq) {
    const size_t dim = cost.size(), m = A.size(), me = Aeq.size();
    const double inf = kHighsInf;
    std::vector<Fmpq> sc(m), sce(me);
    for (size_t i = 0; i < m; ++i) {
        Fmpq mx = qabs(b[i]);
        for (const auto& x : A[i]) if (mx < qabs(x)) mx = qabs(x);
        sc[i] = pow2_of(mx);
    }
    for (size_t e = 0; e < me; ++e) {
        Fmpq mx = qabs(beq[e]);
        for (const auto& x : Aeq[e]) if (mx < qabs(x)) mx = qabs(x);
        sce[e] = pow2_of(mx);
    }
    std::vector<std::vector<double>> Af(m, std::vector<double>(dim)), Ae(me, std::vector<double>(dim));
    std::vector<double> bf(m), be(me);
    for (size_t i = 0; i < m; ++i) {
        for (size_t j = 0; j < dim; ++j) Af[i][j] = fmpq_get_d((A[i][j] / sc[i]).get());
        bf[i] = fmpq_get_d((b[i] / sc[i]).get());
    }
    for (size_t e = 0; e < me; ++e) {
        for (size_t j = 0; j < dim; ++j) Ae[e][j] = fmpq_get_d((Aeq[e][j] / sce[e]).get());
        be[e] = fmpq_get_d((beq[e] / sce[e]).get());
    }
    // exact (y, z) near the scaled float duals: y >= 0, yᵀA + zᵀAeq = rhs (as exactify of the Python original)
    auto exactify = [&](const std::vector<double>& yf, const QVec& rhs, bool homogeneous)
        -> std::optional<std::pair<std::map<size_t, Fmpq>, std::map<size_t, Fmpq>>> {
        double ymax = 0;
        for (double v : yf) ymax = std::max(ymax, std::fabs(v));
        std::vector<size_t> order(yf.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t c) { return std::fabs(yf[a]) > std::fabs(yf[c]); });
        order.erase(std::remove_if(order.begin(), order.end(), [&](size_t i) { return !(std::fabs(yf[i]) > 1e-11 * std::max(1.0, ymax)); }),
                    order.end());
        std::set<size_t> sizes;
        const long d = static_cast<long>(dim), e = static_cast<long>(me), L = static_cast<long>(order.size());
        for (long s : {d - e, d - e + 1, d + 1, d + 2, d + 4, 2 * d + 4, L})
            if (s > 0) sizes.insert(static_cast<size_t>(std::min(L, s)));
        for (size_t size : sizes) {
            if (size == 0) continue;
            std::vector<size_t> sup(order.begin(), order.begin() + static_cast<long>(size));
            std::vector<size_t> unk = homogeneous ? std::vector<size_t>(sup.begin() + 1, sup.end()) : sup;
            QMat eqs;
            for (size_t j = 0; j < dim; ++j) {
                QVec row;
                for (size_t i : unk) row.push_back(A[i][j] / sc[i]);
                for (size_t q = 0; q < me; ++q) row.push_back(Aeq[q][j] / sce[q]);
                row.push_back(homogeneous ? rhs[j] - A[sup[0]][j] / sc[sup[0]] : rhs[j]);
                eqs.push_back(std::move(row));
            }
            const auto sol = solve_affine(eqs, unk.size() + me);
            if (!sol) continue;
            QVec vals;
            if (homogeneous) vals.push_back(Fmpq(1));
            for (size_t k = 0; k < unk.size(); ++k) vals.push_back(sol->first[k]);
            if (std::any_of(vals.begin(), vals.end(), [](const Fmpq& v) { return fmpq_sgn(v.get()) < 0; })) continue;
            std::map<size_t, Fmpq> y, z;
            for (size_t k = 0; k < sup.size(); ++k)
                if (!vals[k].is_zero()) y[sup[k]] = vals[k] / sc[sup[k]];
            for (size_t q = 0; q < me; ++q)
                if (!sol->first[unk.size() + q].is_zero()) z[q] = sol->first[unk.size() + q] / sce[q];
            return std::make_pair(y, z);
        }
        return std::nullopt;
    };
    auto pairing = [&](const std::map<size_t, Fmpq>& y, const std::map<size_t, Fmpq>& z) {
        Fmpq s;
        for (const auto& [i, v] : y) s = s + v * b[i];
        for (const auto& [q, v] : z) s = s + v * beq[q];
        return s;
    };
    auto try_signs = [&](const std::vector<double>& duals, const QVec& rhs, bool homogeneous) {
        // y = -dual of the <= rows (HiGHS sign for a minimisation), else +dual; the check is exact either way
        for (const double sgn : {-1.0, 1.0}) {
            std::vector<double> yf(m);
            for (size_t i = 0; i < m; ++i) yf[i] = sgn * duals[i];
            if (auto got = exactify(yf, rhs, homogeneous)) return got;
        }
        return std::optional<std::pair<std::map<size_t, Fmpq>, std::map<size_t, Fmpq>>>();
    };
    ExactLp out;
    // phase 1: minimise s subject to A x - s <= b (scaled), the equalities kept
    {
        std::vector<std::vector<double>> rows;
        std::vector<double> rlo, rhi;
        for (size_t i = 0; i < m; ++i) {
            auto r = Af[i];
            r.push_back(-1.0);
            rows.push_back(r);
            rlo.push_back(-inf);
            rhi.push_back(bf[i]);
        }
        for (size_t e = 0; e < me; ++e) {
            auto r = Ae[e];
            r.push_back(0.0);
            rows.push_back(r);
            rlo.push_back(be[e]);
            rhi.push_back(be[e]);
        }
        std::vector<double> c1(dim + 1, 0.0), clo(dim + 1, -inf), chi(dim + 1, inf);
        c1[dim] = 1;
        clo[dim] = 0;
        const Solved r1 = highs_solve(c1, rows, rlo, rhi, clo, chi);
        if (r1.status == HighsModelStatus::kInfeasible && me) {
            QMat eqs;
            for (size_t e = 0; e < me; ++e) {
                QVec row = Aeq[e];
                row.push_back(beq[e]);
                eqs.push_back(row);
            }
            if (!solve_affine(eqs, dim)) {
                out.status = ExactLp::Status::infeasible;
                out.certified = true;
                out.why = "the equations are inconsistent";
            }
            return out;
        }
        if (r1.status != HighsModelStatus::kOptimal) return out;
        if (r1.x[dim] > 1e-9) {
            if (auto got = try_signs(r1.row_dual, QVec(dim), true); got && fmpq_sgn(pairing(got->first, got->second).get()) < 0) {
                out.status = ExactLp::Status::infeasible;
                out.y = got->first;
                out.z = got->second;
                out.certified = true;
            }
            return out;
        }
        if (std::all_of(cost.begin(), cost.end(), [](const Fmpq& x) { return x.is_zero(); })) {
            out.status = ExactLp::Status::bounded;
            out.lower = Fmpq(0);
            out.certified = true;
            out.x.assign(r1.x.begin(), r1.x.begin() + static_cast<long>(dim));
            return out;
        }
    }
    // phase 2: the optimum, rows relaxed by 1e-9 (scaled)
    std::vector<std::vector<double>> rows = Af;
    std::vector<double> rlo(m, -inf), rhi(m);
    for (size_t i = 0; i < m; ++i) rhi[i] = bf[i] + 1e-9;
    for (size_t e = 0; e < me; ++e) {
        rows.push_back(Ae[e]);
        rlo.push_back(be[e]);
        rhi.push_back(be[e]);
    }
    std::vector<double> cf(dim);
    for (size_t j = 0; j < dim; ++j) cf[j] = fmpq_get_d(cost[j].get());
    const Solved r2 = highs_solve(cf, rows, rlo, rhi, std::vector<double>(dim, -inf), std::vector<double>(dim, inf));
    if (r2.status == HighsModelStatus::kUnbounded) {
        out.status = ExactLp::Status::unbounded;
        return out;
    }
    out.status = ExactLp::Status::bounded;
    if (r2.status != HighsModelStatus::kOptimal) return out;
    out.value = r2.value;
    out.x = r2.x;
    QVec rhs(dim);
    for (size_t j = 0; j < dim; ++j) rhs[j] = Fmpq(0) - cost[j];
    if (auto got = try_signs(r2.row_dual, rhs, false)) {
        const Fmpq lower = Fmpq(0) - pairing(got->first, got->second);
        if (!(fmpq_get_d(lower.get()) > r2.value + 1e-6 * std::max(1.0, std::fabs(r2.value)))) {
            out.lower = lower;
            out.y = got->first;
            out.z = got->second;
            out.certified = true;
        }
    }
    return out;
}

}  // namespace voa::lp
