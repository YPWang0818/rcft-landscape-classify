// The second-moment test (Part I, Sec. 2.7): a line-by-line port of current_trace.py of an
// earlier Python implementation.
#include "exclude/second_moment.hpp"

#include <algorithm>
#include <chrono>
#include <functional>
#include <map>
#include <memory>
#include <flint/fmpq_mat.h>
#include <set>

namespace voa::exclude {

namespace {

using lp::ExactLp;
using QMat = std::vector<QVec>;

long to_long(const Fmpq& x) { return fmpz_get_si(fmpq_numref(x.get())); }
bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }
int sgn(const Fmpq& x) { return fmpq_sgn(x.get()); }

QVec eisenstein2(int n) {
    QVec e;
    for (int m = 0; m < n; ++m) {
        if (m == 0) { e.push_back(Fmpq(1)); continue; }
        long s = 0;
        for (int d = 1; d <= m; ++d) if (m % d == 0) s += d;
        e.push_back(Fmpq(-24 * s));
    }
    return e;
}

Rows e2_times(const Rows& rows, int n) {
    const QVec e2 = eisenstein2(n);
    Rows out;
    for (const auto& r : rows) {
        QVec o;
        const int top = std::min(n, static_cast<int>(r.size()));
        for (int i = 0; i < top; ++i) {
            Fmpq s;
            for (int j = 0; j <= i; ++j) s = s + e2[static_cast<size_t>(j)] * r[static_cast<size_t>(i - j)];
            o.push_back(s);
        }
        out.push_back(std::move(o));
    }
    return out;
}

QVec coefs(const Basis& B, size_t r, size_t n) {
    QVec c;
    for (const auto& b : B) c.push_back(b[r][n]);
    return c;
}

struct Cons {
    QMat A;
    QVec b;
};

Cons constraints(const Basis& B, const Rows& rows, const QVec& h, int n_levels) {
    const Rows ex = e2_times(rows, n_levels);
    Cons k;
    for (size_t r = 0; r < rows.size(); ++r) {
        size_t nmax = std::min(static_cast<size_t>(n_levels), rows[r].size());
        nmax = std::min(nmax, ex[r].size());
        for (const auto& b : B) nmax = std::min(nmax, b[r].size());
        for (size_t n = 0; n < nmax; ++n) {
            const QVec c = coefs(B, r, n);
            const Fmpq base = ex[r][n];
            const Fmpq top = Fmpq(24) * (h[r] + Fmpq(static_cast<long>(n))) * rows[r][n];
            QVec neg;
            for (const auto& x : c) neg.push_back(Fmpq(0) - x);
            k.A.push_back(neg);
            k.b.push_back(base);
            k.A.push_back(c);
            k.b.push_back(top - base);
        }
    }
    return k;
}

// Proved outer bounds of func·x over {A x <= b}; nullopt when the set is proved empty.
std::optional<std::pair<Fmpq, Fmpq>> exact_range(const QVec& func, const QMat& A, const QVec& b, std::pair<Fmpq, Fmpq> trivial) {
    auto [lo, hi] = trivial;
    const ExactLp r = lp::exact_lp(func, A, b);
    if (r.status == ExactLp::Status::infeasible) return std::nullopt;
    if (r.status == ExactLp::Status::bounded && r.lower && lo < *r.lower) lo = *r.lower;
    QVec neg;
    for (const auto& x : func) neg.push_back(Fmpq(0) - x);
    const ExactLp r2 = lp::exact_lp(neg, A, b);
    if (r2.status == ExactLp::Status::bounded && r2.lower) {
        const Fmpq up = Fmpq(0) - *r2.lower;
        if (up < hi) hi = up;
    }
    return std::make_pair(lo, hi);
}

int min_levels(const Basis& B, const Rows& rows, int n_levels) {
    size_t nl = static_cast<size_t>(n_levels);
    for (const auto& r : rows) nl = std::min(nl, r.size());
    for (const auto& b : B)
        for (const auto& s : b) nl = std::min(nl, s.size());
    return static_cast<int>(nl);
}

Rows values(const Basis& B, const Rows& ex, const QVec& alpha) {
    Rows out;
    for (size_t r = 0; r < ex.size(); ++r) {
        QVec row;
        for (size_t n = 0; n < ex[r].size(); ++n) {
            Fmpq s = ex[r][n];
            for (size_t a = 0; a < B.size(); ++a) s = s + alpha[a] * B[a][r][n];
            row.push_back(s);
        }
        out.push_back(std::move(row));
    }
    return out;
}

const int EXACT_DIM = 14;

const std::vector<bool>& moments(long d) {
    static std::map<long, std::vector<bool>> cache;
    auto it = cache.find(d);
    if (it != cache.end()) return it->second;
    const long top = d * (d * d - 1) / 3;
    std::vector<std::set<long>> reach(static_cast<size_t>(d) + 1);
    reach[0].insert(0);
    for (long size = 1; size <= d; ++size)
        for (long s1 = 1; s1 <= size; ++s1) {
            const long m = (s1 - 1) * s1 * (s1 + 1) / 3;
            for (long t : reach[static_cast<size_t>(size - s1)]) reach[static_cast<size_t>(size)].insert(t + m);
        }
    std::vector<bool> ok(static_cast<size_t>(top) + 1, false);
    for (long t : reach[static_cast<size_t>(d)]) ok[static_cast<size_t>(t)] = true;
    return cache.emplace(d, ok).first->second;
}

QMat with_rhs(const std::vector<std::pair<QVec, Fmpq>>& eqs) {
    QMat out;
    for (const auto& [c, r] : eqs) {
        QVec row = c;
        row.push_back(r);
        out.push_back(row);
    }
    return out;
}

}  // namespace

std::vector<SimpleAlgebra> simple_algebras(long max_dim, long max_rank) {
    std::vector<SimpleAlgebra> out;
    for (long n = 1; n <= max_rank; ++n) {
        out.push_back({"A" + std::to_string(n), n * (n + 2), n, n + 1});
        if (n >= 2) out.push_back({"B" + std::to_string(n), n * (2 * n + 1), n, 2 * n - 1});
        if (n >= 3) out.push_back({"C" + std::to_string(n), n * (2 * n + 1), n, n + 1});
        if (n >= 4) out.push_back({"D" + std::to_string(n), n * (2 * n - 1), n, 2 * n - 2});
    }
    for (const auto& e : std::vector<SimpleAlgebra>{{"G2", 14, 2, 4}, {"F4", 52, 4, 9}, {"E6", 78, 6, 12}, {"E7", 133, 7, 18}, {"E8", 248, 8, 30}})
        out.push_back(e);
    std::vector<SimpleAlgebra> kept;
    for (const auto& a : out)
        if (a.dim <= max_dim && a.rank <= max_rank) kept.push_back(a);
    return kept;
}

bool sl2_moment_ok(const Fmpq& t, long d) {
    if (!is_int(t) || sgn(t) < 0) return false;
    if (!fmpz_is_even(fmpq_numref(t.get()))) return false;
    if (d > EXACT_DIM) {  // necessary conditions only; exact (d^3 overflows 64 bits for large d)
        const Fmpq dq(d);
        return !((dq * (dq * dq - Fmpq(1))) / Fmpq(3) < t);
    }
    if (!fmpz_fits_si(fmpq_numref(t.get()))) return false;
    const long ti = to_long(t);
    const auto& m = moments(d);
    return ti < static_cast<long>(m.size()) && m[static_cast<size_t>(ti)];
}

Feasible feasible(const Basis& B, const Rows& rows, const QVec& h, int n_levels) {
    const Cons k = constraints(B, rows, h, n_levels);
    const size_t dim = B.size();
    const Fmpq n1 = rows[0].size() > 1 ? rows[0][1] : Fmpq(0);
    Feasible out;
    const Rows ex = e2_times(rows, n_levels);
    if (dim == 0) {
        for (size_t m = 0; m < k.b.size(); ++m)
            if (sgn(k.b[m]) < 0) {
                out.feasible = false;
                out.certificate[m] = Fmpq(1);
                return out;
            }
        out.feasible = true;
        const Fmpq t1 = ex[0].size() > 1 ? ex[0][1] : Fmpq(0);
        out.t1 = std::make_pair(t1, t1);
        return out;
    }
    const ExactLp r = lp::exact_lp(QVec(dim), k.A, k.b);
    if (r.status == ExactLp::Status::infeasible) {
        out.feasible = false;
        out.certificate = r.y;
        return out;
    }
    const Fmpq base = ex[0][1];
    QVec func;
    for (const auto& b : B) func.push_back(b[0][1]);
    const auto rng = exact_range(func, k.A, k.b, {Fmpq(0) - base, Fmpq(24) * n1 - base});
    if (!rng) {
        out.feasible = false;
        out.note = "proved by the range solve";
        return out;
    }
    if (r.status == ExactLp::Status::bounded) out.feasible = true;
    out.t1 = std::make_pair(rng->first + base, rng->second + base);
    return out;
}

Sl2 sl2_test_reference(const Basis& B, const Rows& rows, const QVec& h, long h_dual, long k, int n_levels, long max_enum) {
    (void)h;
    const size_t dim = B.size();
    const int nl = min_levels(B, rows, n_levels);
    Rows cut;
    for (const auto& r : rows) cut.emplace_back(r.begin(), r.begin() + nl);
    const Rows ex = e2_times(cut, nl);
    std::vector<std::pair<QVec, Fmpq>> eqs;
    eqs.push_back({coefs(B, 0, 1), Fmpq(24 * h_dual, k) - ex[0][1]});
    for (size_t r = 0; r < cut.size(); ++r)
        for (int n = 0; n < nl; ++n)
            if (cut[r][static_cast<size_t>(n)].is_zero() || (r == 0 && n == 0))
                eqs.push_back({coefs(B, r, static_cast<size_t>(n)), Fmpq(0) - ex[r][static_cast<size_t>(n)]});
    const auto sol = lp::solve_affine(with_rhs(eqs), dim);
    if (!sol) return {false, "the vacuum value 24 h/k and the empty levels are incompatible with the weight-2 space"};
    const Fmpq k6(k, 6);
    auto check = [&](const QVec& alpha) -> std::optional<std::string> {
        const Rows vals = values(B, ex, alpha);
        for (size_t r = 0; r < cut.size(); ++r)
            for (int n = 0; n < nl; ++n) {
                const Fmpq t = k6 * vals[r][static_cast<size_t>(n)];
                if (!sl2_moment_ok(t, to_long(cut[r][static_cast<size_t>(n)])))
                    return "row " + std::to_string(r) + " level " + std::to_string(n) + ": Tr H^2 = " + t.str() + " on " +
                           cut[r][static_cast<size_t>(n)].str() + " states is no sl2 second moment";
            }
        return std::nullopt;
    };
    const auto& [part, null] = *sol;
    if (null.empty()) {
        const auto bad = check(part);
        if (!bad) return {true, ""};
        return {false, *bad};
    }
    struct Cell {
        long d;
        size_t r;
        int n;
    };
    std::vector<Cell> cells;
    for (size_t r = 0; r < cut.size(); ++r)
        for (int n = 0; n < nl; ++n)
            if (sgn(cut[r][static_cast<size_t>(n)]) > 0 && !(r == 0 && n <= 1)) cells.push_back({to_long(cut[r][static_cast<size_t>(n)]), r, n});
    std::sort(cells.begin(), cells.end(), [](const Cell& a, const Cell& b) {
        return std::tie(a.d, a.r, a.n) < std::tie(b.d, b.r, b.n);
    });
    std::vector<Cell> chosen;
    QMat cur = null;
    for (const auto& cl : cells) {
        QVec cf;
        for (const auto& v : cur) {
            Fmpq s;
            for (size_t a = 0; a < dim; ++a) s = s + v[a] * B[a][cl.r][static_cast<size_t>(cl.n)];
            cf.push_back(s);
        }
        const auto p = std::find_if(cf.begin(), cf.end(), [](const Fmpq& x) { return !x.is_zero(); });
        if (p != cf.end()) {
            chosen.push_back(cl);
            const size_t pi = static_cast<size_t>(p - cf.begin());
            QMat nw;
            for (size_t i = 0; i < cur.size(); ++i) {
                if (i == pi) continue;
                QVec v = cur[i];
                const Fmpq f = cf[i] / cf[pi];
                for (size_t a = 0; a < dim; ++a) v[a] = v[a] - f * cur[pi][a];
                nw.push_back(v);
            }
            cur = std::move(nw);
        }
        if (cur.empty()) break;
    }
    for (const auto& cl : chosen)
        if (cl.d > EXACT_DIM) return {std::nullopt, "free levels of large dimension"};
    std::vector<std::vector<long>> options;
    long total = 1;
    for (const auto& cl : chosen) {
        std::vector<long> o;
        for (long t = 0; t <= cl.d * (cl.d * cl.d - 1) / 3; t += 2)
            if (sl2_moment_ok(Fmpq(t), cl.d)) o.push_back(t);
        total *= static_cast<long>(o.size());
        if (total > max_enum) return {std::nullopt, std::to_string(total) + " cases to enumerate"};
        options.push_back(std::move(o));
    }
    if (total == 0) return {false, "no assignment of sl2 moments to the free levels extends to all levels"};
    // itertools.product order: the last option varies fastest
    std::vector<size_t> idx(options.size(), 0);
    for (;;) {
        auto eq2 = eqs;
        for (size_t i = 0; i < chosen.size(); ++i)
            eq2.push_back({coefs(B, chosen[i].r, static_cast<size_t>(chosen[i].n)),
                           Fmpq(6 * options[i][idx[i]], k) - ex[chosen[i].r][static_cast<size_t>(chosen[i].n)]});
        const auto s2 = lp::solve_affine(with_rhs(eq2), dim);
        if (s2 && s2->second.empty() && !check(s2->first)) return {true, ""};  // the Python original collects up to 20; one decides
        bool done = true;
        for (size_t i = options.size(); i-- > 0;) {
            if (++idx[i] < options[i].size()) {
                done = false;
                break;
            }
            idx[i] = 0;
        }
        if (done) break;
    }
    return {false, "no assignment of sl2 moments to the free levels extends to all levels"};
}

// The sl2 test with everything that does not depend on (h_dual, k) computed once per table: the equations of
// sl2_test_reference differ between (h_dual, k) only in the right-hand side 24 h/k of their first row, so the reduction,
// the null space, the cells that fix the free directions and the inverse of their square system are shared, and each
// enumerated case is a matrix-vector product. Same cases, same verdicts as the reference (sl2_test of the Python original).
class Sl2Prep {
public:
    Sl2Prep(const Basis& B, const Rows& rows, int n_levels, long max_enum) : dim_(B.size()), max_enum_(max_enum) {
        nl_ = min_levels(B, rows, n_levels);
        for (const auto& r : rows) cut_.emplace_back(r.begin(), r.begin() + nl_);
        ex_ = e2_times(cut_, nl_);
        // the equations: row 0 = (coef(0,1), 24 h/k - ex01), then the empty cells and (0,0), rhs -ex
        QMat A;
        QVec b0;
        A.push_back(coefs(B, 0, 1));
        b0.push_back(Fmpq(0) - ex_[0][1]);
        for (size_t r = 0; r < cut_.size(); ++r)
            for (int n = 0; n < nl_; ++n)
                if (cut_[r][static_cast<size_t>(n)].is_zero() || (r == 0 && n == 0)) {
                    A.push_back(coefs(B, r, static_cast<size_t>(n)));
                    b0.push_back(Fmpq(0) - ex_[r][static_cast<size_t>(n)]);
                }
        const size_t m = A.size();
        // RREF of [A | I]: T A = R; the rows with a zero A part are the consistency conditions T_i b = 0
        fmpq_mat_t M;
        fmpq_mat_init(M, static_cast<slong>(m), static_cast<slong>(dim_ + m));
        for (size_t i = 0; i < m; ++i) {
            for (size_t j = 0; j < dim_; ++j) fmpq_set(fmpq_mat_entry(M, i, j), A[i][j].get());
            fmpq_one(fmpq_mat_entry(M, i, dim_ + i));
        }
        fmpq_mat_rref(M, M);
        std::vector<int> piv;
        p0_.assign(dim_, Fmpq(0));
        pe_.assign(dim_, Fmpq(0));
        for (size_t i = 0; i < m; ++i) {
            long pc = -1;
            for (size_t j = 0; j < dim_; ++j)
                if (!fmpq_is_zero(fmpq_mat_entry(M, i, j))) { pc = static_cast<long>(j); break; }
            Fmpq tb0, te;
            for (size_t q = 0; q < m; ++q) {
                Fmpq t;
                fmpq_set(t.get(), fmpq_mat_entry(M, i, dim_ + q));
                if (!t.is_zero()) tb0 = tb0 + t * b0[q];
            }
            fmpq_set(te.get(), fmpq_mat_entry(M, i, dim_));  // T_i e_0
            if (pc < 0) {
                if (!(tb0.is_zero() && te.is_zero())) zero_rows_.push_back({tb0, te});
                continue;
            }
            piv.push_back(static_cast<int>(pc));
            p0_[static_cast<size_t>(pc)] = tb0;
            pe_[static_cast<size_t>(pc)] = te;
            QVec rr(dim_);
            for (size_t j = 0; j < dim_; ++j) fmpq_set(rr[j].get(), fmpq_mat_entry(M, i, j));
            R_.push_back(rr);
        }
        fmpq_mat_clear(M);
        std::set<int> ps(piv.begin(), piv.end());
        for (size_t f = 0; f < dim_; ++f) {  // the original null basis: one per free column, ascending
            if (ps.count(static_cast<int>(f))) continue;
            QVec v(dim_);
            v[f] = Fmpq(1);
            for (size_t i = 0; i < piv.size(); ++i) v[static_cast<size_t>(piv[i])] = Fmpq(0) - R_[i][f];
            null_.push_back(v);
        }
        // every cell, for the checks: value = ex + coef . (p0 + r pe + N beta)
        for (size_t r = 0; r < cut_.size(); ++r)
            for (int n = 0; n < nl_; ++n) {
                Cell c;
                c.r = r;
                c.n = n;
                c.d = to_long(cut_[r][static_cast<size_t>(n)]);
                const QVec cf = coefs(B, r, static_cast<size_t>(n));
                c.base0 = ex_[r][static_cast<size_t>(n)];
                for (size_t a = 0; a < dim_; ++a) {
                    c.base0 = c.base0 + cf[a] * p0_[a];
                    c.basee = c.basee + cf[a] * pe_[a];
                }
                for (const auto& v : null_) {
                    Fmpq s;
                    for (size_t a = 0; a < dim_; ++a) s = s + cf[a] * v[a];
                    c.w.push_back(s);
                }
                cells_.push_back(std::move(c));
            }
        if (null_.empty()) return;
        // the cells that fix the free directions (the original order), and the inverse of their square system
        std::vector<size_t> order;
        for (size_t i = 0; i < cells_.size(); ++i)
            if (cells_[i].d > 0 && !(cells_[i].r == 0 && cells_[i].n <= 1)) order.push_back(i);
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
            return std::tie(cells_[x].d, cells_[x].r, cells_[x].n) < std::tie(cells_[y].d, cells_[y].r, cells_[y].n);
        });
        QMat cur = null_;
        for (size_t i : order) {
            QVec cf;
            for (const auto& v : cur) {
                Fmpq s;
                for (size_t a = 0; a < dim_; ++a) s = s + v[a] * coefs_cache(B, cells_[i].r, cells_[i].n)[a];
                cf.push_back(s);
            }
            const auto pz = std::find_if(cf.begin(), cf.end(), [](const Fmpq& x) { return !x.is_zero(); });
            if (pz != cf.end()) {
                chosen_.push_back(i);
                const size_t pi = static_cast<size_t>(pz - cf.begin());
                QMat nw;
                for (size_t j = 0; j < cur.size(); ++j) {
                    if (j == pi) continue;
                    QVec v = cur[j];
                    const Fmpq f = cf[j] / cf[pi];
                    for (size_t a = 0; a < dim_; ++a) v[a] = v[a] - f * cur[pi][a];
                    nw.push_back(v);
                }
                cur = std::move(nw);
            }
            if (cur.empty()) break;
        }
        unique_ = cur.empty();
        if (!unique_) return;
        const size_t q = chosen_.size();  // == null_.size()
        fmpq_mat_t W, Wi;
        fmpq_mat_init(W, static_cast<slong>(q), static_cast<slong>(q));
        fmpq_mat_init(Wi, static_cast<slong>(q), static_cast<slong>(q));
        for (size_t i = 0; i < q; ++i)
            for (size_t j = 0; j < q; ++j) fmpq_set(fmpq_mat_entry(W, i, j), cells_[chosen_[i]].w[j].get());
        if (!fmpq_mat_inv(Wi, W)) throw std::logic_error("sl2: the chosen cells do not fix the free directions");
        Winv_.assign(q, QVec(q));
        for (size_t i = 0; i < q; ++i)
            for (size_t j = 0; j < q; ++j) fmpq_set(Winv_[i][j].get(), fmpq_mat_entry(Wi, i, j));
        fmpq_mat_clear(W);
        fmpq_mat_clear(Wi);
        U_.assign(cells_.size(), QVec(q));  // U_c = w_c Winv (independent of h_dual, k)
        for (size_t ci = 0; ci < cells_.size(); ++ci)
            for (size_t i = 0; i < q; ++i) {
                Fmpq sum;
                for (size_t j = 0; j < q; ++j) sum = sum + cells_[ci].w[j] * Winv_[j][i];
                U_[ci][i] = sum;
            }
    }

    Sl2 test(long h_dual, long k) const {
        const Fmpq r = Fmpq(24 * h_dual, k);
        for (const auto& [a, e] : zero_rows_)
            if (!(a + r * e).is_zero()) return {false, "the vacuum value 24 h/k and the empty levels are incompatible with the weight-2 space"};
        const Fmpq k6(k, 6);
        auto check = [&](const QVec& beta) -> std::optional<std::string> {
            for (const auto& c : cells_) {
                Fmpq v = c.base0 + r * c.basee;
                for (size_t j = 0; j < beta.size(); ++j) v = v + c.w[j] * beta[j];
                const Fmpq t = k6 * v;
                if (!sl2_moment_ok(t, c.d))
                    return "row " + std::to_string(c.r) + " level " + std::to_string(c.n) + ": Tr H^2 = " + t.str() + " on " +
                           std::to_string(c.d) + " states is no sl2 second moment";
            }
            return std::nullopt;
        };
        if (null_.empty()) {
            const auto bad = check({});
            if (!bad) return {true, ""};
            return {false, *bad};
        }
        for (size_t i : chosen_)
            if (cells_[i].d > EXACT_DIM) return {std::nullopt, "free levels of large dimension"};
        std::vector<std::vector<long>> options;
        long total = 1;
        for (size_t i : chosen_) {
            const long d = cells_[i].d;
            std::vector<long> o;
            for (long t = 0; t <= d * (d * d - 1) / 3; t += 2)
                if (sl2_moment_ok(Fmpq(t), d)) o.push_back(t);
            total *= static_cast<long>(o.size());
            if (total > max_enum_) return {std::nullopt, std::to_string(total) + " cases to enumerate"};
            options.push_back(std::move(o));
        }
        if (!unique_ || total == 0) return {false, "no assignment of sl2 moments to the free levels extends to all levels"};
        const size_t q = chosen_.size();
        // Each cell's t = k/6 * value is affine in the enumerated moments o (beta = Winv rhs, rhs_i = 6 o_i / k - b_i):
        //   t_c = k/6 (B_c - U_c . b) + U_c . o,   U_c = w_c Winv,  B_c = base0_c + r basee_c,  b_i = B_{chosen_i}
        // so every case is checked with integer forms (N0 + N . o) / D: the same cases and verdicts, no rational
        // solve per case; the cell that failed last is tried first.
        QVec bch(q);
        for (size_t i = 0; i < q; ++i) bch[i] = cells_[chosen_[i]].base0 + r * cells_[chosen_[i]].basee;
        struct IntCell {
            Fmpz n0, den;
            std::vector<Fmpz> n;
            long d;
        };
        std::vector<IntCell> ic;
        ic.reserve(cells_.size());
        for (size_t ci = 0; ci < cells_.size(); ++ci) {
            const auto& c = cells_[ci];
            Fmpq alpha = c.base0 + r * c.basee;
            for (size_t i = 0; i < q; ++i) alpha = alpha - U_[ci][i] * bch[i];
            alpha = k6 * alpha;
            IntCell x;
            x.d = c.d;
            fmpz_one(x.den.get());
            fmpz_lcm(x.den.get(), x.den.get(), fmpq_denref(alpha.get()));
            for (size_t i = 0; i < q; ++i) fmpz_lcm(x.den.get(), x.den.get(), fmpq_denref(U_[ci][i].get()));
            auto num = [&](const Fmpq& v) {
                Fmpz o;
                fmpz_divexact(o.get(), x.den.get(), fmpq_denref(v.get()));
                fmpz_mul(o.get(), o.get(), fmpq_numref(v.get()));
                return o;
            };
            x.n0 = num(alpha);
            for (size_t i = 0; i < q; ++i) x.n.push_back(num(U_[ci][i]));
            ic.push_back(std::move(x));
        }
        auto cell_ok = [&](const IntCell& x, const std::vector<size_t>& at, Fmpz& acc, Fmpz& t) {
            fmpz_set(acc.get(), x.n0.get());
            for (size_t i = 0; i < q; ++i) fmpz_addmul_si(acc.get(), x.n[i].get(), options[i][at[i]]);
            if (fmpz_sgn(acc.get()) < 0) return false;
            if (!fmpz_divisible(acc.get(), x.den.get())) return false;
            fmpz_divexact(t.get(), acc.get(), x.den.get());
            if (!fmpz_is_even(t.get())) return false;
            if (x.d > EXACT_DIM) {  // necessary conditions only (as sl2_moment_ok)
                Fmpz cap;
                fmpz_set_si(cap.get(), x.d);
                fmpz_mul_si(cap.get(), cap.get(), x.d);
                fmpz_sub_ui(cap.get(), cap.get(), 1);
                fmpz_mul_si(cap.get(), cap.get(), x.d);  // d (d^2 - 1), compared with 3 t
                Fmpz t3;
                fmpz_mul_ui(t3.get(), t.get(), 3);
                return fmpz_cmp(t3.get(), cap.get()) <= 0;
            }
            if (!fmpz_fits_si(t.get())) return false;
            const long ti = fmpz_get_si(t.get());
            const auto& m = moments(x.d);
            return ti < static_cast<long>(m.size()) && m[static_cast<size_t>(ti)];
        };
        std::vector<size_t> idx(q, 0);
        size_t last = 0;
        Fmpz acc, tv;
        for (;;) {
            bool ok = true;
            for (size_t s2 = 0; s2 < ic.size(); ++s2) {
                const size_t ci = (last + s2) % ic.size();
                if (!cell_ok(ic[ci], idx, acc, tv)) {
                    last = ci;
                    ok = false;
                    break;
                }
            }
            if (ok) return {true, ""};
            bool done = true;
            for (size_t i = q; i-- > 0;) {
                if (++idx[i] < options[i].size()) {
                    done = false;
                    break;
                }
                idx[i] = 0;
            }
            if (done) break;
        }
        return {false, "no assignment of sl2 moments to the free levels extends to all levels"};
    }

private:
    struct Cell {
        size_t r = 0;
        int n = 0;
        long d = 0;
        Fmpq base0, basee;
        QVec w;
    };
    const QVec& coefs_cache(const Basis& B, size_t r, int n) {
        const auto key = std::make_pair(r, n);
        auto it = coef_cache_.find(key);
        if (it == coef_cache_.end()) it = coef_cache_.emplace(key, coefs(B, r, static_cast<size_t>(n))).first;
        return it->second;
    }
    size_t dim_;
    long max_enum_;
    QMat U_;  // per cell: w_c Winv
    int nl_ = 0;
    Rows cut_, ex_;
    std::vector<std::pair<Fmpq, Fmpq>> zero_rows_;
    QVec p0_, pe_;
    QMat R_, null_, Winv_;
    std::vector<Cell> cells_;
    std::vector<size_t> chosen_;
    bool unique_ = true;
    std::map<std::pair<size_t, int>, QVec> coef_cache_;
};

Sl2 sl2_test(const Basis& B, const Rows& rows, const QVec& h, long h_dual, long k, int n_levels, long max_enum) {
    (void)h;
    return Sl2Prep(B, rows, n_levels, max_enum).test(h_dual, k);
}

std::optional<long> max_level(const Basis& B, const Rows& rows, const QVec& h, long h_dual, int n_levels) {
    (void)h;
    const size_t dim = B.size();
    const int nl = min_levels(B, rows, n_levels);
    Rows cut;
    for (const auto& r : rows) cut.emplace_back(r.begin(), r.begin() + nl);
    const Rows ex = e2_times(cut, nl);
    QMat A;
    QVec b;
    for (size_t r = 0; r < rows.size(); ++r)
        for (int n = 0; n < nl; ++n) {
            const long d = to_long(rows[r][static_cast<size_t>(n)]);
            const QVec c = coefs(B, r, static_cast<size_t>(n));
            QVec lo, hi;
            for (const auto& x : c) {
                lo.push_back(Fmpq(0) - x);
                hi.push_back(x);
            }
            lo.push_back(Fmpq(0));
            const Fmpq dq(d);
            hi.push_back(Fmpq(-2) * dq * (dq * dq - Fmpq(1)));  // exact: d^3 overflows 64 bits at depth 9
            A.push_back(lo);
            b.push_back(ex[r][static_cast<size_t>(n)]);
            A.push_back(hi);
            b.push_back(Fmpq(0) - ex[r][static_cast<size_t>(n)]);
        }
    QVec epsrow(dim + 1);
    epsrow[dim] = Fmpq(-1);
    A.push_back(epsrow);
    b.push_back(Fmpq(0));
    QVec eq = coefs(B, 0, 1);
    eq.push_back(Fmpq(-24 * h_dual));
    QVec cost(dim + 1);
    cost[dim] = Fmpq(1);
    const ExactLp res = lp::exact_lp(cost, A, b, {eq}, {Fmpq(0) - ex[0][1]});
    if (res.status == ExactLp::Status::infeasible) return 0L;
    if (res.status != ExactLp::Status::bounded || !res.lower || sgn(*res.lower) <= 0) return std::nullopt;
    const Fmpq inv = Fmpq(1) / *res.lower;
    Fmpz f;
    fmpz_fdiv_q(f.get(), fmpq_numref(inv.get()), fmpq_denref(inv.get()));
    return fmpz_get_si(f.get());
}

bool abelian_allowed(const Basis& B, const Rows& rows, const QVec& h, int n_levels) {
    const Cons k = constraints(B, rows, h, n_levels);
    const Rows ex = e2_times(rows, n_levels);
    if (B.empty()) {
        if (!ex[0][1].is_zero()) return false;
        return std::all_of(k.b.begin(), k.b.end(), [](const Fmpq& x) { return sgn(x) >= 0; });
    }
    const ExactLp res = lp::exact_lp(QVec(B.size()), k.A, k.b, {coefs(B, 0, 1)}, {Fmpq(0) - ex[0][1]});
    return res.status != ExactLp::Status::infeasible;
}

nlohmann::json CurrentAlgebras::to_json() const {
    nlohmann::json j = {{"n1", n1}, {"levels", levels}, {"abelian", abelian}, {"algebras", algebras}, {"truncated", truncated},
                        {"excluded", excluded}};
    j["feasible"] = feasible ? nlohmann::json(*feasible) : nlohmann::json();
    j["t1"] = t1 ? nlohmann::json::array({t1->first.str(), t1->second.str()}) : nlohmann::json();
    nlohmann::json f = nlohmann::json::array();
    for (const auto& x : factors)
        f.push_back({x.name, x.level, !x.tested ? nlohmann::json("untested") : x.ok ? nlohmann::json(*x.ok) : nlohmann::json()});
    j["factors"] = f;
    if (!wall.is_null()) j["wall_s"] = wall;
    if (!certificate.empty()) {
        nlohmann::json c = nlohmann::json::object();
        for (const auto& [i, v] : certificate) c[std::to_string(i)] = v.str();
        j["certificate"] = c;
    }
    return j;
}

CurrentAlgebras current_algebras(const Basis& B, const Rows& rows, const QVec& h, const Fmpq& c, int n_levels, size_t max_list,
                                 long level_cap, bool lazy) {
    CurrentAlgebras out;
    out.levels = n_levels;
    using clk = std::chrono::steady_clock;
    auto t0 = clk::now();
    auto lap = [&](const char* name) {
        const auto now = clk::now();
        if (!out.wall.is_object()) out.wall = nlohmann::json::object();
        out.wall[name] = out.wall.value(name, 0.0) + std::chrono::duration<double>(now - t0).count();
        t0 = now;
    };
    out.n1 = rows[0].size() > 1 ? to_long(rows[0][1]) : 0;
    const Feasible lpf = feasible(B, rows, h, n_levels);
    lap("feasible");
    out.feasible = lpf.feasible;
    out.t1 = lpf.t1;
    out.certificate = lpf.certificate;
    Fmpz cf;
    fmpz_fdiv_q(cf.get(), fmpq_numref(c.get()), fmpq_denref(c.get()));
    const long cint = fmpz_get_si(cf.get());
    // candidate simple factors (every level in the t1 window). The sl2 test, which only removes candidates, runs
    // lazily (lazy = true): on a candidate when the algebra search below first tries it, memoised by (h_dual, k).
    // The search over the candidates that pass is the same search (same algebras, same order, same verdict); a
    // superset only weakens the pruning tables. Candidates the search never tried are listed as "untested".
    std::vector<Factor> cand;
    std::vector<long> cand_hd;
    std::vector<int> cand_state;  // 0 untested, 1 allowed, 2 removed by the sl2 test, 3 no test (above the cap)
    std::unique_ptr<Sl2Prep> prep;
    std::map<std::pair<long, long>, std::optional<bool>> sl2_memo;
    double sl2_seconds = 0;
    auto valid = [&](size_t j) {
        if (cand_state[j] == 0) {
            const auto ts = clk::now();
            const auto key = std::make_pair(cand_hd[j], cand[j].level);
            auto it = sl2_memo.find(key);
            if (it == sl2_memo.end()) {
                if (!prep) prep = std::make_unique<Sl2Prep>(B, rows, n_levels, 3000);
                it = sl2_memo.emplace(key, prep->test(key.first, key.second).ok).first;
            }
            cand[j].ok = it->second;
            cand_state[j] = (it->second && !*it->second) ? 2 : 1;
            sl2_seconds += std::chrono::duration<double>(clk::now() - ts).count();
        }
        return cand_state[j] != 2;
    };
    if (!(lpf.feasible && !*lpf.feasible)) {
        const auto [lo, hi] = *lpf.t1;
        std::map<long, std::optional<long>> kmax_of;
        for (const auto& a : simple_algebras(out.n1, cint)) {
            if (!kmax_of.count(a.h_dual)) {
                lap("other");
                kmax_of[a.h_dual] = max_level(B, rows, h, a.h_dual, n_levels);
                lap("max_level");
            }
            std::optional<long> kmax = kmax_of[a.h_dual];
            if (!kmax) {
                cand.push_back({a.name, a.dim, level_cap + 1, std::nullopt});
                cand_hd.push_back(a.h_dual);
                cand_state.push_back(3);
                kmax = level_cap;
            }
            for (long k = 1; k <= *kmax && !(c < Fmpq(k * a.dim, k + a.h_dual)); ++k) {
                const Fmpq t = Fmpq(24 * a.h_dual, k);
                if (!(t < lo) && !(hi < t)) {
                    cand.push_back({a.name, a.dim, k, std::nullopt});
                    cand_hd.push_back(a.h_dual);
                    cand_state.push_back(0);
                }
            }
        }
        if (!lazy)
            for (size_t j = 0; j < cand.size(); ++j) valid(j);
    }
    lap("other");
    out.abelian = (out.n1 && !(lpf.feasible && !*lpf.feasible)) ? abelian_allowed(B, rows, h, n_levels) : false;
    lap("abelian");
    std::map<std::string, SimpleAlgebra> hd;
    for (const auto& a : simple_algebras(std::max(out.n1, 3L), std::max(8L, cint))) hd[a.name] = a;
    // Exact pruning of the search (same algebras, same order, same verdict; the pruning bound).
    // The candidates come grouped by simple algebra ("type": one dimension and rank, many levels).
    // best[t][d][r] is the least c_Sugawara with which the
    // types t.. (any multiplicity, each copy at the type's cheapest candidate not yet removed) plus u(1)s (when a
    // central current is allowed) fill a dimension d with rank at most r. A node (i, dim_left, rank_left, c_left),
    // i inside type t, has a completion only if some number m of further copies of t, each costing at least the
    // cheapest candidate from i on, leaves a remainder that best[t + 1] can fill within c_left.
    // Until round 2 the bound was the least c and the least rank separately, per candidate: (candidates + 1) x
    // (n1 + 1) rationals (4.9 GB for dim V1 = 309 with 489,978 candidates), and a search that ran for minutes at
    // c > 16 wherever each bound alone could be met but not both together.
    const size_t nf = cand.size();
    const long n1 = out.n1;
    const size_t D = static_cast<size_t>(std::max(0L, n1)) + 1, R = static_cast<size_t>(std::max(0L, cint)) + 1;
    std::vector<Fmpq> cand_cs(nf);
    std::vector<size_t> type_of(nf), type_begin, type_end;
    std::vector<long> type_dim, type_rank;
    for (size_t k = 0; k < nf; ++k) {
        const auto& a = hd.at(cand[k].name);
        cand_cs[k] = Fmpq(cand[k].level * a.dim, cand[k].level + a.h_dual);
        if (k == 0 || cand[k].name != cand[k - 1].name) {
            type_begin.push_back(k);
            type_end.push_back(k);
            type_dim.push_back(a.dim);
            type_rank.push_back(a.rank);
        }
        type_of[k] = type_begin.size() - 1;
        type_end.back() = k + 1;
    }
    const size_t nt = type_begin.size();
    std::vector<std::optional<Fmpq>> cheapest_from(nf);  // over the candidates k.. of the type of k that are not removed
    std::vector<std::vector<std::optional<Fmpq>>> best(nt + 1, std::vector<std::optional<Fmpq>>(D * R));
    std::vector<size_t> type_argmin(nt, static_cast<size_t>(-1));
    bool tables_stale = true;
    auto build_tables = [&]() {
        for (size_t t = 0; t < nt; ++t) {
            std::optional<Fmpq> m;
            type_argmin[t] = static_cast<size_t>(-1);
            for (size_t k = type_end[t]; k-- > type_begin[t];) {
                if (cand_state[k] != 2 && (!m || !(*m < cand_cs[k]))) {
                    m = cand_cs[k];
                    type_argmin[t] = k;
                }
                cheapest_from[k] = m;
            }
        }
        for (size_t d = 0; d < D; ++d)
            for (size_t r = 0; r < R; ++r)
                best[nt][d * R + r] = ((d == 0 || out.abelian) && d <= r) ? std::optional<Fmpq>(Fmpq(static_cast<long>(d))) : std::nullopt;
        for (size_t t = nt; t-- > 0;) {
            const std::optional<Fmpq> cs = type_begin[t] < type_end[t] ? cheapest_from[type_begin[t]] : std::nullopt;
            const size_t dt = static_cast<size_t>(type_dim[t]), rt = static_cast<size_t>(type_rank[t]);
            for (size_t d = 0; d < D; ++d)
                for (size_t r = 0; r < R; ++r) {
                    std::optional<Fmpq> b = best[t + 1][d * R + r];
                    if (cs && d >= dt && r >= rt) {
                        const auto& b2 = best[t][(d - dt) * R + (r - rt)];
                        if (b2 && (!b || *b2 + *cs < *b)) b = *b2 + *cs;
                    }
                    best[t][d * R + r] = b;
                }
        }
        tables_stale = false;
    };
    auto completable = [&](size_t i, long dim_left, long rank_left, const Fmpq& c_left) {
        if (tables_stale) build_tables();
        if (dim_left < 0 || rank_left < 0) return false;
        const size_t d = static_cast<size_t>(dim_left), r = std::min(static_cast<size_t>(rank_left), R - 1);
        if (i >= nf) {
            const auto& b = best[nt][d * R + r];
            return b && !(c_left < *b);
        }
        const size_t t = type_of[i];
        const size_t dt = static_cast<size_t>(type_dim[t]), rt = static_cast<size_t>(type_rank[t]);
        const auto& cs = cheapest_from[i];
        Fmpq used(0);
        for (size_t m = 0; m * dt <= d && m * rt <= r; ++m) {
            const auto& b = best[t + 1][(d - m * dt) * R + (r - m * rt)];
            if (b && !(c_left < *b + used)) return true;
            if (!cs) break;  // no candidate of this type is left from i on
            used = used + *cs;
            if (c_left < used) break;
        }
        return false;
    };
    std::function<void(size_t, long, long, Fmpq, std::vector<std::string>&)> rec = [&](size_t i, long dim_left, long rank_left, Fmpq c_left,
                                                                                    std::vector<std::string>& chosen) {
        if (out.algebras.size() >= max_list) return;
        if (!completable(i, dim_left, rank_left, c_left)) return;  // nothing below this node can be completed
        if (dim_left == 0 || (out.abelian && dim_left <= rank_left && !(c_left < Fmpq(dim_left)))) {
            if (dim_left == 0 || out.abelian) {
                auto alg = chosen;
                if (dim_left) alg.push_back("u(1)^" + std::to_string(dim_left));
                out.algebras.push_back(alg);
            }
        }
        for (size_t j = i; j < cand.size(); ++j) {
            if (out.algebras.size() >= max_list) return;
            const auto& f = cand[j];
            const size_t t = type_of[j];
            const Fmpq& cs = cand_cs[j];
            if (type_dim[t] > dim_left || type_rank[t] > rank_left) {  // no level of this type fits: on to the next type
                j = type_end[t] - 1;
                continue;
            }
            // the child's own bound, before the sl2 test of the candidate: a candidate below which nothing can be
            // completed is never tested
            if (c_left < cs || !completable(j, dim_left - type_dim[t], rank_left - type_rank[t], c_left - cs)) continue;
            if (!valid(j)) {
                if (type_argmin[t] == j) tables_stale = true;  // the type's cheapest candidate is gone: tighter tables
                continue;
            }
            chosen.push_back(f.name + "," + std::to_string(f.level));
            rec(j, dim_left - type_dim[t], rank_left - type_rank[t], c_left - cs, chosen);
            chosen.pop_back();
        }
    };
    if (out.n1) {
        std::vector<std::string> chosen;
        rec(0, out.n1, cint, c, chosen);
    }
    lap("algebras");
    for (size_t j = 0; j < cand.size(); ++j)
        if (cand_state[j] != 2) {
            out.factors.push_back(cand[j]);
            out.factors.back().tested = cand_state[j] != 0;
        }
    out.wall["sl2"] = sl2_seconds;  // inside "algebras" (lazy) or "other" (eager)
    out.truncated = out.algebras.size() >= max_list;
    out.excluded = out.n1 > 0 && out.algebras.empty() && !out.truncated;
    return out;
}

}  // namespace voa::exclude
