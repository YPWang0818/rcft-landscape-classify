#include "vvmf/weight_two.hpp"

#include <stdexcept>

namespace voa::vvmf {

namespace {

// Exact RREF of the rows of A (in place); returns pivot columns.
std::vector<size_t> rref(QMat& A) {
    std::vector<size_t> piv;
    size_t r = 0;
    const size_t cols = A.empty() ? 0 : A[0].size();
    for (size_t c = 0; c < cols && r < A.size(); ++c) {
        size_t p = r;
        while (p < A.size() && A[p][c].is_zero()) ++p;
        if (p == A.size()) continue;
        std::swap(A[p], A[r]);
        const Fmpq inv = Fmpq(1) / A[r][c];
        for (auto& x : A[r]) x = x * inv;
        for (size_t q = 0; q < A.size(); ++q) {
            if (q == r || A[q][c].is_zero()) continue;
            const Fmpq f = A[q][c];
            for (size_t k = 0; k < cols; ++k)
                if (!A[r][k].is_zero()) A[q][k] = A[q][k] - f * A[r][k];
        }
        piv.push_back(c);
        ++r;
    }
    A.resize(r);
    return piv;
}

}  // namespace

WeightTwoSpace weight_two_space(const ReducedData& R, int depth, const SolveOptions& opts) {
    WeightTwoSpace W;
    const int d = R.d();
    ReducedData R2;
    R2.name = R.name + " (weight 2 / eta^4)";
    R2.c = R.c + Fmpq(4);
    R2.w2 = R.w2;
    R2.prec = R.prec;
    for (int j = 0; j < d; ++j) {
        Fmpq h = R.h[static_cast<size_t>(j)];
        Fmpz fl;
        fmpz_fdiv_q(fl.get(), fmpq_numref(h.get()), fmpq_denref(h.get()));
        Fmpq flq;
        fmpq_set_fmpz_frac(flq.get(), fl.get(), Fmpz(1).get());
        R2.h.push_back(h - flq);  // h mod 1
        W.exps.push_back(R2.h.back() - R.c / Fmpq(24));
    }
    R2.Sp = ArbMatrix(d, d);
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) arb_neg(R2.Sp.at(i, j), R.Sp.at(i, j));
    W.fm = fundamental_matrix(R2, opts);
    if (!W.fm.ok()) {
        W.error = "no fundamental matrix for (c + 4, -S'): " + W.fm.failure;
        return W;
    }
    const CharacterSpace cs = character_space(W.fm, R2.Delta(), depth, false);
    // kernel of C (C a = 0)
    const size_t na = cs.coords.size();
    QMat C = cs.C;
    for (auto& row : C) row.resize(na);
    std::vector<size_t> piv = rref(C);
    std::vector<bool> is_piv(na, false);
    for (size_t p : piv) is_piv[p] = true;
    // eta^4 = q^{1/6} Π (1 - q^n)^4
    QVec e4(static_cast<size_t>(depth + 1));
    e4[0] = Fmpq(1);
    for (int n = 1; n <= depth; ++n)
        for (int rep = 0; rep < 4; ++rep)
            for (int k = depth; k >= n; --k) e4[static_cast<size_t>(k)] = e4[static_cast<size_t>(k)] - e4[static_cast<size_t>(k - n)];
    QMat flat;  // basis vectors flattened (row, level)
    for (size_t f = 0; f < na; ++f) {
        if (is_piv[f]) continue;
        QVec a(na);
        a[f] = Fmpq(1);
        for (size_t r = 0; r < piv.size(); ++r) a[piv[r]] = Fmpq(0) - C[r][f];
        const auto Z = cs.rows(a);  // Z_j at q^{e_j - 1/6 + t}
        QVec v;
        for (int j = 0; j < d; ++j)
            for (int t = 0; t <= depth; ++t) {
                Fmpq g;
                for (int k = 0; k <= t; ++k)
                    if (!Z[static_cast<size_t>(j)][static_cast<size_t>(k)].is_zero())
                        g = g + Z[static_cast<size_t>(j)][static_cast<size_t>(k)] * e4[static_cast<size_t>(t - k)];
                v.push_back(g);
            }
        flat.push_back(std::move(v));
    }
    const std::vector<size_t> bp = rref(flat);
    W.dim = static_cast<int>(flat.size());
    for (size_t k = 0; k < flat.size(); ++k) {
        std::vector<QVec> rows(static_cast<size_t>(d));
        for (int j = 0; j < d; ++j)
            rows[static_cast<size_t>(j)].assign(flat[k].begin() + j * (depth + 1), flat[k].begin() + (j + 1) * (depth + 1));
        W.basis.push_back(std::move(rows));
        W.pivots.emplace_back(static_cast<int>(bp[k]) / (depth + 1), static_cast<int>(bp[k]) % (depth + 1));
    }
    return W;
}

bool in_weight_two(const WeightTwoSpace& W, const std::vector<QVec>& v) {
    // coefficients from the pivots, then the combination must reproduce v on every stored level
    if (W.basis.empty()) {
        for (const auto& r : v)
            for (const auto& x : r)
                if (!x.is_zero()) return false;
        return true;
    }
    const size_t d = W.basis[0].size(), L = W.basis[0][0].size();
    for (size_t j = 0; j < d; ++j) {
        const size_t Lj = std::min(L, v[j].size());
        for (size_t t = 0; t < Lj; ++t) {
            Fmpq s;
            for (size_t k = 0; k < W.basis.size(); ++k) {
                const auto [pr, pl] = W.pivots[k];
                const Fmpq& coef = v[static_cast<size_t>(pr)][static_cast<size_t>(pl)];
                if (!coef.is_zero()) s = s + coef * W.basis[k][j][t];
            }
            if (s != v[j][t]) return false;
        }
    }
    return true;
}

}  // namespace voa::vvmf
