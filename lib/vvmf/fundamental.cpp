#include "vvmf/fundamental.hpp"

#include <flint/acb.h>
#include <flint/arb_mat.h>
#include <flint/arf.h>
#include <flint/fmpq.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <optional>
#include <stdexcept>

#include "core/canonical.hpp"
#include "core/modular_data.hpp"

namespace voa::vvmf {

using nlohmann::json;

// ---------------------------------------------------------------- ArbMatrix
ArbMatrix::ArbMatrix(slong rows, slong cols) : r_(rows), c_(cols), v_(_arb_vec_init(rows * cols)) {}
ArbMatrix::~ArbMatrix() {
    if (v_) _arb_vec_clear(v_, r_ * c_);
}
ArbMatrix& ArbMatrix::operator=(ArbMatrix&& o) noexcept {
    if (this != &o) {
        if (v_) _arb_vec_clear(v_, r_ * c_);
        r_ = o.r_; c_ = o.c_; v_ = o.v_;
        o.r_ = o.c_ = 0; o.v_ = nullptr;
    }
    return *this;
}
ArbMatrix::ArbMatrix(const ArbMatrix& o) : r_(o.r_), c_(o.c_), v_(_arb_vec_init(o.r_ * o.c_)) {
    _arb_vec_set(v_, o.v_, r_ * c_);
}

namespace {

// RAII scalars.
struct Arb {
    arb_t x;
    Arb() { arb_init(x); }
    ~Arb() { arb_clear(x); }
    Arb(const Arb&) = delete;
};
struct Acb {
    acb_t x;
    Acb() { acb_init(x); }
    ~Acb() { acb_clear(x); }
    Acb(const Acb&) = delete;
};

void arb_from_fmpq(arb_t out, const Fmpq& q, slong prec) { arb_set_fmpq(out, q.get(), prec); }

// The unique integer in a ball, or nullopt.
std::optional<long> unique_int(const arb_t b) {
    arb_t t;
    arb_init(t);
    fmpz_t lo, hi;
    fmpz_init(lo);
    fmpz_init(hi);
    arf_get_fmpz(lo, arb_midref(b), ARF_RND_FLOOR);
    std::optional<long> hit;
    int count = 0;
    for (long k = fmpz_get_si(lo) - 2; k <= fmpz_get_si(lo) + 3; ++k) {
        if (arb_contains_si(b, k)) {
            hit = k;
            ++count;
        }
    }
    fmpz_clear(lo);
    fmpz_clear(hi);
    arb_clear(t);
    if (count != 1) return std::nullopt;
    return hit;
}

// Python's Fraction.limit_denominator on an exact rational x.
Fmpq limit_denominator(const Fmpq& x, long max_den) {
    if (fmpz_cmp_si(fmpq_denref(x.get()), max_den) <= 0) return x;
    Fmpz p0(0), q0(1), p1(1), q1(0), n(fmpq_numref(x.get())), d(fmpq_denref(x.get())), a, t;
    for (;;) {
        fmpz_fdiv_q(a.get(), n.get(), d.get());
        Fmpz q2;
        fmpz_mul(q2.get(), a.get(), q1.get());
        fmpz_add(q2.get(), q2.get(), q0.get());
        if (fmpz_cmp_si(q2.get(), max_den) > 0) break;
        Fmpz p2;
        fmpz_mul(p2.get(), a.get(), p1.get());
        fmpz_add(p2.get(), p2.get(), p0.get());
        p0 = p1; q0 = q1; p1 = p2; q1 = q2;
        // n, d = d, n - a d
        fmpz_mul(t.get(), a.get(), d.get());
        fmpz_sub(t.get(), n.get(), t.get());
        n = d;
        d = t;
        if (fmpz_is_zero(d.get())) break;
    }
    if (fmpz_is_zero(q1.get())) return x;
    // k = (max_den - q0) / q1
    Fmpz k(max_den);
    fmpz_sub(k.get(), k.get(), q0.get());
    fmpz_fdiv_q(k.get(), k.get(), q1.get());
    Fmpz bn, bd;
    fmpz_mul(bn.get(), k.get(), p1.get());
    fmpz_add(bn.get(), bn.get(), p0.get());
    fmpz_mul(bd.get(), k.get(), q1.get());
    fmpz_add(bd.get(), bd.get(), q0.get());
    Fmpq b1, b2;
    fmpq_set_fmpz_frac(b1.get(), bn.get(), bd.get());
    fmpq_set_fmpz_frac(b2.get(), p1.get(), q1.get());
    Fmpq e1 = b1 - x, e2 = b2 - x;
    fmpq_abs(e1.get(), e1.get());
    fmpq_abs(e2.get(), e2.get());
    return (e2 < e1 || e2 == e1) ? b2 : b1;
}

Fmpq midpoint_fmpq(const arb_t b) {
    Fmpq q;
    arf_get_fmpq(q.get(), arb_midref(b));
    return q;
}

double fmpq_to_double(const Fmpq& q) { return fmpq_get_d(q.get()); }

}  // namespace

// ---------------------------------------------------------------- reduced data
QVec ReducedData::Delta() const {
    QVec D;
    for (const auto& x : h) D.push_back(x - c / Fmpq(24));
    return D;
}

ReducedData reduced_from_modular(const core::ModularData& md, int n_selfdual, int n_pairs, const Fmpq& c, slong prec) {
    ReducedData R;
    R.name = md.source_id;
    R.c = c;
    R.prec = prec;
    const int d = 1 + n_selfdual + n_pairs;
    for (int j = 0; j < d; ++j) {
        Fmpq hj = md.h[static_cast<size_t>(j)];
        if (j > 0 && hj.is_zero()) hj = Fmpq(1);  // no weight-0 states besides the vacuum
        R.h.push_back(hj);
        R.w2.push_back(j <= n_selfdual ? 1 : 2);
    }
    const slong wp = prec + 64;
    Acb D2, D, x, s;
    md.D2().to_acb(D2.x, wp);
    acb_sqrt(D.x, D2.x, wp);  // D > 0 for pseudo-unitary data (principal branch)
    R.Sp = ArbMatrix(d, d);
    for (int j = 0; j < d; ++j)
        for (int k = 0; k < d; ++k) {
            acb_zero(s.x);
            md.S[static_cast<size_t>(j)][static_cast<size_t>(k)].to_acb(x.x, wp);
            acb_add(s.x, s.x, x.x, wp);
            if (k > n_selfdual) {  // a pair representative: add its conjugate's column
                const int kc = k + n_pairs;
                md.S[static_cast<size_t>(j)][static_cast<size_t>(kc)].to_acb(x.x, wp);
                acb_add(s.x, s.x, x.x, wp);
            }
            acb_div(s.x, s.x, D.x, wp);
            if (!arb_contains_zero(acb_imagref(s.x)))
                throw std::domain_error(md.source_id + ": S' is not real at (" + std::to_string(j) + "," + std::to_string(k) + ")");
            arb_set_round(R.Sp.at(j, k), acb_realref(s.x), prec);
        }
    return R;
}

ReducedData reduced_from_spec(const json& spec) {
    ReducedData R;
    R.name = spec.value("name", "");
    R.c = Fmpq(spec.at("c").get<std::string>());
    for (const auto& x : spec.at("h")) R.h.emplace_back(x.get<std::string>());
    for (const auto& x : spec.at("w2")) R.w2.push_back(x.get<int>());
    R.prec = spec.at("prec").get<slong>();
    const int d = R.d();
    R.Sp = ArbMatrix(d, d);
    Arb rad;
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) {
            const auto& b = spec.at("Sp")[static_cast<size_t>(i)][static_cast<size_t>(j)];
            arb_set_str(R.Sp.at(i, j), b[0].get<std::string>().c_str(), R.prec + 64);
            arb_set_str(rad.x, b[1].get<std::string>().c_str(), 64);
            arb_add_error(R.Sp.at(i, j), rad.x);
        }
    return R;
}

// ---------------------------------------------------------------- multiplicities and lifts
Fmpq Multiplicities::trace_target() const { return Fmpq(0) - (Fmpq(a_minus, 2) + Fmpq(b[1] + 2 * b[2], 3)); }

Multiplicities multiplicities(const ReducedData& R) {
    const int d = R.d();
    const slong prec = 512;
    const QVec Delta = R.Delta();
    std::vector<Acb> Tinv(static_cast<size_t>(d));
    Arb t;
    for (int j = 0; j < d; ++j) {  // exp(-2πi Δ_j)
        arb_from_fmpq(t.x, Delta[static_cast<size_t>(j)], prec);
        arb_mul_si(t.x, t.x, -2, prec);
        acb_set_arb(Tinv[static_cast<size_t>(j)].x, t.x);
        acb_exp_pi_i(Tinv[static_cast<size_t>(j)].x, Tinv[static_cast<size_t>(j)].x, prec);
    }
    // U = S' T'^-1, traces of S', U, U^2.
    std::vector<Acb> U(static_cast<size_t>(d * d));
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) {
            acb_set_arb(U[static_cast<size_t>(i * d + j)].x, R.Sp.at(i, j));
            acb_mul(U[static_cast<size_t>(i * d + j)].x, U[static_cast<size_t>(i * d + j)].x, Tinv[static_cast<size_t>(j)].x, prec);
        }
    Acb trS, trU, trU2, p;
    for (int i = 0; i < d; ++i) {
        acb_add_arb(trS.x, trS.x, R.Sp.at(i, i), prec);
        acb_add(trU.x, trU.x, U[static_cast<size_t>(i * d + i)].x, prec);
        for (int k = 0; k < d; ++k) {
            acb_mul(p.x, U[static_cast<size_t>(i * d + k)].x, U[static_cast<size_t>(k * d + i)].x, prec);
            acb_add(trU2.x, trU2.x, p.x, prec);
        }
    }
    Multiplicities m;
    Acb am;
    acb_set_si(am.x, d);
    acb_sub(am.x, am.x, trS.x, prec);
    acb_mul_2exp_si(am.x, am.x, -1);
    const auto a = unique_int(acb_realref(am.x));
    if (!a) throw std::runtime_error(R.name + ": multiplicity of -1 in S' not decided");
    m.a_minus = static_cast<int>(*a);
    m.a_plus = d - m.a_minus;
    for (int k = 0; k < 3; ++k) {  // (d + Tr U ω^{-k} + Tr U² ω^{-2k}) / 3, ω = e^{2πi/3}
        Acb w1, w2, v, tmp;
        arb_set_si(t.x, -2 * k);
        arb_div_ui(t.x, t.x, 3, prec);
        acb_set_arb(w1.x, t.x);
        acb_exp_pi_i(w1.x, w1.x, prec);
        acb_mul(w2.x, w1.x, w1.x, prec);
        acb_set_si(v.x, d);
        acb_mul(tmp.x, trU.x, w1.x, prec);
        acb_add(v.x, v.x, tmp.x, prec);
        acb_mul(tmp.x, trU2.x, w2.x, prec);
        acb_add(v.x, v.x, tmp.x, prec);
        acb_div_ui(v.x, v.x, 3, prec);
        const auto bk = unique_int(acb_realref(v.x));
        if (!bk) throw std::runtime_error(R.name + ": eigenvalue multiplicities of S'T'^-1 not decided");
        m.b[k] = static_cast<int>(*bk);
    }
    if (m.b[0] + m.b[1] + m.b[2] != d) throw std::runtime_error(R.name + ": multiplicities of S'T'^-1 do not add up");
    return m;
}

std::vector<LiftCandidate> lift_candidates(const QVec& Delta, const Fmpq& target, size_t max_candidates) {
    const size_t d = Delta.size();
    QVec std_lift;
    for (const auto& x : Delta) {  // Λ = Δ − ceil(Δ) ∈ (−1, 0]
        Fmpz c;
        fmpz_cdiv_q(c.get(), fmpq_numref(x.get()), fmpq_denref(x.get()));
        Fmpq cq;
        fmpq_set_fmpz_frac(cq.get(), c.get(), Fmpz(1).get());
        std_lift.push_back(x - cq);
    }
    Fmpq sum;
    for (const auto& x : std_lift) sum = sum + x;
    const Fmpq gap = sum - target;
    std::vector<LiftCandidate> out;
    auto make = [&](const std::vector<int>& lower, const std::string& rule) {
        LiftCandidate c;
        c.Lam = std_lift;
        for (size_t j = 0; j < d; ++j) c.Lam[j] = c.Lam[j] - Fmpq(lower[j]);
        for (size_t j = 0; j < d; ++j) {
            const Fmpq sj = Delta[j] - c.Lam[j];
            c.s.push_back(fmpz_get_si(fmpq_numref(sj.get())));
        }
        c.rule = rule;
        out.push_back(std::move(c));
    };
    if (gap.is_zero()) {
        make(std::vector<int>(d, 0), "standard");
        return out;
    }
    if (!fmpz_is_one(fmpq_denref(gap.get())) || fmpq_sgn(gap.get()) < 0) return out;  // no bijective lift
    const long g = fmpz_get_si(fmpq_numref(gap.get()));
    // Multisets of `g` lowerings (at most 2 per row), larger total Δ first (the original "lower the largest Δ" first).
    std::vector<std::pair<Fmpq, std::vector<int>>> cands;
    std::vector<int> cur(d, 0);
    std::function<void(size_t, long)> rec = [&](size_t j, long left) {
        if (cands.size() > 20000) return;
        if (j == d) {
            if (left == 0) {
                Fmpq w;
                for (size_t k = 0; k < d; ++k) w = w + Delta[k] * Fmpq(cur[k]);
                cands.emplace_back(w, cur);
            }
            return;
        }
        for (int k = 0; k <= 2 && k <= left; ++k) {
            cur[j] = k;
            rec(j + 1, left - k);
        }
        cur[j] = 0;
    };
    rec(0, g);
    std::stable_sort(cands.begin(), cands.end(), [](const auto& x, const auto& y) { return y.first < x.first; });
    for (const auto& [w, lower] : cands) {
        if (out.size() >= max_candidates) break;
        std::string rule = "lowered";
        for (size_t j = 0; j < d; ++j)
            if (lower[j]) rule += " " + std::to_string(j) + (lower[j] > 1 ? "x2" : "");
        make(lower, rule);
    }
    return out;
}

// ---------------------------------------------------------------- the solve
namespace {

struct NumericXi {
    // X[n][i][j] for n = 1..N_cut as midpoints (exact dyadic rationals)
    std::vector<std::vector<std::vector<Fmpq>>> X;
    bool ok = false;
};

NumericXi solve_numeric(const ReducedData& R, const QVec& Lam, const SolveOptions& o) {
    const int d = R.d();
    const slong prec = R.prec;
    const int Nc = o.N_cut;
    const int nunk = d * Nc;
    const int P = static_cast<int>(std::ceil(o.oversample * nunk / (2.0 * d))) + 2;
    const int rows = 2 * d * P;
    arb_mat_t A, B, At, AtA, AtB, X;
    arb_mat_init(A, rows, nunk);
    arb_mat_init(B, rows, d);
    Arb pi, th, lo, span, ex, w, tmp;
    arb_const_pi(pi.x, prec);
    // weights w_(i,n) = exp(-2π (λ_i + n) y_scale)
    std::vector<Arb> weight(static_cast<size_t>(nunk));
    std::vector<Arb> lam(static_cast<size_t>(d));
    for (int i = 0; i < d; ++i) arb_from_fmpq(lam[static_cast<size_t>(i)].x, Lam[static_cast<size_t>(i)], prec);
    Arb ys;
    arb_set_d(ys.x, o.y_scale);
    for (int i = 0; i < d; ++i)
        for (int n = 1; n <= Nc; ++n) {
            arb_add_si(ex.x, lam[static_cast<size_t>(i)].x, n, prec);
            arb_mul(tmp.x, ex.x, pi.x, prec);
            arb_mul_2exp_si(tmp.x, tmp.x, 1);
            arb_mul(tmp.x, tmp.x, ys.x, prec);
            arb_neg(tmp.x, tmp.x);
            arb_exp(weight[static_cast<size_t>(i * Nc + (n - 1))].x, tmp.x, prec);
        }
    // points θ_k = π/3 + (π/6)(2k+1)/(2P)
    arb_div_ui(lo.x, pi.x, 3, prec);
    arb_div_ui(span.x, pi.x, 6, prec);
    Acb tau, e2pii, v, z, known, kc;
    std::vector<Acb> vals(static_cast<size_t>(nunk));
    std::vector<Acb> kn(static_cast<size_t>(d));
    int r = 0;
    for (int k = 0; k < P; ++k) {
        arb_mul_si(th.x, span.x, 2 * k + 1, prec);
        arb_div_si(th.x, th.x, 2 * P, prec);
        arb_add(th.x, th.x, lo.x, prec);
        arb_cos(acb_realref(tau.x), th.x, prec);
        arb_sin(acb_imagref(tau.x), th.x, prec);
        // exp(2πi e τ) = exp_pi_i(2 e τ)
        for (int i = 0; i < d; ++i) {
            for (int n = 1; n <= Nc; ++n) {
                arb_add_si(ex.x, lam[static_cast<size_t>(i)].x, n, prec);
                acb_mul_arb(z.x, tau.x, ex.x, prec);
                acb_mul_2exp_si(z.x, z.x, 1);
                acb_exp_pi_i(vals[static_cast<size_t>(i * Nc + (n - 1))].x, z.x, prec);
            }
            acb_mul_arb(z.x, tau.x, lam[static_cast<size_t>(i)].x, prec);
            acb_mul_2exp_si(z.x, z.x, 1);
            acb_exp_pi_i(kn[static_cast<size_t>(i)].x, z.x, prec);
        }
        for (int a = 0; a < d; ++a) {
            for (int i = 0; i < d; ++i)
                for (int n = 1; n <= Nc; ++n) {
                    const int u = i * Nc + (n - 1);
                    acb_mul_arb(z.x, vals[static_cast<size_t>(u)].x, R.Sp.at(a, i), prec);
                    if (i == a) {
                        acb_conj(v.x, vals[static_cast<size_t>(u)].x);
                        acb_sub(z.x, z.x, v.x, prec);
                    }
                    acb_div_arb(z.x, z.x, weight[static_cast<size_t>(u)].x, prec);
                    arb_set(arb_mat_entry(A, r, u), acb_realref(z.x));
                    arb_set(arb_mat_entry(A, r + 1, u), acb_imagref(z.x));
                    mag_zero(arb_radref(arb_mat_entry(A, r, u)));
                    mag_zero(arb_radref(arb_mat_entry(A, r + 1, u)));
                }
            for (int j = 0; j < d; ++j) {
                acb_mul_arb(z.x, kn[static_cast<size_t>(j)].x, R.Sp.at(a, j), prec);
                if (j == a) {
                    acb_conj(kc.x, kn[static_cast<size_t>(j)].x);
                    acb_sub(z.x, z.x, kc.x, prec);
                }
                acb_neg(z.x, z.x);
                arb_set(arb_mat_entry(B, r, j), acb_realref(z.x));
                arb_set(arb_mat_entry(B, r + 1, j), acb_imagref(z.x));
                mag_zero(arb_radref(arb_mat_entry(B, r, j)));
                mag_zero(arb_radref(arb_mat_entry(B, r + 1, j)));
            }
            r += 2;
        }
    }
    arb_mat_init(At, nunk, rows);
    arb_mat_transpose(At, A);
    arb_mat_init(AtA, nunk, nunk);
    arb_mat_init(AtB, nunk, d);
    arb_mat_approx_mul(AtA, At, A, prec);
    arb_mat_approx_mul(AtB, At, B, prec);
    arb_mat_init(X, nunk, d);
    NumericXi out;
    out.ok = arb_mat_approx_solve(X, AtA, AtB, prec) != 0;
    if (out.ok) {
        out.X.assign(static_cast<size_t>(Nc + 1), std::vector<std::vector<Fmpq>>(static_cast<size_t>(d), std::vector<Fmpq>(static_cast<size_t>(d))));
        for (int i = 0; i < d; ++i)
            for (int n = 1; n <= Nc; ++n)
                for (int j = 0; j < d; ++j) {
                    const int u = i * Nc + (n - 1);
                    arb_div(tmp.x, arb_mat_entry(X, u, j), weight[static_cast<size_t>(u)].x, prec);
                    out.X[static_cast<size_t>(n)][static_cast<size_t>(i)][static_cast<size_t>(j)] = midpoint_fmpq(tmp.x);
                }
    }
    arb_mat_clear(X);
    arb_mat_clear(AtB);
    arb_mat_clear(AtA);
    arb_mat_clear(At);
    arb_mat_clear(B);
    arb_mat_clear(A);
    return out;
}

}  // namespace

std::vector<int> FundamentalMatrix::principal() const {
    std::vector<int> p;
    for (size_t j = 0; j < s.size(); ++j)
        if (s[j] == 0) p.push_back(static_cast<int>(j));
    return p;
}

json FundamentalMatrix::to_json() const {
    json chi_j = json::array();
    for (const auto& row : chi) {
        json r = json::array();
        for (const auto& x : row) r.push_back(x.str());
        chi_j.push_back(r);
    }
    json lam = json::array();
    for (const auto& x : Lam) lam.push_back(x.str());
    json res = json::array();
    for (const auto& [k, v] : resonant) res.push_back({std::get<0>(k), std::get<1>(k), std::get<2>(k), v.str()});
    return {{"Lambda", lam}, {"s", s}, {"chi", chi_j}, {"rule", rule}, {"principal", principal()},
            {"multiplicities", {{"S", {mult.a_plus, mult.a_minus}}, {"ST^-1", {mult.b[0], mult.b[1], mult.b[2]}}}},
            {"rh_checks", {{"local2", checks.local2}, {"local3", checks.local3}, {"trB2", checks.trB2}, {"trB3sq", checks.trB3sq}}},
            {"resonant", res}, {"recognition_error", recognition_error}, {"attempts", attempts}, {"failure", failure}};
}

FundamentalMatrix fundamental_matrix(const ReducedData& R, const SolveOptions& o) {
    FundamentalMatrix fm;
    fm.mult = multiplicities(R);
    const auto cands = lift_candidates(R.Delta(), fm.mult.trace_target(), o.max_candidates);
    if (cands.empty()) {
        fm.failure = "no exponent with the bijective trace (the standard lift is off by a non-integer or negative gap)";
        return fm;
    }
    std::string last_reason;
    for (const auto& cand : cands) {
        ++fm.attempts;
        const NumericXi num = solve_numeric(R, cand.Lam, o);
        if (!num.ok) {
            last_reason = cand.rule + ": the least-squares solve failed";
            continue;
        }
        const int d = R.d();
        QMat chi = qmat(static_cast<size_t>(d), static_cast<size_t>(d));
        double err = 0;
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < d; ++j) {
                const Fmpq& x = num.X[1][static_cast<size_t>(i)][static_cast<size_t>(j)];
                chi[static_cast<size_t>(i)][static_cast<size_t>(j)] = limit_denominator(x, o.max_den);
                err = std::max(err, std::abs(fmpq_to_double(x - chi[static_cast<size_t>(i)][static_cast<size_t>(j)])));
            }
        const RHChecks rc = rh_checks(cand.Lam, chi, fm.mult.trB2(), fm.mult.trB3sq());
        if (!rc.all()) {
            last_reason = cand.rule + ": the recognised chi fails the exact RH equations (recognition error " + std::to_string(err) + ")";
            continue;
        }
        // Resonant entries (n >= 2) come from the solve, recognised as rationals.
        std::map<std::tuple<int, int, int>, Fmpq> res;
        for (int n = 2; n <= o.N_cut; ++n)
            for (int i = 0; i < d; ++i)
                for (int j = 0; j < d; ++j)
                    if ((Fmpq(n) + cand.Lam[static_cast<size_t>(i)] - cand.Lam[static_cast<size_t>(j)]).is_zero())
                        res[{n, i, j}] = limit_denominator(num.X[static_cast<size_t>(n)][static_cast<size_t>(i)][static_cast<size_t>(j)], o.max_den);
        const XiSeries xs = xi_series(cand.Lam, chi, o.N_cut, res);
        if (!xs.ok) {
            last_reason = cand.rule + ": " + xs.error;
            continue;
        }
        fm.Lam = cand.Lam;
        fm.s = cand.s;
        fm.chi = std::move(chi);
        fm.resonant = std::move(res);
        fm.rule = cand.rule;
        fm.checks = rc;
        fm.recognition_error = err;
        fm.failure.clear();
        return fm;
    }
    fm.failure = "no candidate exponent passed (" + std::to_string(fm.attempts) + " tried); last: " + last_reason;
    return fm;
}

}  // namespace voa::vvmf

namespace voa::vvmf {

std::vector<int> table_row_map(const ReducedData& R, const QVec& h_tab, const std::vector<std::vector<double>>& Sp_tab) {
    const int d = R.d();
    if (static_cast<int>(h_tab.size()) != d) throw std::invalid_argument("table has " + std::to_string(h_tab.size()) + " rows, datum " + std::to_string(d));
    std::vector<double> S(static_cast<size_t>(d * d));
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) S[static_cast<size_t>(i * d + j)] = arf_get_d(arb_midref(R.Sp.at(i, j)), ARF_RND_NEAR);
    std::vector<int> map(static_cast<size_t>(d), -1);
    std::vector<bool> used(static_cast<size_t>(d), false);
    std::function<bool(int)> go = [&](int i) {
        if (i == d) return true;
        for (int r = 0; r < d; ++r) {
            if (used[static_cast<size_t>(r)] || R.h[static_cast<size_t>(r)].mod(Fmpq(1)) != h_tab[static_cast<size_t>(i)]) continue;
            bool ok = true;
            for (int k = 0; k <= i && ok; ++k) {
                const int rk = k == i ? r : map[static_cast<size_t>(k)];
                ok = std::fabs(Sp_tab[static_cast<size_t>(i)][static_cast<size_t>(k)] - S[static_cast<size_t>(r * d + rk)]) < 1e-6 &&
                     std::fabs(Sp_tab[static_cast<size_t>(k)][static_cast<size_t>(i)] - S[static_cast<size_t>(rk * d + r)]) < 1e-6;
            }
            if (!ok) continue;
            map[static_cast<size_t>(i)] = r;
            used[static_cast<size_t>(r)] = true;
            if (go(i + 1)) return true;
            used[static_cast<size_t>(r)] = false;
        }
        return false;
    };
    if (!go(0)) throw std::runtime_error("no row map of the table onto the canonical rows (h and S')");
    return map;
}

}  // namespace voa::vvmf
