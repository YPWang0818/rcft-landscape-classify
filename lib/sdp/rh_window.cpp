#include "sdp/rh_window.hpp"
#include "sdp/functional.hpp"

#include <flint/arb.h>
#include <flint/fmpq_poly.h>

#include <chrono>
#include <cmath>
#include <stdexcept>

namespace voa::sdp {

using core::Fmpq;
using core::Fmpz;
using nlohmann::json;

using namespace detail;

const std::vector<Rung>& rh_ladder() {
    static const std::vector<Rung> L = {{15, 16}, {15, 32}, {23, 32}, {31, 64}};
    return L;
}

RhWindows::RhWindows(const vvmf::ReducedData& R, Rung rung) : p_(new RhProblem(R, rung.D, rung.H)) {}
RhWindows::~RhWindows() { delete p_; }
int RhWindows::vars() const { return static_cast<int>(p_->vars.size()); }

json RhWindows::solver_options(size_t precision) {
    return {{"max_iterations", 500}, {"precision", precision}, {"duality_gap_threshold", "1e-40"},
            {"primal_error_threshold", "1e-40"}, {"dual_error_threshold", "1e-40"}, {"want_z", true}};
}

json RhWindows::pass1_pmp(const std::map<Coord, long>& fixed, const std::map<Coord, long>& lower, Coord target,
                          const std::string& side) const {
    const RhProblem& P = *p_;
    const int sigma = side == "upper" ? 1 : -1;
    const auto phi = P.phi(fixed, lower, target);
    auto norm = P.alpha_generic(target.first, target.second);
    json o = json::array(), nm = json::array();
    for (const auto& x : phi) o.push_back(dec(x.x, P.prec));
    for (auto& x : norm) {
        if (sigma < 0) arb_neg(x.x, x.x);
        nm.push_back(dec(x.x, P.prec));
    }
    return {{"objective", o}, {"normalization", nm}, {"matrices", P.matrices(fixed, target, false, nullptr)}};
}

json WindowResult::to_json() const {
    return {{"target", {target.first, target.second}}, {"side", side}, {"status", status}, {"claim", claim},
            {"numeric", numeric}, {"eps", eps}, {"seconds", std::round(seconds * 100) / 100}, {"detail", detail}};
}

int sturm_positive_roots(const std::vector<Fmpq>& coeffs) {
    fmpq_poly_t p, dp, g, a, b, r;
    fmpq_poly_init(p);
    fmpq_poly_init(dp);
    fmpq_poly_init(g);
    fmpq_poly_init(a);
    fmpq_poly_init(b);
    fmpq_poly_init(r);
    for (size_t k = 0; k < coeffs.size(); ++k) fmpq_poly_set_coeff_fmpq(p, static_cast<slong>(k), coeffs[k].get());
    int result = 0;
    if (fmpq_poly_degree(p) > 0) {
        fmpq_poly_derivative(dp, p);
        fmpq_poly_gcd(g, p, dp);
        if (fmpq_poly_degree(g) > 0) fmpq_poly_div(p, p, g);
        std::vector<fmpq_poly_struct*> seq;
        auto push = [&](const fmpq_poly_t q) {
            auto* x = new fmpq_poly_struct;
            fmpq_poly_init(x);
            fmpq_poly_set(x, q);
            seq.push_back(x);
        };
        push(p);
        fmpq_poly_derivative(dp, p);
        push(dp);
        while (fmpq_poly_degree(seq.back()) > 0) {
            fmpq_poly_rem(r, seq[seq.size() - 2], seq.back());
            fmpq_poly_neg(r, r);
            if (fmpq_poly_is_zero(r)) break;
            push(r);
        }
        auto changes = [&](bool at_zero) {
            std::vector<int> s;
            fmpq_t v;
            fmpq_init(v);
            for (auto* q : seq) {
                if (at_zero) fmpq_poly_get_coeff_fmpq(v, q, 0);
                else fmpq_poly_get_coeff_fmpq(v, q, fmpq_poly_degree(q));
                const int sg = fmpq_sgn(v);
                if (sg) s.push_back(sg);
            }
            fmpq_clear(v);
            int ch = 0;
            for (size_t k = 1; k < s.size(); ++k) ch += s[k] != s[k - 1];
            return ch;
        };
        result = changes(true) - changes(false);
        for (auto* q : seq) {
            fmpq_poly_clear(q);
            delete q;
        }
    }
    fmpq_poly_clear(r);
    fmpq_poly_clear(b);
    fmpq_poly_clear(a);
    fmpq_poly_clear(g);
    fmpq_poly_clear(dp);
    fmpq_poly_clear(p);
    return result;
}

WindowResult RhWindows::window(SdpbProcess& sdpb, const std::map<Coord, long>& fixed, const std::map<Coord, long>& lower,
                               Coord target, const std::string& side, double timeout_s) const {
    const RhProblem& P = *p_;
    const auto t0 = std::chrono::steady_clock::now();
    auto secs = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    WindowResult res;
    res.target = target;
    res.side = side;
    const int sigma = side == "upper" ? 1 : -1;
    const slong prec = P.prec;
    const json opts = solver_options(static_cast<size_t>(prec));
    // pass 1
    const json pmp1 = pass1_pmp(fixed, lower, target, side);
    const SolveOutcome s1 = sdpb.solve(pmp1, opts, timeout_s);
    if (s1.death != Death::none) {
        res.status = "resource";
        res.death = s1;
        res.detail = std::string("pass 1: child ") + to_string(s1.death);
        res.seconds = secs();
        return res;
    }
    if (!s1.ok) {
        res.status = "solver";
        res.detail = "pass 1: " + s1.error;
        res.seconds = secs();
        return res;
    }
    if (s1.solution.value("terminate_reason", "") != "found primal-dual optimal solution") {
        res.status = "no_bound";
        res.detail = s1.solution.value("terminate_reason", "");
        res.seconds = secs();
        return res;
    }
    Arb A, U, kk, need, tiny;
    arb_set_str(A.x, s1.solution.at("dual_objective").get<std::string>().c_str(), prec + 64);
    arb_set_str(tiny.x, "1e-20", prec + 64);
    long k;
    if (sigma > 0) {
        arb_neg(U.x, A.x);
        arb_add(kk.x, U.x, tiny.x, prec + 64);
        k = static_cast<long>(std::floor(arf_get_d(arb_midref(kk.x), ARF_RND_FLOOR)));
        arb_add_si(need.x, U.x, k + 1, prec + 64);  // need = -(U + k + 1)/2
        arb_mul_2exp_si(need.x, need.x, -1);
        arb_neg(need.x, need.x);
        res.numeric = arf_get_d(arb_midref(U.x), ARF_RND_NEAR);
    } else {
        arb_sub(kk.x, A.x, tiny.x, prec + 64);
        k = static_cast<long>(std::ceil(arf_get_d(arb_midref(kk.x), ARF_RND_CEIL)));
        arb_add_si(need.x, A.x, k - 1, prec + 64);  // need = (L + k - 1)/2
        arb_mul_2exp_si(need.x, need.x, -1);
        res.numeric = arf_get_d(arb_midref(A.x), ARF_RND_NEAR);
    }
    // pass 2
    const auto phi = P.phi(fixed, lower, target);
    auto norm = P.alpha_generic(target.first, target.second);
    if (sigma < 0)
        for (auto& x : norm) arb_neg(x.x, x.x);
    std::vector<Arb> bound_row(phi.size() + 1);
    for (size_t j = 0; j < phi.size(); ++j) {
        arb_mul(bound_row[j].x, need.x, norm[j].x, prec + 64);
        arb_sub(bound_row[j].x, phi[j].x, bound_row[j].x, prec + 64);
    }
    json obj2 = json::array(), nm2 = json::array();
    for (size_t j = 0; j < norm.size(); ++j) {
        obj2.push_back("0");
        nm2.push_back(dec(norm[j].x, prec));
    }
    obj2.push_back("1");
    nm2.push_back("0");
    const json pmp2 = {{"objective", obj2}, {"normalization", nm2}, {"matrices", P.matrices(fixed, target, true, &bound_row)}};
    const SolveOutcome s2 = sdpb.solve(pmp2, opts, timeout_s);
    if (s2.death != Death::none) {
        res.status = "resource";
        res.death = s2;
        res.detail = std::string("pass 2: child ") + to_string(s2.death);
        res.seconds = secs();
        return res;
    }
    if (!s2.ok) {
        res.status = "solver";
        res.detail = "pass 2: " + s2.error;
        res.seconds = secs();
        return res;
    }
    Arb eps;
    arb_set_str(eps.x, s2.solution.at("dual_objective").get<std::string>().c_str(), prec + 64);
    res.eps = arf_get_d(arb_midref(eps.x), ARF_RND_NEAR);
    if (s2.solution.value("terminate_reason", "") != "found primal-dual optimal solution" || !(arf_sgn(arb_midref(eps.x)) > 0)) {
        res.status = "unresolved";
        res.detail = "pass 2 " + s2.solution.value("terminate_reason", "") + ", eps " + std::to_string(res.eps);
        res.seconds = secs();
        return res;
    }
    // certification at 1024 bits from the exact functional z
    std::vector<Fmpq> z;
    const auto& zs = s2.solution.at("z");
    for (size_t j = 0; j < norm.size(); ++j) z.push_back(parse_decimal(zs.at(j).get<std::string>()));
    const slong cp = 1024;
    auto p_ball = [&](arb_t out, int i, const arb_t yb) {
        arb_zero(out);
        Arb pm, e, zc;
        for (size_t j = 0; j < P.vars.size(); ++j) {
            if (z[j].is_zero()) continue;
            P.Pm(pm.x, P.vars[j].first, yb);
            P.entry(e.x, P.vars[j].first, i, P.vars[j].second);
            arb_set_fmpq(zc.x, z[j].get(), cp);
            arb_mul(e.x, e.x, zc.x, cp);
            arb_addmul(out, e.x, pm.x, cp);
        }
    };
    Arb v, yb;
    for (const auto& [i, n] : P.head(fixed, target)) {
        P.y(yb.x, i, n);
        p_ball(v.x, i, yb.x);
        if (!arb_is_positive(v.x)) {
            res.status = "unresolved";
            res.detail = "head (" + std::to_string(i) + "," + std::to_string(n) + ") not certified positive";
            res.seconds = secs();
            return res;
        }
    }
    for (int i = 0; i < P.d; ++i) {
        P.y(yb.x, i, P.H);
        std::vector<Arb> coeffs(static_cast<size_t>(P.D) + 1);
        for (size_t j = 0; j < P.vars.size(); ++j) {
            if (z[j].is_zero()) continue;
            Arb e, zc;
            P.entry(e.x, P.vars[j].first, i, P.vars[j].second);
            arb_set_fmpq(zc.x, z[j].get(), cp);
            arb_mul(e.x, e.x, zc.x, cp);
            std::vector<Arb> pm(P.P[static_cast<size_t>(P.vars[j].first)].size());
            for (size_t k2 = 0; k2 < pm.size(); ++k2) arb_set_fmpq(pm[k2].x, P.P[static_cast<size_t>(P.vars[j].first)][k2].get(), cp);
            const auto sh = P.shift(pm, yb.x, P.two_pi.x);
            for (size_t k2 = 0; k2 < sh.size(); ++k2) arb_addmul(coeffs[k2].x, e.x, sh[k2].x, cp);
        }
        std::vector<Fmpq> minor;
        for (const auto& cb : coeffs) {  // the exact lower end of each coefficient ball
            arf_t lo;
            arf_init(lo);
            arb_get_lbound_arf(lo, cb.x, cp);
            Fmpq q;
            arf_get_fmpq(q.get(), lo);
            arf_clear(lo);
            minor.push_back(q);
        }
        while (minor.size() > 1 && minor.back().is_zero()) minor.pop_back();
        if (!(fmpq_sgn(minor.front().get()) > 0) || !(fmpq_sgn(minor.back().get()) > 0) || sturm_positive_roots(minor) != 0) {
            res.status = "unresolved";
            res.detail = "tail of row " + std::to_string(i) + " not certified";
            res.seconds = secs();
            return res;
        }
    }
    auto alpha = [&](arb_t out, int i, int n) {
        Arb yy, ex;
        P.y(yy.x, i, n);
        p_ball(out, i, yy.x);
        arb_neg(ex.x, yy.x);
        arb_exp(ex.x, ex.x, cp);
        arb_mul(out, out, ex.x, cp);
        arb_mul(out, out, P.w[static_cast<size_t>(i)].x, cp);
    };
    Arb aphi, y0, y1, e0, e2, pa, pb, at, tmp;
    P.y(y0.x, 0, 0);
    arb_add(y1.x, y0.x, P.two_pi.x, cp);
    p_ball(pa.x, 0, y0.x);
    p_ball(pb.x, 0, y1.x);
    arb_neg(e2.x, P.two_pi.x);
    arb_exp(e2.x, e2.x, cp);
    arb_mul(pb.x, pb.x, e2.x, cp);
    arb_sub(aphi.x, pa.x, pb.x, cp);
    arb_neg(e0.x, y0.x);
    arb_exp(e0.x, e0.x, cp);
    arb_mul(aphi.x, aphi.x, e0.x, cp);
    auto addv = [&](Coord c, long val) {
        if (!val) return;
        alpha(tmp.x, c.first, c.second);
        arb_addmul_si(aphi.x, tmp.x, val, cp);
    };
    for (const auto& [c, val] : fixed) addv(c, val);
    for (const auto& [c, val] : lower)
        if (c != target && !fixed.count(c)) addv(c, val);
    alpha(at.x, target.first, target.second);
    long claim;
    if (sigma > 0) {
        if (!arb_is_positive(at.x)) {
            res.status = "unresolved";
            res.detail = "alpha(F_t) not positive";
            res.seconds = secs();
            return res;
        }
        arb_div(tmp.x, aphi.x, at.x, cp);
        arb_neg(tmp.x, tmp.x);
        arf_t up;
        arf_init(up);
        arb_get_ubound_arf(up, tmp.x, cp);
        Fmpq q;
        arf_get_fmpq(q.get(), up);
        arf_clear(up);
        Fmpz fl;
        fmpz_fdiv_q(fl.get(), fmpq_numref(q.get()), fmpq_denref(q.get()));
        claim = fmpz_get_si(fl.get());
    } else {
        if (!arb_is_negative(at.x)) {
            res.status = "unresolved";
            res.detail = "alpha(F_t) not negative";
            res.seconds = secs();
            return res;
        }
        arb_neg(at.x, at.x);
        arb_div(tmp.x, aphi.x, at.x, cp);
        arf_t lo;
        arf_init(lo);
        arb_get_lbound_arf(lo, tmp.x, cp);
        Fmpq q;
        arf_get_fmpq(q.get(), lo);
        arf_clear(lo);
        Fmpz ce;
        fmpz_cdiv_q(ce.get(), fmpq_numref(q.get()), fmpq_denref(q.get()));
        claim = fmpz_get_si(ce.get());
    }
    res.status = "verified";
    res.claim = claim;
    if (claim != k) res.detail = "certified claim " + std::to_string(claim) + ", phase-1 integer " + std::to_string(k);
    res.seconds = secs();
    return res;
}

}  // namespace voa::sdp
