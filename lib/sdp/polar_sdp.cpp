#include "sdp/polar_sdp.hpp"

#include <algorithm>
#include <cmath>

#include "sdp/functional.hpp"

namespace voa::sdp {

using nlohmann::json;

namespace {

const char* kOptimal = "found primal-dual optimal solution";
const char* kMaxCompl = "maxComplementarity exceeded";

double num(const json& sol, const char* k) {
    if (!sol.contains(k)) return 0;
    const auto& v = sol.at(k);
    return v.is_string() ? std::strtod(v.get<std::string>().c_str(), nullptr) : v.get<double>();
}

bool cholesky_error(const std::string& e) {
    return e.find("compute_Q") != std::string::npos || e.find("Cholesky") != std::string::npos || e.find("HPD") != std::string::npos;
}

json confirm_overrides() {  // SDPB's own start and step (CONFIRM_FIELDS, char_sdp.py:809)
    return {{"initial_matrix_scale_primal", "1e20"}, {"initial_matrix_scale_dual", "1e20"}, {"step_length_reduction", "0.7"}};
}

}  // namespace

json polar_solver_options(size_t precision, const json& overrides) {
    json o = {{"precision", precision}, {"duality_gap_threshold", "1e-20"}, {"primal_error_threshold", "1e-20"},
              {"dual_error_threshold", "1e-20"}, {"max_iterations", 1000}, {"initial_matrix_scale_primal", "1e15"},
              {"initial_matrix_scale_dual", "1e15"}, {"step_length_reduction", "0.8"}, {"fast_step_length", true}};
    for (auto it = overrides.begin(); it != overrides.end(); ++it) o[it.key()] = it.value();
    return o;
}

json Interval::to_json() const {
    return {{"l", l}, {"u", u ? json(*u) : json()}, {"certificate", certificate}, {"L", L ? json(*L) : json()},
            {"U", U ? json(*U) : json()}, {"eps", eps}, {"lower_skipped", lower_skipped}};
}

PolarSdp::PolarSdp(const vvmf::ReducedData& R, const std::vector<Coord>& window, const PolarSdpOptions& opt)
    : p_(new RhProblem(R, opt.M, 0)), opt_(opt), window_(window) {
    top_.assign(static_cast<size_t>(R.d()), -1);
    for (const auto& [i, n] : window) top_[static_cast<size_t>(i)] = std::max(top_[static_cast<size_t>(i)], n);
}
PolarSdp::~PolarSdp() { delete p_; }

SolveOutcome PolarSdp::timed(SdpbProcess& sdpb, const json& pmp, const json& opts, const char* kind) const {
    ++solves_;
    SolveOutcome s = sdpb.solve(pmp, opts, opt_.timeout_s);
    std::lock_guard<std::mutex> g(stats_mu_);
    auto& st = stats_[kind];
    ++st.n;
    st.seconds += s.seconds;
    if (s.ok && s.solution.contains("iterations") && s.solution.at("iterations").is_number()) st.iterations += s.solution.at("iterations").get<long>();
    return s;
}

std::map<std::string, SolveStats> PolarSdp::stats() const {
    std::lock_guard<std::mutex> g(stats_mu_);
    return stats_;
}

json PolarSdp::matrices(const Assignment& a, std::optional<Coord> target) const {
    const RhProblem& P = *p_;
    json mats = json::array();
    Arb yv, ex, base;
    auto scalar = [&](int i, int n) {
        P.y(yv.x, i, n);
        json polys = json::array();
        for (const auto& x : P.blk(i, yv.x)) polys.push_back(json::array({dec(x.x, P.prec)}));
        arb_neg(ex.x, yv.x);
        arb_exp(ex.x, ex.x, P.prec + 64);
        mats.push_back(block(polys, prefactor(dec(ex.x, P.prec), "1")));
    };
    arb_neg(base.x, P.two_pi.x);
    arb_exp(base.x, base.x, P.prec + 64);
    for (int i = 0; i < P.d; ++i) {
        const int top = top_[static_cast<size_t>(i)];
        for (int n = 0; n <= top; ++n) {
            const Coord c{i, n};
            if (c == Coord{0, 0} || a.count(c) || (target && c == *target)) continue;
            scalar(i, n);
        }
        for (int t = 0; t < opt_.hybrid_T; ++t) scalar(i, top + 1 + t);
        const int n0 = top + 1 + opt_.hybrid_T;
        P.y(yv.x, i, n0);
        json polys = json::array();
        Arb t2;
        for (const auto& [m, c] : P.vars) {
            Arb e;
            P.entry(e.x, m, i, c);
            std::vector<Arb> pm(P.P[static_cast<size_t>(m)].size());
            for (size_t k = 0; k < pm.size(); ++k) arb_set_fmpq(pm[k].x, P.P[static_cast<size_t>(m)][k].get(), P.prec + 64);
            const auto sh = P.shift(pm, yv.x, P.two_pi.x);
            json coeffs = json::array();
            for (size_t k = 0; k <= static_cast<size_t>(P.D); ++k) {
                if (k < sh.size()) {
                    arb_mul(t2.x, sh[k].x, e.x, P.prec + 64);
                    coeffs.push_back(dec(t2.x, P.prec));
                } else {
                    coeffs.push_back("0.0");
                }
            }
            polys.push_back(coeffs);
        }
        arb_neg(ex.x, yv.x);
        arb_exp(ex.x, ex.x, P.prec + 64);
        mats.push_back(block(polys, prefactor(dec(ex.x, P.prec), dec(base.x, P.prec))));
    }
    return mats;
}

json PolarSdp::bound_pmp(const Assignment& a, Coord target, int sigma) const {
    const RhProblem& P = *p_;
    std::map<Coord, long> fixed;
    for (const auto& [c, v] : a)
        if (c != Coord{0, 0}) fixed[c] = v;
    const auto phi = P.phi(fixed, {}, target);
    auto norm = P.alpha_generic(target.first, target.second);
    json o = json::array(), nm = json::array();
    for (const auto& x : phi) o.push_back(dec(x.x, P.prec));
    for (auto& x : norm) {
        if (sigma < 0) arb_neg(x.x, x.x);
        nm.push_back(dec(x.x, P.prec));
    }
    return {{"objective", o}, {"normalization", nm}, {"matrices", matrices(a, target)}};
}

json PolarSdp::exclusion_pmp(const Assignment& a) const {
    const RhProblem& P = *p_;
    std::map<Coord, long> fixed;
    for (const auto& [c, v] : a)
        if (c != Coord{0, 0}) fixed[c] = v;
    const auto phi = P.phi(fixed, {}, Coord{-1, -1});
    json o = json::array(), nm = json::array();
    for (const auto& x : phi) {
        o.push_back("0");
        nm.push_back(dec(x.x, P.prec));
    }
    return {{"objective", o}, {"normalization", nm}, {"matrices", matrices(a, std::nullopt)}};
}

BoundResult PolarSdp::bound(SdpbProcess& sdpb, const Assignment& a, Coord target, int sigma) const {
    const json pmp = bound_pmp(a, target, sigma);
    json opts = polar_solver_options(opt_.precision, opt_.solver);
    auto classify = [&](const SolveOutcome& s, BoundResult& r) {
        if (s.death != Death::none) {
            r.outcome = BoundOutcome::resource;
            r.death = s;
            return;
        }
        if (!s.ok) {
            // Python original: a Cholesky failure is a certificate; any other SDPB error crashes the run (here: undecided)
            r.outcome = cholesky_error(s.error) ? BoundOutcome::certificate : BoundOutcome::undecided;
            return;
        }
        const std::string tr = s.solution.value("terminate_reason", "");
        const double pobj = num(s.solution, "primal_objective"), dobj = num(s.solution, "dual_objective");
        r.gap = std::abs(pobj - dobj);
        if (tr == kOptimal) {
            r.outcome = BoundOutcome::optimal;
            r.value = sigma > 0 ? -dobj : dobj;
        } else if (tr == kMaxCompl && num(s.solution, "dual_error") < opt_.cert_dual_error) {
            r.outcome = BoundOutcome::certificate;
        } else if (tr == kMaxCompl && num(s.solution, "primal_error") < opt_.unc_primal_error) {
            r.outcome = BoundOutcome::unconstrained;
        } else {
            r.outcome = BoundOutcome::undecided;
        }
    };
    BoundResult r;
    classify(timed(sdpb, pmp, opts, "bound"), r);
    r.first = r.outcome == BoundOutcome::certificate ? "certificate" : "";
    if (r.outcome == BoundOutcome::certificate && opt_.confirm_certificates) {
        json o2 = opts;
        for (auto it = confirm_overrides().begin(); it != confirm_overrides().end(); ++it) o2[it.key()] = it.value();
        BoundResult c2;
        classify(timed(sdpb, pmp, o2, "confirm"), c2);
        c2.first = "certificate";
        c2.confirmation = c2.outcome == BoundOutcome::certificate ? "upheld"
                          : (c2.outcome == BoundOutcome::optimal || c2.outcome == BoundOutcome::unconstrained) ? "false_certificate"
                                                                                                             : "unconfirmed";
        return c2;  // the second outcome is final
    }
    return r;
}

Interval PolarSdp::interval(SdpbProcess& sdpb, const Assignment& a, Coord target, long known_l, std::optional<long> known_u) const {
    Interval iv;
    const long l_known = std::max(0L, known_l);
    iv.upper = bound(sdpb, a, target, +1);
    if (iv.upper.outcome == BoundOutcome::resource) {
        iv.resource = true;
        iv.death = iv.upper.death;
        return iv;
    }
    bool need_lower;
    if (iv.upper.outcome == BoundOutcome::certificate) need_lower = false;
    else if (iv.upper.outcome != BoundOutcome::optimal) need_lower = true;
    else {
        const double eps_u = std::max(opt_.eps_floor, opt_.eps_factor * iv.upper.gap);
        need_lower = static_cast<long>(std::floor(iv.upper.value + eps_u)) > l_known;
    }
    if (need_lower) {
        iv.lower = bound(sdpb, a, target, -1);
        if (iv.lower.outcome == BoundOutcome::resource) {
            iv.resource = true;
            iv.death = iv.lower.death;
            return iv;
        }
    } else if (iv.upper.outcome != BoundOutcome::certificate) {
        iv.lower_skipped = true;
    }
    // finish_interval (char_sdp.py:771)
    if (iv.upper.outcome == BoundOutcome::certificate || (need_lower && iv.lower.outcome == BoundOutcome::certificate)) {
        iv.certificate = true;
        iv.l = 1;
        iv.u = 0;
        return iv;
    }
    double eps = opt_.eps_floor;
    if (iv.upper.outcome == BoundOutcome::optimal) {
        iv.U = iv.upper.value;
        eps = std::max(eps, opt_.eps_factor * iv.upper.gap);
    }
    if (need_lower && iv.lower.outcome == BoundOutcome::optimal) {
        iv.L = iv.lower.value;
        eps = std::max(eps, opt_.eps_factor * iv.lower.gap);
    }
    iv.eps = eps;
    iv.l = iv.L ? std::max(0L, static_cast<long>(std::ceil(*iv.L - eps))) : 0;
    if (iv.U) iv.u = static_cast<long>(std::floor(*iv.U + eps));
    iv.l = std::max(iv.l, l_known);
    if (known_u) iv.u = iv.u ? std::min(*iv.u, *known_u) : *known_u;
    return iv;
}

ExclusionOutcome PolarSdp::exclusion(SdpbProcess& sdpb, const Assignment& a, SolveOutcome* death) const {
    const json pmp = exclusion_pmp(a);
    json opts = polar_solver_options(opt_.precision, opt_.solver);
    opts["find_primal_feasible"] = true;
    opts["find_dual_feasible"] = true;
    auto classify = [&](const SolveOutcome& s) {
        if (s.death != Death::none) {
            if (death) *death = s;
            return ExclusionOutcome::resource;
        }
        if (!s.ok) return ExclusionOutcome::undecided;
        const std::string tr = s.solution.value("terminate_reason", "");
        if (tr == "found dual feasible solution" || tr == "dual feasible jump detected" || tr == kOptimal) return ExclusionOutcome::excluded;
        if (tr == "found primal feasible solution" || tr == "primal feasible jump detected") return ExclusionOutcome::not_excluded;
        return ExclusionOutcome::undecided;
    };
    ExclusionOutcome r = classify(timed(sdpb, pmp, opts, "exclusion"));
    if (r == ExclusionOutcome::excluded && opt_.confirm_certificates) {
        json o2 = opts;
        for (auto it = confirm_overrides().begin(); it != confirm_overrides().end(); ++it) o2[it.key()] = it.value();
        r = classify(timed(sdpb, pmp, o2, "exclusion_confirm"));
    }
    return r;
}

}  // namespace voa::sdp
