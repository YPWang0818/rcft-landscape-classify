#include "rh/rh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <mutex>
#include <random>
#include <set>
#include <thread>

#include "lp/lp.hpp"

namespace voa::rh {

using core::Fmpq;
using core::Fmpz;
using nlohmann::json;

// ---------------------------------------------------------------- the certified box
json BoxState::to_json() const {
    json b = json::array(), r = json::array(), a = json::array();
    for (const auto& [k, v] : box) b.push_back({k.first, k.second, v.first, v.second ? json(*v.second) : json()});
    for (const auto& [ks, i] : rung) r.push_back({ks.first.first, ks.first.second, ks.second, i});
    for (const auto& ks : active) a.push_back({ks.first.first, ks.first.second, ks.second});
    return {{"box", b}, {"rung", r}, {"active", a}, {"started", started}};
}

BoxState BoxState::from_json(const json& j) {
    BoxState s;
    for (const auto& x : j.at("box"))
        s.box[{x[0].get<int>(), x[1].get<int>()}] = {x[2].get<long>(), x[3].is_null() ? std::nullopt : std::optional<long>(x[3].get<long>())};
    for (const auto& x : j.at("rung")) s.rung[{{x[0].get<int>(), x[1].get<int>()}, x[2].get<std::string>()}] = x[3].get<size_t>();
    for (const auto& x : j.at("active")) s.active.push_back({{x[0].get<int>(), x[1].get<int>()}, x[2].get<std::string>()});
    s.started = j.at("started").get<bool>();
    return s;
}

BoxResult certified_box(const vvmf::ReducedData& R, const std::vector<Coord>& coords, const Box& start, const BoxOptions& opt) {
    BoxState st;
    st.box = start;
    return certified_box(R, coords, st, opt, [&](const BoxState&) { return !(opt.stop && opt.stop->load()); });
}

BoxResult certified_box(const vvmf::ReducedData& R, const std::vector<Coord>& coords, BoxState& state, const BoxOptions& opt,
                        const std::function<bool(const BoxState&)>& on_round) {
    BoxResult out;
    const auto& ladder = sdp::rh_ladder();
    if (!state.started) {
        Box dom;
        for (const auto& k : coords) dom[k] = {0, std::nullopt};
        for (const auto& [k, v] : state.box) dom[k] = v;
        state.box = dom;
        state.rung.clear();
        state.active.clear();
        for (const auto& k : coords)
            for (const char* s : {"upper", "lower"}) {
                state.rung[{k, s}] = 0;
                if (!(dom[k].second && *dom[k].second == dom[k].first)) state.active.push_back({k, s});
            }
        state.started = true;
    }
    Box& dom = state.box;
    auto& rung = state.rung;
    std::set<std::pair<Coord, std::string>> active(state.active.begin(), state.active.end());
    auto log = [&](const std::string& m) {
        if (opt.log) opt.log(m);
    };
    while (!active.empty()) {
        if (opt.stop && opt.stop->load()) {
            out.box = dom;
            out.status = "stopped";
            return out;
        }
        std::map<Coord, long> fixed, lower;
        for (const auto& [k, v] : dom) {
            if (v.second && *v.second == v.first) fixed[k] = v.first;
            else if (v.first) lower[k] = v.first;
        }
        const std::vector<std::pair<Coord, std::string>> tasks(active.begin(), active.end());
        std::vector<sdp::WindowResult> results(tasks.size());
        std::atomic<size_t> next{0};
        std::vector<std::thread> pool;
        const int nthreads = std::max(1, std::min<int>(opt.jobs, static_cast<int>(tasks.size())));
        for (int w = 0; w < nthreads; ++w)
            pool.emplace_back([&] {
                sdp::SdpbProcessOptions po;
                po.executable = opt.sdpb;
                po.precision = static_cast<size_t>(R.prec);
                sdp::SdpbProcess proc(po);
                std::map<size_t, std::unique_ptr<sdp::RhWindows>> problems;  // per rung, in this thread
                for (size_t i = next++; i < tasks.size(); i = next++) {
                    const size_t ru = rung[tasks[i]];
                    if (!problems.count(ru)) problems[ru] = std::make_unique<sdp::RhWindows>(R, ladder[ru]);
                    results[i] = problems[ru]->window(proc, fixed, lower, tasks[i].first, tasks[i].second, opt.window_timeout_s);
                }
            });
        for (auto& t : pool) t.join();
        std::set<std::pair<Coord, std::string>> gained;
        for (size_t i = 0; i < tasks.size(); ++i) {
            const auto& r = results[i];
            json rec = r.to_json();
            rec["rung"] = {ladder[rung[tasks[i]]].D, ladder[rung[tasks[i]]].H};
            json fj = json::array(), lj = json::array();
            for (const auto& [k, v] : fixed) fj.push_back({k.first, k.second, v});
            for (const auto& [k, v] : lower) lj.push_back({k.first, k.second, v});
            rec["node"] = {{"fixed", fj}, {"lower", lj}};
            out.windows.push_back(rec);
            log("window (" + std::to_string(r.target.first) + "," + std::to_string(r.target.second) + ") " + r.side + " rung " +
                rec["rung"].dump() + ": " + r.status + " claim " + std::to_string(r.claim) + " " + std::to_string(static_cast<long>(r.seconds)) + "s " + r.detail);
            if (r.status == "resource") {
                out.box = dom;
                out.status = "resource";
                out.death = r.death;
                return out;
            }
            if (r.status != "verified") continue;
            auto& [lo, hi] = dom[r.target];
            if (r.side == "upper" && (!hi || r.claim < *hi)) {
                hi = r.claim;
                gained.insert(tasks[i]);
            }
            if (r.side == "lower" && r.claim > lo) {
                lo = r.claim;
                gained.insert(tasks[i]);
            }
        }
        std::set<std::pair<Coord, std::string>> nw;
        for (const auto& ks : active) {
            const auto& [lo, hi] = dom[ks.first];
            if (hi && lo > *hi) {
                out.box = dom;
                out.status = "empty";
                return out;
            }
            if (hi && lo == *hi) continue;
            if (gained.count(ks) && rung[ks] + 1 < ladder.size()) {
                ++rung[ks];
                nw.insert(ks);
            }
        }
        active = std::move(nw);
        state.active.assign(active.begin(), active.end());
        std::string b = "box:";
        for (const auto& [k, v] : dom)
            b += " (" + std::to_string(k.first) + "," + std::to_string(k.second) + "): [" + std::to_string(v.first) + ", " +
                 (v.second ? std::to_string(*v.second) : std::string("inf")) + "]";
        log(b);
        if (!active.empty() && !on_round(state)) {
            out.box = dom;
            out.status = "stopped";
            return out;
        }
    }
    out.box = dom;
    out.status = "ok";
    return out;
}

// ---------------------------------------------------------------- the exact presolve
Presolve presolve(const vvmf::CharacterSpace& cs) {
    Presolve out;
    const size_t na = cs.coords.size();
    std::vector<std::vector<Fmpq>> A;  // rows [C | c0]
    for (size_t k = 0; k < cs.C.size(); ++k) {
        std::vector<Fmpq> r(cs.C[k].begin(), cs.C[k].end());
        r.push_back(cs.c0[k]);
        A.push_back(std::move(r));
    }
    // reduced row echelon form over Q
    size_t row = 0;
    for (size_t col = 0; col < na && row < A.size(); ++col) {
        size_t piv = row;
        while (piv < A.size() && A[piv][col].is_zero()) ++piv;
        if (piv == A.size()) continue;
        std::swap(A[row], A[piv]);
        const Fmpq inv = Fmpq(1) / A[row][col];
        for (auto& x : A[row]) x = x * inv;
        for (size_t r = 0; r < A.size(); ++r) {
            if (r == row || A[r][col].is_zero()) continue;
            const Fmpq f = A[r][col];
            for (size_t j = 0; j <= na; ++j) A[r][j] = A[r][j] - f * A[row][j];
        }
        ++row;
    }
    for (const auto& r : A) {
        size_t nz = 0, at = 0;
        for (size_t j = 0; j < na; ++j)
            if (!r[j].is_zero()) ++nz, at = j;
        if (nz == 0) {
            if (!r[na].is_zero()) {
                out.status = "empty";
                out.reason = "the constraints are inconsistent (0 = " + r[na].str() + ")";
                return out;
            }
            continue;
        }
        if (nz > 1) continue;  // a relation between free coordinates: the selection imposes it
        const Fmpq v = Fmpq(0) - r[na];
        const auto& k = cs.coords[at];
        const std::string name = "a(" + std::to_string(k.first) + "," + std::to_string(k.second) + ")";
        if (!fmpz_is_one(fmpq_denref(v.get())) || fmpq_sgn(v.get()) < 0 || !fmpz_fits_si(fmpq_numref(v.get()))) {
            out.status = "empty";
            out.reason = "the constraints fix " + name + " = " + v.str() + ", not a non-negative integer";
            return out;
        }
        const long x = fmpz_get_si(fmpq_numref(v.get()));
        out.fixed[k] = {x, x};
    }
    return out;
}

bool apply_presolve(const Presolve& pre, BoxState& state) {
    for (const auto& [k, v] : pre.fixed) {
        auto it = state.box.find(k);
        if (it != state.box.end()) {
            const auto& [lo, hi] = it->second;
            if (v.first < lo || (hi && v.first > *hi)) return false;
        }
        state.box[k] = v;
        std::erase_if(state.active, [&](const auto& ks) { return ks.first == k; });
    }
    return true;
}

// ---------------------------------------------------------------- the exact selection
namespace {

struct Affine {  // const + Σ coeff_i a_i
    Fmpq c0;
    std::vector<Fmpq> c;
};

// state counts of row j at levels 0..L as affine forms in the coordinates a
std::vector<std::vector<Affine>> state_forms(const vvmf::CharacterSpace& cs, int L) {
    const size_t na = cs.coords.size();
    std::vector<std::vector<Affine>> out(static_cast<size_t>(cs.d()));
    for (int j = 0; j < cs.d(); ++j)
        for (int t = 0; t <= L; ++t) {
            const auto f = cs.coef_form(j, static_cast<int>(cs.s[static_cast<size_t>(j)]) + t);
            Affine a;
            a.c.assign(na, Fmpq(0));
            for (size_t k = 0; k < f.size(); ++k) {
                if (f[k].is_zero()) continue;
                a.c0 = a.c0 + f[k] * cs.p0[k];
                for (size_t i = 0; i < na; ++i)
                    if (!cs.M[k][i].is_zero()) a.c[i] = a.c[i] + f[k] * cs.M[k][i];
            }
            out[static_cast<size_t>(j)].push_back(std::move(a));
        }
    return out;
}

// Virasoro multiplicities of a row as affine forms (the transform is linear)
std::vector<Affine> vir_forms(const std::vector<Affine>& states, bool vacuum, size_t na) {
    const int N = static_cast<int>(states.size()) - 1;
    std::vector<Affine> out(states.size());
    auto apply = [&](const std::function<Fmpq(const Affine&)>& get, const std::function<void(Affine&, const Fmpq&)>& set) {
        vvmf::QVec v;
        for (const auto& s : states) v.push_back(get(s));
        const auto m = vvmf::virasoro_multiplicities(v, vacuum);
        for (int t = 0; t <= N; ++t) set(out[static_cast<size_t>(t)], m[static_cast<size_t>(t)]);
    };
    for (auto& o : out) o.c.assign(na, Fmpq(0));
    apply([](const Affine& a) { return a.c0; }, [](Affine& o, const Fmpq& x) { o.c0 = x; });
    for (size_t i = 0; i < na; ++i)
        apply([i](const Affine& a) { return a.c[i]; }, [i](Affine& o, const Fmpq& x) { o.c[i] = x; });
    return out;
}

Fmpq eval(const Affine& f, const std::vector<long>& a) {
    Fmpq v = f.c0;
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] && !f.c[i].is_zero()) v = v + f.c[i] * Fmpq(a[i]);
    return v;
}


}  // namespace

struct ExactCheck::Impl {
    const vvmf::CharacterSpace& cs;
    const std::vector<catalogue::Partner>& partners;
    catalogue::GlueTarget shape;
    int depth, glue_depth;
    size_t na;
    int d;
    std::vector<std::vector<Affine>> states, vir;
    // the same tests as integer forms (n0 + Σ n_i a_i) / den, den > 0: kind 0 must vanish (the constraints),
    // kind 1 must be a non-negative integer (multiplicities, then state counts)
    struct IntForm {
        Fmpz n0, den;
        std::vector<Fmpz> n;
        int kind;
    };
    std::vector<IntForm> forms;
    mutable size_t last_fail = 0;  // the test that failed last is tried first: most leaves fail the same one
    mutable long n_positive = 0;   // points passing the forms (before gluing)
    mutable double glue_seconds = 0;
};

namespace {
ExactCheck::Impl::IntForm int_form(const Fmpq& c0, const std::vector<Fmpq>& c, int kind) {
    ExactCheck::Impl::IntForm f;
    f.kind = kind;
    fmpz_one(f.den.get());
    fmpz_lcm(f.den.get(), f.den.get(), fmpq_denref(c0.get()));
    for (const auto& x : c) fmpz_lcm(f.den.get(), f.den.get(), fmpq_denref(x.get()));
    auto num = [&](const Fmpq& x) {  // x * den, an integer
        Fmpz r;
        fmpz_divexact(r.get(), f.den.get(), fmpq_denref(x.get()));
        fmpz_mul(r.get(), r.get(), fmpq_numref(x.get()));
        return r;
    };
    f.n0 = num(c0);
    for (const auto& x : c) f.n.push_back(num(x));
    return f;
}
}  // namespace

ExactCheck::ExactCheck(const vvmf::CharacterSpace& cs, const std::vector<catalogue::Partner>& partners,
                       const catalogue::GlueTarget& shape, int depth, int glue_depth)
    : impl_(new Impl{cs, partners, shape, depth, glue_depth, cs.coords.size(), cs.d(), {}, {}, {}, 0}) {
    impl_->states = state_forms(cs, depth);
    impl_->vir.resize(static_cast<size_t>(impl_->d));
    for (int j = 0; j < impl_->d; ++j)
        impl_->vir[static_cast<size_t>(j)] = vir_forms(impl_->states[static_cast<size_t>(j)], j == 0, impl_->na);
    for (size_t k = 0; k < cs.C.size(); ++k) impl_->forms.push_back(int_form(cs.c0[k], cs.C[k], 0));
    for (const auto& row : impl_->vir)
        for (const auto& f : row) impl_->forms.push_back(int_form(f.c0, f.c, 1));
    for (const auto& row : impl_->states)
        for (const auto& f : row) impl_->forms.push_back(int_form(f.c0, f.c, 1));
}
ExactCheck::~ExactCheck() { delete impl_; }

bool ExactCheck::operator()(const std::vector<long>& a) const {
    const Impl& I = *impl_;
    const size_t nf = I.forms.size();
    Fmpz acc;
    for (size_t t = 0; t < nf; ++t) {
        const size_t q = (I.last_fail + t) % nf;
        const auto& f = I.forms[q];
        fmpz_set(acc.get(), f.n0.get());
        for (size_t i = 0; i < I.na; ++i) fmpz_addmul_si(acc.get(), f.n[i].get(), a[i]);
        const bool ok = f.kind == 0 ? fmpz_is_zero(acc.get()) : fmpz_sgn(acc.get()) >= 0 && fmpz_divisible(acc.get(), f.den.get());
        if (!ok) {
            I.last_fail = q;
            return false;
        }
    }
    ++I.n_positive;
    if (I.partners.empty()) return true;
    const auto tg = std::chrono::steady_clock::now();
    struct Clock {
        double& s;
        std::chrono::steady_clock::time_point t;
        ~Clock() { s += std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); }
    } clock{I.glue_seconds, tg};
    catalogue::GlueTarget T = I.shape;
    T.rows.assign(static_cast<size_t>(I.d), {});
    for (int j = 0; j < I.d; ++j)
        for (int t = 0; t <= I.glue_depth && t <= I.depth; ++t) {
            const Fmpq v = eval(I.states[static_cast<size_t>(j)][static_cast<size_t>(t)], a);
            T.rows[static_cast<size_t>(j)].push_back(Fmpz(fmpq_numref(v.get())));
        }
    for (const auto& p : I.partners)
        if (catalogue::glue(T, p) != catalogue::GlueStatus::glue) return false;
    return true;
}

Selection select(const vvmf::CharacterSpace& cs, const Box& box, const std::vector<catalogue::Partner>& partners,
                 const catalogue::GlueTarget& shape, const SelectOptions& opt) {
    const auto t0 = std::chrono::steady_clock::now();
    auto secs = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    Selection sel;
    const size_t na = cs.coords.size();
    const int d = cs.d();
    const ExactCheck exact_ok(cs, partners, shape, opt.depth, opt.glue_depth);
    const auto& vir = exact_ok.impl().vir;
    auto accept = [&](const std::vector<long>& a) {
        ++sel.n_points;
        if (opt.on_point) opt.on_point(a);
        if (opt.keep_points) sel.points.push_back(a);
    };
    if (na == 0) {
        if (opt.resume.empty() && exact_ok({})) accept({});
        sel.seconds = secs();
        return sel;
    }
    // the float LP: multiplicities >= 0 (rows scaled), the constraints C a + c0 = 0, the box as column bounds
    std::vector<std::vector<double>> A;
    std::vector<double> lo, hi;
    for (int j = 0; j < d; ++j)
        for (const auto& f : vir[static_cast<size_t>(j)]) {
            std::vector<double> row(na);
            double sc = std::max(1.0, std::abs(fmpq_get_d(f.c0.get())));
            for (size_t i = 0; i < na; ++i) sc = std::max(sc, std::abs(fmpq_get_d(f.c[i].get())));
            for (size_t i = 0; i < na; ++i) row[i] = fmpq_get_d(f.c[i].get()) / sc;
            A.push_back(row);
            lo.push_back(-fmpq_get_d(f.c0.get()) / sc - 1e-9);
            hi.push_back(1e30);
        }
    for (size_t k = 0; k < cs.C.size(); ++k) {
        std::vector<double> row(na);
        for (size_t i = 0; i < na; ++i) row[i] = fmpq_get_d(cs.C[k][i].get());
        A.push_back(row);
        lo.push_back(-fmpq_get_d(cs.c0[k].get()) - 1e-9);
        hi.push_back(-fmpq_get_d(cs.c0[k].get()) + 1e-9);
    }
    std::vector<std::pair<long, long>> bx(na);
    for (size_t i = 0; i < na; ++i) {
        const auto it = box.find(cs.coords[i]);
        if (it == box.end() || !it->second.second) throw std::invalid_argument("select: the box does not bound every coordinate");
        bx[i] = {it->second.first, *it->second.second};
    }
    // A coordinate the constraints determine from the earlier ones (in the enumeration order) is computed exactly,
    // not bounded by two LPs: reduce [C | c0] from the right, so the row of pivot m involves only coordinates < m:
    //   a_m = -(r0 + Σ_{i<m} r_i a_i)
    std::vector<std::optional<std::vector<Fmpq>>> det(na);  // det[m] = (r_0..r_{m-1}, r0)
    {
        std::vector<std::vector<Fmpq>> M;
        for (size_t k = 0; k < cs.C.size(); ++k) {
            std::vector<Fmpq> r(cs.C[k].begin(), cs.C[k].end());
            r.push_back(cs.c0[k]);
            M.push_back(std::move(r));
        }
        std::vector<bool> used(M.size(), false);
        std::vector<long> pivot_row(na, -1);
        for (size_t col = na; col-- > 0;) {
            size_t piv = 0;
            while (piv < M.size() && (used[piv] || M[piv][col].is_zero())) ++piv;
            if (piv == M.size()) continue;
            used[piv] = true;
            pivot_row[col] = static_cast<long>(piv);
            const Fmpq inv = Fmpq(1) / M[piv][col];
            for (auto& x : M[piv]) x = x * inv;
            for (size_t r = 0; r < M.size(); ++r) {
                if (r == piv || M[r][col].is_zero()) continue;
                const Fmpq f = M[r][col];
                for (size_t j = 0; j <= na; ++j) M[r][j] = M[r][j] - f * M[piv][j];
            }
        }
        for (size_t m = 0; m < na; ++m) {
            if (pivot_row[m] < 0) continue;
            const auto& r = M[static_cast<size_t>(pivot_row[m])];
            std::vector<Fmpq> v(r.begin(), r.begin() + static_cast<long>(m));
            v.push_back(r[na]);
            det[m] = std::move(v);
        }
    }
    // the exact value of a determined coordinate; false: not an integer in the box (no child)
    auto det_value = [&](const std::vector<long>& fixed, long& v) {
        const size_t m = fixed.size();
        const auto& r = *det[m];
        Fmpq x = r[m];
        for (size_t i = 0; i < m; ++i) x = x + r[i] * Fmpq(fixed[i]);
        x = Fmpq(0) - x;
        if (!fmpz_is_one(fmpq_denref(x.get())) || !fmpz_fits_si(fmpq_numref(x.get()))) return false;
        v = fmpz_get_si(fmpq_numref(x.get()));
        return bx[m].first <= v && v <= bx[m].second;
    };
    lp::FloatLp flp(A, lo, hi, na);  // one model, warm-started from solve to solve
    // the LP range of coordinate k given the first k coordinates; false: pruned
    auto lp_range = [&](const std::vector<long>& fixed, long& a0, long& a1) {
        const size_t k = fixed.size();
        if (det[k]) {
            if (!det_value(fixed, a0)) return false;
            a1 = a0;
            return true;
        }
        const auto tl = std::chrono::steady_clock::now();
        struct Clock {
            Selection& s;
            std::chrono::steady_clock::time_point t;
            ~Clock() { s.lp_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); }
        } clock{sel, tl};
        std::vector<double> clo(na), chi(na);
        for (size_t i = 0; i < na; ++i) {
            clo[i] = i < k ? static_cast<double>(fixed[i]) : static_cast<double>(bx[i].first);
            chi[i] = i < k ? static_cast<double>(fixed[i]) : static_cast<double>(bx[i].second);
        }
        double rlo = 0, rhi = 0;
        for (int sgn : {1, -1}) {
            std::vector<double> cost(na, 0.0);
            cost[k] = 1.0;
            const auto r = flp.solve(clo, chi, cost, sgn < 0);
            ++sel.lp_solves;
            if (r.status == lp::FloatLpResult::Status::infeasible) return false;
            if (r.status != lp::FloatLpResult::Status::optimal) {
                rlo = static_cast<double>(bx[k].first);
                rhi = static_cast<double>(bx[k].second);
                break;
            }
            (sgn > 0 ? rlo : rhi) = r.x[k];
        }
        a0 = std::max(bx[k].first, static_cast<long>(std::ceil(rlo - 1e-6)));
        a1 = std::min(bx[k].second, static_cast<long>(std::floor(rhi + 1e-6)));
        return a0 <= a1;
    };
    if (opt.estimate_dives > 0) {  // Knuth's estimator: E[prod of branchings] = the number of leaves
        std::mt19937_64 rng(opt.estimate_seed);
        double sum_n = 0, sum_l = 0, sum_l2 = 0, sum_acc = 0, sum_before = 0;
        for (long dive = 0; dive < opt.estimate_dives; ++dive) {
            std::vector<long> fixed;
            double w = 1, nodes = 1;
            for (size_t k = 0; k < na; ++k) {
                long a0, a1;
                if (!lp_range(fixed, a0, a1)) {
                    w = 0;
                    break;
                }
                w *= static_cast<double>(a1 - a0 + 1);
                if (k + 1 < na) nodes += w;
                fixed.push_back(std::uniform_int_distribution<long>(a0, a1)(rng));
            }
            if (w > 0) {
                if (exact_ok(fixed)) sum_acc += w;
                if (!opt.resume.empty() && std::lexicographical_compare(fixed.begin(), fixed.end(), opt.resume.begin(), opt.resume.end()))
                    sum_before += w;
            }
            sum_n += nodes;
            sum_l += w;
            sum_l2 += w * w;
        }
        const double n = static_cast<double>(opt.estimate_dives);
        sel.est_nodes = sum_n / n;
        sel.est_leaves = sum_l / n;
        sel.est_accepted = sum_acc / n;
        sel.est_before_resume = sum_l > 0 ? sum_before / sum_l : 0;
        const double var = std::max(0.0, sum_l2 / n - sel.est_leaves * sel.est_leaves);
        sel.est_leaves_rel_err = sel.est_leaves > 0 ? std::sqrt(var / n) / sel.est_leaves : 0;
        sel.complete = false;
        sel.stopped = "estimate";
        sel.seconds = secs();
        return sel;
    }
    long last_log = 0;
    bool resuming = !opt.resume.empty();
    std::function<void(std::vector<long>&)> rec = [&](std::vector<long>& fixed) {
        if (!sel.complete) return;
        if (resuming && fixed.size() >= opt.resume.size()) resuming = false;  // the resume prefix is reached
        if (opt.should_stop && opt.should_stop()) {
            sel.complete = false;
            sel.stopped = "stopped";
            sel.next = fixed;
            return;
        }
        if (sel.n_points >= opt.cap) {
            sel.complete = false;
            sel.stopped = "cap";
            sel.next = fixed;
            return;
        }
        if (opt.time_limit_s > 0 && secs() > opt.time_limit_s) {
            sel.complete = false;
            sel.stopped = "time limit";
            return;
        }
        ++sel.lp_nodes;
        if (opt.log && static_cast<long>(secs()) / 60 > last_log) {
            last_log = static_cast<long>(secs()) / 60;
            opt.log(std::to_string(sel.lp_nodes) + " LP nodes, " + std::to_string(sel.n_points) + " kept");
        }
        const size_t k = fixed.size();
        long a0 = 0, a1 = -1;
        if (!lp_range(fixed, a0, a1)) return;  // the LP is a relaxation (or the exact value is not admissible): prune
        if (resuming && k < opt.resume.size()) a0 = std::max(a0, opt.resume[k]);
        for (long v = a0; v <= a1 && sel.complete; ++v) {
            if (resuming && k < opt.resume.size() && v > opt.resume[k]) resuming = false;  // past the resume point
            fixed.push_back(v);
            if (opt.skip_prefix && opt.skip_prefix(fixed)) {  // e.g. no orbit representative starts like this
                ++sel.skipped_prefixes;
                fixed.pop_back();
                continue;
            }
            if (fixed.size() == na) {
                resuming = false;
                if (opt.should_stop && opt.should_stop()) {  // stop before this leaf: it is the resume point
                    sel.complete = false;
                    sel.stopped = "stopped";
                    sel.next = fixed;
                    fixed.pop_back();
                    return;
                }
                const auto te = std::chrono::steady_clock::now();
                const bool ok = exact_ok(fixed);
                ++sel.exact_calls;
                sel.exact_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - te).count();
                if (ok) accept(fixed);
            } else {
                rec(fixed);
            }
            fixed.pop_back();
        }
    };
    std::vector<long> fixed;
    rec(fixed);
    sel.n_positive = exact_ok.impl().n_positive;
    sel.glue_seconds = exact_ok.impl().glue_seconds;
    sel.seconds = secs();
    return sel;
}

// ---------------------------------------------------------------- the exact LP fallback box
LpBox lp_box(const vvmf::CharacterSpace& cs, const Box& box, int depth) {
    LpBox out;
    out.box = box;
    const size_t na = cs.coords.size();
    std::vector<size_t> open;
    for (size_t i = 0; i < na; ++i) {
        const auto it = box.find(cs.coords[i]);
        if (it == box.end() || !it->second.second) open.push_back(i);
    }
    if (open.empty()) return out;
    lp::QMat A, Aeq;
    lp::QVec b, beq;
    const auto states = state_forms(cs, depth);
    auto add_nonneg = [&](const Affine& f) {  // c0 + c.a >= 0  <=>  -c.a <= c0
        lp::QVec row;
        for (size_t i = 0; i < na; ++i) row.push_back(Fmpq(0) - f.c[i]);
        A.push_back(std::move(row));
        b.push_back(f.c0);
    };
    for (int j = 0; j < cs.d(); ++j) {
        for (const auto& f : states[static_cast<size_t>(j)]) add_nonneg(f);
        for (const auto& f : vir_forms(states[static_cast<size_t>(j)], j == 0, na)) add_nonneg(f);
    }
    for (size_t i = 0; i < na; ++i) {
        const auto it = box.find(cs.coords[i]);
        const long lo = it == box.end() ? 0 : it->second.first;
        lp::QVec row(na, Fmpq(0));
        row[i] = Fmpq(-1);
        A.push_back(row);
        b.push_back(Fmpq(-lo));  // a_i >= lo
        if (it != box.end() && it->second.second) {
            row[i] = Fmpq(1);
            A.push_back(row);
            b.push_back(Fmpq(*it->second.second));  // a_i <= hi
        }
    }
    for (size_t k = 0; k < cs.C.size(); ++k) {
        Aeq.push_back(lp::QVec(cs.C[k].begin(), cs.C[k].end()));
        beq.push_back(Fmpq(0) - cs.c0[k]);
    }
    for (size_t i : open) {
        lp::QVec cost(na, Fmpq(0));
        cost[i] = Fmpq(-1);  // min -a_i = -(max a_i)
        const auto r = lp::exact_lp(cost, A, b, Aeq, beq);
        const auto& k = cs.coords[i];
        const std::string name = "a(" + std::to_string(k.first) + "," + std::to_string(k.second) + ")";
        if (r.status == lp::ExactLp::Status::infeasible && r.certified) {
            out.status = "empty";
            out.notes.push_back("exact LP (multiplicities through depth " + std::to_string(depth) + "): infeasible, certified");
            return out;
        }
        if (r.status == lp::ExactLp::Status::bounded && r.certified && r.lower) {
            Fmpz hi;
            const Fmpq m = Fmpq(0) - *r.lower;  // max a_i
            fmpz_fdiv_q(hi.get(), fmpq_numref(m.get()), fmpq_denref(m.get()));
            if (!fmpz_fits_si(hi.get())) continue;
            const long h = fmpz_get_si(hi.get());
            auto& dom = out.box[k];
            if (box.find(k) == box.end()) dom.first = 0;
            if (h < dom.first) {
                out.status = "empty";
                out.notes.push_back("exact LP: " + name + " <= " + std::to_string(h) + " is below its lower bound, certified");
                return out;
            }
            dom.second = h;
            out.notes.push_back("exact LP (multiplicities through depth " + std::to_string(depth) + "): " + name + " <= " + std::to_string(h) +
                                ", certified");
        } else {
            out.notes.push_back("exact LP: no certified bound on " + name);
        }
    }
    return out;
}

}  // namespace voa::rh
