// charlib kind "affine": every integrable module of L_g(k), exact to any depth (after kp_series of
// kinds/affine.py of an earlier Python implementation). Spec {"kind": "affine", "g": "E7" | "A3" | ..., "k": int}.
//   χ_λ = q^{E_0} Σ_j N_j q^j / η^{dim g},  N_j = Σ over x = λ + ρ + m γ (γ in the coroot lattice,
//   m = k + h^∨, |x|²/2m = E_0 + j) of Π_{α > 0} (x, α)/(ρ, α).
#include <map>
#include <mutex>
#include <numeric>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"
#include "charlib/lie.hpp"
#include "charlib/native.hpp"

namespace voa::charlib {

namespace {

long lcm_den(long acc, const Fmpq& q) { return std::lcm(acc, fmpz_get_si(fmpq_denref(q.get()))); }
long to_long(const Fmpq& q) {
    if (!fmpz_is_one(fmpq_denref(q.get()))) throw std::logic_error("affine: expected an integer");
    return fmpz_get_si(fmpq_numref(q.get()));
}

Series kp_series(const RootData& rd, const std::vector<long>& dynkin, long k, int n) {
    const int r = rd.rank;
    const long m = k + rd.h_dual;
    std::vector<Fmpq> lam = rd.weight(dynkin), lr(static_cast<size_t>(r)), cor(static_cast<size_t>(r));
    for (int i = 0; i < r; ++i) {
        lr[static_cast<size_t>(i)] = lam[static_cast<size_t>(i)] + rd.rho[static_cast<size_t>(i)];
        cor[static_cast<size_t>(i)] = Fmpq(2) / rd.gram[static_cast<size_t>(i)][static_cast<size_t>(i)];
    }
    long D = 1, Lg = 1;
    for (int i = 0; i < r; ++i) D = lcm_den(lcm_den(D, lr[static_cast<size_t>(i)]), Fmpq(m) * cor[static_cast<size_t>(i)]);
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) Lg = lcm_den(Lg, rd.gram[static_cast<size_t>(i)][static_cast<size_t>(j)]);
    native::ShiftedLattice L;
    L.r = r;
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) L.G.push_back(to_long(rd.gram[static_cast<size_t>(i)][static_cast<size_t>(j)] * Fmpq(Lg)));
    for (int i = 0; i < r; ++i) {
        L.A.push_back(to_long(Fmpq(D) * lr[static_cast<size_t>(i)]));
        L.B.push_back(to_long(Fmpq(D * m) * cor[static_cast<size_t>(i)]));
    }
    const size_t P = rd.pos_roots.size();
    std::vector<std::vector<int64_t>> galpha(static_cast<size_t>(r), std::vector<int64_t>(P));
    for (int i = 0; i < r; ++i)
        for (size_t a = 0; a < P; ++a) {
            long s = 0;
            for (int j = 0; j < r; ++j) s += L.G[static_cast<size_t>(i * r + j)] * rd.pos_roots[a][static_cast<size_t>(j)];
            galpha[static_cast<size_t>(i)][a] = s;
        }
    __int128 q0 = 0;
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) q0 += static_cast<__int128>(L.A[static_cast<size_t>(i)]) * L.G[static_cast<size_t>(i * r + j)] * L.A[static_cast<size_t>(j)];
    const __int128 den = static_cast<__int128>(2) * m * D * D * Lg;
    const native::ZVec N = native::kp_numerator(L, galpha, q0, den, n);
    // scale = 1 / ((D Lg)^{|Δ+|} Π_α (ρ, α))
    Fmpq den_rho(1);
    for (const auto& a : rd.pos_roots) {
        std::vector<Fmpq> av;
        for (long x : a) av.emplace_back(x);
        den_rho = den_rho * rd.inner(rd.rho, av);
    }
    Fmpz scale_den(D * Lg);
    fmpz_pow_ui(scale_den.get(), scale_den.get(), P);
    Fmpq scale;
    fmpq_set_fmpz_frac(scale.get(), Fmpz(1).get(), scale_den.get());
    scale = scale / den_rho;
    // integer numerators M = vals * S, S = lcm of the denominators
    std::vector<Fmpq> vals;
    Fmpz S(1);
    for (int j = 0; j < n; ++j) {
        Fmpq v;
        fmpq_set_fmpz_frac(v.get(), N[static_cast<size_t>(j)], Fmpz(1).get());
        v = v * scale;
        fmpz_lcm(S.get(), S.get(), fmpq_denref(v.get()));
        vals.push_back(v);
    }
    Series Mi(static_cast<size_t>(n));
    for (int j = 0; j < n; ++j) {
        Fmpq t;
        fmpq_mul_fmpz(t.get(), vals[static_cast<size_t>(j)].get(), S.get());
        fmpz_set(Mi[static_cast<size_t>(j)].get(), fmpq_numref(t.get()));
    }
    Series conv = series_mul(Mi, inv_eta_power(rd.dim, n), n);
    Series out(static_cast<size_t>(n));
    for (int j = 0; j < n; ++j) {
        Fmpz q, rem;
        fmpz_fdiv_qr(q.get(), rem.get(), conv[static_cast<size_t>(j)].get(), S.get());
        if (!fmpz_is_zero(rem.get())) throw std::logic_error("affine: non-integer Kac-Peterson coefficient for " + rd.name);
        out[static_cast<size_t>(j)] = q;
    }
    return out;
}

CharTable build_affine(const json& spec, int n) {
    const std::string g = spec.at("g").get<std::string>();
    const long k = spec.at("k").get<long>();
    if (k < 1) throw std::invalid_argument("affine: level must be >= 1");
    const RootData& rd = root_data(g);
    CharTable t;
    t.c = central_charge(rd, k);
    for (const auto& lam : level_weights(rd, k)) {
        Module mod;
        mod.h = conformal_weight(rd, lam, k);
        mod.coeffs = affine_series(g, lam, k, n);
        mod.label = lam;
        t.modules.push_back(std::move(mod));
    }
    return t;
}

// SU(r+1)_1, all r+1 modules at once (Python original: character_constructions._an_level1): the theta function of the
// coset [j] of the A_r weight lattice is the sum over m in Z^{r+1} with sum m = j of q^{(|m|^2 - j)/2} (relative
// to h_j), divided by phi^r. Exact and much faster than the Kac-Peterson sum at high rank.
std::vector<Series> an_level1(int r, int n) {
    static std::mutex mu;
    static std::map<std::pair<int, int>, std::vector<Series>> cache;
    {
        std::lock_guard<std::mutex> lk(mu);
        for (const auto& [key, v] : cache)
            if (key.first == r && key.second >= n) {
                std::vector<Series> out;
                for (const auto& s : v) out.emplace_back(s.begin(), s.begin() + n);
                return out;
            }
    }
    const long N = r + 1, D = n - 1;
    long M = 0;
    while ((M + 1) * (M + 1) <= 2 * D + 1) ++M;
    M += 2;
    std::vector<long> ms;
    for (long m = -M; m <= M; ++m)
        if (m * (m - 1) / 2 <= D) ms.push_back(m);
    const long mmin = ms.front(), mmax = ms.back();
    const long zmin = mmin * N, zmax = mmax * N, off = -zmin, width = zmax - zmin + 1;
    std::vector<Series> acc(static_cast<size_t>(width), Series(static_cast<size_t>(n)));
    fmpz_one(acc[static_cast<size_t>(off)][0].get());
    long lo = 0, hi = 0;
    for (long step = 0; step < N; ++step) {
        std::vector<Series> nw(static_cast<size_t>(width), Series(static_cast<size_t>(n)));
        for (long m : ms) {
            const long e = m * (m - 1) / 2;
            for (long z = lo; z <= hi; ++z) {
                const Series& src = acc[static_cast<size_t>(off + z)];
                Series& dst = nw[static_cast<size_t>(off + z + m)];
                for (long t = 0; t + e < n; ++t)
                    if (!fmpz_is_zero(src[static_cast<size_t>(t)].get()))
                        fmpz_add(dst[static_cast<size_t>(t + e)].get(), dst[static_cast<size_t>(t + e)].get(), src[static_cast<size_t>(t)].get());
            }
        }
        acc = std::move(nw);
        lo += mmin;
        hi += mmax;
    }
    const Series inv = inv_eta_power(r, n);
    std::vector<Series> out;
    for (long j = 0; j < N; ++j) out.push_back(series_mul(acc[static_cast<size_t>(off + j)], inv, n));
    std::lock_guard<std::mutex> lk(mu);
    cache[{r, n}] = out;
    return out;
}

}  // namespace

Series affine_series(const std::string& g, const std::vector<long>& dynkin, long k, int n) {
    if (g[0] == 'A' && k == 1) {  // j = the index of the fundamental weight (0 = vacuum)
        long j = 0;
        for (size_t i = 0; i < dynkin.size(); ++i)
            if (dynkin[i]) {
                j = static_cast<long>(i) + 1;
                break;
            }
        return an_level1(static_cast<int>(dynkin.size()), n)[static_cast<size_t>(j)];
    }
    return kp_series(root_data(g), dynkin, k, n);
}

void register_affine_kind() { register_kind("affine", build_affine); }

}  // namespace voa::charlib
