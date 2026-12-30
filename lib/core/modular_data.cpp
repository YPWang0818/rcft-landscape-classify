#include "core/modular_data.hpp"

#include <flint/fmpz.h>

#include <numeric>
#include <sstream>
#include <stdexcept>

namespace voa::core {

using nlohmann::json;

namespace {

using Matrix = std::vector<std::vector<Cyclo>>;

Matrix zeros(const FieldPtr& K, int r) {
    return Matrix(static_cast<size_t>(r), std::vector<Cyclo>(static_cast<size_t>(r), Cyclo(K)));
}

Matrix mul(const Matrix& A, const Matrix& B) {
    const size_t r = A.size();
    const FieldPtr& K = A[0][0].field();
    Matrix C = zeros(K, static_cast<int>(r));
    for (size_t i = 0; i < r; ++i)
        for (size_t k = 0; k < r; ++k) {
            if (A[i][k].is_zero()) continue;
            for (size_t j = 0; j < r; ++j)
                if (!B[k][j].is_zero()) C[i][j] += A[i][k] * B[k][j];
        }
    return C;
}

std::string pos(int a, int b) { return "(" + std::to_string(a) + "," + std::to_string(b) + ")"; }

}  // namespace

// ---------------------------------------------------------------- ModularData
Cyclo ModularData::D2() const {
    Cyclo s(K);
    for (int a = 0; a < rank; ++a) s += d(a) * d(a);
    return s;
}

Cyclo ModularData::theta(int a) const { return Cyclo::root_of_unity(K, h[static_cast<size_t>(a)]); }

ulong ModularData::ord_T() const {
    ulong n = 1;
    for (const auto& x : h) n = std::lcm(n, fmpz_get_ui(fmpq_denref(x.get())));
    return n;
}

ModularData modular_data_from_atlas(const json& rec) {
    ModularData md;
    md.source_id = rec.value("id", "");
    const auto& ids = rec.at("identifiers");
    md.rank = ids.at("rank").get<int>();
    md.c_mod8 = Fmpq(ids.at("centralCharge").get<std::string>()).mod(Fmpq(8));
    const auto& S = rec.at("modularData").at("S");
    const auto& T = rec.at("modularData").at("T");
    if (static_cast<int>(S.size()) != md.rank || static_cast<int>(T.size()) != md.rank)
        throw std::invalid_argument(md.source_id + ": S/T size does not match rank " + std::to_string(md.rank));
    // Parse everything first to find the common field.
    std::vector<std::vector<std::vector<AtlasTerm>>> sterms(static_cast<size_t>(md.rank));
    ulong N = 1;
    for (int a = 0; a < md.rank; ++a) {
        if (static_cast<int>(S[static_cast<size_t>(a)].size()) != md.rank)
            throw std::invalid_argument(md.source_id + ": S row " + std::to_string(a) + " has the wrong length");
        for (int b = 0; b < md.rank; ++b) {
            sterms[static_cast<size_t>(a)].push_back(parse_atlas_terms(S[static_cast<size_t>(a)][static_cast<size_t>(b)].get<std::string>()));
            N = std::lcm(N, atlas_conductor(sterms[static_cast<size_t>(a)].back()));
        }
    }
    for (int a = 0; a < md.rank; ++a) {
        const auto t = parse_atlas_terms(T[static_cast<size_t>(a)].get<std::string>());
        if (t.size() != 1 || !fmpz_is_one(t[0].coeff.get()))
            throw std::invalid_argument(md.source_id + ": T entry " + std::to_string(a) + " is not a root of unity: " +
                                        T[static_cast<size_t>(a)].get<std::string>());
        md.h.push_back(t[0].exponent);
        N = std::lcm(N, atlas_conductor(t));
    }
    md.K = CycloField::get(N);
    md.S.resize(static_cast<size_t>(md.rank));
    for (int a = 0; a < md.rank; ++a)
        for (int b = 0; b < md.rank; ++b)
            md.S[static_cast<size_t>(a)].push_back(atlas_to_cyclo(sterms[static_cast<size_t>(a)][static_cast<size_t>(b)], md.K));
    return md;
}

FusionRules fusion_from_atlas(const json& rec, int rank) {
    FusionRules f;
    f.rank = rank;
    f.N.assign(static_cast<size_t>(rank * rank * rank), 0);
    const auto& lifts = rec.at("fusionRules").at("lifts");
    if (lifts.size() != 1) throw std::invalid_argument("expected exactly one fusion lift");
    for (const auto& e : lifts.at(0).at("coefficients")) {
        const int i = e.at(0), j = e.at(1), k = e.at(2), n = e.at(3);
        if (i < 0 || j < 0 || k < 0 || i >= rank || j >= rank || k >= rank) throw std::invalid_argument("fusion index out of range");
        f.N[static_cast<size_t>((i * rank + j) * rank + k)] = n;
        f.N[static_cast<size_t>((j * rank + i) * rank + k)] = n;
    }
    return f;
}

FusionRules verlinde(const ModularData& md) {
    const int r = md.rank;
    const FieldPtr& K = md.K;
    const Cyclo D2 = md.D2();
    std::vector<Cyclo> inv_d;
    for (int x = 0; x < r; ++x) inv_d.push_back(Cyclo(K, 1L) / md.d(x));
    FusionRules f;
    f.rank = r;
    f.N.assign(static_cast<size_t>(r * r * r), 0);
    for (int a = 0; a < r; ++a)
        for (int b = a; b < r; ++b)
            for (int c = 0; c < r; ++c) {
                Cyclo s(K);
                for (int x = 0; x < r; ++x)
                    s += md.S[a][x] * md.S[b][x] * md.S[c][x].conj() * inv_d[static_cast<size_t>(x)];
                s = s / D2;
                Fmpq q;
                if (!s.is_rational(&q) || !fmpz_is_one(fmpq_denref(q.get())))
                    throw std::domain_error("Verlinde coefficient N_" + std::to_string(a) + std::to_string(b) + "^" +
                                            std::to_string(c) + " is not an integer");
                const int n = static_cast<int>(fmpz_get_si(fmpq_numref(q.get())));
                f.N[static_cast<size_t>((a * r + b) * r + c)] = n;
                f.N[static_cast<size_t>((b * r + a) * r + c)] = n;
            }
    return f;
}

// ---------------------------------------------------------------- validation
bool ValidationReport::ok() const {
    for (const auto& c : checks)
        if (!c.ok) return false;
    return true;
}

json ValidationReport::to_json() const {
    json out = json::object();
    json failed = json::array();
    for (const auto& c : checks) {
        out[c.name] = c.ok;
        if (!c.ok) failed.push_back({{"check", c.name}, {"detail", c.detail}});
    }
    return {{"ok", ok()}, {"checks", out}, {"failures", failed}};
}

namespace {

// ν_n(a) for all a, from u_i = d_i θ_i^n: ν_n(a) = (1/D²) Σ_i u_i Σ_j N_ij^a conj(u_j).
std::vector<Cyclo> nu_n(const ModularData& md, const FusionRules& f, ulong n, const Cyclo& D2) {
    const int r = md.rank;
    const FieldPtr& K = md.K;
    std::vector<Cyclo> u, ub;
    for (int i = 0; i < r; ++i) {
        u.push_back(md.d(i) * md.theta(i).pow(n));
        ub.push_back(u.back().conj());
    }
    std::vector<Cyclo> out;
    for (int a = 0; a < r; ++a) {
        Cyclo s(K);
        for (int i = 0; i < r; ++i) {
            Cyclo inner(K);
            for (int j = 0; j < r; ++j) {
                const int m = f.at(i, j, a);
                if (m != 0) inner += Cyclo(K, static_cast<long>(m)) * ub[static_cast<size_t>(j)];
            }
            if (!inner.is_zero()) s += u[static_cast<size_t>(i)] * inner;
        }
        out.push_back(s / D2);
    }
    return out;
}

}  // namespace

ValidationReport validate(const ModularData& md, const FusionRules& fusion, const json& rec,
                          const ValidationOptions& opts) {
    ValidationReport rep;
    auto add = [&](const std::string& name, bool ok, const std::string& detail = "") {
        rep.checks.push_back({name, ok, detail});
        return ok;
    };
    const int r = md.rank;
    const FieldPtr& K = md.K;

    // Ŝ symmetric, S₀₀ = 1, dₐ real.
    {
        std::string bad;
        for (int a = 0; a < r && bad.empty(); ++a)
            for (int b = a + 1; b < r; ++b)
                if (md.S[a][b] != md.S[b][a]) { bad = pos(a, b); break; }
        add("S_symmetric", bad.empty(), bad.empty() ? "" : "S" + bad + " != S^T");
        add("S00_is_1", md.S[0][0].is_one());
        std::string nreal;
        for (int a = 0; a < r; ++a)
            if (!md.d(a).is_real()) nreal += " " + std::to_string(a);
        add("dims_real", nreal.empty(), "non-real d at" + nreal);
    }
    const Cyclo D2 = md.D2();

    // Unitarity Ŝ Ŝ† = D² I.
    {
        std::string bad;
        for (int a = 0; a < r && bad.empty(); ++a)
            for (int b = a; b < r; ++b) {
                Cyclo s(K);
                for (int x = 0; x < r; ++x) s += md.S[a][x] * md.S[b][x].conj();
                if (s != (a == b ? D2 : Cyclo(K))) { bad = pos(a, b); break; }
            }
        add("S_unitary", bad.empty(), "(S S^dagger)" + bad + " != D^2 delta");
    }

    // Ŝ² = D² C, C a permutation (charge conjugation), C₀₀ = 1, C an involution.
    std::vector<int> dual(static_cast<size_t>(r), -1);
    {
        const Matrix S2 = mul(md.S, md.S);
        std::string bad;
        for (int a = 0; a < r && bad.empty(); ++a)
            for (int b = 0; b < r; ++b) {
                if (S2[a][b].is_zero()) continue;
                if (S2[a][b] == D2 && dual[static_cast<size_t>(a)] < 0) {
                    dual[static_cast<size_t>(a)] = b;
                } else {
                    bad = "S^2" + pos(a, b) + " is neither 0 nor D^2 (or a second D^2 in the row)";
                    break;
                }
            }
        for (int a = 0; a < r && bad.empty(); ++a) {
            const int b = dual[static_cast<size_t>(a)];
            if (b < 0 || dual[static_cast<size_t>(b)] != a) bad = "C is not an involutive permutation at " + std::to_string(a);
        }
        if (bad.empty() && dual[0] != 0) bad = "the vacuum is not self-dual";
        add("S2_is_charge_conjugation", bad.empty(), bad);
    }

    // T: θ₀ = 1.
    add("theta0_is_1", md.h[0].is_zero());

    // (Ŝ T)³ = p₊ Ŝ², p₊ = Σ θₐ dₐ².
    Cyclo pplus(K);
    for (int a = 0; a < r; ++a) pplus += md.theta(a) * md.d(a) * md.d(a);
    {
        Matrix ST = md.S;
        for (int a = 0; a < r; ++a)
            for (int b = 0; b < r; ++b) ST[a][b] *= md.theta(b);
        const Matrix ST3 = mul(mul(ST, ST), ST);
        const Matrix S2 = mul(md.S, md.S);
        std::string bad;
        for (int a = 0; a < r && bad.empty(); ++a)
            for (int b = 0; b < r; ++b)
                if (ST3[a][b] != pplus * S2[a][b]) { bad = pos(a, b); break; }
        add("ST_cubed", bad.empty(), "(S T)^3" + bad + " != p_+ S^2");
    }

    // Pseudo-unitarity: every dₐ > 0.
    bool pseudo_unitary = true;
    for (int a = 0; a < r; ++a)
        if (md.d(a).is_real() && md.d(a).real_sign() <= 0) pseudo_unitary = false;
    {
        bool atlas_pu = false;
        for (const auto& t : rec.at("propertiesAndRealizations").value("propertyTags", json::array()))
            if (t == "Pseudo-unitary") atlas_pu = true;
        add("pseudo_unitary_matches_atlas", pseudo_unitary == atlas_pu,
            std::string("computed ") + (pseudo_unitary ? "pseudo-unitary" : "not pseudo-unitary") + ", Atlas tag " +
                (atlas_pu ? "present" : "absent"));
    }

    // Gauss sum: p₊ = D e^{2πi c/8}: x = p₊ e^{-2πi c/8} is real, x² = D², and x > 0 when pseudo-unitary.
    {
        const Fmpq c8 = md.c_mod8 / Fmpq(8);
        const ulong den = fmpz_get_ui(fmpq_denref(c8.get()));
        const FieldPtr M = CycloField::get(std::lcm(K->N(), den));
        const Cyclo x = pplus.lift(M) * Cyclo::root_of_unity(M, c8).conj();
        std::string bad;
        if (!x.is_real())
            bad = "p_+ e^{-2 pi i c/8} is not real";
        else if (x * x != D2.lift(M))
            bad = "|p_+| != D";
        else if (pseudo_unitary && x.real_sign() <= 0)
            bad = "p_+ e^{-2 pi i c/8} = -D: c is off by 4 mod 8";
        add("gauss_sum_c_mod8", bad.empty(), bad + " (c mod 8 = " + md.c_mod8.str() + ")");
    }

    // Fusion rules: non-negative, N_{a b}^0 = δ_{b, ā}, and N_a Ŝ = Ŝ diag(Ŝ_ax / Ŝ_0x) (⟺ Verlinde).
    {
        std::string bad;
        for (int a = 0; a < r && bad.empty(); ++a)
            for (int b = 0; b < r && bad.empty(); ++b) {
                for (int c = 0; c < r; ++c)
                    if (fusion.at(a, b, c) < 0) { bad = "negative N"; break; }
                if (bad.empty() && fusion.at(a, b, 0) != (b == dual[static_cast<size_t>(a)] ? 1 : 0))
                    bad = "N_" + pos(a, b) + "^0 does not match the duals";
            }
        if (bad.empty()) {
            std::vector<std::vector<Cyclo>> ratio(static_cast<size_t>(r));
            for (int a = 0; a < r; ++a)
                for (int x = 0; x < r; ++x) ratio[static_cast<size_t>(a)].push_back(md.S[a][x] / md.d(x));
            for (int a = 0; a < r && bad.empty(); ++a)
                for (int b = 0; b < r && bad.empty(); ++b)
                    for (int x = 0; x < r; ++x) {
                        Cyclo lhs(K);
                        for (int c = 0; c < r; ++c) {
                            const int m = fusion.at(a, b, c);
                            if (m != 0) lhs += Cyclo(K, static_cast<long>(m)) * md.S[c][x];
                        }
                        if (lhs != md.S[b][x] * ratio[static_cast<size_t>(a)][static_cast<size_t>(x)]) {
                            bad = "Verlinde fails: (N_" + std::to_string(a) + " S)" + pos(b, x);
                            break;
                        }
                    }
        }
        add("fusion_verlinde", bad.empty(), bad);
    }

    // Second Frobenius–Schur indicators against the Atlas values, and the ν_n bound.
    if (opts.check_nu && rep.ok()) {
        const auto nu2 = nu_n(md, fusion, 2, D2);
        const auto& atlas_nu2 = rec.at("identifiers").at("secondFrobeniusSchurIndicators");
        std::string bad;
        for (int a = 0; a < r; ++a) {
            const Cyclo want(K, static_cast<long>(atlas_nu2.at(static_cast<size_t>(a)).get<int>()));
            if (nu2[static_cast<size_t>(a)] != want) { bad = "nu_2(" + std::to_string(a) + ") differs from the Atlas"; break; }
        }
        add("nu2_matches_atlas", bad.empty(), bad);

        const ulong nmax = opts.nu_n_max > 0 ? static_cast<ulong>(opts.nu_n_max) : md.ord_T();
        std::string viol;
        // v[a] = multiplicities of the simple objects in a^{⊗n} (row vector e_0 N_a^n).
        std::vector<std::vector<Fmpz>> v(static_cast<size_t>(r), std::vector<Fmpz>(static_cast<size_t>(r)));
        for (int a = 0; a < r; ++a) fmpz_one(v[a][static_cast<size_t>(a)].get());  // a^{⊗1} = a
        for (ulong n = 2; n <= nmax && viol.empty(); ++n) {
            for (int a = 0; a < r; ++a) {  // v[a] <- v[a] N_a
                std::vector<Fmpz> w(static_cast<size_t>(r));
                for (int b = 0; b < r; ++b) {
                    if (fmpz_is_zero(v[a][static_cast<size_t>(b)].get())) continue;
                    for (int c = 0; c < r; ++c) {
                        const int m = fusion.at(b, a, c);
                        if (m != 0) fmpz_addmul_ui(w[static_cast<size_t>(c)].get(), v[a][static_cast<size_t>(b)].get(), static_cast<ulong>(m));
                    }
                }
                v[a] = std::move(w);
            }
            const auto nu = nu_n(md, fusion, n, D2);
            for (int a = 0; a < r; ++a) {
                const Fmpz& m = v[a][0];  // dim Hom(1, a^{⊗n})
                Fmpq m2;
                fmpq_set_fmpz_frac(m2.get(), m.get(), Fmpz(1).get());
                m2 = m2 * m2;
                const Cyclo diff = Cyclo(K, m2) - nu[a] * nu[a].conj();
                if (diff.real_sign() < 0) {
                    viol = "|nu_" + std::to_string(n) + "(" + std::to_string(a) + ")| > dim Hom(1, a^n) = " + m.str();
                    break;
                }
            }
        }
        add("nu_n_bound", viol.empty(), viol);
    }
    return rep;
}

ModularData modular_data_from_normalised(const nlohmann::json& record) {
    ModularData md;
    md.source_id = record.value("atlas_id", std::string());
    md.rank = record.at("rank").get<int>();
    md.K = CycloField::get(record.at("N").get<ulong>());
    for (const auto& row : record.at("S")) {
        std::vector<Cyclo> r;
        for (const auto& x : row) {
            Cyclo z = Cyclo::from_json(x);
            if (z.field()->N() != md.N()) z = z.lift(md.K);
            r.push_back(std::move(z));
        }
        md.S.push_back(std::move(r));
    }
    for (const auto& h : record.at("h")) md.h.emplace_back(h.get<std::string>());
    md.c_mod8 = Fmpq(record.at("c_mod8").get<std::string>());
    if (static_cast<int>(md.S.size()) != md.rank || static_cast<int>(md.h.size()) != md.rank)
        throw std::invalid_argument("normalised record: S or h of the wrong size");
    return md;
}

}  // namespace voa::core
