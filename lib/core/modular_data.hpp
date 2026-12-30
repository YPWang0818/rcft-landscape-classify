#pragma once
// Modular data (Ŝ, T) in exact form, read from an Anyon Atlas record, and its exact validation.
//
// Conventions: Ŝ = S/S₀₀ is the unnormalised S-matrix (Ŝ₀ₐ = dₐ), with entries in Q(ζ_N), where
// N is the least common field of Ŝ and T; T = diag(θₐ), θₐ = e^{2πi hₐ}, hₐ ∈ [0, 1) rational;
// c is known mod 8. D² = Σ dₐ²; the normalised S = Ŝ/D.
#include <string>
#include <vector>

#include "core/cyclotomic.hpp"
#include "core/flint.hpp"
#include "nlohmann/json.hpp"

namespace voa::core {

struct ModularData {
    std::string source_id;               // e.g. the Atlas record id "B02-00000"
    int rank = 0;
    FieldPtr K;                           // Q(ζ_N)
    std::vector<std::vector<Cyclo>> S;    // Ŝ, rank x rank
    std::vector<Fmpq> h;                  // twists mod 1
    Fmpq c_mod8;                          // c mod 8, in [0, 8)

    ulong N() const { return K->N(); }
    const Cyclo& d(int a) const { return S[0][static_cast<size_t>(a)]; }
    Cyclo D2() const;                     // Σ dₐ²
    Cyclo theta(int a) const;             // e^{2πi hₐ}
    // The order of T (lcm of the denominators of h).
    ulong ord_T() const;
};

// Reads modularData.{S,T}, identifiers.{rank, centralCharge} of an Atlas record (throws on bad
// input). The field is the least Q(ζ_N) containing every entry of Ŝ and T.
ModularData modular_data_from_atlas(const nlohmann::json& record);

// Reads a normalised record of db/mtc.json (voa-admin mtc normalise): Ŝ in the power basis of Q(ζ_N), h, c_mod8,
// already in canonical order (its n_selfdual / n_pairs give the reduced rows).
ModularData modular_data_from_normalised(const nlohmann::json& record);

// Sparse fusion rules N_ab^c (all a, b, c; not only a <= b).
struct FusionRules {
    int rank = 0;
    std::vector<int> N;  // N[(a * rank + b) * rank + c]
    int at(int a, int b, int c) const { return N[static_cast<size_t>((a * rank + b) * rank + c)]; }
};

// Reads fusionRules.lifts[0].coefficients ([i, j, k, N] with i <= j); fills the symmetric part.
FusionRules fusion_from_atlas(const nlohmann::json& record, int rank);

// One validation result.
struct Check {
    std::string name;
    bool ok = false;
    std::string detail;  // why it failed, or a short summary
};

struct ValidationReport {
    std::vector<Check> checks;
    bool ok() const;
    nlohmann::json to_json() const;
};

struct ValidationOptions {
    // The higher Frobenius–Schur bound |ν_n(a)| <= dim Hom(1, a^{⊗n}) for 2 <= n <= n_max
    // (0: up to the FS exponent = ord T).
    int nu_n_max = 0;
    bool check_nu = true;
};

// Every exact check: Ŝ symmetric, dₐ real, Ŝ Ŝ† = D² I, Ŝ² = D² C with C a
// permutation (the duals), θ₀ = 1, (Ŝ T)³ = p₊ Ŝ², the Gauss-sum c mod 8 against the given one,
// Verlinde fusion rules non-negative integers equal to `fusion`, pseudo-unitarity, ν₂ against the
// given second indicators, and the ν_n bound. `record` supplies the Atlas-side values to compare.
ValidationReport validate(const ModularData& md, const FusionRules& fusion, const nlohmann::json& record,
                          const ValidationOptions& opts = {});

// The fusion rules computed from Ŝ by the Verlinde formula; throws if a coefficient is not an
// integer (the caller reports it).
FusionRules verlinde(const ModularData& md);

}  // namespace voa::core
