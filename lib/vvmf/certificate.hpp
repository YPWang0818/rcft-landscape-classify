#pragma once
// The Ξ certificate (Part I, Sec. 2.6): evidence that the exact fundamental matrix
// Ξ of (Λ, χ) transforms with the S of the modular datum, Ξ(-1/τ) = S' Ξ(τ). On the arc |τ| = 1 this reads
// conj Ξ_a(τ) = Σ_i S'_{ai} Ξ_i(τ) (real coefficients; -1/τ = -conj τ), the relation the Hejhal solve imposes
// on θ in (π/3, π/2); the certificate checks it on the whole arc (π/3, 2π/3) with the exact Ξ to N terms.
//
// HONEST STATUS: not rigorous. The partial sums are enclosed rigorously (Arb balls, exact coefficients and
// the ball S'), but the tail Σ_{n>N} is an ESTIMATE (geometric continuation of the last computed terms), not a
// bound: the q-expansions behind the recursion (through 1/E10) converge only for Im τ > 1, while S relates
// points whose heights multiply to at most 1, so a rigorous tail needs a connection-problem argument for the
// Fuchsian system in J (tracked research item). The certificate says so in its JSON ("rigorous": false).
#include <string>

#include "nlohmann/json.hpp"
#include "vvmf/fundamental.hpp"

namespace voa::vvmf {

struct CertificateOptions {
    int N = 60;           // exact Ξ terms
    int points = 8;       // arc points θ_k = π/3 + (π/3)(k + 1/2)/points
    double threshold = 1e-30;  // pass: max |residual| + tail estimate below this
};

struct XiCertificate {
    bool pass = false;
    bool rigorous = false;
    double max_residual = 0;   // upper bound of the enclosed residual of the partial sums
    double tail_estimate = 0;  // estimated size of the omitted terms (not a bound)
    double worst_theta = 0;
    int N = 0, points = 0;
    long prec = 0;
    std::string error;
    nlohmann::json to_json() const;
};

XiCertificate xi_certificate(const ReducedData& R, const FundamentalMatrix& fm, const CertificateOptions& o = {});

}  // namespace voa::vvmf
