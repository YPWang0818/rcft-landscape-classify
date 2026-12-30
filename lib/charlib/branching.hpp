#pragma once
// Branching of lattice VOAs and affine VOAs under embedded affine algebras, after an earlier Python
// implementation: lattice_branching.py, affine_coset.py, mirror_extension.peel_levels, c8_branch.py and the commutant
// assembly of charlib/kinds/commutant.py. Exact throughout: weights are Dynkin labels,
// grades are integers above a rational lowest grade, multiplicities are fmpz.
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "charlib/charlib.hpp"
#include "charlib/lie.hpp"

namespace voa::charlib::branch {

using QV = std::vector<Fmpq>;
using IV = std::vector<long>;

// A simple factor of the embedded algebra: type, level (or index of a piece), coroots of its simple roots as vectors
// in the coordinates of the ambient lattice (Python original: lattice_branching.SimpleFactor).
struct Factor {
    std::string series;
    json n;  // rank for A-D, null otherwise
    long level = 0;
    std::vector<QV> coroots;
    const RootData* rd = nullptr;
    std::vector<IV> cartan;     // cartan[i][j] = Dynkin label j of alpha_i
    std::vector<IV> pos_roots;  // in Dynkin labels
    std::vector<QV> W;          // (omega_a, omega_b)
    int rank() const { return rd->rank; }
    std::string name() const;  // "A1", "E7", ...
    std::vector<IV> integrable() const;
    Fmpq h(const IV& lab) const;
    Fmpq c() const;
};
Factor make_factor(const json& f);  // {series, n, level, coroots (rationals as strings or ints)}
Factor bare_factor(const std::string& series, const json& n, long level, std::vector<QV> coroots = {});

using Denom = std::map<std::pair<long, IV>, Fmpz>;  // (grade, weight) -> coefficient
// Weyl-Kac numerator of L_k(lam), grades relative to h_lam (k = 0, lam = 0: Macdonald's identity, the denominator)
Denom numerator(const Factor& f, long k, const IV& lam, long N);
Denom denominator(const std::vector<Factor>& fs, long N);  // product over the factors, cached
// the Weyl-Kac terms of L_k(lam) to grade N (Python original: inner_orbifold._terms): x = lam + rho + (k + h) t, t in Q^vee, grade
// j_t, x brought to the dominant chamber (sign (-1)^#reflections, terms on walls dropped), nu = x_dom - rho;
// ch L(lam) = sum_t sign chi_nu q^{j_t} / prod (1 - q^n)^r prod_alpha (1 - q^n e^alpha)
struct WKTerm {
    long j;
    int sign;
    IV nu;
};
std::vector<WKTerm> weyl_kac_terms(const Factor& f, long k, const IV& lam, long N);
std::map<IV, Fmpz> finite_weights(const Factor& f, const IV& hw);  // all weights of the finite irrep hw, with multiplicity
std::vector<IV> integrable(const std::vector<Factor>& fs);  // concatenated labels, original order
Fmpq affine_weight(const std::vector<Factor>& fs, const IV& lam);

// {lambda: {t: multiplicity}} of V_{L + shift} under the factors, grade = low + t, t = 0..N (L integral, even)
struct Branching {
    Fmpq low;
    std::map<IV, std::map<long, Fmpz>> B;
};
Branching branching_functions(const std::vector<IV>& G, const std::vector<Factor>& fs, long N, const QV& shift = {});
std::pair<Fmpq, Series> unflavoured(const std::vector<IV>& G, long N, const QV& shift);  // dims at low + t, t <= N

// weight-refined characters of L_k(lam) (k = f.level): per grade relative to h_lam, {weight: multiplicity}
using WChar = std::vector<std::map<IV, Fmpz>>;
std::shared_ptr<const WChar> refined_character(const Factor& f, const IV& lam, long N);
// L_ka(la) x L_kb(lb) = sum_mu L_{ka+kb}(mu) x B_mu: {mu: [B_mu(t), t = 0..N]}, grades relative to h_la + h_lb
std::map<IV, Series> coset(const Factor& f, long ka, const IV& la, long kb, const IV& lb, long N);
// multiplicity spaces of prod L(eta_i) in a refined character projected by `forms` (one per simple coroot of `sub`)
std::map<std::vector<IV>, std::map<long, Fmpz>> peel_levels(const WChar& levels, const std::vector<Factor>& sub,
                                                            const std::vector<QV>& forms, long depth);

std::vector<IV> e8_gram();

// Com of W = Ex_H(blocks) from the multiplicity spaces (Python original: e16_commutant.extend, commutant._check_counts,
// _assemble, fixedpoint.equal_split). Throws Retry when an orbit or the module count does not match.
struct MSpace {
    Fmpq h;
    Series s;
    IV lam;
    long g0 = 0;
};
struct Retry : std::logic_error {
    using std::logic_error::logic_error;
};
CharTable assemble_commutant(const std::vector<MSpace>& mods, const std::vector<int>& ranks, const std::vector<std::string>& blocks,
                             const std::vector<json>& gens, const Fmpq& c);

}  // namespace voa::charlib::branch
