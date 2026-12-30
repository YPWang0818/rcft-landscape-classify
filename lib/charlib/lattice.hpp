#pragma once
// Lattice VOAs and their orbifolds, after an earlier Python implementation: lattice_genus.py (Lattice,
// lattice_voa_modules, orbifold_modules = V_L^+ after Abe-Dong) and lattice_orbifold.py (_theta, Involution,
// orbifold_modules = V_L^g for g = exp(2 pi i beta(0)) g0^, lattice_s3). Exact: theta
// series by the vendored Fincke-Pohst enumerator (exact leaves), discriminant groups and kernels by FLINT HNF.
// Coordinates are columns in the basis of L, <x, y> = x^T G y; cosets of L*/L as rationals in [0, 1).
#include <optional>
#include <string>
#include <vector>

#include "charlib/charlib.hpp"

namespace voa::charlib::lattice {

using QVec = std::vector<Fmpq>;
using QMat = std::vector<QVec>;
using IMat = std::vector<std::vector<long>>;

struct Mod {
    Fmpq h;
    Series s;
    std::string label;
};

// (h0, n terms) of sum over x in Z^k + shift of s(x) q^{x^T gram x / 2}, s(x) = (-1)^{w.(x - shift)} (w = signs) or 1,
// in powers of q^{1/step} from q^{h0}, h0 = the least norm / 2 of the unsigned sum.
std::pair<Fmpq, Series> theta(const QMat& gram, const QVec& shift, int n, const std::vector<long>* signs = nullptr, int step = 1);

class Lattice {
public:
    explicit Lattice(const IMat& gram);
    int r() const { return r_; }
    const Fmpz& det() const { return det_; }
    const QMat& gram() const { return G_; }
    std::vector<QVec> cosets() const;  // sorted
    std::vector<QVec> two_torsion() const;
    std::pair<Fmpq, Series> coset_theta(const QVec& a, int n) const { return theta(G_, a, n); }

private:
    int r_;
    QMat G_;
    Fmpz det_;
};

std::string coset_label(const QVec& a);

// helpers shared with lib/charlib/branching.cpp
QMat kernel_basis(const QMat& A);                          // integer basis (rows) of Z^r cap ker A
std::vector<QVec> coset_reps(const QMat& basis, size_t k);  // representatives of Z^k / span(basis)
QMat qinverse(const QMat& A);  // "a=x1,x2,..."

std::vector<Mod> lattice_voa_modules(const IMat& gram, int n);
std::vector<Mod> vl_plus_modules(const IMat& gram, int n);
std::vector<Mod> involution_orbifold_modules(const IMat& gram, const IMat& g0, const QVec& beta, int n);
std::vector<Mod> s3_orbifold_modules(const IMat& gram, const IMat& tau, const IMat& sigma, const QVec& beta_tau, int n,
                                     const QVec& beta_sigma);

}  // namespace voa::charlib::lattice
