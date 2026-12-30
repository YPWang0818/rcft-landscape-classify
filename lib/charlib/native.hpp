// The C core of an earlier implementation's charlib, pybind-free:
// fmpz series, Fincke-Pohst enumeration, Kac-Peterson numerators. Namespace voa::charlib::native.
// charlib C++ engine: exact q-series kernels (FLINT fmpz), bound to Python by bind.cpp.
#pragma once
#include <cstdint>
#include <functional>
#include <string>
#include <vector>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>

namespace voa::charlib::native {

// RAII vector of fmpz (big integers)
struct ZVec {
    std::vector<fmpz> v;
    explicit ZVec(size_t n = 0) : v(n) { for (auto &x : v) fmpz_init(&x); }
    ZVec(const ZVec &o) : v(o.v.size()) { for (size_t i = 0; i < v.size(); i++) { fmpz_init(&v[i]); fmpz_set(&v[i], &o.v[i]); } }
    ZVec &operator=(const ZVec &) = delete;
    ~ZVec() { for (auto &x : v) fmpz_clear(&x); }
    size_t size() const { return v.size(); }
    fmpz *operator[](size_t i) { return &v[i]; }
    const fmpz *operator[](size_t i) const { return &v[i]; }
};

// series.cpp: truncated products and eta powers (decimal strings cross the Python boundary)
ZVec mul_trunc(const ZVec &a, const ZVec &b, long n);
ZVec inv_eta_power(long d, long n);        // prod_{m>=1} (1 - q^m)^(-d) mod q^n
ZVec eta_power(long d, long n);            // prod_{m>=1} (1 - q^m)^(d) mod q^n

// lattice.cpp: integer points n with Q(n) = (A + B n)^T G (A + B n) <= bound, G positive definite integer,
// A, B integer vectors (B_i > 0); visits each point with its exact value Q.
struct ShiftedLattice {
    int r;
    std::vector<int64_t> G;    // r x r, row major
    std::vector<int64_t> A, B;
};
using Visit = std::function<void(const std::vector<int64_t> &, __int128)>;
void enumerate(const ShiftedLattice &L, __int128 bound, const Visit &visit);
void enumerate_points(const ShiftedLattice &L, __int128 bound, std::vector<std::vector<int64_t>> &pts,
                      std::vector<__int128> &vals);

// kacpeterson.cpp: sum over the points of prod_alpha <X, G alpha> grouped by (Q - Q0) / den (an integer < nterms)
ZVec kp_numerator(const ShiftedLattice &L, const std::vector<std::vector<int64_t>> &galpha, __int128 q0,
                  __int128 den, long nterms);

}  // namespace voa::charlib::native
