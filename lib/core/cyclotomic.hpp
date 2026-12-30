#pragma once
// Exact arithmetic in cyclotomic fields Q(ζ_N).
//
// Q(ζ_N) is represented as Q[x]/Φ_N(x) with x = ζ_N = e^{2πi/N}, through FLINT's number fields
// (nf_t / nf_elem_t). The canonical storage form of an element is its coefficient vector in the
// power basis 1, ζ_N, …, ζ_N^{φ(N)-1}: JSON {"N": N, "c": ["p/q", …]} with exactly φ(N) entries.
//
// Elements of different fields are combined by lifting both into Q(ζ_lcm) (common_field / lift).
// Note Q(ζ_N) = Q(ζ_2N) for odd N; fields are nevertheless keyed by N as given, and the canonical
// form of an element always uses the field it lives in.
#include <flint/acb.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>

#include <memory>
#include <string>
#include <vector>

#include "core/flint.hpp"
#include "nlohmann/json.hpp"

namespace voa::core {

class CycloField {
public:
    // The field Q(ζ_N), N >= 1; cached and shared (thread-safe).
    static std::shared_ptr<const CycloField> get(ulong N);
    ~CycloField();
    CycloField(const CycloField&) = delete;
    CycloField& operator=(const CycloField&) = delete;

    ulong N() const { return N_; }
    slong degree() const { return degree_; }  // φ(N)
    const nf_struct* nf() const { return nf_; }
    nf_struct* nf_mut() const { return nf_; }  // FLINT's API takes non-const nf in places

private:
    explicit CycloField(ulong N);
    ulong N_;
    slong degree_;
    mutable nf_t nf_;
};

using FieldPtr = std::shared_ptr<const CycloField>;

class Cyclo {
public:
    explicit Cyclo(FieldPtr K);  // zero of K
    Cyclo(FieldPtr K, long n);   // the integer n in K
    Cyclo(FieldPtr K, const Fmpq& q);
    Cyclo(const Cyclo& o);
    Cyclo(Cyclo&& o) noexcept;
    Cyclo& operator=(const Cyclo& o);
    Cyclo& operator=(Cyclo&& o) noexcept;
    ~Cyclo();

    // ζ_N^k (any integer k).
    static Cyclo zeta_pow(FieldPtr K, long k);
    // e^{2πi q} for a rational q whose denominator divides N (throws otherwise).
    static Cyclo root_of_unity(FieldPtr K, const Fmpq& q);

    const FieldPtr& field() const { return K_; }
    ulong N() const { return K_->N(); }

    Cyclo operator+(const Cyclo& o) const;
    Cyclo operator-(const Cyclo& o) const;
    Cyclo operator*(const Cyclo& o) const;
    Cyclo operator/(const Cyclo& o) const;  // throws std::domain_error on division by zero
    Cyclo operator-() const;
    Cyclo& operator+=(const Cyclo& o);
    Cyclo& operator-=(const Cyclo& o);
    Cyclo& operator*=(const Cyclo& o);
    Cyclo pow(ulong e) const;
    bool operator==(const Cyclo& o) const;
    bool operator!=(const Cyclo& o) const { return !(*this == o); }
    bool is_zero() const;
    bool is_one() const;
    // True and the value when the element is rational.
    bool is_rational(Fmpq* out = nullptr) const;
    // True when the element is real, i.e. fixed by complex conjugation.
    bool is_real() const { return conj() == *this; }

    // The Galois automorphism ζ ↦ ζ^k (gcd(k, N) = 1).
    Cyclo galois(long k) const;
    // Complex conjugation (= galois(-1)).
    Cyclo conj() const { return galois(-1); }
    // The same number in Q(ζ_M), N | M.
    Cyclo lift(const FieldPtr& M) const;
    // The same number in the subfield Q(ζ_n), n | N, if it lies there (exact; false otherwise).
    bool descend(const FieldPtr& n, Cyclo* out) const;

    // Power-basis coefficients (exactly φ(N) rationals).
    std::vector<Fmpq> coefficients() const;
    static Cyclo from_coefficients(FieldPtr K, const std::vector<Fmpq>& c);
    // Canonical JSON {"N": N, "c": [...]} and back.
    nlohmann::json to_json() const;
    static Cyclo from_json(const nlohmann::json& j);
    // Human-readable sum of terms "a*z^k" (z = ζ_N), for messages and tests.
    std::string str() const;

    // The complex value at ζ_N = e^{2πi/N}, as a ball at `prec` bits.
    void to_acb(acb_t out, slong prec) const;
    // The sign of a real element (-1, 0, 1), decided exactly for 0 and by certified balls otherwise.
    int real_sign() const;

private:
    FieldPtr K_;
    mutable nf_elem_t x_;  // FLINT functions take non-const pointers
};

// Q(ζ_lcm(a, b)).
FieldPtr common_field(const FieldPtr& a, const FieldPtr& b);

// A term of the Anyon Atlas exact syntax: an integer coefficient times E(p/q) = e^{2πi p/q}, or a
// plain integer (q = 1, p = 0).
struct AtlasTerm {
    Fmpz coeff;
    Fmpq exponent;  // p/q (reduced, in [0, 1)); 0 for a plain integer
};
// Parses "[±][n*]E(p/q) ± …" / "[±]n ± …" (doc/atlas-fields.md). Throws std::invalid_argument.
std::vector<AtlasTerm> parse_atlas_terms(const std::string& expr);
// The least N such that every term lives in Q(ζ_N) (lcm of the exponent denominators).
ulong atlas_conductor(const std::vector<AtlasTerm>& terms);
// The element in K (whose N must be a multiple of every exponent denominator).
Cyclo atlas_to_cyclo(const std::vector<AtlasTerm>& terms, const FieldPtr& K);

}  // namespace voa::core
