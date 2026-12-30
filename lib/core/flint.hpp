#pragma once
// Small RAII wrappers over FLINT scalars used throughout the engine (exact integers and rationals).
#include <flint/fmpq.h>
#include <flint/fmpz.h>

#include <string>
#include <utility>

namespace voa::core {

class Fmpz {
public:
    Fmpz() { fmpz_init(v_); }
    Fmpz(long x) { fmpz_init_set_si(v_, x); }  // NOLINT: implicit from integers is convenient
    Fmpz(int x) : Fmpz(static_cast<long>(x)) {}  // NOLINT (a literal 0 would also convert to fmpz_t)
    explicit Fmpz(const fmpz_t x) { fmpz_init_set(v_, x); }
    explicit Fmpz(const std::string& s);
    Fmpz(const Fmpz& o) { fmpz_init_set(v_, o.v_); }
    Fmpz(Fmpz&& o) noexcept { fmpz_init(v_); fmpz_swap(v_, o.v_); }
    Fmpz& operator=(const Fmpz& o) { fmpz_set(v_, o.v_); return *this; }
    Fmpz& operator=(Fmpz&& o) noexcept { fmpz_swap(v_, o.v_); return *this; }
    ~Fmpz() { fmpz_clear(v_); }

    fmpz* get() { return v_; }
    const fmpz* get() const { return v_; }
    std::string str() const;
    bool operator==(const Fmpz& o) const { return fmpz_equal(v_, o.v_) != 0; }
    bool operator!=(const Fmpz& o) const { return !(*this == o); }
    bool operator<(const Fmpz& o) const { return fmpz_cmp(v_, o.v_) < 0; }

private:
    fmpz_t v_;
};

class Fmpq {
public:
    Fmpq() { fmpq_init(v_); }
    Fmpq(long num, long den = 1);  // NOLINT
    Fmpq(int num) : Fmpq(static_cast<long>(num)) {}  // NOLINT (a literal 0 would also convert to fmpq_t)
    explicit Fmpq(const fmpq_t x) { fmpq_init(v_); fmpq_set(v_, x); }
    // "p/q" or "p"; throws std::invalid_argument on malformed input or zero denominator.
    explicit Fmpq(const std::string& s);
    Fmpq(const Fmpq& o) { fmpq_init(v_); fmpq_set(v_, o.v_); }
    Fmpq(Fmpq&& o) noexcept { fmpq_init(v_); fmpq_swap(v_, o.v_); }
    Fmpq& operator=(const Fmpq& o) { fmpq_set(v_, o.v_); return *this; }
    Fmpq& operator=(Fmpq&& o) noexcept { fmpq_swap(v_, o.v_); return *this; }
    ~Fmpq() { fmpq_clear(v_); }

    fmpq* get() { return v_; }
    const fmpq* get() const { return v_; }
    // Canonical text: "p/q" with q > 1, or "p".
    std::string str() const;
    bool operator==(const Fmpq& o) const { return fmpq_equal(v_, o.v_) != 0; }
    bool operator!=(const Fmpq& o) const { return !(*this == o); }
    bool operator<(const Fmpq& o) const { return fmpq_cmp(v_, o.v_) < 0; }
    Fmpq operator+(const Fmpq& o) const;
    Fmpq operator-(const Fmpq& o) const;
    Fmpq operator*(const Fmpq& o) const;
    Fmpq operator/(const Fmpq& o) const;
    // The representative of x mod m in [0, m) (m > 0).
    Fmpq mod(const Fmpq& m) const;
    bool is_zero() const { return fmpq_is_zero(v_) != 0; }

private:
    fmpq_t v_;
};

}  // namespace voa::core
