#include "core/flint.hpp"

#include <flint/fmpq.h>

#include <memory>
#include <stdexcept>

namespace voa::core {

namespace {
struct FlintStr {
    char* p;
    ~FlintStr() { flint_free(p); }
};
}  // namespace

Fmpz::Fmpz(const std::string& s) {
    fmpz_init(v_);
    if (s.empty() || fmpz_set_str(v_, s.c_str(), 10) != 0) {
        fmpz_clear(v_);
        throw std::invalid_argument("not an integer: '" + s + "'");
    }
}

std::string Fmpz::str() const {
    FlintStr t{fmpz_get_str(nullptr, 10, v_)};
    return t.p;
}

Fmpq::Fmpq(long num, long den) {
    if (den == 0) throw std::invalid_argument("zero denominator");
    fmpq_init(v_);
    fmpq_set_si(v_, num, static_cast<ulong>(den < 0 ? -den : den));
    if (den < 0) fmpq_neg(v_, v_);
}

Fmpq::Fmpq(const std::string& s) {
    fmpq_init(v_);
    const auto slash = s.find('/');
    Fmpz num(slash == std::string::npos ? s : s.substr(0, slash));
    Fmpz den(slash == std::string::npos ? std::string("1") : s.substr(slash + 1));
    if (fmpz_is_zero(den.get())) {
        fmpq_clear(v_);
        throw std::invalid_argument("zero denominator in '" + s + "'");
    }
    fmpq_set_fmpz_frac(v_, num.get(), den.get());
}

std::string Fmpq::str() const {
    FlintStr t{fmpq_get_str(nullptr, 10, v_)};
    return t.p;
}

Fmpq Fmpq::operator+(const Fmpq& o) const { Fmpq r; fmpq_add(r.v_, v_, o.v_); return r; }
Fmpq Fmpq::operator-(const Fmpq& o) const { Fmpq r; fmpq_sub(r.v_, v_, o.v_); return r; }
Fmpq Fmpq::operator*(const Fmpq& o) const { Fmpq r; fmpq_mul(r.v_, v_, o.v_); return r; }
Fmpq Fmpq::operator/(const Fmpq& o) const {
    if (o.is_zero()) throw std::domain_error("division by zero");
    Fmpq r;
    fmpq_div(r.v_, v_, o.v_);
    return r;
}

Fmpq Fmpq::mod(const Fmpq& m) const {
    if (fmpq_sgn(m.v_) <= 0) throw std::invalid_argument("mod: modulus must be positive");
    // x - m * floor(x / m)
    Fmpq q = *this / m;
    Fmpz fl;
    fmpz_fdiv_q(fl.get(), fmpq_numref(q.v_), fmpq_denref(q.v_));
    Fmpq flq;
    fmpq_set_fmpz_frac(flq.v_, fl.get(), Fmpz(1).get());
    return *this - m * flq;
}

}  // namespace voa::core
