// truncated q-series over fmpz
#include "charlib/native.hpp"

namespace voa::charlib::native {

static void to_poly(fmpz_poly_t p, const ZVec &a) {
    fmpz_poly_fit_length(p, (slong)a.size());
    for (size_t i = 0; i < a.size(); i++) fmpz_poly_set_coeff_fmpz(p, (slong)i, a[i]);
}

static ZVec from_poly(const fmpz_poly_t p, long n) {
    ZVec out(n);
    for (long i = 0; i < n; i++) fmpz_poly_get_coeff_fmpz(out[i], p, i);
    return out;
}

ZVec mul_trunc(const ZVec &a, const ZVec &b, long n) {
    fmpz_poly_t pa, pb, pc;
    fmpz_poly_init(pa); fmpz_poly_init(pb); fmpz_poly_init(pc);
    to_poly(pa, a); to_poly(pb, b);
    fmpz_poly_mullow(pc, pa, pb, n);
    ZVec out = from_poly(pc, n);
    fmpz_poly_clear(pa); fmpz_poly_clear(pb); fmpz_poly_clear(pc);
    return out;
}

// prod (1 - q^m) mod q^n by Euler's pentagonal theorem
static void euler(fmpz_poly_t p, long n) {
    fmpz_poly_zero(p);
    for (long k = 0;; k++) {
        bool any = false;
        for (int s = 0; s < 2; s++) {
            long kk = s ? -k : k;
            if (s && k == 0) continue;
            long e = kk * (3 * kk - 1) / 2;
            if (e < n) {
                any = true;
                fmpz_poly_set_coeff_si(p, e, (k % 2) ? -1 : 1);
            }
        }
        if (!any) break;
    }
}

ZVec eta_power(long d, long n) {
    fmpz_poly_t e, r;
    fmpz_poly_init(e); fmpz_poly_init(r);
    euler(e, n);
    fmpz_poly_pow_trunc(r, e, (ulong)d, n);
    ZVec out = from_poly(r, n);
    fmpz_poly_clear(e); fmpz_poly_clear(r);
    return out;
}

ZVec inv_eta_power(long d, long n) {
    fmpz_poly_t e, p, r;
    fmpz_poly_init(e); fmpz_poly_init(p); fmpz_poly_init(r);
    euler(e, n);
    fmpz_poly_pow_trunc(p, e, (ulong)d, n);
    fmpz_poly_inv_series(r, p, n);
    ZVec out = from_poly(r, n);
    fmpz_poly_clear(e); fmpz_poly_clear(p); fmpz_poly_clear(r);
    return out;
}

}  // namespace voa::charlib::native
