// the Kac-Peterson numerator: sum over x = lambda + rho + m gamma of prod_{alpha > 0} (x, alpha), by exponent
#include <stdexcept>
#include "charlib/native.hpp"

namespace voa::charlib::native {

ZVec kp_numerator(const ShiftedLattice &L, const std::vector<std::vector<int64_t>> &galpha, __int128 q0,
                  __int128 den, long nterms) {
    ZVec N(nterms);
    const int r = L.r;
    const size_t P = galpha.empty() ? 0 : galpha[0].size();
    __int128 bound = q0 + den * (__int128)(nterms - 1);
    fmpz_t prod;
    fmpz_init(prod);
    std::vector<__int128> X(r);
    enumerate(L, bound, [&](const std::vector<int64_t> &n, __int128 q) {
        __int128 dq = q - q0;
        if (dq < 0) throw std::runtime_error("kp_numerator: a point below the leading exponent");
        if (dq % den != 0) throw std::runtime_error("kp_numerator: exponent is not an integer offset");
        long j = (long)(dq / den);
        if (j >= nterms) return;
        for (int i = 0; i < r; i++) X[i] = (__int128)L.A[i] + (__int128)L.B[i] * n[i];
        fmpz_one(prod);
        for (size_t a = 0; a < P; a++) {
            __int128 dot = 0;
            for (int i = 0; i < r; i++) dot += X[i] * galpha[i][a];
            if (dot == 0) { fmpz_zero(prod); break; }
            if (dot >= INT64_MIN && dot <= INT64_MAX) {
                fmpz_mul_si(prod, prod, (slong)dot);
            } else {
                fmpz_t t;
                fmpz_init(t);
                // split into 64-bit halves
                __int128 hi = dot >> 62, lo = dot - (hi << 62);
                fmpz_set_si(t, (slong)hi);
                fmpz_mul_2exp(t, t, 62);
                fmpz_add_si(t, t, (slong)lo);
                fmpz_mul(prod, prod, t);
                fmpz_clear(t);
            }
        }
        fmpz_add(N[j], N[j], prod);
    });
    fmpz_clear(prod);
    return N;
}

}  // namespace voa::charlib::native
