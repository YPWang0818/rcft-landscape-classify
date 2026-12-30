#include "catalogue/glue.hpp"

#include <algorithm>

#include "charlib/holomorphic.hpp"

namespace voa::catalogue {

using core::Fmpq;
using core::Fmpz;

int reduced_row(const GlueTarget& t, int a) {
    const int nred = 1 + t.n_selfdual + t.n_pairs;
    return a < nred ? a : a - t.n_pairs;
}

GlueStatus glue(const GlueTarget& t, const Partner& p, int min_checked) {
    const int r = static_cast<int>(p.row_map.size());
    // the holomorphic character of the total (coefficient 1 is free at 24)
    const int total = p.total;
    bool any_tested = false;
    std::vector<std::vector<int>> autos = t.automorphisms;
    if (autos.empty()) {
        autos.emplace_back(r);
        for (int i = 0; i < r; ++i) autos.back()[static_cast<size_t>(i)] = i;
    }
    for (const auto& sigma : autos) {
        // π(a): the partner module glued to target primary a
        std::vector<int> pi(static_cast<size_t>(r), -1);
        for (int m = 0; m < r; ++m) pi[static_cast<size_t>(sigma[static_cast<size_t>(p.row_map[static_cast<size_t>(m)])])] = m;
        // shifts and the depth to which g is exact
        std::vector<long> k(static_cast<size_t>(r));
        long n_max = 1L << 30;
        bool integral = true;
        for (int a = 0; a < r && integral; ++a) {
            const int j = reduced_row(t, a), m = pi[static_cast<size_t>(a)];
            const Fmpq sh = t.h[static_cast<size_t>(j)] + p.h[static_cast<size_t>(m)];
            if (!fmpz_is_one(fmpq_denref(sh.get()))) {
                integral = false;
                break;
            }
            k[static_cast<size_t>(a)] = fmpz_get_si(fmpq_numref(sh.get()));
            n_max = std::min<long>(n_max, k[static_cast<size_t>(a)] + static_cast<long>(std::min(t.rows[static_cast<size_t>(j)].size(), p.rows[static_cast<size_t>(m)].size())) - 1);
        }
        if (!integral || n_max < 0) continue;
        std::vector<Fmpz> g(static_cast<size_t>(n_max) + 1);
        for (int a = 0; a < r; ++a) {
            const auto& x = t.rows[static_cast<size_t>(reduced_row(t, a))];
            const auto& y = p.rows[static_cast<size_t>(pi[static_cast<size_t>(a)])];
            const long ka = k[static_cast<size_t>(a)];
            for (size_t n = 0; n < x.size() && static_cast<long>(n) + ka <= n_max; ++n) {
                if (fmpz_is_zero(x[n].get())) continue;
                for (size_t m = 0; m < y.size() && static_cast<long>(n + m) + ka <= n_max; ++m)
                    fmpz_addmul(g[n + m + static_cast<size_t>(ka)].get(), x[n].get(), y[m].get());
            }
        }
        const charlib::Series H = charlib::holomorphic_series(total, 0, static_cast<int>(g.size()));
        const size_t first = total == 24 ? 2 : 1;
        if (g.size() < first + static_cast<size_t>(min_checked)) continue;
        any_tested = true;
        if (!fmpz_is_one(g[0].get())) continue;  // m = 1: one vacuum
        bool ok = true;
        for (size_t i = first; i < g.size() && ok; ++i) ok = g[i] == H[i];
        if (ok && total == 24) {
            const long N = fmpz_get_si(g[1].get());
            bool listed = false;
            for (const auto& a : charlib::schellekens_list()) listed = listed || charlib::algebra_data(a).dim == N;
            ok = listed;
        }
        if (ok) return GlueStatus::glue;
    }
    return any_tested ? GlueStatus::not_modular : GlueStatus::untested;
}

}  // namespace voa::catalogue
