#include "core/md_ops.hpp"

#include <numeric>

namespace voa::core {

namespace {
Fmpq frac(const Fmpq& x, long m) {  // x mod m in [0, m)
    Fmpq q = x / Fmpq(m);
    Fmpz fl;
    fmpz_fdiv_q(fl.get(), fmpq_numref(q.get()), fmpq_denref(q.get()));
    Fmpq f;
    fmpq_set_fmpz_frac(f.get(), fl.get(), Fmpz(1).get());
    return x - Fmpq(m) * f;
}
}  // namespace

ModularData conjugate(const ModularData& md) {
    ModularData o = md;
    o.source_id = md.source_id.empty() ? "" : md.source_id + "*";
    for (auto& row : o.S)
        for (auto& x : row) x = x.conj();
    for (auto& h : o.h) h = frac(Fmpq(0) - h, 1);
    o.c_mod8 = frac(Fmpq(0) - md.c_mod8, 8);
    return o;
}

ModularData deligne_product(const ModularData& a, const ModularData& b) {
    ModularData o;
    o.source_id = a.source_id + "x" + b.source_id;
    o.rank = a.rank * b.rank;
    const ulong g = a.N(), h = b.N();
    const ulong l = g / std::gcd(g, h) * h;
    o.K = CycloField::get(l);
    std::vector<std::vector<Cyclo>> Sa(a.S.size()), Sb(b.S.size());
    for (size_t i = 0; i < a.S.size(); ++i)
        for (const auto& x : a.S[i]) Sa[i].push_back(x.lift(o.K));
    for (size_t i = 0; i < b.S.size(); ++i)
        for (const auto& x : b.S[i]) Sb[i].push_back(x.lift(o.K));
    o.S.assign(static_cast<size_t>(o.rank), std::vector<Cyclo>(static_cast<size_t>(o.rank), Cyclo(o.K)));
    for (int i = 0; i < a.rank; ++i)
        for (int j = 0; j < b.rank; ++j) {
            const size_t r = static_cast<size_t>(i * b.rank + j);
            o.h.push_back(frac(a.h[static_cast<size_t>(i)] + b.h[static_cast<size_t>(j)], 1));
            for (int k = 0; k < a.rank; ++k)
                for (int m = 0; m < b.rank; ++m)
                    o.S[r][static_cast<size_t>(k * b.rank + m)] = Sa[static_cast<size_t>(i)][static_cast<size_t>(k)] * Sb[static_cast<size_t>(j)][static_cast<size_t>(m)];
        }
    o.c_mod8 = frac(a.c_mod8 + b.c_mod8, 8);
    return o;
}

ModularData descend_to_ord_t(const ModularData& md) {
    const ulong ordT = md.ord_T();
    if (md.N() == ordT || md.N() % ordT != 0) return md;
    const FieldPtr F = CycloField::get(ordT);
    std::vector<std::vector<Cyclo>> S2(md.S.size());
    for (size_t a = 0; a < md.S.size(); ++a)
        for (const auto& x : md.S[a]) {
            Cyclo y(F);
            if (!x.descend(F, &y)) return md;
            S2[a].push_back(std::move(y));
        }
    ModularData o = md;
    o.S = std::move(S2);
    o.K = F;
    return o;
}

CanonicalForm canonical_after_descent(const ModularData& md) { return canonical_form(descend_to_ord_t(md)); }

}  // namespace voa::core
