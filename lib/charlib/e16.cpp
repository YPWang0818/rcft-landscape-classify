// Commutants in V_{E8+E8} of an embedded affine algebra, after an earlier Python implementation: e16_commutant.py
// (pieces_from_coroots, copy_branching, su2_coset / affine_coset.coset for the diagonal factors, multiplicity_spaces),
// c8_branch.py (split_regular, branching_with_regular) and the kind e16_commutant of charlib/kinds/commutant.py
// (build_e16: the depth loop, extend, _check_counts, _assemble, equal_split).
//   V_{E8+E8} = sum_lambda L(lambda) (x) B_lambda: each copy of V_E8 is branched under the pieces it holds (lattice
//   branching; the coset decomposition of the lattice under a regular simply-laced level-1 piece; or, for F4,1 with
//   sl2s in its centraliser g2, V_E8 = F4(0) G2(0) + F4(26) G2(7)), the diagonal factors by the coset rule
//   L_ka(a) (x) L_kb(b) = sum_j L_(ka+kb)(j) (x) C^{ab}_j.
#include <algorithm>
#include <cstdlib>
#include <map>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/branching.hpp"
#include "charlib/lattice.hpp"

namespace voa::charlib {

using namespace branch;

namespace {

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }
long int_of(const Fmpq& x, const char* what) {
    if (!is_int(x)) throw std::logic_error(std::string("e16_commutant: ") + what + " is not an integer");
    return fmpz_get_si(fmpq_numref(x.get()));
}
Fmpq parse_q(const json& e) { return e.is_string() ? Fmpq(e.get<std::string>()) : Fmpq(e.get<long>()); }
IV json_iv(const json& j) {
    IV o;
    for (const auto& x : j) o.push_back(x.get<long>());
    return o;
}

Fmpq ip(const std::vector<IV>& G, const QV& a, const QV& b) {
    Fmpq s;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].is_zero()) continue;
        for (size_t j = 0; j < b.size(); ++j)
            if (!b[j].is_zero()) s = s + a[i] * Fmpq(G[i][j]) * b[j];
    }
    return s;
}

struct Piece {
    int side;
    long index;
    std::vector<QV> crs;  // 8 coordinates per simple coroot
};
struct EFac {
    Factor full;  // 16 coordinates, the factor's level
    std::vector<Piece> pieces;
};

// as pieces_from_coroots of the Python original: the restriction to each copy; the index is half the least norm of its simple coroots
std::vector<Piece> pieces_from_coroots(const Factor& f, const std::vector<IV>& E8) {
    std::vector<Piece> out;
    for (int side : {0, 1}) {
        std::vector<QV> crs;
        for (const auto& c : f.coroots) crs.push_back(QV(c.begin() + 8 * side, c.begin() + 8 * side + 8));
        std::vector<Fmpq> norms;
        for (const auto& c : crs) norms.push_back(ip(E8, c, c));
        const bool all0 = std::all_of(norms.begin(), norms.end(), [](const Fmpq& x) { return x.is_zero(); });
        if (all0) continue;
        if (std::any_of(norms.begin(), norms.end(), [](const Fmpq& x) { return x.is_zero(); }))
            throw std::invalid_argument("e16_commutant: a piece of a simple factor vanishes on some but not all simple coroots");
        Fmpq mn = norms[0];
        for (const auto& x : norms)
            if (x < mn) mn = x;
        out.push_back({side, int_of(mn / Fmpq(2), "the index of a piece"), crs});
    }
    long sum = 0;
    for (const auto& p : out) sum += p.index;
    if (sum != f.level) throw std::invalid_argument("e16_commutant: the indices of the pieces do not add up to the level");
    return out;
}

std::vector<EFac> normalize_factors(const json& factors) {
    const auto E8 = e8_gram();
    std::vector<EFac> out;
    for (const auto& f : factors) {
        EFac e{make_factor(f), {}};
        if (f.contains("pieces") && !f.at("pieces").empty()) {
            for (const auto& p : f.at("pieces")) {
                Piece pc{p.at(0).get<int>(), p.at(1).get<long>(), {}};
                for (const auto& c : p.at(2)) {
                    QV v;
                    for (const auto& x : c) v.push_back(parse_q(x));
                    pc.crs.push_back(v);
                }
                e.pieces.push_back(std::move(pc));
            }
        } else {
            e.pieces = pieces_from_coroots(e.full, E8);
        }
        out.push_back(std::move(e));
    }
    return out;
}

using Labels = std::vector<IV>;  // one per factor of the spec, empty = no piece in this copy
using CopyB = std::map<Labels, std::map<long, Fmpz>>;  // absolute (integer) L0 grades in V_E8

// z with v = sum z_i rows_i (Python original: c8_branch._solve), checked
QV solve(const std::vector<QV>& GP, const std::vector<QV>& P, const std::vector<IV>& G, const QV& v) {
    const auto Gi = lattice::qinverse(GP);
    QV rhs;
    for (const auto& r : P) rhs.push_back(ip(G, r, v));
    QV z(P.size());
    for (size_t i = 0; i < P.size(); ++i)
        for (size_t j = 0; j < P.size(); ++j) z[i] = z[i] + Gi[i][j] * rhs[j];
    for (size_t t = 0; t < v.size(); ++t) {
        Fmpq b;
        for (size_t i = 0; i < P.size(); ++i) b = b + z[i] * P[i][t];
        if (b != v[t]) throw std::logic_error("e16_commutant: a vector is not in the span of P");
    }
    return z;
}

// as c8_branch.branching_with_regular of the Python original: V_L = sum over L/(X + P) of L_X(lambda) (x) V_{P + mu}, X regular level 1
CopyB branching_with_regular(const std::vector<IV>& G, size_t x_index, const std::vector<Factor>& sf, long n) {
    const size_t r = G.size();
    const Factor& fx = sf[x_index];
    const std::vector<QV>& X = fx.coroots;
    std::vector<QV> GXrows;
    for (const auto& x : X) {
        QV row(r);
        for (size_t i = 0; i < r; ++i)
            for (size_t j = 0; j < r; ++j) row[i] = row[i] + Fmpq(G[i][j]) * x[j];
        GXrows.push_back(row);
    }
    const std::vector<QV> P = lattice::kernel_basis(GXrows);
    std::vector<QV> GX(X.size(), QV(X.size())), GP(P.size(), QV(P.size()));
    for (size_t a = 0; a < X.size(); ++a)
        for (size_t b = 0; b < X.size(); ++b) GX[a][b] = ip(G, X[a], X[b]);
    for (size_t a = 0; a < P.size(); ++a)
        for (size_t b = 0; b < P.size(); ++b) GP[a][b] = ip(G, P[a], P[b]);
    std::vector<QV> basis = X;
    basis.insert(basis.end(), P.begin(), P.end());
    const auto reps = lattice::coset_reps(basis, r);
    const auto Ginv = lattice::qinverse(GX);
    const auto labels = fx.integrable();
    auto weight_of = [&](const IV& lab) {
        QV w(X.size());
        for (size_t j = 0; j < X.size(); ++j)
            for (size_t i = 0; i < X.size(); ++i) w[j] = w[j] + Fmpq(lab[i]) * Ginv[i][j];
        return w;
    };
    struct Coset {
        IV lab;
        QV mu;
        Fmpq hx;
    };
    std::vector<Coset> cosets;
    for (const auto& v : reps) {
        QV pr(X.size());
        for (size_t j = 0; j < X.size(); ++j) pr[j] = ip(G, X[j], v);
        QV lam(X.size());
        for (size_t i = 0; i < X.size(); ++i)
            for (size_t j = 0; j < X.size(); ++j) lam[i] = lam[i] + Ginv[i][j] * pr[j];
        QV rest(v);
        for (size_t t = 0; t < r; ++t)
            for (size_t i = 0; i < X.size(); ++i) rest[t] = rest[t] - lam[i] * X[i][t];
        QV mu = P.empty() ? QV{} : solve(GP, P, G, rest);
        for (auto& x : mu) x = x.mod(Fmpq(1));
        const IV* pick = nullptr;
        for (const auto& lab : labels) {
            const QV w = weight_of(lab);
            bool ok = true;
            for (size_t j = 0; j < X.size() && ok; ++j) ok = is_int(lam[j] - w[j]);
            if (ok) {
                pick = &lab;
                break;
            }
        }
        if (!pick) throw std::logic_error("e16_commutant: no level-1 module for a coset of L/(X + P)");
        cosets.push_back({*pick, mu, fx.h(*pick)});
    }
    std::vector<IV> GPi;
    for (const auto& row : GP) {
        IV o;
        for (const auto& x : row) o.push_back(int_of(x, "a Gram entry of P"));
        GPi.push_back(o);
    }
    std::vector<size_t> rest_ix;
    std::vector<Factor> rest_sf;
    for (size_t i = 0; i < sf.size(); ++i) {
        if (i == x_index) continue;
        std::vector<QV> crs;
        for (const auto& c : sf[i].coroots) crs.push_back(solve(GP, P, G, c));
        rest_sf.push_back(bare_factor(sf[i].series, sf[i].n, sf[i].level, std::move(crs)));
        rest_ix.push_back(i);
    }
    CopyB out;
    for (const auto& cs : cosets) {
        if (!rest_sf.empty()) {
            if (P.empty()) throw std::logic_error("e16_commutant: factors beside a regular piece of full rank");
            const Branching B = branching_functions(GPi, rest_sf, n, cs.mu);
            for (const auto& [lam, byt] : B.B) {
                Labels labs(sf.size());
                labs[x_index] = cs.lab;
                size_t o = 0;
                for (size_t k = 0; k < rest_sf.size(); ++k) {
                    labs[rest_ix[k]] = IV(lam.begin() + static_cast<long>(o), lam.begin() + static_cast<long>(o + static_cast<size_t>(rest_sf[k].rank())));
                    o += static_cast<size_t>(rest_sf[k].rank());
                }
                auto& acc = out[labs];
                for (const auto& [t, m] : byt) {
                    const long g = int_of(cs.hx + B.low + Fmpq(t), "a grade");
                    if (g <= n) fmpz_add(acc[g].get(), acc[g].get(), m.get());
                }
            }
        } else {
            Labels labs(sf.size());
            labs[x_index] = cs.lab;
            auto& acc = out[labs];
            Fmpq low;
            Series U{Fmpz(1)};
            if (!P.empty()) std::tie(low, U) = unflavoured(GPi, n, cs.mu);
            for (size_t t = 0; t < U.size(); ++t) {
                if (fmpz_is_zero(U[t].get())) continue;
                const long g = int_of(cs.hx + low + Fmpq(static_cast<long>(t)), "a grade");
                if (g <= n) fmpz_add(acc[g].get(), acc[g].get(), U[t].get());
            }
        }
    }
    return out;
}

const std::map<long, IV> G2_SL2 = {{1, {0, 1}}, {3, {2, 3}}, {4, {2, 4}}, {28, {6, 10}}};  // (short, long) g2 coordinates

// as e16_commutant.copy_branching of the Python original
CopyB copy_branching(const std::vector<EFac>& facs, int copy, long depth) {
    const auto E8 = e8_gram();
    std::vector<Factor> sf;
    std::vector<size_t> where;
    for (size_t i = 0; i < facs.size(); ++i)
        for (const auto& p : facs[i].pieces)
            if (p.side == copy) {
                sf.push_back(bare_factor(facs[i].full.series, facs[i].full.n, p.index, p.crs));
                where.push_back(i);
            }
    const size_t nf = facs.size();
    if (sf.empty()) return CopyB{{Labels(nf), {{0, Fmpz(1)}}}};
    if (sf.size() == 1 && sf[0].level == 1 && (sf[0].series == "G2" || sf[0].series == "F4"))
        throw std::invalid_argument("e16_commutant: the conformal embedding G2,1 x F4,1 path is not ported (no tracked spec uses it)");
    // F4,1 with sl2 pieces (or g2 itself) in its centraliser g2: V_E8 = F4(0) G2(0) + F4(26) G2(7)
    std::vector<size_t> f4, rest;
    for (size_t j = 0; j < sf.size(); ++j) (sf[j].series == "F4" && sf[j].level == 1 ? f4 : rest).push_back(j);
    bool sl2s = !rest.empty();
    std::vector<long> lev;
    for (size_t j : rest) {
        sl2s = sl2s && sf[j].series == "A" && sf[j].rank() == 1;
        lev.push_back(sf[j].level);
    }
    std::sort(lev.begin(), lev.end());
    sl2s = sl2s && (lev == std::vector<long>{1} || lev == std::vector<long>{3} || lev == std::vector<long>{4} || lev == std::vector<long>{28} ||
                    lev == std::vector<long>{1, 3});
    const bool whole = rest.size() == 1 && sf[rest[0]].series == "G2" && sf[rest[0]].level == 1;
    if (f4.size() == 1 && (sl2s || whole) && !std::getenv("RCFT_E16_GENERIC")) {
        const std::string kF4 = "F4,1", kG2 = "G2,1";
        const Block& F4b = block(kF4);
        const Block& G2b = block(kG2);
        const Factor g2 = bare_factor("G2", json(), 1);
        std::vector<Factor> sub;
        std::vector<QV> forms;
        if (whole) {
            sub.push_back(bare_factor("G2", json(), 1));
            forms = {QV{Fmpq(1), Fmpq(0)}, QV{Fmpq(0), Fmpq(1)}};
        } else {
            for (size_t j : rest) {
                sub.push_back(bare_factor("A", json(1), sf[j].level));
                const IV& c = G2_SL2.at(sf[j].level);
                forms.push_back(QV{Fmpq(c[0]), Fmpq(c[1])});
            }
        }
        CopyB out;
        for (const auto& fl : F4b.labels()) {
            const Fmpq hf = F4b.h(fl);
            json gl;
            for (const auto& l : G2b.labels())
                if (G2b.h(l).is_zero() == hf.is_zero()) {
                    gl = l;
                    break;
                }
            const Fmpq h0 = G2b.h(gl);
            const auto chi = refined_character(g2, json_iv(gl), depth);
            for (const auto& [eta, acc] : peel_levels(*chi, sub, forms, depth)) {
                Labels labs(nf);
                labs[where[f4[0]]] = json_iv(fl);
                for (size_t k = 0; k < rest.size(); ++k) labs[where[rest[k]]] = eta[k];
                std::map<long, Fmpz> by;
                for (const auto& [g, m] : acc) {
                    const Fmpq x = hf + h0 + Fmpq(g);
                    if (Fmpq(depth) < x) continue;
                    by[int_of(x, "a grade")] = m;
                }
                if (!by.empty()) out[labs] = std::move(by);
            }
        }
        return out;
    }
    // a regular simply-laced level-1 piece (E6, E7, D_n, A_n with n >= 2)
    for (size_t j = 0; j < sf.size(); ++j) {
        const auto& s = sf[j];
        const bool reg = s.level == 1 && (s.series == "A" || s.series == "D" || s.series == "E6" || s.series == "E7") && !(s.series == "A" && s.rank() == 1);
        if (!reg) continue;
        CopyB out;
        for (const auto& [lc, byg] : branching_with_regular(E8, j, sf, depth)) {
            Labels labs(nf);
            for (size_t k = 0; k < where.size(); ++k) labs[where[k]] = lc[k];
            out[labs] = byg;
        }
        return out;
    }
    const Branching B = branching_functions(E8, sf, depth);
    CopyB out;
    for (const auto& [lam, byt] : B.B) {
        Labels labs(nf);
        size_t o = 0;
        for (size_t k = 0; k < sf.size(); ++k) {
            labs[where[k]] = IV(lam.begin() + static_cast<long>(o), lam.begin() + static_cast<long>(o + static_cast<size_t>(sf[k].rank())));
            o += static_cast<size_t>(sf[k].rank());
        }
        out[labs] = byt;  // low = 0: grades are absolute
    }
    return out;
}

Series dense(const std::map<long, Fmpz>& by, long top, long& g0) {
    g0 = by.begin()->first;
    Series a(static_cast<size_t>(std::max<long>(0, top - g0 + 1)));
    for (const auto& [g, m] : by)
        if (g - g0 < static_cast<long>(a.size())) a[static_cast<size_t>(g - g0)] = m;
    return a;
}

// as e16_commutant.multiplicity_spaces of the Python original
std::vector<MSpace> multiplicity_spaces(const std::vector<EFac>& facs, int n, long depth) {
    std::vector<Factor> full;
    for (const auto& f : facs) full.push_back(f.full);
    const CopyB Ba = copy_branching(facs, 0, depth), Bb = copy_branching(facs, 1, depth);
    std::vector<size_t> diag;
    for (size_t i = 0; i < facs.size(); ++i)
        if (facs[i].pieces.size() == 2) {
            if (facs[i].pieces[0].side != 0 || facs[i].pieces[1].side != 1) throw std::invalid_argument("e16_commutant: pieces out of order");
            diag.push_back(i);
        }
    std::map<IV, std::map<long, Fmpz>> total;
    const int L1 = static_cast<int>(depth) + 1;
    for (const auto& [la, ga] : Ba)
        for (const auto& [lb, gb] : Bb) {
            Labels base(facs.size());
            for (size_t i = 0; i < facs.size(); ++i) base[i] = la[i].empty() ? lb[i] : la[i];
            Series one(static_cast<size_t>(L1));
            one[0] = Fmpz(1);
            std::vector<std::pair<Labels, Series>> combos{{base, one}};
            for (size_t i : diag) {
                const auto cs = coset(facs[i].full, facs[i].pieces[0].index, la[i], facs[i].pieces[1].index, lb[i], depth);
                std::vector<std::pair<Labels, Series>> nx;
                for (const auto& [labs, ser] : combos)
                    for (const auto& [j, cser] : cs) {
                        Labels l2 = labs;
                        l2[i] = j;
                        nx.push_back({l2, series_mul(ser, cser, L1)});
                    }
                combos = std::move(nx);
            }
            long a0 = 0, b0 = 0;
            const Series A = dense(ga, depth, a0), B = dense(gb, depth, b0);
            const long L = depth - a0 - b0 + 1;
            if (L <= 0) continue;
            const Series P = series_mul(A, B, static_cast<int>(L));
            for (const auto& [labs, ser] : combos) {
                IV lam;
                for (const auto& l : labs) lam.insert(lam.end(), l.begin(), l.end());
                auto& acc = total[lam];
                const Series Q = series_mul(P, ser, static_cast<int>(L));
                for (long i = 0; i < L; ++i)
                    if (!fmpz_is_zero(Q[static_cast<size_t>(i)].get())) fmpz_add(acc[a0 + b0 + i].get(), acc[a0 + b0 + i].get(), Q[static_cast<size_t>(i)].get());
            }
        }
    std::vector<MSpace> out;
    for (auto& [lam, by] : total) {
        for (auto it = by.begin(); it != by.end();) it = fmpz_is_zero(it->second.get()) ? by.erase(it) : std::next(it);
        if (by.empty()) continue;
        const long g0 = by.begin()->first;
        Series ser;
        for (int i = 0; i < n; ++i) {
            auto it = by.find(g0 + i);
            ser.push_back(it == by.end() ? Fmpz(0) : it->second);
        }
        out.push_back({Fmpq(g0) - affine_weight(full, lam), ser, lam, g0});
    }
    return out;
}

// the kind e16_commutant: Com_{V_E8+E8}(Ex_H(blocks)) (Python original: charlib/kinds/commutant.py build_e16)
CharTable build_e16_commutant(const json& spec, int n) {
    const auto facs = normalize_factors(spec.at("factors"));
    const auto blocks = spec.at("blocks").get<std::vector<std::string>>();
    std::vector<json> gens;
    if (spec.contains("generators"))
        for (const auto& g : spec.at("generators")) gens.push_back(g);
    std::vector<int> ranks;
    for (const auto& f : facs) ranks.push_back(f.full.rank());
    Fmpq c(16);
    for (const auto& k : blocks) c = c - block(k).c;
    long depth = n + 6;
    std::string why;
    for (int attempt = 0; attempt < 6; ++attempt) {
        const auto mods = multiplicity_spaces(facs, n, depth);
        long need = 0;
        for (const auto& m : mods) need = std::max(need, m.g0 + n);
        if (need > depth) {
            depth = need + 1;
            why = "depth";
            continue;
        }
        try {
            return assemble_commutant(mods, ranks, blocks, gens, c);
        } catch (const Retry& e) {
            why = e.what();
        }
        depth += 6;
    }
    throw std::invalid_argument("e16_commutant (not buildable): " + why + " (internal depth " + std::to_string(depth) + ")");
}

}  // namespace

void register_e16_commutant_kind() { register_kind("e16_commutant", build_e16_commutant); }

}  // namespace voa::charlib
