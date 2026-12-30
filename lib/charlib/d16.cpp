// V_{D16+} under a semisimple affine subalgebra acting on the 32 fermions by an orthogonal representation, after
// an earlier Python implementation: d16_blocks.py (blocks_of, block_branching, _merge, multiplicity_spaces), the parts
// of d16_general.py it uses (Irrep, ProdIrrep: dimension, Dynkin index, Frobenius-Schur indicator, weights),
// d16_branch.fermion_characters, and the kind d16_commutant of charlib/kinds/commutant.py (_d16_rep,
// build_d16: the depth loop, extend, count check, equal split).
// Chirality: the Python original orients the zero-mode pairs (w, -w) by the order of its weight list (a Python set order). Here
// every pair is oriented along the larger of w, -w. When the representation has a trivial summand, a reflection of a
// trivial direction commutes with g and exchanges the two chiralities of V_{D16+}, so the commutant does not depend
// on the convention; without one the build is refused (the Python original's convention would be needed).
#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/branching.hpp"

namespace voa::charlib {

using namespace branch;

namespace {

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }

Factor parse_block(const std::string& key) {
    const auto comma = key.find(',');
    const std::string name = key.substr(0, comma);
    const long k = std::stol(key.substr(comma + 1));
    if (name == "G2" || name == "F4" || name == "E6" || name == "E7" || name == "E8") return bare_factor(name, json(), k);
    return bare_factor(name.substr(0, 1), json(std::stol(name.substr(1))), k);
}

std::string key_at(const Factor& f, long k) { return f.name() + "," + std::to_string(k); }

Fmpq winner(const Factor& f, const IV& x, const IV& y) {
    Fmpq s;
    for (size_t a = 0; a < x.size(); ++a)
        for (size_t b = 0; b < y.size(); ++b)
            if (x[a] && y[b]) s = s + Fmpq(x[a] * y[b]) * f.W[a][b];
    return s;
}

IV dual_hw(const Factor& f, const IV& hw) {
    if (f.series == "A") return IV(hw.rbegin(), hw.rend());
    if (f.series == "D" && f.rank() % 2 == 1) {
        IV o(hw);
        std::swap(o[o.size() - 1], o[o.size() - 2]);
        return o;
    }
    if (f.series == "E6") throw std::invalid_argument("d16_commutant: E6 irreps are not ported");
    return hw;
}

struct Irrep {
    long dim = 1;
    Fmpq index;  // Dynkin index (long roots of norm 2)
    int fs = 1;  // Frobenius-Schur indicator (0: complex)
    std::vector<IV> weights;
};

Irrep make_irrep(const Factor& f, const IV& hw) {
    Irrep ir;
    ir.dim = fmpz_get_si(weyl_dimension(*f.rd, hw).get());
    IV lr(hw);
    for (auto& x : lr) x += 2;  // hw + 2 rho
    for (size_t i = 0; i < hw.size(); ++i) lr[i] = hw[i] + 2;
    ir.index = Fmpq(ir.dim) * winner(f, hw, lr) / Fmpq(f.rd->dim);
    if (dual_hw(f, hw) != hw) ir.fs = 0;
    else {
        Fmpq t;
        for (const auto& a : f.pos_roots) t = t + Fmpq(2) * winner(f, hw, a) / winner(f, a, a);
        if (!is_int(t)) throw std::logic_error("d16_commutant: <lam, 2 rho^vee> is not an integer");
        ir.fs = fmpz_is_even(fmpq_numref(t.get())) ? 1 : -1;
    }
    for (const auto& [w, m] : finite_weights(f, hw))
        for (long i = 0; i < fmpz_get_si(m.get()); ++i) ir.weights.push_back(w);
    if (static_cast<long>(ir.weights.size()) != ir.dim) throw std::logic_error("d16_commutant: weight multiplicities do not add up to the dimension");
    return ir;
}

struct Item {
    bool trivial = false;
    long t = 0;                // trivial: the number of fermions
    std::vector<IV> weights;   // the product irrep's weights (concatenated labels)
    std::vector<Fmpq> index;   // per factor
    int fs = 1;
    long mult = 0, dfac = 1;
};

struct Block {
    std::vector<IV> W;
    std::vector<Fmpq> levels;
};

// as blocks_of of the Python original: the even-dimensional orthogonal blocks; odd constituents and the trivial part pooled into the last
std::vector<Block> blocks_of(const std::vector<Factor>& fs, const std::vector<Item>& rep) {
    size_t R = 0;
    for (const auto& f : fs) R += static_cast<size_t>(f.rank());
    std::vector<Block> out;
    Block pool{{}, std::vector<Fmpq>(fs.size())};
    for (const auto& it : rep) {
        if (it.trivial) {
            for (long i = 0; i < it.t; ++i) pool.W.push_back(IV(R, 0));
            continue;
        }
        std::vector<Fmpq> lev;
        for (const auto& x : it.index) lev.push_back(x / Fmpq(2));
        std::vector<std::pair<std::vector<IV>, std::vector<Fmpq>>> units;
        if (it.dfac == 2) {
            std::vector<IV> ws = it.weights;
            for (const auto& w : it.weights) {
                IV m(w);
                for (auto& x : m) x = -x;
                ws.push_back(m);
            }
            std::vector<Fmpq> l2;
            for (const auto& x : lev) l2.push_back(Fmpq(2) * x);
            for (long i = 0; i < it.mult; ++i) units.push_back({ws, l2});
        } else if (it.fs < 0) {
            if (it.mult % 2) throw std::invalid_argument("d16_commutant: a quaternionic constituent with odd multiplicity");
            std::vector<IV> ws = it.weights;
            ws.insert(ws.end(), it.weights.begin(), it.weights.end());
            std::vector<Fmpq> l2;
            for (const auto& x : lev) l2.push_back(Fmpq(2) * x);
            for (long i = 0; i < it.mult / 2; ++i) units.push_back({ws, l2});
        } else {
            for (long i = 0; i < it.mult; ++i) units.push_back({it.weights, lev});
        }
        for (auto& [w, l] : units) {
            if (w.size() % 2 == 0) out.push_back({w, l});
            else {
                pool.W.insert(pool.W.end(), w.begin(), w.end());
                for (size_t i = 0; i < l.size(); ++i) pool.levels[i] = pool.levels[i] + l[i];
            }
        }
    }
    if (!pool.W.empty()) out.push_back(pool);
    size_t tot = 0;
    for (const auto& b : out) tot += b.W.size();
    if (tot != 32) throw std::invalid_argument("d16_commutant: the representation has dimension " + std::to_string(tot) + ", not 32");
    for (const auto& b : out) {
        if (b.W.size() % 2) throw std::invalid_argument("d16_commutant: a block of odd dimension");
        for (const auto& l : b.levels)
            if (!is_int(l)) throw std::invalid_argument("d16_commutant: a block of non-integral level");
    }
    return out;
}

using Refined = std::vector<std::map<IV, Fmpz>>;  // per half-grade

IV addv(const IV& a, const IV& b, long s = 1) {
    IV o(a);
    for (size_t i = 0; i < o.size(); ++i) o[i] += s * b[i];
    return o;
}

// A[i] (x) (1 + sign q^{r/2} x^w), half-grade index, through m entries
void mul_binomial(Refined& A, const IV& w, long r, int sign, long m) {
    for (long i = m - 1; i >= r; --i) {
        const auto src = A[static_cast<size_t>(i - r)];
        if (src.empty()) continue;
        auto& row = A[static_cast<size_t>(i)];
        for (const auto& [pw, v] : src) {
            auto& d = row[addv(pw, w)];
            if (sign > 0) fmpz_add(d.get(), d.get(), v.get());
            else fmpz_sub(d.get(), d.get(), v.get());
        }
    }
}

void prune(Refined& r) {
    for (auto& d : r)
        for (auto it = d.begin(); it != d.end();) it = fmpz_is_zero(it->second.get()) ? d.erase(it) : std::next(it);
}

// as d16_branch.fermion_characters of the Python original (canonical orientation of the zero-mode pairs): {sector: per half-grade
// {charge: count}} relative to the sector's lowest weight (O 0, V 1/2, S / C N/16), 2n + 1 half-steps
std::map<std::string, Refined> fermion_characters(const std::vector<IV>& weights, long n) {
    const size_t m = weights.empty() ? 0 : weights[0].size();
    const IV zero(m, 0);
    {
        std::multiset<IV> a(weights.begin(), weights.end()), b;
        for (const auto& w : weights) b.insert(addv(zero, w, -1));
        if (a != b) throw std::invalid_argument("d16_commutant: weights of a real representation come in pairs w, -w");
    }
    const long L = 2 * n + 2;
    Refined A(static_cast<size_t>(L)), B(static_cast<size_t>(L));
    A[0][zero] = Fmpz(1);
    B[0][zero] = Fmpz(1);
    for (long r2 = 1; r2 < L; r2 += 2)
        for (const auto& w : weights) {
            mul_binomial(A, w, r2, 1, L);
            mul_binomial(B, w, r2, -1, L);
        }
    prune(A);
    prune(B);
    std::map<std::string, Refined> out;
    for (long g2 = 0; g2 <= 2 * n; ++g2)
        for (const auto& [sec, sign, off] : {std::tuple<const char*, int, long>{"O", 1, 0}, {"V", -1, 1}}) {
            const long i = g2 + off;
            std::map<IV, Fmpz> d;
            if (i < L) {
                d = A[static_cast<size_t>(i)];
                for (const auto& [k, v] : B[static_cast<size_t>(i)]) {
                    if (sign > 0) fmpz_add(d[k].get(), d[k].get(), v.get());
                    else fmpz_sub(d[k].get(), d[k].get(), v.get());
                }
            }
            std::map<IV, Fmpz> h;
            for (const auto& [k, v] : d) {
                if (fmpz_is_zero(v.get())) continue;
                if (!fmpz_is_even(v.get())) throw std::logic_error("d16_commutant: NS projection is not integral");
                Fmpz x;
                fmpz_divexact_ui(x.get(), v.get(), 2);
                h[k] = x;
            }
            out[sec].push_back(std::move(h));
        }
    // Ramond: zero modes on the pairs (w, -w), each oriented along the larger of w, -w
    std::multiset<IV> pool(weights.begin(), weights.end());
    std::vector<IV> pairs;
    while (!pool.empty()) {
        const IV w = *pool.rbegin();
        pool.erase(std::prev(pool.end()));
        auto it = pool.find(addv(zero, w, -1));
        if (it == pool.end()) throw std::logic_error("d16_commutant: an unpaired fermion weight");
        pool.erase(it);
        pairs.push_back(w);
    }
    auto ramond = [&](bool twist) {
        std::map<IV, Fmpz> zm{{zero, Fmpz(1)}};
        for (const auto& w : pairs) {
            std::map<IV, Fmpz> nw;
            for (const auto& [k, v] : zm) {
                fmpz_add(nw[addv(k, w)].get(), nw[addv(k, w)].get(), v.get());
                if (twist) fmpz_sub(nw[addv(k, w, -1)].get(), nw[addv(k, w, -1)].get(), v.get());
                else fmpz_add(nw[addv(k, w, -1)].get(), nw[addv(k, w, -1)].get(), v.get());
            }
            zm.clear();
            for (auto& [k, v] : nw)
                if (!fmpz_is_zero(v.get())) zm[k] = v;
        }
        Refined res(static_cast<size_t>(2 * n + 1));
        for (const auto& [k, v] : zm) {
            IV h(k);
            for (auto& x : h) {
                if (x % 2) throw std::invalid_argument("d16_commutant: Ramond ground states have half-integral Dynkin labels");
                x /= 2;
            }
            res[0][h] = v;
        }
        for (long kq = 1; kq <= n; ++kq)
            for (const auto& w : weights) mul_binomial(res, w, 2 * kq, twist ? -1 : 1, 2 * n + 1);
        prune(res);
        return res;
    };
    const Refined tot = ramond(false), tw = ramond(true);
    for (const auto& [sec, sign] : {std::pair<const char*, int>{"S", 1}, {"C", -1}}) {
        Refined lst;
        for (size_t i = 0; i < tot.size(); ++i) {
            std::map<IV, Fmpz> d = tot[i];
            for (const auto& [k, v] : tw[i]) {
                if (sign > 0) fmpz_add(d[k].get(), d[k].get(), v.get());
                else fmpz_sub(d[k].get(), d[k].get(), v.get());
            }
            std::map<IV, Fmpz> h;
            for (const auto& [k, v] : d) {
                if (fmpz_is_zero(v.get())) continue;
                if (!fmpz_is_even(v.get())) throw std::logic_error("d16_commutant: chirality projection is not integral");
                Fmpz x;
                fmpz_divexact_ui(x.get(), v.get(), 2);
                h[k] = x;
            }
            lst.push_back(std::move(h));
        }
        out[sec] = std::move(lst);
    }
    return out;
}

using Labels = std::vector<IV>;  // per factor, empty = the factor does not act
using Decomp = std::map<std::tuple<std::string, int, Labels>, std::map<Fmpq, Fmpz>>;  // (NS/R, parity, labels)

// as block_branching of the Python original, collected into the (type, parity, labels) form of multiplicity_spaces
Decomp block_branching(const std::vector<Factor>& fs, const Block& blk, long depth) {
    std::vector<size_t> ranks, offs;
    size_t o = 0;
    for (const auto& f : fs) {
        ranks.push_back(static_cast<size_t>(f.rank()));
        offs.push_back(o);
        o += static_cast<size_t>(f.rank());
    }
    std::vector<size_t> act;
    for (size_t i = 0; i < fs.size(); ++i)
        if (!blk.levels[i].is_zero()) act.push_back(i);
    const long d = static_cast<long>(blk.W.size());
    const std::map<std::string, std::pair<std::string, int>> sector = {{"O", {"NS", 0}}, {"V", {"NS", 1}}, {"S", {"R", 0}}, {"C", {"R", 1}}};
    Decomp out;
    if (act.empty()) {
        for (const auto& w : blk.W)
            if (std::any_of(w.begin(), w.end(), [](long x) { return x != 0; })) throw std::invalid_argument("d16_commutant: a block with weights but no level");
        const std::string so_key = "SO(" + std::to_string(d) + ")_1";
        const charlib::Block& so = block(so_key);
        const auto labs = so.labels();
        for (const char* sec : {"O", "V", "S", "C"}) {
            json lab = sec;
            if (std::find(labs.begin(), labs.end(), lab) == labs.end()) lab = "S";
            const Series ser = so.series(lab, static_cast<int>(depth) + 1);
            auto& acc = out[{sector.at(sec).first, sector.at(sec).second, Labels(fs.size())}];
            for (size_t i = 0; i < ser.size(); ++i) {
                const Fmpq g = so.h(lab) + Fmpq(static_cast<long>(i));
                if (!fmpz_is_zero(ser[i].get()) && !(Fmpq(depth) < g)) acc[g] = ser[i];
            }
        }
        return out;
    }
    std::vector<IV> sub;
    for (const auto& w : blk.W) {
        IV x;
        for (size_t i : act) x.insert(x.end(), w.begin() + static_cast<long>(offs[i]), w.begin() + static_cast<long>(offs[i] + ranks[i]));
        sub.push_back(x);
    }
    std::vector<Factor> sf;
    Fmpq c_aff;
    for (size_t i : act) {
        const long lev = fmpz_get_si(fmpq_numref(blk.levels[i].get()));
        sf.push_back(bare_factor(fs[i].series, fs[i].n, lev));
        c_aff = c_aff + block(key_at(fs[i], lev)).c;
    }
    const bool conformal = c_aff == Fmpq(d, 2);
    if (Fmpq(d, 2) < c_aff) throw std::invalid_argument("d16_commutant: a partial affine algebra of c above half the fermions");
    const auto targets = integrable(sf);
    Fmpq topq(depth);
    if (conformal) {
        topq = Fmpq(0);
        for (const auto& lam : targets)
            if (topq < affine_weight(sf, lam)) topq = affine_weight(sf, lam);
    }
    Fmpz fl;
    fmpz_fdiv_q(fl.get(), fmpq_numref(topq.get()), fmpq_denref(topq.get()));
    const long top = fmpz_get_si(fl.get()) + 1;
    const auto FC = fermion_characters(sub, top);
    const std::map<std::string, Fmpq> base = {{"O", Fmpq(0)}, {"V", Fmpq(1, 2)}, {"S", Fmpq(d, 16)}, {"C", Fmpq(d, 16)}};
    const Denom D = denominator(sf, top + 1);
    std::map<IV, std::vector<std::pair<long, Fmpz>>> by_nu;
    for (const auto& [k, dc] : D) by_nu[k.second].push_back({k.first, dc});
    for (const char* sec : {"O", "V", "S", "C"}) {
        std::map<IV, std::map<Fmpq, Fmpz>> acc;
        const auto& lst = FC.at(sec);
        for (size_t g2 = 0; g2 < lst.size(); ++g2) {
            const Fmpq g = base.at(sec) + Fmpq(static_cast<long>(g2), 2);
            if (Fmpq(top) < g) continue;
            for (const auto& [mu, cnt] : lst[g2])
                for (const auto& lam : targets) {
                    auto it = by_nu.find(addv(lam, mu, -1));
                    if (it == by_nu.end()) continue;
                    for (const auto& [n2, dc] : it->second) {
                        const Fmpq gg = g + Fmpq(n2);
                        if (!(Fmpq(top) < gg)) fmpz_addmul(acc[lam][gg].get(), dc.get(), cnt.get());
                    }
                }
        }
        for (auto& [lam, by] : acc) {
            std::map<Fmpq, Fmpz> clean;
            for (auto& [g, v] : by) {
                if (fmpz_is_zero(v.get())) continue;
                if (fmpz_sgn(v.get()) < 0) throw std::logic_error("d16_commutant: a negative branching multiplicity");
                clean[g] = v;
            }
            if (clean.empty()) continue;
            if (conformal && (clean.size() != 1 || clean.begin()->first != affine_weight(sf, lam)))
                throw std::logic_error("d16_commutant: a conformal block's multiplicity space away from h_lambda");
            Labels labs(fs.size());
            size_t q = 0;
            for (size_t a = 0; a < act.size(); ++a) {
                labs[act[a]] = IV(lam.begin() + static_cast<long>(q), lam.begin() + static_cast<long>(q + ranks[act[a]]));
                q += ranks[act[a]];
            }
            auto& dst = out[{sector.at(sec).first, sector.at(sec).second, labs}];
            for (const auto& [g, v] : clean) fmpz_add(dst[g].get(), dst[g].get(), v.get());
        }
    }
    return out;
}

// as _merge of the Python original: the product of two partial decompositions, factors in both combined by the coset rule
Decomp merge(const Decomp& A, const std::vector<Fmpq>& levA, const Decomp& B, const std::vector<Fmpq>& levB, const std::vector<Factor>& fs, long depth) {
    const Fmpq top(depth);
    std::vector<size_t> diag;
    for (size_t i = 0; i < fs.size(); ++i)
        if (!levA[i].is_zero() && !levB[i].is_zero()) diag.push_back(i);
    Decomp out;
    for (const auto& [ka, ga] : A)
        for (const auto& [kb, gb] : B) {
            if (std::get<0>(ka) != std::get<0>(kb)) continue;
            const Labels& la = std::get<2>(ka);
            const Labels& lb = std::get<2>(kb);
            Labels base(fs.size());
            for (size_t i = 0; i < fs.size(); ++i) base[i] = la[i].empty() ? lb[i] : la[i];
            struct Combo {
                Labels labs;
                bool none;  // Python None: no diagonal factor yet (the series 1)
                Series ser;
            };
            std::vector<Combo> combos{{base, true, Series{Fmpz(1)}}};
            for (size_t i : diag) {
                const long a = fmpz_get_si(fmpq_numref(levA[i].get())), b = fmpz_get_si(fmpq_numref(levB[i].get()));
                const auto cs = coset(fs[i], a, la[i], b, lb[i], depth);
                std::vector<Combo> nx;
                for (const auto& cb : combos)
                    for (const auto& [j, cser] : cs) {
                        Labels l2 = cb.labs;
                        l2[i] = j;
                        nx.push_back({l2, false, cb.none ? cser : series_mul(cb.ser, cser, static_cast<int>(std::min(cb.ser.size(), cser.size())))});
                    }
                combos = std::move(nx);
            }
            for (const auto& cb : combos) {
                const Labels& labs = cb.labs;
                const Series& ser = cb.ser;
                auto& acc = out[{std::get<0>(ka), (std::get<1>(ka) + std::get<1>(kb)) % 2, labs}];
                for (const auto& [g1, m1] : ga)
                    for (const auto& [g2, m2] : gb) {
                        if (top < g1 + g2) continue;
                        for (size_t t = 0; t < ser.size(); ++t) {
                            if (fmpz_is_zero(ser[t].get())) continue;
                            const Fmpq g = g1 + g2 + Fmpq(static_cast<long>(t));
                            if (top < g) continue;
                            Fmpz x;
                            fmpz_mul(x.get(), m1.get(), m2.get());
                            fmpz_addmul(acc[g].get(), x.get(), ser[t].get());
                        }
                    }
            }
        }
    for (auto it = out.begin(); it != out.end();) it = it->second.empty() ? out.erase(it) : std::next(it);
    return out;
}

std::vector<MSpace> multiplicity_spaces(const std::vector<Factor>& fs, const std::vector<Item>& rep, const std::string& chirality, int n, long depth) {
    const auto blocks = blocks_of(fs, rep);
    const int want = chirality == "S" ? 0 : 1;
    Decomp state;
    std::vector<Fmpq> lev;
    bool first = true;
    for (const auto& blk : blocks) {
        const Decomp B = block_branching(fs, blk, depth);
        if (first) {
            state = B;
            lev = blk.levels;
            first = false;
        } else {
            state = merge(state, lev, B, blk.levels, fs, depth);
            for (size_t i = 0; i < lev.size(); ++i) lev[i] = lev[i] + blk.levels[i];
        }
    }
    for (size_t i = 0; i < fs.size(); ++i)
        if (lev[i] != Fmpq(fs[i].level)) throw std::invalid_argument("d16_commutant: the blocks' levels differ from the factors'");
    std::map<IV, std::map<Fmpq, Fmpz>> total;
    for (const auto& [k, acc] : state) {
        const auto& [typ, par, labs] = k;
        if (!((typ == "NS" && par == 0) || (typ == "R" && par == want))) continue;
        IV lam;
        for (const auto& l : labs) {
            if (l.empty()) throw std::invalid_argument("d16_commutant: a factor acts on no block");
            lam.insert(lam.end(), l.begin(), l.end());
        }
        for (const auto& [g, m] : acc) fmpz_add(total[lam][g].get(), total[lam][g].get(), m.get());
    }
    std::vector<MSpace> out;
    for (auto& [lam, by] : total) {
        for (auto it = by.begin(); it != by.end();) it = fmpz_is_zero(it->second.get()) ? by.erase(it) : std::next(it);
        if (by.empty()) continue;
        const Fmpq g0 = by.begin()->first;
        for (const auto& [g, v] : by)
            if (!is_int(g - g0)) throw std::logic_error("d16_commutant: grades of one multiplicity space differ by non-integers");
        if (!is_int(g0)) throw std::logic_error("d16_commutant: a non-integral grade in V_D16+");
        Series ser;
        for (int i = 0; i < n; ++i) {
            auto it = by.find(g0 + Fmpq(i));
            ser.push_back(it == by.end() ? Fmpz(0) : it->second);
        }
        out.push_back({g0 - affine_weight(fs, lam), ser, lam, fmpz_get_si(fmpq_numref(g0.get()))});
    }
    return out;
}

CharTable build_d16(const json& spec, int n) {
    const auto blocks = spec.at("blocks").get<std::vector<std::string>>();
    std::vector<json> gens;
    if (spec.contains("generators"))
        for (const auto& g : spec.at("generators")) gens.push_back(g);
    std::vector<Factor> fs;
    for (const auto& b : blocks) fs.push_back(parse_block(b));
    // as _d16_rep of the Python original
    std::vector<Item> rep;
    bool has_trivial = false;
    for (const auto& item : spec.at("rep")) {
        if (item.at(0).is_string()) {
            if (item.at(0).get<std::string>() != "trivial") throw std::invalid_argument("d16_commutant: unknown rep item");
            Item it;
            it.trivial = true;
            it.t = item.at(1).get<long>();
            has_trivial = has_trivial || it.t > 0;
            rep.push_back(it);
            continue;
        }
        Item it;
        it.mult = item.at(1).get<long>();
        std::vector<std::vector<IV>> per;
        long dim = 1;
        std::vector<Irrep> parts;
        std::vector<bool> present;
        for (size_t i = 0; i < fs.size(); ++i) {
            const json& hw = item.at(0).at(i);
            if (hw.is_null()) {
                parts.push_back(Irrep{});
                present.push_back(false);
                per.push_back({IV(static_cast<size_t>(fs[i].rank()), 0)});
                continue;
            }
            IV h;
            for (const auto& x : hw) h.push_back(x.get<long>());
            parts.push_back(make_irrep(fs[i], h));
            present.push_back(true);
            per.push_back(parts.back().weights);
            dim *= parts.back().dim;
        }
        bool complex = false;
        int fsv = 1;
        for (size_t i = 0; i < fs.size(); ++i) {
            it.index.push_back(present[i] ? parts[i].index * Fmpq(dim / parts[i].dim) : Fmpq(0));
            if (present[i]) {
                complex = complex || parts[i].fs == 0;
                fsv *= parts[i].fs == 0 ? 1 : parts[i].fs;
            }
        }
        it.fs = complex ? 0 : fsv;
        it.dfac = complex ? 2 : 1;
        std::vector<IV> ws{IV{}};
        for (const auto& p : per) {
            std::vector<IV> nx;
            for (const auto& a : ws)
                for (const auto& b : p) {
                    IV c(a);
                    c.insert(c.end(), b.begin(), b.end());
                    nx.push_back(c);
                }
            ws = std::move(nx);
        }
        it.weights = std::move(ws);
        rep.push_back(std::move(it));
    }
    for (size_t i = 0; i < fs.size(); ++i) {
        Fmpq l;
        for (const auto& it : rep)
            if (!it.trivial) l = l + it.index[i] * Fmpq(it.mult * it.dfac);
        if (l / Fmpq(2) != Fmpq(fs[i].level)) throw std::invalid_argument("d16_commutant: the representation's levels differ from the blocks'");
    }
    if (!has_trivial)
        throw std::invalid_argument("d16_commutant: no trivial summand, so the chirality depends on an orientation convention (not implemented)");
    const std::string chirality = spec.at("pairing").get<std::string>();
    std::vector<int> ranks;
    for (const auto& f : fs) ranks.push_back(f.rank());
    Fmpq c(16);
    for (const auto& b : blocks) c = c - block(b).c;
    long depth = n + 6;
    std::string why;
    for (int attempt = 0; attempt < 6; ++attempt) {
        const auto mods = multiplicity_spaces(fs, rep, chirality, n, depth);
        long need = 0;
        for (const auto& m : mods) need = std::max(need, m.g0 + n - 1);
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
    throw std::invalid_argument("d16_commutant (not buildable): " + why);
}

}  // namespace

void register_d16_kind() { register_kind("d16_commutant", build_d16); }

}  // namespace voa::charlib
