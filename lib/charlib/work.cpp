// The Work layer (lib/charlib/work.hpp): a line-by-line port of character_constructions.py of an earlier Python
// implementation (Expr, Work, Rule, the rule builders, refined su(2) peeling, refined free fermions, commutant_characters) and of the named
// ambients and rules of manual_constructions.py and c8_gluing.py. Python's sorted(..., key=str) is py_str.
#include "charlib/work.hpp"

#include <flint/fmpq_mat.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <regex>
#include <set>

#include "charlib/blocks.hpp"
#include "charlib/holomorphic.hpp"
#include "charlib/lie.hpp"

namespace voa::charlib {

namespace {

using Terms = std::vector<std::pair<json, Fmpz>>;

Series one_series(int n) {
    Series s(static_cast<size_t>(n));
    if (n > 0) fmpz_one(s[0].get());
    return s;
}

Fmpq h_tuple(const std::vector<std::string>& keys, const json& labs) {
    Fmpq h;
    for (size_t i = 0; i < keys.size(); ++i) h = h + block(keys[i]).h(labs[i]);
    return h;
}

json act_tuple(const std::vector<std::string>& keys, const json& J, const json& labs) {
    json o = json::array();
    for (size_t i = 0; i < keys.size(); ++i) o.push_back(block(keys[i]).act(J[i], labs[i]));
    return o;
}

json conj_tuple(const std::vector<std::string>& keys, const json& labs) {
    json o = json::array();
    for (size_t i = 0; i < keys.size(); ++i) o.push_back(block(keys[i]).conj(labs[i]));
    return o;
}

Series product_series(const std::vector<std::string>& keys, const json& labs, int n) {
    Series s = one_series(n);
    for (size_t i = 0; i < keys.size(); ++i) s = series_mul(s, block(keys[i]).series(labs[i], n), n);
    return s;
}

std::vector<json> labels_product(const std::vector<std::string>& keys) {  // itertools.product order
    std::vector<json> out{json::array()};
    for (const auto& k : keys) {
        std::vector<json> nx;
        for (const auto& t : out)
            for (const auto& l : block(k).labels()) {
                json u = t;
                u.push_back(l);
                nx.push_back(u);
            }
        out = std::move(nx);
    }
    return out;
}

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }
long to_long(const Fmpq& x) { return fmpz_get_si(fmpq_numref(x.get())); }
Fmpq frac_part(const Fmpq& x) { return x.mod(Fmpq(1)); }

int lead(const Series& s) {
    for (size_t i = 0; i < s.size(); ++i)
        if (!fmpz_is_zero(s[i].get())) return static_cast<int>(i);
    return -1;
}

void sort_py(std::vector<json>& v) {
    std::stable_sort(v.begin(), v.end(), [](const json& a, const json& b) { return py_str(a) < py_str(b); });
}

std::vector<std::string> keys_of(const std::vector<Slot>& slots) {
    std::vector<std::string> k;
    for (const auto& s : slots) k.push_back(s.second);
    return k;
}

std::vector<Slot> child_slots(const std::vector<std::string>& keys) {
    std::vector<Slot> s;
    for (size_t i = 0; i < keys.size(); ++i) s.push_back({"c" + std::to_string(i), keys[i]});
    return s;
}

}  // namespace

// ------------------------------------------------------------------ Expr
Expr::Expr(std::vector<Slot> s, const Terms& t) : slots(std::move(s)) {
    std::map<std::string, size_t> idx;
    for (const auto& [labs, c] : t) {
        auto it = idx.find(labs.dump());
        if (it == idx.end()) {
            idx[labs.dump()] = terms.size();
            terms.push_back({labs, c});
        } else {
            fmpz_add(terms[it->second].second.get(), terms[it->second].second.get(), c.get());
        }
    }
    terms.erase(std::remove_if(terms.begin(), terms.end(), [](const auto& x) { return fmpz_is_zero(x.second.get()); }), terms.end());
}

Fmpq Expr::term_h(const json& labs) const { return h_tuple(keys_of(slots), labs); }

std::pair<Fmpq, Series> Expr::evaluate(int n, const std::optional<Fmpq>& h0) const {
    if (terms.empty()) throw std::invalid_argument("empty expression");
    const auto keys = keys_of(slots);
    std::vector<const Block*> bl;
    for (const auto& k : keys) bl.push_back(&block(k));
    std::map<std::pair<size_t, std::string>, Fmpq> hcache;
    std::map<std::pair<size_t, std::string>, Series> pcache;
    std::vector<Fmpq> hs;
    for (const auto& [labs, c] : terms) {
        Fmpq h;
        for (size_t i = 0; i < bl.size(); ++i) {
            const auto key = std::make_pair(i, labs[i].dump());
            auto it = hcache.find(key);
            if (it == hcache.end()) it = hcache.emplace(key, bl[i]->h(labs[i])).first;
            h = h + it->second;
        }
        hs.push_back(h);
    }
    Fmpq h = h0 ? *h0 : *std::min_element(hs.begin(), hs.end(), [](const Fmpq& a, const Fmpq& b) { return a < b; });
    Series total(static_cast<size_t>(n));
    for (size_t t = 0; t < terms.size(); ++t) {
        const Fmpq shift = hs[t] - h;
        if (!is_int(shift) || fmpq_sgn(shift.get()) < 0)
            throw std::invalid_argument("term " + terms[t].first.dump() + ": weight offset " + shift.str() + " is not a non-negative integer");
        const long sh = to_long(shift);
        if (sh >= n) continue;
        Series prod = one_series(n);
        for (size_t i = 0; i < bl.size(); ++i) {
            const auto key = std::make_pair(i, terms[t].first[i].dump());
            auto it = pcache.find(key);
            if (it == pcache.end()) it = pcache.emplace(key, bl[i]->series(terms[t].first[i], n)).first;
            prod = series_mul(prod, it->second, n);
        }
        for (long i = 0; i + sh < n; ++i)
            fmpz_addmul(total[static_cast<size_t>(i + sh)].get(), terms[t].second.get(), prod[static_cast<size_t>(i)].get());
    }
    return {h, total};
}

// ------------------------------------------------------------------ current groups
std::vector<json> current_group(const std::vector<std::string>& keys, const std::vector<json>& generators) {
    json vac = json::array();
    for (const auto& k : keys) vac.push_back(block(k).vacuum());
    std::set<std::string> seen{vac.dump()};
    std::vector<json> group{vac}, frontier{vac};
    while (!frontier.empty()) {
        std::vector<json> nx;
        for (const auto& g : frontier)
            for (const auto& J : generators) {
                json x = act_tuple(keys, J, g);
                if (seen.insert(x.dump()).second) {
                    group.push_back(x);
                    nx.push_back(x);
                }
            }
        frontier = std::move(nx);
    }
    sort_py(group);
    return group;
}

// ------------------------------------------------------------------ rules
const Terms* Rule::find(const json& mu) const {
    for (const auto& [m, rhs] : table)
        if (m == mu) return &rhs;
    return nullptr;
}

void Rule::verify(int n) {
    if (n <= verified) return;
    for (const auto& [mu, rhs] : table) {
        if (rhs.empty()) throw std::logic_error("rule " + name + ": " + mu.dump() + " has no branching");
        const Fmpq h_mu = h_tuple(parent, mu);
        const Series lhs = product_series(parent, mu, n);
        const Expr e(child_slots(children), rhs);
        const Series val = e.evaluate(n, h_mu).second;
        if (val != lhs) {
            size_t i = 0;
            while (val[i] == lhs[i]) ++i;
            throw std::logic_error("rule " + name + ": identity fails for " + mu.dump() + " at q^" + std::to_string(i) + " (" + val[i].str() + " vs " +
                                   lhs[i].str() + ")");
        }
    }
    verified = n;
}

namespace {

std::unique_ptr<Rule> explicit_rule(const std::string& name, std::vector<std::string> parent, std::vector<std::string> children,
                                    std::vector<std::pair<json, Terms>> table, int check = 30) {
    auto r = std::make_unique<Rule>();
    r->name = name;
    r->parent = std::move(parent);
    r->children = std::move(children);
    r->table = std::move(table);
    r->verify(check);
    return r;
}

Terms ones(std::initializer_list<json> labs) {
    Terms t;
    for (const auto& l : labs) t.push_back({l, Fmpz(1)});
    return t;
}

// U' = Ex(prod children) by the simple currents `generators`: each parent label restricts to the sum over its orbit
std::unique_ptr<Rule> extension_rule(const std::string& name, std::vector<std::string> parent, std::vector<std::string> children,
                                     const std::vector<json>& generators, int check = 30) {
    const int n = check;
    const auto mods = simple_current_extension(children, generators, n);
    const auto cs = child_slots(children);
    std::vector<std::pair<Fmpq, Series>> sig;
    for (const auto& m : mods) {
        Terms t;
        for (const auto& o : m.orbit) t.push_back({o, Fmpz(1)});
        sig.push_back(Expr(cs, t).evaluate(n));
    }
    auto plabs = labels_product(parent);
    std::map<std::string, std::pair<Fmpq, Series>> psig;
    for (const auto& mu : plabs) psig[mu.dump()] = {h_tuple(parent, mu), product_series(parent, mu, n)};
    std::vector<bool> used(mods.size(), false);
    std::vector<std::pair<json, Terms>> table;
    auto in_table = [&](const json& mu) {
        for (const auto& e : table)
            if (e.first == mu) return true;
        return false;
    };
    sort_py(plabs);
    for (const auto& mu : plabs) {
        if (in_table(mu)) continue;
        const auto& ps = psig.at(mu.dump());
        size_t i = mods.size();
        for (size_t j = 0; j < mods.size(); ++j)
            if (!used[j] && sig[j].first == ps.first && sig[j].second == ps.second) {
                i = j;
                break;
            }
        if (i == mods.size()) throw std::logic_error("rule " + name + ": no extended module matches " + mu.dump());
        used[i] = true;
        Terms t;
        for (const auto& o : mods[i].orbit) t.push_back({o, Fmpz(1)});
        table.push_back({mu, t});
        const json cmu = conj_tuple(parent, mu);
        if (cmu != mu && !in_table(cmu)) {
            std::vector<json> corb;
            for (const auto& o : mods[i].orbit) corb.push_back(conj_tuple(children, o));
            sort_py(corb);
            corb.erase(std::unique(corb.begin(), corb.end()), corb.end());
            const auto& pc = psig.at(cmu.dump());
            size_t j = mods.size();
            for (size_t q = 0; q < mods.size(); ++q) {
                if (used[q] || !(sig[q].first == pc.first && sig[q].second == pc.second)) continue;
                std::vector<json> ob(mods[q].orbit.begin(), mods[q].orbit.end());
                sort_py(ob);
                if (ob == corb) {
                    j = q;
                    break;
                }
            }
            if (j == mods.size()) throw std::logic_error("rule " + name + ": no conjugate module for " + cmu.dump());
            used[j] = true;
            Terms u;
            for (const auto& o : mods[j].orbit) u.push_back({o, Fmpz(1)});
            table.push_back({cmu, u});
        }
    }
    for (size_t j = 0; j < used.size(); ++j)
        if (!used[j]) throw std::logic_error("rule " + name + ": an extended module matches no parent label");
    return explicit_rule(name, std::move(parent), std::move(children), std::move(table), check);
}

Fmpq q_charge(const std::vector<std::string>& keys, const json& J, const json& labs) {
    Fmpq s;
    for (size_t i = 0; i < keys.size(); ++i) {
        const Block& b = block(keys[i]);
        s = s + b.h(J[i]) + b.h(labs[i]) - b.h(b.act(J[i], labs[i]));
    }
    return frac_part(s);
}

// A conformal embedding from the q-series identity: per parent label the unique non-negative integral combination of
// children products (weight offsets 0..max_offset) through q^depth; candidates with equal series form one unknown, split
// equally. `currents` = [(J_parent, J_children)] select by monodromy charge.
std::unique_ptr<Rule> solve_rule(const std::string& name, std::vector<std::string> parent, std::vector<std::string> children, int depth = 24,
                                 int max_offset = -1, const std::vector<std::pair<json, json>>& currents = {}, int check = 30) {
    const int n = depth + 1;
    if (max_offset < 0) max_offset = depth / 2;
    const auto plabs = labels_product(parent);
    const auto clabs = labels_product(children);
    std::vector<Fmpq> ch_h;
    for (const auto& c : clabs) ch_h.push_back(h_tuple(children, c));
    std::vector<std::pair<json, Terms>> table;
    for (const auto& mu : plabs) {
        const Fmpq h_mu = h_tuple(parent, mu);
        const Series target = product_series(parent, mu, n);
        std::vector<std::pair<Series, std::vector<json>>> classes;  // insertion order
        std::map<std::string, size_t> cidx;
        for (size_t ci = 0; ci < clabs.size(); ++ci) {
            const Fmpq d = ch_h[ci] - h_mu;
            if (!is_int(d) || fmpq_sgn(d.get()) < 0 || to_long(d) > max_offset) continue;
            bool ok = true;
            for (const auto& [Jp, Jc] : currents)
                if (q_charge(children, Jc, clabs[ci]) != q_charge(parent, Jp, mu)) {
                    ok = false;
                    break;
                }
            if (!ok) continue;
            const long dd = to_long(d);
            const int m = n - static_cast<int>(dd);
            Series ser = product_series(children, clabs[ci], m);
            Series sh(static_cast<size_t>(n));
            for (int i = 0; i < m; ++i) sh[static_cast<size_t>(i + dd)] = ser[static_cast<size_t>(i)];
            std::string key;
            for (const auto& x : sh) key += x.str() + ",";
            auto it = cidx.find(key);
            if (it == cidx.end()) {
                cidx[key] = classes.size();
                classes.push_back({sh, {clabs[ci]}});
            } else {
                classes[it->second].second.push_back(clabs[ci]);
            }
        }
        if (classes.empty()) throw std::logic_error("rule " + name + ": no candidates for " + mu.dump());
        const slong cols = static_cast<slong>(classes.size());
        fmpq_mat_t A;
        fmpq_mat_init(A, n, cols + 1);
        for (slong j = 0; j < cols; ++j)
            for (int i = 0; i < n; ++i) fmpq_set_fmpz_frac(fmpq_mat_entry(A, i, j), classes[static_cast<size_t>(j)].first[static_cast<size_t>(i)].get(), Fmpz(1).get());
        for (int i = 0; i < n; ++i) fmpq_set_fmpz_frac(fmpq_mat_entry(A, i, cols), target[static_cast<size_t>(i)].get(), Fmpz(1).get());
        const slong rank = fmpq_mat_rref(A, A);
        std::vector<slong> piv;
        for (slong i = 0; i < rank; ++i)
            for (slong j = 0; j <= cols; ++j)
                if (!fmpq_is_zero(fmpq_mat_entry(A, i, j))) {
                    piv.push_back(j);
                    break;
                }
        auto fail = [&](const std::string& why) {
            fmpq_mat_clear(A);
            throw std::logic_error("rule " + name + ": " + why + " for " + mu.dump());
        };
        if (std::find(piv.begin(), piv.end(), cols) != piv.end()) fail("no solution");
        if (rank < cols) fail("not determined (" + std::to_string(cols) + " unknowns, rank " + std::to_string(rank) + ")");
        Terms rhs;
        std::map<std::string, size_t> ridx;
        for (slong i = 0; i < rank; ++i) {
            Fmpq x;
            fmpq_set(x.get(), fmpq_mat_entry(A, i, cols));
            if (!is_int(x) || fmpq_sgn(x.get()) < 0) fail("coefficient " + x.str());
            const long xi = to_long(x);
            if (!xi) continue;
            const auto& cls = classes[static_cast<size_t>(piv[static_cast<size_t>(i)])].second;
            if (xi % static_cast<long>(cls.size())) fail(std::to_string(xi) + " copies cannot be split equally");
            for (const auto& lab : cls) {
                const long y = xi / static_cast<long>(cls.size());
                auto it = ridx.find(lab.dump());
                if (it == ridx.end()) {
                    ridx[lab.dump()] = rhs.size();
                    rhs.push_back({lab, Fmpz(y)});
                } else {
                    fmpz_add_si(rhs[it->second].second.get(), rhs[it->second].second.get(), y);
                }
            }
        }
        fmpq_mat_clear(A);
        table.push_back({mu, rhs});
    }
    return explicit_rule(name, std::move(parent), std::move(children), std::move(table), check);
}

// SO(n)_1 > SO(m)_1 x SO(n-m)_1 (free fermions, labels O V S C)
std::unique_ptr<Rule> fermion_rule(long nn, long m, int check = 30) {
    const long a = m, b = nn - m;
    std::vector<std::pair<json, Terms>> t;
    t.push_back({json::array({"O"}), ones({json::array({"O", "O"}), json::array({"V", "V"})})});
    t.push_back({json::array({"V"}), ones({json::array({"V", "O"}), json::array({"O", "V"})})});
    if (a % 2 == 0 && b % 2 == 0) {
        t.push_back({json::array({"S"}), ones({json::array({"S", "S"}), json::array({"C", "C"})})});
        t.push_back({json::array({"C"}), ones({json::array({"S", "C"}), json::array({"C", "S"})})});
    } else if (a % 2 && b % 2) {
        t.push_back({json::array({"S"}), ones({json::array({"S", "S"})})});
        t.push_back({json::array({"C"}), ones({json::array({"S", "S"})})});
    } else if (a % 2) {
        t.push_back({json::array({"S"}), ones({json::array({"S", "S"}), json::array({"S", "C"})})});
    } else {
        t.push_back({json::array({"S"}), ones({json::array({"S", "S"}), json::array({"C", "S"})})});
    }
    const std::string sn = "SO(" + std::to_string(nn) + ")", sm = "SO(" + std::to_string(m) + ")", sr = "SO(" + std::to_string(nn - m) + ")";
    return explicit_rule(sn + ">" + sm + "x" + sr, {sn + "_1"}, {sm + "_1", sr + "_1"}, std::move(t), check);
}

// ---- refined su(2) characters and peeling
using RSeries = std::vector<std::map<long, Fmpz>>;

RSeries rs_mul(const RSeries& A, const RSeries& B, int n) {
    RSeries out(static_cast<size_t>(n));
    for (int i = 0; i < n && i < static_cast<int>(A.size()); ++i) {
        if (A[static_cast<size_t>(i)].empty()) continue;
        for (int j = 0; i + j < n && j < static_cast<int>(B.size()); ++j)
            for (const auto& [ka, va] : A[static_cast<size_t>(i)])
                for (const auto& [kb, vb] : B[static_cast<size_t>(j)]) fmpz_addmul(out[static_cast<size_t>(i + j)][ka + kb].get(), va.get(), vb.get());
    }
    for (auto& row : out)
        for (auto it = row.begin(); it != row.end();) it = fmpz_is_zero(it->second.get()) ? row.erase(it) : std::next(it);
    return out;
}

// R = sum_j b_j chi^{(k)}_j: b_j is the coefficient of y^j in D R (D the affine denominator), checked
std::map<long, Series> peel_su2(const RSeries& R, long k, int n) {
    std::vector<std::pair<long, long>> ms;  // (x, 2x^2 + x)
    for (long m = 0; 2 * m * m - m < n; ++m)
        for (long x : (m ? std::vector<long>{m, -m} : std::vector<long>{0}))
            if (2 * x * x + x < n) ms.push_back({x, 2 * x * x + x});
    auto row = [&](long t) -> const std::map<long, Fmpz>* { return t < static_cast<long>(R.size()) ? &R[static_cast<size_t>(t)] : nullptr; };
    auto coeff = [&](long p, long t) {
        Fmpz v;
        for (const auto& [x, e] : ms) {
            if (e > t) continue;
            const auto* r = row(t - e);
            if (!r || r->empty()) continue;
            auto a = r->find(p - 4 * x);
            if (a != r->end()) fmpz_add(v.get(), v.get(), a->second.get());
            auto b = r->find(p + 4 * x + 2);
            if (b != r->end()) fmpz_sub(v.get(), v.get(), b->second.get());
        }
        return v;
    };
    std::map<long, Series> out;
    for (long j = 0; j <= k; ++j) {
        Series ser;
        bool any = false;
        for (long t = 0; t < n; ++t) {
            Fmpz v = coeff(j, t);
            if (fmpz_sgn(v.get()) < 0) throw std::logic_error("peeling failed: negative multiplicity of spin " + std::to_string(j) + "/2");
            any = any || !fmpz_is_zero(v.get());
            Fmpz w = coeff(-j - 2, t);
            fmpz_neg(w.get(), w.get());
            if (w != v) throw std::logic_error("peeling failed: not a combination of SU(2)_" + std::to_string(k) + " characters");
            ser.push_back(v);
        }
        if (any) out[j] = ser;
    }
    for (long t = 0; t < n; ++t)
        if (!fmpz_is_zero(coeff(k + 1, t).get())) throw std::logic_error("peeling failed: a weight beyond level " + std::to_string(k));
    return out;
}

RSeries refined(long k, long j2, int n) { return su2_refined(k, j2, n); }

Fmpq hk(long k, long j2) { return Fmpq(j2 * (j2 + 2), 4 * (k + 2)); }

std::unique_ptr<Rule> diagonal_su2_rule(long k, long l, int check = 30) {
    const std::string key = "W(A1;" + std::to_string(k) + "," + std::to_string(l) + ")";
    const long K = k + l;
    auto canon = [&](long a, long b, long c) { return std::min(std::make_tuple(a, b, c), std::make_tuple(k - a, l - b, K - c)); };
    struct Peel {
        std::mutex mu;
        std::map<std::pair<long, long>, std::pair<int, std::map<long, Series>>> deep;
    };
    auto st = std::make_shared<Peel>();
    auto peel = [st, k, l, K](long a, long b, int n) {
        std::lock_guard<std::mutex> g(st->mu);
        auto it = st->deep.find({a, b});
        if (it == st->deep.end() || it->second.first < n) {
            const int d = 16 * ((n + 15) / 16);
            const RSeries R = rs_mul(refined(k, a, d), refined(l, b, d), d);
            st->deep[{a, b}] = {d, peel_su2(R, K, d)};
            it = st->deep.find({a, b});
        }
        return it->second.second;
    };
    const int probe = static_cast<int>(2 * K + 6);
    std::vector<std::pair<json, std::pair<Fmpq, TableBlock::SeriesFn>>> entries;
    std::set<std::tuple<long, long, long>> have;
    std::vector<std::pair<json, Terms>> table;
    for (long a = 0; a <= k; ++a)
        for (long b = 0; b <= l; ++b) {
            // every c = a + b mod 2 has a non-zero branching function; its leading grade can exceed the probe (up to
            // h_{1,K+1} of the coset, e.g. 39 for M(14,15)), so peel deeper until all appear (the Python original stops at the probe
            // and loses those terms: its identity then fails beyond q^probe)
            int pd = probe;
            for (;;) {
                const auto& g = peel(a, b, pd);
                bool all = true;
                for (long c = (a + b) % 2; c <= K && all; c += 2) all = g.count(c) && lead(g.at(c)) >= 0;
                if (all) break;
                pd *= 2;
                if (pd > 64 * probe) throw std::logic_error("diagonal_su2_rule: no branching for a coset label");
            }
            const auto got = peel(a, b, pd);
            Terms rhs;
            for (const auto& [c, ser] : got) {
                if (lead(ser) < 0) continue;
                const auto w = canon(a, b, c);
                const auto [aa, bb, cc] = w;
                if (!have.count(w)) {
                    have.insert(w);
                    int depth = probe;
                    while (!peel(aa, bb, depth).count(cc)) {
                        depth *= 2;
                        if (depth > 64 * probe) throw std::logic_error("diagonal_su2_rule: no branching for a coset label");
                    }
                    const Series s0 = peel(aa, bb, depth).at(cc);
                    TableBlock::SeriesFn fn = [peel, aa = aa, bb = bb, cc = cc, probe](int nn) {
                        int m = nn + probe;
                        for (;;) {
                            const auto p = peel(aa, bb, m);
                            auto f = p.find(cc);
                            if (f != p.end()) {
                                const int j0 = lead(f->second);
                                if (j0 >= 0 && static_cast<int>(f->second.size()) >= j0 + nn)
                                    return Series(f->second.begin() + j0, f->second.begin() + j0 + nn);
                            }
                            m *= 2;
                        }
                    };
                    entries.push_back({json::array({aa, bb, cc}), {hk(k, aa) + hk(l, bb) - hk(K, cc) + Fmpq(lead(s0)), fn}});
                }
                rhs.push_back({json::array({json::array({c}), json::array({aa, bb, cc})}), Fmpz(1)});
            }
            table.push_back({json::array({json::array({a}), json::array({b})}), rhs});
        }
    register_block(std::make_unique<TableBlock>(key, Fmpq(3 * k, k + 2) + Fmpq(3 * l, l + 2) - Fmpq(3 * K, K + 2), std::move(entries)));
    return explicit_rule("A1," + std::to_string(k) + "xA1," + std::to_string(l) + ">A1," + std::to_string(K),
                         {"A1," + std::to_string(k), "A1," + std::to_string(l)}, {"A1," + std::to_string(K), key}, std::move(table), check);
}

// ---- refined free fermions (su(2) weights w: y^w; NS sectors O / V, Ramond R, chiralities S / C)
void mul_binomial(RSeries& A, long w, long r, long sign, long m) {
    for (long i = m - 1; i >= r; --i) {
        const auto src = A[static_cast<size_t>(i - r)];
        if (src.empty()) continue;
        auto& row = A[static_cast<size_t>(i)];
        for (const auto& [pw, v] : src) {
            if (sign > 0) fmpz_add(row[pw + w].get(), row[pw + w].get(), v.get());
            else fmpz_sub(row[pw + w].get(), row[pw + w].get(), v.get());
        }
    }
}

std::map<long, Fmpz> poly_mul2(const std::map<long, Fmpz>& a, const std::map<long, Fmpz>& b) {
    std::map<long, Fmpz> o;
    for (const auto& [i, x] : a)
        for (const auto& [j, y] : b) fmpz_addmul(o[i + j].get(), x.get(), y.get());
    for (auto it = o.begin(); it != o.end();) it = fmpz_is_zero(it->second.get()) ? o.erase(it) : std::next(it);
    return o;
}

void prune(RSeries& r) {
    for (auto& d : r)
        for (auto it = d.begin(); it != d.end();) it = fmpz_is_zero(it->second.get()) ? d.erase(it) : std::next(it);
}

RSeries refined_fermions(const std::vector<long>& weights, const std::string& sector, int n) {
    std::vector<long> s1 = weights, s2;
    for (long w : weights) s2.push_back(-w);
    std::sort(s1.begin(), s1.end());
    std::sort(s2.begin(), s2.end());
    if (s1 != s2) throw std::invalid_argument("weights of a real representation come in pairs w, -w");
    const long nf = static_cast<long>(weights.size());
    if (sector == "O" || sector == "V") {
        const long m = 2L * n + 2;
        RSeries A(static_cast<size_t>(m)), B(static_cast<size_t>(m));
        A[0][0] = Fmpz(1);
        B[0][0] = Fmpz(1);
        for (long r2 = 1; r2 < m; r2 += 2)
            for (long w : weights) {
                mul_binomial(A, w, r2, 1, m);
                mul_binomial(B, w, r2, -1, m);
            }
        const long sign = sector == "O" ? 1 : -1, off = sector == "O" ? 0 : 1;
        RSeries out;
        for (long i = 0; i < n; ++i) {
            const auto& a = A[static_cast<size_t>(2 * i + off)];
            const auto& b = B[static_cast<size_t>(2 * i + off)];
            std::map<long, Fmpz> d;
            for (const auto& [kk, v] : a) fmpz_add(d[kk].get(), d[kk].get(), v.get());
            for (const auto& [kk, v] : b) {
                if (sign > 0) fmpz_add(d[kk].get(), d[kk].get(), v.get());
                else fmpz_sub(d[kk].get(), d[kk].get(), v.get());
            }
            std::map<long, Fmpz> h;
            for (auto& [kk, v] : d) {
                if (!fmpz_is_even(v.get())) throw std::logic_error("NS projection is not integral");
                if (!fmpz_is_zero(v.get())) {
                    Fmpz q;
                    fmpz_divexact_ui(q.get(), v.get(), 2);
                    h[kk] = q;
                }
            }
            out.push_back(h);
        }
        return out;
    }
    std::vector<long> pos;
    long zeros = 0;
    for (long w : weights) {
        if (w > 0) pos.push_back(w);
        if (w == 0) ++zeros;
    }
    std::sort(pos.begin(), pos.end());
    for (long w : pos)
        if (w % 2) throw std::invalid_argument("Ramond ground states need even weights (integer spins)");
    auto ramond = [&](bool twist) {
        std::map<long, Fmpz> zm{{0, Fmpz(1)}};
        for (long w : pos) zm = poly_mul2(zm, {{w / 2, Fmpz(1)}, {-(w / 2), Fmpz(twist ? -1 : 1)}});
        if (twist && zeros) zm.clear();
        RSeries res(static_cast<size_t>(n));
        if (zm.empty()) return res;
        res[0] = zm;
        for (long kq = 1; kq < n; ++kq)
            for (long w : weights) mul_binomial(res, w, kq, twist ? -1 : 1, n);
        prune(res);
        return res;
    };
    const long mult = 1L << (zeros / 2);
    RSeries total = ramond(false);
    for (auto& d : total)
        for (auto& [kk, v] : d) fmpz_mul_si(v.get(), v.get(), mult);
    if (sector == "R") return total;
    if (nf % 2) throw std::invalid_argument("S / C need an even number of fermions");
    RSeries tw = ramond(true);
    for (auto& d : tw)
        for (auto& [kk, v] : d) fmpz_mul_si(v.get(), v.get(), mult);
    const long sign = sector == "S" ? 1 : -1;
    RSeries out;
    for (size_t i = 0; i < total.size(); ++i) {
        std::map<long, Fmpz> d;
        for (const auto& [kk, v] : total[i]) fmpz_add(d[kk].get(), d[kk].get(), v.get());
        for (const auto& [kk, v] : tw[i]) {
            if (sign > 0) fmpz_add(d[kk].get(), d[kk].get(), v.get());
            else fmpz_sub(d[kk].get(), d[kk].get(), v.get());
        }
        std::map<long, Fmpz> h;
        for (auto& [kk, v] : d) {
            if (!fmpz_is_even(v.get())) throw std::logic_error("chirality projection is not integral");
            if (!fmpz_is_zero(v.get())) {
                Fmpz q;
                fmpz_divexact_ui(q.get(), v.get(), 2);
                h[kk] = q;
            }
        }
        out.push_back(h);
    }
    return out;
}

std::unique_ptr<Rule> fermion_su2_rule(long nn, const std::vector<long>& weights, const std::string& name, int check = 30) {
    long k4 = 0;
    for (long w : weights) k4 += w * w;
    if (k4 % 4) throw std::invalid_argument("weights do not give an integer level");
    const long k = k4 / 4;
    const std::string so_key = "SO(" + std::to_string(nn) + ")_1";
    const Block& so = block(so_key);
    const std::string key = "Com(" + name + ")";
    const int probe = static_cast<int>(2 * k + 6);
    struct Cache {
        std::mutex mu;
        std::map<std::pair<std::string, int>, std::map<long, Series>> m;
    };
    auto st = std::make_shared<Cache>();
    auto peel = [st, weights, nn, k](const std::string& X, int n) {
        std::lock_guard<std::mutex> g(st->mu);
        auto it = st->m.find({X, n});
        if (it != st->m.end()) return it->second;
        const RSeries R = refined_fermions(weights, (X == "S" && nn % 2) ? "R" : X, n);
        return st->m[{X, n}] = peel_su2(R, k, n);
    };
    std::vector<std::pair<json, std::pair<Fmpq, TableBlock::SeriesFn>>> entries;
    std::vector<std::pair<json, Terms>> table;
    for (const auto& Xj : so.labels()) {
        const std::string X = Xj.get<std::string>();
        const auto got = peel(X, probe);
        Terms rhs;
        for (const auto& [c, ser] : got) {
            const int i0 = lead(ser);
            if (i0 < 0) continue;
            TableBlock::SeriesFn fn = [peel, X, c = c, probe](int m) {
                const auto p = peel(X, m + probe);
                const Series& s = p.at(c);
                const int j0 = lead(s);
                return Series(s.begin() + j0, s.begin() + j0 + m);
            };
            entries.push_back({json::array({X, c}), {so.h(Xj) - hk(k, c) + Fmpq(i0), fn}});
            rhs.push_back({json::array({json::array({c}), json::array({X, c})}), Fmpz(1)});
        }
        table.push_back({json::array({X}), rhs});
    }
    register_block(std::make_unique<TableBlock>(key, so.c - Fmpq(3 * k, k + 2), std::move(entries)));
    return explicit_rule("SO(" + std::to_string(nn) + ")>A1," + std::to_string(k) + "[" + name + "]", {so_key},
                         {"A1," + std::to_string(k), key}, std::move(table), check);
}

// ---- Lie helpers for the named theories
json fund(const std::string& key, int j) {
    const std::string g = key.substr(0, key.find(','));
    const auto& rd = root_data(g);
    json o = json::array();
    for (int i = 0; i < rd.rank; ++i) o.push_back(i + 1 == j ? 1 : 0);
    return o;
}

json by_dim(const std::string& key, long d) {
    const std::string g = key.substr(0, key.find(','));
    const auto& rd = root_data(g);
    std::vector<json> c;
    for (const auto& l : block(key).labels())
        if (weyl_dimension(rd, l.get<std::vector<long>>()) == Fmpz(d)) c.push_back(l);
    if (c.size() != 1) throw std::logic_error(key + ": " + std::to_string(c.size()) + " weights of dimension " + std::to_string(d));
    return c[0];
}

json vac(const std::string& key) { return block(key).vacuum(); }
json T(std::initializer_list<json> x) {
    json a = json::array();
    for (const auto& v : x) a.push_back(v);
    return a;
}

struct AmbientDef {
    std::function<Work()> build;
    long c;
    long N;  // c = 24: dim V_1
};

const std::map<std::string, AmbientDef>& ambient_defs() {
    static const std::map<std::string, AmbientDef> defs = [] {
        std::map<std::string, AmbientDef> d;
        const json e8v = vac("E8,1");
        d["E8"] = {[=] { return Work::glue({{"E8a", "E8,1"}}, {T({e8v})}); }, 8, 0};
        d["E8^2"] = {[=] { return Work::glue({{"E8a", "E8,1"}, {"E8b", "E8,1"}}, {T({e8v, e8v})}); }, 16, 0};
        d["E8^3"] = {[=] { return Work::glue({{"E8a", "E8,1"}, {"E8b", "E8,1"}, {"E8c", "E8,1"}}, {T({e8v, e8v, e8v})}); }, 24, 744};
        d["D16+"] = {[] { return Work::glue({{"D16", "SO(32)_1"}}, {T({"O"}), T({"S"})}); }, 16, 0};
        d["D10E7^2"] = {[] {
                            const json w7 = fund("E7,1", 7), O7 = vac("E7,1");
                            return Work::glue_currents({{"D10", "SO(20)_1"}, {"E7a", "E7,1"}, {"E7b", "E7,1"}}, {T({"S", w7, O7}), T({"C", O7, w7})});
                        },
                        24, 456};
        d["A15D9"] = {[] { return Work::glue_currents({{"A15", "A15,1"}, {"D9", "SO(18)_1"}}, {T({fund("A15,1", 2), "S"})}); }, 24, 408};
        d["D8^3"] = {[] {
                         return Work::glue_currents({{"D8a", "SO(16)_1"}, {"D8b", "SO(16)_1"}, {"D8c", "SO(16)_1"}},
                                                    {T({"S", "V", "V"}), T({"V", "S", "V"}), T({"V", "V", "S"})});
                     },
                     24, 360};
        d["A11D7E6"] = {[] {
                            return Work::glue_currents({{"A11", "A11,1"}, {"D7", "SO(14)_1"}, {"E6", "E6,1"}},
                                                       {T({fund("A11,1", 1), "S", fund("E6,1", 1)})});
                        },
                        24, 312};
        d["E6^4"] = {[] {
                         const json a = fund("E6,1", 1), ab = fund("E6,1", 6), O6 = vac("E6,1");
                         return Work::glue_currents({{"E6a", "E6,1"}, {"E6b", "E6,1"}, {"E6c", "E6,1"}, {"E6d", "E6,1"}},
                                                    {T({a, O6, a, ab}), T({a, ab, O6, a}), T({a, a, ab, O6})});
                     },
                     24, 312};
        d["D12^2"] = {[] { return Work::glue_currents({{"D12a", "SO(24)_1"}, {"D12b", "SO(24)_1"}}, {T({"S", "V"}), T({"V", "S"})}); }, 24, 552};
        d["D6^4"] = {[] {
                         std::vector<json> gens;
                         std::vector<int> p{0, 1, 2, 3};
                         const char* osvc[] = {"O", "S", "V", "C"};
                         do {
                             int inv = 0;
                             for (int i = 0; i < 4; ++i)
                                 for (int j = i + 1; j < 4; ++j) inv += p[static_cast<size_t>(i)] > p[static_cast<size_t>(j)];
                             if (inv % 2 == 0) gens.push_back(T({osvc[p[0]], osvc[p[1]], osvc[p[2]], osvc[p[3]]}));
                         } while (std::next_permutation(p.begin(), p.end()));
                         return Work::glue_currents({{"D6a", "SO(12)_1"}, {"D6b", "SO(12)_1"}, {"D6c", "SO(12)_1"}, {"D6d", "SO(12)_1"}}, gens);
                     },
                     24, 264};
        d["No.52"] = {[] {
                          const json f0 = vac("F4,1"), f26 = fund("F4,1", 4);
                          Work w;
                          w.expr = Expr({{"C8", "C8,1"}, {"F4a", "F4,1"}, {"F4b", "F4,1"}},
                                        {{T({fund("C8,1", 0), f0, f0}), Fmpz(1)}, {T({fund("C8,1", 8), f0, f0}), Fmpz(1)},
                                         {T({fund("C8,1", 2), f26, f26}), Fmpz(1)}, {T({fund("C8,1", 6), f26, f26}), Fmpz(1)},
                                         {T({fund("C8,1", 4), f26, f0}), Fmpz(1)}, {T({fund("C8,1", 4), f0, f26}), Fmpz(1)}});
                          return w;
                      },
                      24, 240};
        d["No.53"] = {[] {
                          const json f0 = vac("F4,1"), f26 = fund("F4,1", 4);
                          return Work::glue({{"E72", "E7,2"}, {"B5", "SO(11)_1"}, {"F4", "F4,1"}},
                                            {T({fund("E7,2", 0), "O", f0}), T({by_dim("E7,2", 56), "S", f26}), T({by_dim("E7,2", 133), "V", f26}),
                                             T({by_dim("E7,2", 912), "S", f0}), T({by_dim("E7,2", 1463), "V", f0}), T({by_dim("E7,2", 1539), "O", f26})});
                      },
                      24, 240};
        d["No.62"] = {[] {
                          return Work::glue({{"E82", "E8,2"}, {"B8", "SO(17)_1"}},
                                            {T({fund("E8,2", 0), "O"}), T({by_dim("E8,2", 248), "S"}), T({by_dim("E8,2", 3875), "V"})});
                      },
                      24, 384};
        d["No.62xE8"] = {[=] {
                             return Work::glue({{"E82", "E8,2"}, {"B8", "SO(17)_1"}, {"E8c", "E8,1"}},
                                               {T({fund("E8,2", 0), "O", e8v}), T({by_dim("E8,2", 248), "S", e8v}), T({by_dim("E8,2", 3875), "V", e8v})});
                         },
                         32, 384};
        return d;
    }();
    return defs;
}

using RuleFn = std::function<std::unique_ptr<Rule>()>;

const std::map<std::string, RuleFn>& rule_defs() {
    static const std::map<std::string, RuleFn> defs = [] {
        std::map<std::string, RuleFn> d;
        const auto E6w1 = [] { return fund("E6,1", 1); };
        // manual_constructions._rule_defs
        d["E8>E7A1"] = [] { return extension_rule("E8>E7A1", {"E8,1"}, {"E7,1", "A1,1"}, {T({fund("E7,1", 7), T({1})})}); };
        d["E8>E6A2"] = [=] { return extension_rule("E8>E6A2", {"E8,1"}, {"E6,1", "A2,1"}, {T({E6w1(), T({1, 0})})}); };
        d["E8>G2F4"] = [] { return solve_rule("E8>G2F4", {"E8,1"}, {"G2,1", "F4,1"}); };
        d["E8>D8"] = [] { return extension_rule("E8>D8", {"E8,1"}, {"SO(16)_1"}, {T({"S"})}); };
        d["E7>A1D6"] = [] { return extension_rule("E7>A1D6", {"E7,1"}, {"A1,1", "SO(12)_1"}, {T({T({1}), "S"})}); };
        d["E7>A13F4"] = [] { return solve_rule("E7>A13F4", {"E7,1"}, {"A1,3", "F4,1"}); };
        d["E7>G2C3"] = [] { return solve_rule("E7>G2C3", {"E7,1"}, {"G2,1", "C3,1"}); };
        d["E7>A2A5"] = [] { return extension_rule("E7>A2A5", {"E7,1"}, {"A2,1", "A5,1"}, {T({T({1, 0}), fund("A5,1", 2)})}); };
        d["E7>E6U1"] = [=] { return extension_rule("E7>E6U1", {"E7,1"}, {"E6,1", "U1(6)"}, {T({E6w1(), 2})}); };
        d["E6>F4PF3"] = [=] { return solve_rule("E6>F4PF3", {"E6,1"}, {"F4,1", "PF3"}, 24, -1, {{T({E6w1()}), T({vac("F4,1"), T({0, 2})})}}); };
        d["E6>G2A22"] = [=] { return solve_rule("E6>G2A22", {"E6,1"}, {"G2,1", "A2,2"}, 24, -1, {{T({E6w1()}), T({vac("G2,1"), T({2, 0})})}}); };
        d["E6>D5U1"] = [] { return extension_rule("E6>D5U1", {"E6,1"}, {"SO(10)_1", "U1(12)"}, {T({"S", 3})}); };
        d["F4>G2A18"] = [] { return solve_rule("F4>G2A18", {"F4,1"}, {"G2,1", "A1,8"}); };
        d["F4>B4M54"] = [] { return solve_rule("F4>B4M54", {"F4,1"}, {"SO(9)_1", "M(5,4)"}); };
        d["B3>G2M54"] = [] { return solve_rule("B3>G2M54", {"SO(7)_1"}, {"G2,1", "M(5,4)"}); };
        d["SO8>Spin7I"] = [] {
            return explicit_rule("SO8>Spin7I", {"SO(8)_1"}, {"SO(7)_1", "SO(1)_1"},
                                 {{T({"O"}), ones({T({"O", "O"}), T({"V", "V"})})}, {T({"S"}), ones({T({"V", "O"}), T({"O", "V"})})},
                                  {T({"V"}), ones({T({"S", "S"})})}, {T({"C"}), ones({T({"S", "S"})})}});
        };
        d["SO8>A3U1"] = [] {
            return explicit_rule("SO8>A3U1", {"SO(8)_1"}, {"A3,1", "U1(4)"},
                                 {{T({"O"}), ones({T({T({0, 0, 0}), 0}), T({T({0, 1, 0}), 2})})},
                                  {T({"S"}), ones({T({T({0, 1, 0}), 0}), T({T({0, 0, 0}), 2})})},
                                  {T({"V"}), ones({T({T({1, 0, 0}), 1}), T({T({0, 0, 1}), 3})})},
                                  {T({"C"}), ones({T({T({1, 0, 0}), 3}), T({T({0, 0, 1}), 1})})}});
        };
        d["SO9>A16A16"] = [] { return solve_rule("SO9>A16A16", {"SO(9)_1"}, {"A1,6", "A1,6"}, 30); };
        d["SO4=A1A1"] = [] {
            return explicit_rule("SO4=A1A1", {"SO(4)_1"}, {"A1,1", "A1,1"},
                                 {{T({"O"}), ones({T({T({0}), T({0})})})}, {T({"V"}), ones({T({T({1}), T({1})})})},
                                  {T({"S"}), ones({T({T({1}), T({0})})})}, {T({"C"}), ones({T({T({0}), T({1})})})}});
        };
        d["SO6=A3"] = [] {
            return explicit_rule("SO6=A3", {"SO(6)_1"}, {"A3,1"},
                                 {{T({"O"}), ones({T({T({0, 0, 0})})})}, {T({"V"}), ones({T({T({0, 1, 0})})})},
                                  {T({"S"}), ones({T({T({1, 0, 0})})})}, {T({"C"}), ones({T({T({0, 0, 1})})})}});
        };
        d["SO3=A12"] = [] {
            return explicit_rule("SO3=A12", {"SO(3)_1"}, {"A1,2"},
                                 {{T({"O"}), ones({T({T({0})})})}, {T({"V"}), ones({T({T({2})})})}, {T({"S"}), ones({T({T({1})})})}});
        };
        d["A3>A2U1"] = [] { return extension_rule("A3>A2U1", {"A3,1"}, {"A2,1", "U1(12)"}, {T({T({1, 0}), 4})}); };
        d["A21>A14"] = [] { return solve_rule("A21>A14", {"A2,1"}, {"A1,4"}); };
        d["A15>A1A13U1"] = [] { return extension_rule("A15>A1A13U1", {"A15,1"}, {"A1,1", "A13,1", "U1(112)"}, {T({T({1}), fund("A13,1", 1), 8})}); };
        d["SO8>A112"] = [] { return fermion_su2_rule(8, {4, 2, 0, -2, -4, 2, 0, -2}, "SO8/A1,12"); };
        d["E8E8>E82I"] = [] { return solve_rule("E8E8>E82I", {"E8,1", "E8,1"}, {"E8,2", "Ising"}); };
        d["E82E8>E83M"] = [] { return solve_rule("E82E8>E83M", {"E8,2", "E8,1"}, {"E8,3", "M(12,11)"}, 30, 24); };
        d["F4F4>F42M"] = [] { return solve_rule("F4F4>F42M", {"F4,1", "F4,1"}, {"F4,2", "M(11,10)"}, 30, 24); };
        d["G2G2>G22M"] = [] { return solve_rule("G2G2>G22M", {"G2,1", "G2,1"}, {"G2,2", "M(10,9)"}, 30, 24); };
        // c8_gluing._extra_rule_defs
        d["G2>A2M65"] = [] { return solve_rule("G2>A2M65", {"G2,1"}, {"A2,1", "M(6,5)"}); };
        d["G2>A1A13"] = [] { return solve_rule("G2>A1A13", {"G2,1"}, {"A1,1", "A1,3"}); };
        d["G2>A128"] = [] { return solve_rule("G2>A128", {"G2,1"}, {"A1,28"}); };
        d["F4>A2A22"] = [] { return solve_rule("F4>A2A22", {"F4,1"}, {"A2,1", "A2,2"}, 24, -1, {{T({vac("F4,1")}), T({T({1, 0}), T({2, 0})})}}); };
        d["E6>A1A5"] = [] { return solve_rule("E6>A1A5", {"E6,1"}, {"A1,1", "A5,1"}, 24, -1, {{T({fund("E6,1", 1)}), T({T({0}), fund("A5,1", 2)})}}); };
        d["E6>A2A2A2"] = [] { return extension_rule("E6>A2A2A2", {"E6,1"}, {"A2,1", "A2,1", "A2,1"}, {T({T({1, 0}), T({1, 0}), T({1, 0})})}); };
        d["E7>A7"] = [] { return extension_rule("E7>A7", {"E7,1"}, {"A7,1"}, {T({T({0, 0, 0, 1, 0, 0, 0})})}); };
        d["E8>A8"] = [] { return extension_rule("E8>A8", {"E8,1"}, {"A8,1"}, {T({T({0, 0, 1, 0, 0, 0, 0, 0})})}); };
        d["E8>A4A4"] = [] { return extension_rule("E8>A4A4", {"E8,1"}, {"A4,1", "A4,1"}, {T({T({1, 0, 0, 0}), T({0, 1, 0, 0})})}); };
        d["A5>A22A13"] = [] { return solve_rule("A5>A22A13", {"A5,1"}, {"A2,2", "A1,3"}, 24, -1, {{T({fund("A5,1", 1)}), T({T({2, 0}), T({3})})}}); };
        d["A3>A12A12"] = [] { return solve_rule("A3>A12A12", {"A3,1"}, {"A1,2", "A1,2"}); };
        d["E6>A29"] = [] { return solve_rule("E6>A29", {"E6,1"}, {"A2,9"}); };
        d["D4>A23"] = [] { return solve_rule("D4>A23", {"D4,1"}, {"A2,3"}); };
        d["B2>A110"] = [] { return solve_rule("B2>A110", {"B2,1"}, {"A1,10"}); };
        d["E8>A116A26"] = [] { return solve_rule("E8>A116A26", {"E8,1"}, {"A1,16", "A2,6"}, 24); };
        d["E8>B212"] = [] { return solve_rule("E8>B212", {"E8,1"}, {"B2,12"}, 24); };
        return d;
    }();
    return defs;
}

}  // namespace

// ------------------------------------------------------------------ Work
Work Work::glue(const std::vector<Slot>& slots, const std::vector<json>& code) {
    Terms t;
    for (const auto& g : code) t.push_back({g, Fmpz(1)});
    Work w;
    w.expr = Expr(slots, t);
    return w;
}

Work Work::glue_currents(const std::vector<Slot>& slots, const std::vector<json>& generators) {
    return glue(slots, current_group(keys_of(slots), generators));
}

std::string Work::key_of(const std::string& name) const {
    for (const auto& s : expr.slots)
        if (s.first == name) return s.second;
    throw std::invalid_argument("no slot " + name);
}

Work Work::substitute(const std::vector<std::string>& names, const Rule& rule, const std::vector<std::string>& new_names) const {
    if (new_names.size() != rule.children.size()) throw std::invalid_argument("rule " + rule.name + " has " + std::to_string(rule.children.size()) + " children");
    std::vector<size_t> idx;
    for (const auto& nm : names) {
        size_t i = 0;
        while (i < expr.slots.size() && expr.slots[i].first != nm) ++i;
        if (i == expr.slots.size()) throw std::invalid_argument("no slot " + nm);
        idx.push_back(i);
    }
    for (size_t q = 0; q < idx.size(); ++q)
        if (block(expr.slots[idx[q]].second).key != block(rule.parent[q]).key)
            throw std::invalid_argument("rule " + rule.name + " is for " + rule.parent[q] + ", the slot holds " + expr.slots[idx[q]].second);
    std::vector<size_t> keep;
    for (size_t i = 0; i < expr.slots.size(); ++i)
        if (std::find(idx.begin(), idx.end(), i) == idx.end()) keep.push_back(i);
    std::vector<Slot> ns;
    for (size_t i : keep) ns.push_back(expr.slots[i]);
    for (size_t i = 0; i < new_names.size(); ++i) ns.push_back({new_names[i], rule.children[i]});
    std::set<std::string> uniq;
    for (const auto& s : ns)
        if (!uniq.insert(s.first).second) throw std::invalid_argument("duplicate slot names after " + rule.name);
    Terms terms;
    for (const auto& [labs, c] : expr.terms) {
        json mu = json::array(), rest = json::array();
        for (size_t i : idx) mu.push_back(labs[i]);
        for (size_t i : keep) rest.push_back(labs[i]);
        const auto* rhs = rule.find(mu);
        if (!rhs) throw std::invalid_argument("rule " + rule.name + " has no entry for " + mu.dump());
        for (const auto& [child, b] : *rhs) {
            json kk = rest;
            for (const auto& x : child) kk.push_back(x);
            Fmpz v;
            fmpz_mul(v.get(), c.get(), b.get());
            terms.push_back({kk, v});
        }
    }
    Work w;
    w.expr = Expr(ns, terms);
    return w;
}

std::vector<std::pair<json, Expr>> Work::collect(const std::vector<std::string>& names) const {
    std::vector<size_t> idx;
    for (const auto& nm : names) {
        size_t i = 0;
        while (i < expr.slots.size() && expr.slots[i].first != nm) ++i;
        if (i == expr.slots.size()) throw std::invalid_argument("no slot " + nm);
        idx.push_back(i);
    }
    std::vector<size_t> keep;
    for (size_t i = 0; i < expr.slots.size(); ++i)
        if (std::find(idx.begin(), idx.end(), i) == idx.end()) keep.push_back(i);
    std::vector<Slot> rest;
    for (size_t i : keep) rest.push_back(expr.slots[i]);
    std::vector<std::pair<json, Terms>> groups;
    std::map<std::string, size_t> gidx;
    for (const auto& [labs, c] : expr.terms) {
        json alpha = json::array(), k = json::array();
        for (size_t i : idx) alpha.push_back(labs[i]);
        for (size_t i : keep) k.push_back(labs[i]);
        auto it = gidx.find(alpha.dump());
        if (it == gidx.end()) {
            gidx[alpha.dump()] = groups.size();
            groups.push_back({alpha, {}});
            it = gidx.find(alpha.dump());
        }
        groups[it->second].second.push_back({k, c});
    }
    std::vector<std::pair<json, Expr>> out;
    for (auto& [a, t] : groups) out.push_back({a, Expr(rest, t)});
    return out;
}

std::vector<CommutantModule> commutant_characters(const Work& w, const std::vector<std::string>& a_names, int n,
                                                  const std::optional<std::vector<json>>& extension) {
    auto X = w.collect(a_names);
    std::stable_sort(X.begin(), X.end(), [](const auto& a, const auto& b) { return py_str(a.first) < py_str(b.first); });
    std::vector<CommutantModule> out;
    if (!extension) {
        for (const auto& [a, e] : X) {
            auto [h, ser] = e.evaluate(n);
            out.push_back({a, h, ser, 1});
        }
        return out;
    }
    std::vector<std::string> keys;
    for (const auto& nm : a_names) keys.push_back(w.key_of(nm));
    const auto G = current_group(keys, *extension);
    std::set<std::string> seen;
    auto find_x = [&](const json& o) -> const Expr* {
        for (const auto& [a, e] : X)
            if (a == o) return &e;
        return nullptr;
    };
    for (const auto& [a, e0] : X) {
        if (seen.count(a.dump())) continue;
        std::vector<json> orbit;
        std::set<std::string> os;
        for (const auto& J : G) {
            json x = act_tuple(keys, J, a);
            if (os.insert(x.dump()).second) orbit.push_back(x);
        }
        sort_py(orbit);
        for (const auto& o : orbit) seen.insert(o.dump());
        std::vector<std::pair<Fmpq, Series>> vals;
        for (const auto& o : orbit) {
            const Expr* xe = find_x(o);
            if (!xe) throw std::logic_error("orbit: " + o.dump() + " does not occur");
            vals.push_back(xe->evaluate(n));
        }
        for (const auto& v : vals)
            if (!(v.first == vals[0].first && v.second == vals[0].second)) throw std::logic_error("the branching functions differ along an orbit");
        const long stab = static_cast<long>(G.size()) / static_cast<long>(orbit.size());
        Series ser = vals[0].second;
        for (auto& x : ser) {
            if (!fmpz_divisible_si(x.get(), stab)) throw std::logic_error("character not divisible by the stabilizer");
            fmpz_divexact_si(x.get(), x.get(), stab);
        }
        for (long s = 0; s < stab; ++s) out.push_back({orbit[0], vals[0].first, ser, static_cast<int>(stab)});
    }
    return out;
}

// ------------------------------------------------------------------ the named theories and rules
Fmpq ambient_c(const std::string& name) {
    const auto& d = ambient_defs();
    auto it = d.find(name);
    if (it == d.end()) throw std::invalid_argument("unknown ambient theory '" + name + "'");
    return Fmpq(it->second.c);
}

Work ambient(const std::string& name, int n) {
    static std::mutex mu;
    static std::map<std::string, std::pair<Work, int>> cache;
    const auto& d = ambient_defs();
    auto def = d.find(name);
    if (def == d.end()) throw std::invalid_argument("unknown ambient theory '" + name + "'");
    std::lock_guard<std::mutex> g(mu);
    auto it = cache.find(name);
    if (it == cache.end()) it = cache.emplace(name, std::make_pair(def->second.build(), 0)).first;
    if (n > it->second.second) {
        const Series tot = it->second.first.expr.evaluate(n, Fmpq(0)).second;
        const long c = def->second.c;
        const Series ref = c == 32 ? series_mul(holomorphic_series(24, def->second.N, n), holomorphic_series(8, 0, n), n)
                                   : holomorphic_series(c, c == 24 ? def->second.N : 0, n);
        if (tot != ref) throw std::logic_error("ambient " + name + ": the character differs from the holomorphic one");
        it->second.second = n;
    }
    return it->second.first;
}

Rule& rule(const std::string& name, int n) {
    static std::mutex mu;
    static std::map<std::string, std::unique_ptr<Rule>> cache;
    std::unique_lock<std::mutex> g(mu);
    auto it = cache.find(name);
    if (it == cache.end()) {
        std::unique_ptr<Rule> r;
        std::smatch m;
        static const std::regex so(R"(SO\((\d+)\)>SO\((\d+)\))"), di(R"(A1,(\d+)xA1,(\d+))");
        if (std::regex_match(name, m, so)) r = fermion_rule(std::stol(m[1]), std::stol(m[2]));
        else if (std::regex_match(name, m, di)) r = diagonal_su2_rule(std::stol(m[1]), std::stol(m[2]));
        else {
            const auto& d = rule_defs();
            auto f = d.find(name);
            if (f == d.end()) throw std::invalid_argument("unknown rule '" + name + "'");
            r = f->second();
        }
        it = cache.emplace(name, std::move(r)).first;
    }
    it->second->verify(n);
    return *it->second;
}

std::vector<Slot> ambient_slots(const std::string& name) { return ambient(name, 0).expr.slots; }

std::vector<std::string> rule_names() {
    std::vector<std::string> out;
    for (const auto& [k, f] : rule_defs()) out.push_back(k);
    return out;
}

std::vector<std::string> rule_children(const std::string& name) {
    std::smatch m;
    static const std::regex so(R"(SO\((\d+)\)>SO\((\d+)\))"), di(R"(A1,(\d+)xA1,(\d+))");
    if (std::regex_match(name, m, so)) {
        const long a = std::stol(m[1]), b = std::stol(m[2]);
        return {"SO(" + std::to_string(b) + ")_1", "SO(" + std::to_string(a - b) + ")_1"};
    }
    if (std::regex_match(name, m, di))
        return {"A1," + std::to_string(std::stol(m[1]) + std::stol(m[2])), "W(A1;" + m[1].str() + "," + m[2].str() + ")"};
    // the children of rule_defs (a unit test compares them with the built rules)
    static const std::map<std::string, std::vector<std::string>> t = {
        {"E8>E7A1", {"E7,1", "A1,1"}},       {"E8>E6A2", {"E6,1", "A2,1"}},     {"E8>G2F4", {"G2,1", "F4,1"}},
        {"E8>D8", {"SO(16)_1"}},             {"E7>A1D6", {"A1,1", "SO(12)_1"}}, {"E7>A13F4", {"A1,3", "F4,1"}},
        {"E7>G2C3", {"G2,1", "C3,1"}},       {"E7>A2A5", {"A2,1", "A5,1"}},     {"E7>E6U1", {"E6,1", "U1(6)"}},
        {"E6>F4PF3", {"F4,1", "PF3"}},       {"E6>G2A22", {"G2,1", "A2,2"}},    {"E6>D5U1", {"SO(10)_1", "U1(12)"}},
        {"F4>G2A18", {"G2,1", "A1,8"}},      {"F4>B4M54", {"SO(9)_1", "M(5,4)"}}, {"B3>G2M54", {"G2,1", "M(5,4)"}},
        {"SO8>Spin7I", {"SO(7)_1", "SO(1)_1"}}, {"SO8>A3U1", {"A3,1", "U1(4)"}}, {"SO9>A16A16", {"A1,6", "A1,6"}},
        {"SO4=A1A1", {"A1,1", "A1,1"}},      {"SO6=A3", {"A3,1"}},              {"SO3=A12", {"A1,2"}},
        {"A3>A2U1", {"A2,1", "U1(12)"}},     {"A21>A14", {"A1,4"}},             {"A15>A1A13U1", {"A1,1", "A13,1", "U1(112)"}},
        {"SO8>A112", {"A1,12", "Com(SO8/A1,12)"}}, {"E8E8>E82I", {"E8,2", "Ising"}}, {"E82E8>E83M", {"E8,3", "M(12,11)"}},
        {"F4F4>F42M", {"F4,2", "M(11,10)"}}, {"G2G2>G22M", {"G2,2", "M(10,9)"}}, {"G2>A2M65", {"A2,1", "M(6,5)"}},
        {"G2>A1A13", {"A1,1", "A1,3"}},      {"G2>A128", {"A1,28"}},            {"F4>A2A22", {"A2,1", "A2,2"}},
        {"E6>A1A5", {"A1,1", "A5,1"}},       {"E6>A2A2A2", {"A2,1", "A2,1", "A2,1"}}, {"E7>A7", {"A7,1"}},
        {"E8>A8", {"A8,1"}},                 {"E8>A4A4", {"A4,1", "A4,1"}},     {"A5>A22A13", {"A2,2", "A1,3"}},
        {"A3>A12A12", {"A1,2", "A1,2"}},     {"E6>A29", {"A2,9"}},              {"D4>A23", {"A2,3"}},
        {"B2>A110", {"A1,10"}},              {"E8>A116A26", {"A1,16", "A2,6"}}, {"E8>B212", {"B2,12"}}};
    const auto it = t.find(name);
    if (it == t.end()) throw std::invalid_argument("unknown rule '" + name + "'");
    return it->second;
}

CosetResult coset_modules(const json& recipe, int n) {
    const std::string amb = recipe.at("ambient").get<std::string>();
    Work w = ambient(amb, n);
    for (const auto& st : recipe.at("steps")) {
        const std::string rname = st[0].get<std::string>();
        const Rule& r = rule(rname, n);
        w = w.substitute(st[1].get<std::vector<std::string>>(), r, st[2].get<std::vector<std::string>>());
    }
    const auto sub = recipe.at("sub").get<std::vector<std::string>>();
    std::optional<std::vector<json>> ext;
    if (recipe.contains("ext") && !recipe.at("ext").is_null()) ext = std::vector<json>(recipe.at("ext").begin(), recipe.at("ext").end());
    CosetResult res;
    res.c = ambient_c(amb);
    for (const auto& nm : sub) res.c = res.c - block(w.key_of(nm)).c;
    res.modules = commutant_characters(w, sub, n, ext);
    return res;
}

}  // namespace voa::charlib

namespace voa::charlib {

std::unique_ptr<Rule> make_solved_rule(const std::string& name, const std::vector<std::string>& parent, const std::vector<std::string>& children,
                                       const std::vector<std::pair<json, json>>& currents) {
    return solve_rule(name, parent, children, 24, -1, currents);
}

}  // namespace voa::charlib
