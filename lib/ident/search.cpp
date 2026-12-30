// simple-voa-identification: the candidate constructions of a datum (lib/ident/search.hpp).
#include "ident/search.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <mutex>
#include <numeric>
#include <set>

#include "catalogue/partners.hpp"
#include "charlib/blocks.hpp"
#include "charlib/naming.hpp"
#include "charlib/holomorphic.hpp"
#include "charlib/identify.hpp"
#include "core/md_ops.hpp"
#include "engine/sqlite.hpp"

namespace voa::ident {

namespace {

// ---- one block: labels, weights, simple currents (Python original: c8_search.block_table) -----------
struct BlockTable {
    std::string key;
    Fmpq c;
    std::vector<json> labels;
    std::vector<Fmpq> h;
    std::vector<std::pair<int, std::vector<int>>> currents;  // (label index, permutation of label indices)
    std::vector<std::vector<int>> mult;                      // current x current -> current
    int identity = 0;
    int n = 0;
};

const BlockTable& block_table(const std::string& key) {
    static std::mutex mu;
    static std::map<std::string, std::unique_ptr<BlockTable>> cache;
    std::lock_guard<std::mutex> g(mu);
    auto it = cache.find(key);
    if (it != cache.end()) return *it->second;
    auto t = std::make_unique<BlockTable>();
    const charlib::Block& b = charlib::block(key);
    t->key = key;
    t->c = b.c;
    t->labels = b.labels();
    t->n = static_cast<int>(t->labels.size());
    std::map<std::string, int> idx;
    for (int i = 0; i < t->n; ++i) {
        idx[t->labels[static_cast<size_t>(i)].dump()] = i;
        t->h.push_back(b.h(t->labels[static_cast<size_t>(i)]));
    }
    for (int j = 0; j < t->n; ++j) {
        std::vector<int> perm;
        try {
            for (const auto& l : t->labels) {
                auto f = idx.find(b.act(t->labels[static_cast<size_t>(j)], l).dump());
                if (f == idx.end()) throw std::invalid_argument("label outside the block");
                perm.push_back(f->second);
            }
        } catch (const std::exception&) {
            continue;
        }
        std::vector<int> s = perm;
        std::sort(s.begin(), s.end());
        bool is_perm = true;
        for (int i = 0; i < t->n; ++i) is_perm = is_perm && s[static_cast<size_t>(i)] == i;
        if (is_perm) t->currents.push_back({j, perm});
    }
    const int vac = idx.at(b.vacuum().dump());
    std::map<int, int> cur_idx;
    for (size_t a = 0; a < t->currents.size(); ++a) cur_idx[t->currents[a].first] = static_cast<int>(a);
    for (const auto& [ja, pa] : t->currents) {
        std::vector<int> row;
        for (const auto& [jb, pb] : t->currents) row.push_back(cur_idx.at(pa[static_cast<size_t>(jb)]));
        t->mult.push_back(row);
    }
    for (size_t a = 0; a < t->currents.size(); ++a)
        if (t->currents[a].first == vac) t->identity = static_cast<int>(a);
    return *cache.emplace(key, std::move(t)).first->second;
}

long lcm_den(long acc, const Fmpq& q) { return std::lcm(acc, fmpz_get_si(fmpq_denref(q.get()))); }
long scaled(const Fmpq& q, long den) {  // den * q, an integer
    Fmpq x = q * Fmpq(den);
    return fmpz_get_si(fmpq_numref(x.get()));
}

// ---- a block product (Python original: Product) --------------------------------------------------------------------
struct Product {
    std::vector<const BlockTable*> tabs;
    std::vector<long> shape, cur_shape;
    long N = 1, den = 1, ncur = 1;
    std::vector<long> h, cur_h;
    std::map<long, std::vector<long>> perm_cache;

    explicit Product(const std::vector<std::string>& keys) {
        for (const auto& k : keys) tabs.push_back(&block_table(k));
        for (const auto* t : tabs) {
            shape.push_back(t->n);
            cur_shape.push_back(static_cast<long>(t->currents.size()));
            N *= t->n;
            ncur *= static_cast<long>(t->currents.size());
            for (const auto& x : t->h) den = lcm_den(den, x);
        }
        h.assign(1, 0);
        for (const auto* t : tabs) {
            std::vector<long> nh;
            for (long a : h)
                for (const auto& x : t->h) nh.push_back(a + scaled(x, den));
            h = std::move(nh);
        }
        cur_h.assign(1, 0);
        for (const auto* t : tabs) {
            std::vector<long> nh;
            for (long a : cur_h)
                for (const auto& [j, p] : t->currents) nh.push_back(a + scaled(t->h[static_cast<size_t>(j)], den));
            cur_h = std::move(nh);
        }
    }
    std::vector<long> tuple(long g) const {  // numpy unravel_index (last index fastest)
        std::vector<long> out(tabs.size());
        for (size_t i = tabs.size(); i-- > 0;) {
            out[i] = g % cur_shape[i];
            g /= cur_shape[i];
        }
        return out;
    }
    long index(const std::vector<long>& tup) const {
        long g = 0;
        for (size_t i = 0; i < tabs.size(); ++i) g = g * cur_shape[i] + tup[i];
        return g;
    }
    long mul(long a, long b) const {
        const auto ta = tuple(a), tb = tuple(b);
        std::vector<long> t(tabs.size());
        for (size_t i = 0; i < tabs.size(); ++i) t[i] = tabs[i]->mult[static_cast<size_t>(ta[i])][static_cast<size_t>(tb[i])];
        return index(t);
    }
    long identity() const {
        std::vector<long> t;
        for (const auto* tb : tabs) t.push_back(tb->identity);
        return index(t);
    }
    const std::vector<long>& perm(long g) {
        auto it = perm_cache.find(g);
        if (it != perm_cache.end()) return it->second;
        const auto tup = tuple(g);
        std::vector<long> out(1, 0);
        for (size_t i = 0; i < tabs.size(); ++i) {
            const auto& p = tabs[i]->currents[static_cast<size_t>(tup[i])].second;
            std::vector<long> nw;
            for (long o : out)
                for (int x : p) nw.push_back(o * tabs[i]->n + x);
            out = std::move(nw);
        }
        return perm_cache.emplace(g, std::move(out)).first->second;
    }
    json current_label(long g) const {
        const auto tup = tuple(g);
        json o = json::array();
        for (size_t i = 0; i < tabs.size(); ++i) o.push_back(tabs[i]->labels[static_cast<size_t>(tabs[i]->currents[static_cast<size_t>(tup[i])].first)]);
        return o;
    }
};

long pmod(long x, long m) { return ((x % m) + m) % m; }

using Group = std::vector<long>;  // sorted elements

std::vector<std::pair<Group, std::vector<long>>> isotropic_subgroups(Product& P, size_t min_order, size_t cap) {
    const long e = P.identity();
    std::set<long> integer;
    for (long g = 0; g < P.ncur; ++g)
        if (pmod(P.cur_h[static_cast<size_t>(g)], P.den) == 0) integer.insert(g);
    std::vector<std::pair<Group, std::vector<long>>> cyclic, found;
    std::set<Group> seen_c, seen_f;
    for (long g : integer) {
        Group els{e};
        long x = g;
        bool ok = true;
        while (x != e) {
            if (!integer.count(x)) { ok = false; break; }
            els.push_back(x);
            x = P.mul(x, g);
        }
        if (!ok) continue;
        std::sort(els.begin(), els.end());
        els.erase(std::unique(els.begin(), els.end()), els.end());
        if (seen_c.insert(els).second) cyclic.push_back({els, g != e ? std::vector<long>{g} : std::vector<long>{}});
    }
    found = cyclic;
    seen_f = seen_c;
    auto frontier = cyclic;
    while (!frontier.empty() && found.size() < 20 * cap) {
        decltype(frontier) nxt;
        for (const auto& [H, gens] : frontier) {
            for (const auto& [C, cg] : cyclic) {
                if (std::includes(H.begin(), H.end(), C.begin(), C.end())) continue;
                std::set<long> els;
                bool bad = false;
                for (long a : H) {
                    for (long b : C) {
                        const long x = P.mul(a, b);
                        if (!integer.count(x)) { bad = true; break; }
                        els.insert(x);
                    }
                    if (bad) break;
                }
                if (bad) continue;
                Group K(els.begin(), els.end());
                if (seen_f.insert(K).second) {
                    auto g2 = gens;
                    g2.insert(g2.end(), cg.begin(), cg.end());
                    found.push_back({K, g2});
                    nxt.push_back({K, g2});
                }
            }
        }
        frontier = std::move(nxt);
    }
    std::vector<std::pair<Group, std::vector<long>>> out;
    for (auto& f : found)
        if (f.first.size() >= min_order) out.push_back(f);
    std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
        if (a.first.size() != b.first.size()) return a.first.size() > b.first.size();
        return a.first < b.first;
    });
    if (out.size() > cap) out.resize(cap);
    return out;
}

// (rank, sorted weights mod 1) of the extension by H, or nullopt when it has more than max_rank modules.
std::optional<std::pair<int, std::vector<Fmpq>>> extension_signature(Product& P, const Group& H, const std::vector<long>& gens, int max_rank) {
    const long N = P.N, den = P.den;
    std::vector<char> ok(static_cast<size_t>(N), 1);
    for (long g : gens) {
        const auto& p = P.perm(g);
        for (long i = 0; i < N; ++i)
            if (ok[static_cast<size_t>(i)] &&
                pmod(P.cur_h[static_cast<size_t>(g)] + P.h[static_cast<size_t>(i)] - P.h[static_cast<size_t>(p[static_cast<size_t>(i)])], den) != 0)
                ok[static_cast<size_t>(i)] = 0;
    }
    long n_ok = 0;
    for (char x : ok) n_ok += x;
    if (n_ok > static_cast<long>(max_rank) * static_cast<long>(H.size()) || n_ok * static_cast<long>(H.size()) < 1) return std::nullopt;
    std::vector<long> rep(static_cast<size_t>(N));
    std::iota(rep.begin(), rep.end(), 0);
    for (long g : H) {
        const auto& p = P.perm(g);
        for (long i = 0; i < N; ++i) rep[static_cast<size_t>(i)] = std::min(rep[static_cast<size_t>(i)], p[static_cast<size_t>(i)]);
    }
    std::map<long, long> counts;
    for (long i = 0; i < N; ++i)
        if (ok[static_cast<size_t>(i)]) ++counts[rep[static_cast<size_t>(i)]];
    int rank = 0;
    std::vector<Fmpq> w;
    for (const auto& [u, cnt] : counts) {
        const long stab = static_cast<long>(H.size()) / cnt;
        rank += static_cast<int>(stab);
        if (rank > max_rank) return std::nullopt;
        for (long s = 0; s < stab; ++s) w.push_back(Fmpq(pmod(P.h[static_cast<size_t>(u)], den), den));
    }
    std::sort(w.begin(), w.end(), [](const Fmpq& a, const Fmpq& b) { return a < b; });
    return std::make_pair(rank, w);
}

std::vector<std::vector<std::string>> products_at(const Fmpq& c, const std::vector<std::string>& keys, const SearchOptions& o) {
    struct T {
        Fmpq c;
        int n;
        std::string key;
    };
    std::vector<T> tabs;
    for (const auto& k : keys) {
        const auto& b = block_table(k);
        tabs.push_back({b.c, b.n, k});
    }
    std::sort(tabs.begin(), tabs.end(), [](const T& a, const T& b) {
        if (a.c != b.c) return a.c < b.c;
        if (a.n != b.n) return a.n < b.n;
        return a.key < b.key;
    });
    std::vector<std::vector<std::string>> out;
    std::vector<std::string> chosen;
    std::function<void(size_t, Fmpq, long, bool)> rec = [&](size_t start, Fmpq left, long n_lab, bool all_small) {
        if (left.is_zero()) {
            out.push_back(chosen);
            return;
        }
        for (size_t i = start; i < tabs.size(); ++i) {
            if (left < tabs[i].c) break;
            const bool small_now = all_small && tabs[i].n <= o.small;
            if (static_cast<int>(chosen.size()) + 1 > (small_now ? o.max_blocks_small : o.max_blocks) || n_lab * tabs[i].n > o.max_labels) continue;
            chosen.push_back(tabs[i].key);
            rec(i, left - tabs[i].c, n_lab * tabs[i].n, small_now);
            chosen.pop_back();
        }
    };
    rec(0, c, 1, true);
    return out;
}

}  // namespace

std::vector<std::string> default_blocks() {
    std::vector<std::string> k;
    for (int m = 3; m <= 30; ++m) k.push_back("M(" + std::to_string(m + 1) + "," + std::to_string(m) + ")");
    for (int n = 1; n <= 40; ++n) k.push_back("U1(" + std::to_string(2 * n) + ")");
    for (int p = 3; p <= 40; ++p) k.push_back("PF" + std::to_string(p));
    for (int l = 1; l <= 60; ++l) k.push_back("A1," + std::to_string(l));
    for (int l = 1; l <= 12; ++l) k.push_back("A2," + std::to_string(l));
    for (int l = 1; l <= 6; ++l) k.push_back("A3," + std::to_string(l));
    for (const char* x : {"A4,2", "B4,2", "C3,2", "C3,3", "D4,2", "D4,3", "E6,2", "E7,2", "F4,2"}) k.push_back(x);
    for (int l = 2; l <= 12; ++l) k.push_back("B2," + std::to_string(l));
    for (int l = 2; l <= 4; ++l) k.push_back("B3," + std::to_string(l));
    for (int l = 1; l <= 6; ++l) k.push_back("G2," + std::to_string(l));
    // level one, rank <= 24 (the original list stopped at c <= 8)
    for (int n = 4; n <= 24; ++n) k.push_back("A" + std::to_string(n) + ",1");
    for (int n = 2; n <= 24; ++n) k.push_back("B" + std::to_string(n) + ",1");
    for (int n = 3; n <= 12; ++n) k.push_back("C" + std::to_string(n) + ",1");
    for (int n = 4; n <= 24; ++n) k.push_back("D" + std::to_string(n) + ",1");
    for (const char* x : {"F4,1", "E6,1", "E7,1", "Potts3", "TriPotts3"}) k.push_back(x);
    std::vector<std::string> out;
    std::set<std::string> seen;
    for (const auto& x : k) {
        if (!seen.insert(x).second) continue;
        try {
            (void)block_table(x);
            out.push_back(x);
        } catch (const std::exception&) {
            // a key the registry does not build: skipped
        }
    }
    return out;
}

std::vector<SceHit> sce_search(const Fmpq& c, int rank, const std::vector<Fmpq>& weights, const SearchOptions& opt) {
    const auto keys = opt.blocks.empty() ? default_blocks() : opt.blocks;
    std::vector<SceHit> hits;
    const json e8vac = charlib::block("E8,1").vacuum();
    for (long k = 0; Fmpq(8 * k) < c || Fmpq(8 * k) == c; ++k) {  // (E8)_1^k: not counted among the blocks
        const Fmpq cl = c - Fmpq(8 * k);
        if (cl.is_zero()) continue;  // rank-1 datum: not this search
        for (const auto& prod : products_at(cl, keys, opt)) {
            Product P(prod);
            const size_t min_order = std::max<long>(1, static_cast<long>(std::sqrt(std::max<long>(1, (P.N - 1) / rank))));
            for (const auto& [H, gens] : isotropic_subgroups(P, min_order, opt.subgroup_cap)) {
                const auto sig = extension_signature(P, H, gens, rank);
                if (!sig || sig->first != rank || sig->second != weights) continue;
                SceHit hit;
                hit.blocks = prod;
                for (long j = 0; j < k; ++j) hit.blocks.push_back("E8,1");
                hit.generators = json::array();
                for (long g : gens) {
                    json lab = P.current_label(g);
                    for (long j = 0; j < k; ++j) lab.push_back(e8vac);
                    hit.generators.push_back(lab);
                }
                hit.order = H.size();
                hits.push_back(std::move(hit));
            }
        }
    }
    return hits;
}

std::vector<Construction> candidates(engine::Db* cat, const core::ModularData& md, const json& record, const Fmpq& c,
                                     const SearchOptions& opt, json* log) {
    (void)record;  // the numeric check runs later, on matches only (check_md)
    std::vector<Construction> out;
    std::vector<Fmpq> w;
    for (const auto& h : md.h) w.push_back(h.mod(Fmpq(1)));
    std::sort(w.begin(), w.end(), [](const Fmpq& a, const Fmpq& b) { return a < b; });
    const int rank = md.rank;
    // catalogue theories and products realising the datum, times holomorphic factors (c_h = 0, 8, 16)
    if (cat) {
        const core::ModularData conj = core::conjugate(md);
        // The holomorphic factors: none, V_E8, and at c = 16 every holomorphic VOA: V_E8^2 and V_D16+ have one
        // character and are two VOAs, so each gives its own construction (X x V_D16+ is found as well as X x V_E8^2).
        struct Holo {
            long c;
            const char* v1;
        };
        for (const Holo& hf : {Holo{0, ""}, Holo{8, "E8,1"}, Holo{16, "E8,1^2"}, Holo{16, "D16,1"}}) {
            const long ch = hf.c;
            const Fmpq cr = c - Fmpq(ch);
            if (fmpq_sgn(cr.get()) <= 0) continue;
            catalogue::PartnerOptions po;
            po.totals = {100};  // realisations of conj(conj(md)) = md at 100 - (100 - c_r) = c_r
            po.with_same_characters = true;  // a theory with the characters of an earlier one may be another VOA
            const auto ps = catalogue::find_partners(*cat, conj, Fmpq(100) - cr, po);
            const charlib::Series H = ch ? charlib::holomorphic_series(ch, 0, opt.depth + 10) : charlib::Series{};
            for (const auto& p : ps) {
                Construction k;
                k.kind = "catalogue";
                k.md_check = "exact-key";
                // a charlib spec that rebuilds the construction: the theories' own specs, and the holomorphic factor
                json factors = json::array();
                for (const auto id : p.theory_ids) {
                    engine::Stmt st(*cat, "SELECT spec FROM theory WHERE id = ?");
                    st.bind(1, id);
                    if (!st.step()) throw std::runtime_error("catalogue: no theory " + std::to_string(id));
                    factors.push_back(json::parse(st.col_text(0)));
                }
                if (ch) factors.push_back({{"kind", "holomorphic"}, {"c", ch}, {"V1", hf.v1}});
                k.spec = factors.size() == 1 ? factors[0] : charlib::canonical_spec({{"kind", "product"}, {"factors", factors}});
                const auto nm = charlib::voa_name(k.spec);  // doc/voa-names.md: the name is a function of the spec
                k.name = nm.name;
                k.canonical = nm.canonical;
                for (size_t m = 0; m < p.rows.size(); ++m) {
                    k.h.push_back(p.h[m]);
                    k.rows.push_back(ch ? charlib::series_mul(p.rows[m], H, static_cast<int>(std::min(p.rows[m].size(), H.size()))) : p.rows[m]);
                }
                out.push_back(std::move(k));
            }
        }
    }
    // simple-current extensions of block products
    const auto hits = sce_search(c, rank, w, opt);
    if (log) (*log)["sce_hits"] = hits.size();
    for (const auto& hit : hits) {
        if (out.size() >= opt.max_constructions) break;
        std::vector<json> gens(hit.generators.begin(), hit.generators.end());
        std::vector<charlib::ExtModule> mods;
        try {
            mods = charlib::simple_current_extension(hit.blocks, gens, opt.depth);
        } catch (const std::exception& e) {
            if (log) (*log)["build_errors"].push_back(e.what());
            continue;
        }
        if (static_cast<int>(mods.size()) != rank) continue;
        Construction k;
        k.kind = "sce";
        k.spec = charlib::canonical_spec({{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", hit.blocks}, {"generators", hit.generators}}}});
        const auto nm = charlib::voa_name(k.spec);
        k.name = nm.name;
        k.canonical = nm.canonical;
        for (const auto& m : mods) {
            k.h.push_back(m.h);
            k.rows.push_back(m.coeffs);
        }
        k.md_check = "pending";  // the numeric check runs only on a construction that matches (check_md)
        out.push_back(std::move(k));
    }
    return out;
}

namespace {
// (h mod 1, the series with h - h mod 1 leading zeros): rows of one twist compared on one grid
std::pair<std::string, std::vector<Fmpz>> on_grid(const Fmpq& h, const std::vector<Fmpz>& s) {
    const Fmpq g = h.mod(Fmpq(1));
    const Fmpq sh = h - g;
    std::vector<Fmpz> out(static_cast<size_t>(fmpz_get_si(fmpq_numref(sh.get()))), Fmpz(0));
    out.insert(out.end(), s.begin(), s.end());
    return {g.str(), out};
}
}  // namespace

bool matches(const Construction& k, const Target& t) {
    using Entry = std::pair<std::string, std::vector<Fmpz>>;
    std::vector<Entry> a, b;
    for (size_t m = 0; m < k.rows.size(); ++m) a.push_back(on_grid(k.h[m], k.rows[m]));
    for (size_t r = 0; r < t.rows.size(); ++r)
        for (int i = 0; i < t.w2[r]; ++i) b.push_back(on_grid(t.h[r], t.rows[r]));
    if (a.size() != b.size()) return false;
    size_t L = 1u << 30;
    for (const auto& e : a) L = std::min(L, e.second.size());
    for (const auto& e : b) L = std::min(L, e.second.size());
    for (auto* v : {&a, &b})
        for (auto& e : *v) e.second.resize(L);
    auto less = [](const Entry& x, const Entry& y) {
        if (x.first != y.first) return x.first < y.first;
        for (size_t i = 0; i < x.second.size(); ++i)
            if (x.second[i] != y.second[i]) return x.second[i] < y.second[i];
        return false;
    };
    std::sort(a.begin(), a.end(), less);
    std::sort(b.begin(), b.end(), less);
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i].first != b[i].first || a[i].second != b[i].second) return false;
    return true;
}

void check_md(Construction& k, const json& record, const Fmpq& c) {
    if (k.md_check != "pending") return;
    charlib::CharTable t;
    t.c = c;
    for (size_t m = 0; m < k.rows.size(); ++m) {
        charlib::Module cm;
        cm.h = k.h[m];
        cm.coeffs = k.rows[m];
        t.modules.push_back(cm);
    }
    t.depth = k.rows.empty() ? 0 : static_cast<int>(k.rows[0].size());
    k.md_check = "none";
    try {
        const auto idr = charlib::identify_modular_data(t, {&record});
        if (idr.error.empty() && !idr.matches.empty()) k.md_check = "numeric";
    } catch (const std::exception&) {
    }
}

namespace {
std::string entries_key(std::vector<std::pair<std::string, std::vector<Fmpz>>> e, size_t L) {
    std::vector<std::string> parts;
    for (auto& x : e) {
        if (x.second.size() < L) return "";  // too short for this index
        std::string s = x.first + ":";
        for (size_t i = 0; i < L; ++i) s += x.second[i].str() + ",";
        parts.push_back(s);
    }
    std::sort(parts.begin(), parts.end());
    std::string out;
    for (const auto& p : parts) out += p + ";";
    return out;
}
std::string construction_key(const Construction& k, size_t L) {
    std::vector<std::pair<std::string, std::vector<Fmpz>>> e;
    for (size_t m = 0; m < k.rows.size(); ++m) e.push_back(on_grid(k.h[m], k.rows[m]));
    return entries_key(e, L);
}
json rank_matches(std::vector<Construction*> m, const Target& t, const json& record, const Fmpq& c, size_t keep, size_t md_checks);
}  // namespace

std::string grid_key(const Target& t, size_t L) {
    std::vector<std::pair<std::string, std::vector<Fmpz>>> e;
    for (size_t r = 0; r < t.rows.size(); ++r)
        for (int i = 0; i < t.w2[r]; ++i) e.push_back(on_grid(t.h[r], t.rows[r]));
    return entries_key(e, L);
}

Index make_index(std::vector<Construction> ks, size_t L) {
    Index ix;
    ix.ks = std::move(ks);
    ix.L = L;
    for (size_t i = 0; i < ix.ks.size(); ++i) {
        const std::string k = construction_key(ix.ks[i], L);
        if (!k.empty()) ix.by_key[k].push_back(i);
    }
    return ix;
}

json identify(Index& ix, const Target& t, const json& record, const Fmpq& c, size_t keep, size_t md_checks) {
    std::vector<Construction*> m;
    const auto it = ix.by_key.find(grid_key(t, ix.L));
    if (it != ix.by_key.end())
        for (size_t i : it->second) m.push_back(&ix.ks[i]);
    return rank_matches(m, t, record, c, keep, md_checks);
}

json identify(std::vector<Construction>& ks, const Target& t, const json& record, const Fmpq& c, size_t keep, size_t md_checks) {
    std::vector<Construction*> m;
    for (auto& k : ks)
        if (matches(k, t)) m.push_back(&k);
    return rank_matches(m, t, record, c, keep, md_checks);
}

namespace {
// charlib::build(spec) must give exactly the characters of the vector (the infrastructure that recomputes every
// identified VOA, e.g. as a gluing partner later). Asked once per construction: every vector it matches has its
// characters, so the answer is the same for all of them.
bool rebuilds(Construction& k, const Target& t, const Fmpq& c) {
    if (k.rebuilt) return k.rebuilt == 1;
    k.rebuilt = 2;
    try {
        const charlib::CharTable tb = charlib::build(k.spec, 31);
        if (tb.c != c) {
            k.rebuild_error = "central charge " + tb.c.str();
            return false;
        }
        Construction r;
        for (const auto& mod : tb.modules) {
            r.h.push_back(mod.h);
            r.rows.push_back(mod.coeffs);
        }
        if (!matches(r, t)) {
            k.rebuild_error = "the rebuilt characters differ";
            return false;
        }
        k.rebuilt = 1;
        return true;
    } catch (const std::exception& e) {
        k.rebuild_error = e.what();
        return false;
    }
}

const size_t kMembersTried = 5;  // members of one group tried as its representative (rank_matches)

// does the construction have V_D16+ among its factors (the order of the proper-name table: V_E8, V_E8^2, V_D16+)
bool has_d16(const json& spec) {
    if (spec.value("kind", std::string()) == "holomorphic") return spec.value("V1", std::string()) == "D16,1";
    if (spec.value("kind", std::string()) == "product")
        for (const auto& f : spec.at("factors"))
            if (has_d16(f)) return true;
    return false;
}

json rank_matches(std::vector<Construction*> m, const Target& t, const json& record, const Fmpq& c, size_t keep, size_t md_checks) {
    (void)md_checks;
    auto blocks_of = [](const Construction* k) {
        return k->spec.contains("recipe") && k->spec["recipe"].contains("blocks") ? k->spec["recipe"]["blocks"].size() : 0;
    };
    std::map<const Construction*, bool> d16;
    for (const auto* k : m) d16[k] = has_d16(k->spec);
    std::stable_sort(m.begin(), m.end(), [&](const Construction* a, const Construction* b) {
        if ((a->kind == "catalogue") != (b->kind == "catalogue")) return a->kind == "catalogue";
        if (blocks_of(a) != blocks_of(b)) return blocks_of(a) < blocks_of(b);
        if (d16[a] != d16[b]) return !d16[a];
        return a->name < b->name;
    });
    // the groups: matches with one canonical form (one VOA by construction or by a proven identity). A described
    // construction has no canonical form and is a group of its own.
    std::vector<std::vector<Construction*>> groups;
    std::map<const Construction*, size_t> group_of;
    {
        std::map<std::string, size_t> at;
        for (auto* k : m) {
            const std::string key = k->canonical.empty() ? "spec:" + charlib::spec_id(k->spec) : k->canonical;
            const auto [it, fresh] = at.emplace(key, groups.size());
            if (fresh) groups.emplace_back();
            groups[it->second].push_back(k);
            group_of[k] = it->second;
        }
    }
    bool identified = false;
    json construction, gl = json::array();
    for (size_t g = 0; g < groups.size() && gl.size() < keep; ++g) {
        // The representative of a group: its members are one VOA, so any member that verifies stands for it. They are
        // tried in the stated order (at most kMembersTried of them; a build can be slow): the first whose modular data
        // is confirmed AND whose spec rebuilds to the vector's characters is taken; if none does, the first whose
        // modular data is confirmed; else the first. Which member was taken, and what was tried, is in the result.
        const size_t n_try = std::min(groups[g].size(), kMembersTried);
        size_t taken = 0;
        bool have_md = false, have_rebuilt = false;
        json tried = json::array();
        for (size_t q = 0; q < n_try && !have_rebuilt; ++q) {
            Construction* k = groups[g][q];
            check_md(*k, record, c);  // "pending" becomes "numeric" or "none"; anything else stays
            const bool ok = k->md_check == "exact-key" || k->md_check == "numeric";
            json tj = {{"name", k->name}, {"md_check", k->md_check}};
            if (ok) {
                const bool rb = rebuilds(*k, t, c);
                tj["rebuilt"] = rb;
                if (!rb) tj["rebuild_error"] = k->rebuild_error;
                if (rb || !have_md) taken = q;
                have_rebuilt = rb;
                have_md = true;
            }
            tried.push_back(tj);
        }
        Construction* rep = groups[g][taken];
        const bool md_ok = have_md;
        identified = identified || md_ok;
        json e = {{"name", rep->name}, {"kind", rep->kind}, {"md_check", rep->md_check}, {"spec", rep->spec}, {"canonical", rep->canonical},
                  {"n_constructions", groups[g].size()}, {"member", taken}, {"members_tried", tried.size()},
                  {"members_not_tried", groups[g].size() - tried.size()}};
        if (tried.size() > 1 || taken != 0) e["tried"] = tried;
        json names = json::array();
        for (size_t q = 0; q < groups[g].size() && q < 5; ++q) names.push_back(groups[g][q]->name);
        e["constructions"] = names;
        if (md_ok) {
            e["rebuilt"] = have_rebuilt;
            if (!have_rebuilt) e["rebuild_error"] = rep->rebuild_error;
            // the single construction of the older consumers: the first confirmed group that rebuilds
            else if (construction.is_null()) {
                construction = {{"name", rep->name}, {"kind", rep->kind}, {"md_check", rep->md_check}, {"spec", rep->spec}, {"rebuilt", true},
                                {"group", g}, {"member", taken}};
                e["chosen"] = true;
            }
        }
        gl.push_back(e);
    }
    json out = json::array();
    for (auto* k : m) {
        if (out.size() >= keep) break;
        json entry = {{"name", k->name}, {"kind", k->kind}, {"md_check", k->md_check}, {"spec", k->spec}, {"group", group_of[k]}};
        if (k->rebuilt) {
            entry["rebuilt"] = k->rebuilt == 1;
            if (k->rebuilt == 2) entry["rebuild_error"] = k->rebuild_error;
        }
        out.push_back(entry);
    }
    json res = {{"identified", identified}, {"n_matches", m.size()}, {"matches", out}, {"n_groups", groups.size()}, {"groups", gl}};
    res["listed"] = {{"matches", out.size()}, {"groups", gl.size()}};
    res["truncated"] = out.size() < m.size() || gl.size() < groups.size();
    res["grouping"] = "one group = the matches with one canonical form (one VOA by construction or by a proven identity); two groups "
                      "are not known to be one VOA, and not known to be two";
    res["order"] = "catalogue constructions first; fewer blocks; V_E8 factors before V_D16+; by name. An order, not a judgment";
    // identified but no rebuildable spec: the construction is not native yet (ported case by case)
    res["construction"] = construction;
    res["native"] = !construction.is_null();
    res["other_groups"] = groups.size() - (construction.is_null() || groups.empty() ? 0 : 1);
    return res;
}
}  // namespace

}  // namespace voa::ident
