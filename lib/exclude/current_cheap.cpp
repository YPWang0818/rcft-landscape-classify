// The cheap current-algebra tests (Part I, Sec. 2.7; after affine_branching.py and sdp_postanalysis.py
// of an earlier Python implementation).
#include "exclude/current_cheap.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <tuple>

#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"
#include "charlib/lie.hpp"

namespace voa::exclude {

using core::Fmpq;
using core::Fmpz;
using Series = charlib::Series;

namespace {

struct Simple {
    std::string series;
    long n, dim, hv;
};

// affine_branching.simple_algebras: A_n n>=1, B_n n>=2, C_n n>=3, D_n n>=4, exceptional
std::vector<Simple> ab_simple_algebras(long max_dim) {
    std::vector<Simple> out;
    for (long n = 1; n * (n + 2) <= max_dim; ++n) out.push_back({"A", n, n * (n + 2), n + 1});
    for (long n = 2; n * (2 * n + 1) <= max_dim; ++n) {
        out.push_back({"B", n, n * (2 * n + 1), 2 * n - 1});
        if (n >= 3) out.push_back({"C", n, n * (2 * n + 1), n + 1});
    }
    for (long n = 4; n * (2 * n - 1) <= max_dim; ++n) out.push_back({"D", n, n * (2 * n - 1), 2 * n - 2});
    for (const auto& e : std::vector<Simple>{{"G2", 0, 14, 4}, {"F4", 0, 52, 9}, {"E6", 0, 78, 12}, {"E7", 0, 133, 18}, {"E8", 0, 248, 30}})
        if (e.dim <= max_dim) out.push_back(e);
    return out;
}

Series ones(int n) {
    Series s(static_cast<size_t>(n));
    if (n) s[0] = Fmpz(1);
    return s;
}

Series partitions_min2(int n) {  // (1 - q) / phi(q)
    Series p = charlib::inv_eta_power(1, n), out(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        out[static_cast<size_t>(i)] = p[static_cast<size_t>(i)];
        if (i) fmpz_sub(out[static_cast<size_t>(i)].get(), out[static_cast<size_t>(i)].get(), p[static_cast<size_t>(i - 1)].get());
    }
    return out;
}

const Series& wzw_vacuum(const std::string& lie, long k, int n) {
    static std::mutex mu;
    static std::map<std::tuple<std::string, long, int>, Series> cache;
    std::lock_guard<std::mutex> g(mu);
    auto key = std::make_tuple(lie, k, n);
    auto it = cache.find(key);
    if (it != cache.end()) return it->second;
    const auto& rd = charlib::root_data(lie);
    return cache.emplace(key, charlib::affine_series(lie, std::vector<long>(static_cast<size_t>(rd.rank), 0), k, n)).first->second;
}

// (h_lambda, dim lambda) of the integrable weights of one factor, aggregated
const std::vector<std::pair<Fmpq, Fmpz>>& factor_weights(const std::string& lie, long k) {
    static std::mutex mu;
    static std::map<std::pair<std::string, long>, std::vector<std::pair<Fmpq, Fmpz>>> cache;
    std::lock_guard<std::mutex> g(mu);
    auto it = cache.find({lie, k});
    if (it != cache.end()) return it->second;
    const auto& rd = charlib::root_data(lie);
    std::vector<std::pair<Fmpq, Fmpz>> out;
    for (const auto& lab : charlib::level_weights(rd, k)) out.push_back({charlib::conformal_weight(rd, lab, k), charlib::weyl_dimension(rd, lab)});
    return cache.emplace(std::make_pair(lie, k), out).first->second;
}

// The number of integrable weights of g at level k: lambda >= 0 with sum a_i^vee lambda_i <= k (a DP, no enumeration).
size_t count_level_weights(const std::string& lie, long k) {
    const auto& rd = charlib::root_data(lie);
    std::vector<double> ways(static_cast<size_t>(k) + 1, 0.0);
    ways[0] = 1;
    for (long a : rd.comarks)
        for (long s = a; s <= k; ++s) ways[static_cast<size_t>(s)] += ways[static_cast<size_t>(s - a)];
    double total = 0;
    for (double w : ways) total += w;
    return total > 1e18 ? static_cast<size_t>(1e18) : static_cast<size_t>(total);
}

std::optional<std::pair<std::string, long>> commutant_kind(const Fmpq& cp) {
    if (fmpq_sgn(cp.get()) < 0) return std::nullopt;
    if (cp.is_zero()) return std::make_pair(std::string("none"), 0L);
    if (cp == Fmpq(1)) return std::make_pair(std::string("free"), 0L);
    if (Fmpq(1) < cp) return std::make_pair(std::string("verma"), 0L);
    const Fmpq x = Fmpq(6) / (Fmpq(1) - cp);  // m(m+1)
    const long m = std::lround(std::sqrt(fmpq_get_d(x.get())));
    for (long mm = m - 1; mm <= m + 1; ++mm)
        if (mm >= 3 && Fmpq(mm * (mm + 1)) == x) return std::make_pair(std::string("minimal"), mm);
    return std::nullopt;
}

Series commutant_vacuum(const std::pair<std::string, long>& kind, int n) {
    if (kind.first == "none" || kind.first == "free") return ones(n);
    if (kind.first == "verma") return partitions_min2(n);
    const std::string key = "M(" + std::to_string(kind.second + 1) + "," + std::to_string(kind.second) + ")";
    const auto& b = charlib::block(key);
    return b.series(b.vacuum(), n);
}

std::vector<Fmpq> minimal_weights(long m) {
    const std::string key = "M(" + std::to_string(m + 1) + "," + std::to_string(m) + ")";
    const auto& b = charlib::block(key);
    std::set<std::string> seen;
    std::vector<Fmpq> out;
    for (const auto& lab : b.labels()) {
        const Fmpq h = b.h(lab);
        if (seen.insert(h.str()).second) out.push_back(h);
    }
    return out;
}

// Is t a non-negative integer combination of the coins? nullopt when too big to decide (Python original: _representable).
std::optional<bool> representable(const Fmpz& t, const std::set<long>& coins) {
    if (coins.empty()) return fmpz_is_zero(t.get()) != 0;
    if (coins.count(1) || fmpz_is_zero(t.get())) return true;
    if (fmpz_cmp_si(t.get(), 2000000) > 0) return std::nullopt;
    const long tt = fmpz_get_si(t.get());
    std::vector<char> ok(static_cast<size_t>(tt) + 1, 0);
    ok[0] = 1;
    for (long c : coins)
        for (long v = c; v <= tt; ++v)
            if (ok[static_cast<size_t>(v - c)]) ok[static_cast<size_t>(v)] = 1;
    return ok[static_cast<size_t>(tt)] != 0;
}

Fmpz as_int(const Fmpq& x) {
    if (!fmpz_is_one(fmpq_denref(x.get()))) throw std::invalid_argument("cheap tests: non-integer state count");
    return Fmpz(fmpq_numref(x.get()));
}

}  // namespace

std::string AffFactor::lie() const { return n ? series + std::to_string(n) : series; }

std::string AffFactor::label() const {
    std::string name;
    if (series == "A") name = "su(" + std::to_string(n + 1) + ")";
    else if (series == "B") name = "so(" + std::to_string(2 * n + 1) + ")";
    else if (series == "C") name = "sp(" + std::to_string(2 * n) + ")";
    else if (series == "D") name = "so(" + std::to_string(2 * n) + ")";
    else {
        name = series;
        std::transform(name.begin(), name.end(), name.begin(), ::tolower);
    }
    return name + "_" + std::to_string(k) + (open ? "+" : "");
}

Fmpq AffCandidate::c_sug() const {
    Fmpq s(n_u1);
    for (const auto& f : factors) s = s + f.c();
    return s;
}

bool AffCandidate::open() const {
    return std::any_of(factors.begin(), factors.end(), [](const AffFactor& f) { return f.open; });
}

std::string AffCandidate::label() const {
    std::vector<std::pair<std::string, int>> counts;
    for (const auto& f : factors) {
        const std::string l = f.label();
        auto it = std::find_if(counts.begin(), counts.end(), [&](const auto& p) { return p.first == l; });
        if (it == counts.end()) counts.push_back({l, 1});
        else ++it->second;
    }
    std::string out;
    for (const auto& [l, n] : counts) out += (out.empty() ? "" : " + ") + (n > 1 ? std::to_string(n) + "x" : "") + l;
    if (n_u1) out += (out.empty() ? "" : " + ") + std::string("u(1)^") + std::to_string(n_u1);
    return out.empty() ? "trivial" : out;
}

std::pair<std::vector<AffCandidate>, bool> enumerate_candidates(long n1, const Fmpq& c, long level_cap, size_t limit) {
    std::vector<AffFactor> pool;
    const auto algs = ab_simple_algebras(n1);
    for (const auto& a : algs)
        for (long k = 1; k <= level_cap + 1; ++k) {
            AffFactor f{a.series, a.n, k, a.dim, a.hv, k == level_cap + 1};
            if (c < f.c()) break;
            pool.push_back(f);
        }
    std::stable_sort(pool.begin(), pool.end(), [](const AffFactor& x, const AffFactor& y) {
        return std::tie(x.dim, x.series, x.n, x.k) < std::tie(y.dim, y.series, y.n, y.k);
    });
    // c_Sugawara of every pool entry, once (it was rebuilt at every node of the search: most of the time of a list),
    // and where the levels of one algebra end: c grows with the level, so the first level that costs too much ends
    // the algebra at that node.
    std::vector<Fmpq> pool_c;
    std::vector<size_t> next_algebra(pool.size());
    for (const auto& f : pool) pool_c.push_back(f.c());
    for (size_t j = pool.size(); j-- > 0;)
        next_algebra[j] = (j + 1 < pool.size() && pool[j + 1].series == pool[j].series && pool[j + 1].n == pool[j].n) ? next_algebra[j + 1] : j + 1;
    // cheapest[d]: the least central charge of any reductive algebra of dimension d (every factor at level 1)
    std::vector<std::pair<long, Fmpq>> items = {{1, Fmpq(1)}};
    for (const auto& a : algs) items.push_back({a.dim, Fmpq(a.dim, 1 + a.hv)});
    std::vector<std::optional<Fmpq>> cheapest(static_cast<size_t>(n1) + 1);
    cheapest[0] = Fmpq(0);
    for (long d = 1; d <= n1; ++d)
        for (const auto& [dim, cost] : items)
            if (dim <= d && cheapest[static_cast<size_t>(d - dim)]) {
                const Fmpq v = *cheapest[static_cast<size_t>(d - dim)] + cost;
                if (!cheapest[static_cast<size_t>(d)] || v < *cheapest[static_cast<size_t>(d)]) cheapest[static_cast<size_t>(d)] = v;
            }
    std::vector<AffCandidate> out;
    std::vector<AffFactor> chosen;
    std::function<void(size_t, long, Fmpq)> rec = [&](size_t i, long dim_left, Fmpq c_left) {
        if (out.size() >= limit) return;
        const auto& ch = cheapest[static_cast<size_t>(dim_left)];
        if (!ch || c_left < *ch) return;
        if (dim_left == 0) {
            out.push_back({chosen, 0});
            return;
        }
        if (!(c_left < Fmpq(dim_left))) out.push_back({chosen, dim_left});
        for (size_t j = i; j < pool.size();) {
            const auto& f = pool[j];
            if (f.dim > dim_left) break;
            if (c_left < pool_c[j]) {  // so do the higher levels of this algebra
                j = next_algebra[j];
                continue;
            }
            chosen.push_back(f);
            rec(j, dim_left - f.dim, c_left - pool_c[j]);
            chosen.pop_back();
            ++j;
        }
    };
    rec(0, n1, c);
    return {out, out.size() < limit};
}

std::shared_ptr<const CandidateList> candidate_list(long n1, const Fmpq& c, long level_cap, size_t limit) {
    static std::mutex mu;
    static std::map<std::tuple<long, std::string, long, size_t>, std::shared_ptr<const CandidateList>> cache;
    static size_t held = 0;
    const auto key = std::make_tuple(n1, c.str(), level_cap, limit);
    {
        std::lock_guard<std::mutex> lk(mu);
        if (const auto it = cache.find(key); it != cache.end()) return it->second;
    }
    auto list = std::make_shared<CandidateList>();
    auto [cands, complete] = enumerate_candidates(n1, c, level_cap, limit);
    list->complete = complete;
    list->n = cands.size();
    if (complete) list->cands = std::move(cands);
    std::lock_guard<std::mutex> lk(mu);
    if (held + list->cands.size() > 2000000) {
        cache.clear();
        held = 0;
    }
    held += list->cands.size();
    cache[key] = list;
    return list;
}

nlohmann::json CheapResult::to_json() const {
    std::map<std::string, int> by;
    for (const auto& v : verdicts) ++by[v.status];
    nlohmann::json sample = nlohmann::json::array();
    const size_t cap = reasons.empty() ? 20 : 5000;  // an exclusion keeps every candidate's failure (its certificate)
    for (const auto& v : verdicts) {
        if (sample.size() >= cap) break;
        if (v.status != "central-charge" || !reasons.empty()) sample.push_back({{"algebra", v.algebra}, {"c_prime", v.c_prime.str()}, {"status", v.status}, {"detail", v.detail}});
    }
    return {{"n1", n1},           {"reasons", reasons}, {"complete", complete}, {"n_candidates", n_candidates},
            {"by_status", by},    {"candidates", sample}, {"empty_rows", empty_rows}};
}

CheapResult cheap_current_tests(const Fmpq& c, const std::vector<Fmpq>& h, const std::vector<std::vector<Fmpq>>& rows_in, const CheapOptions& opt) {
    CheapResult out;
    std::vector<std::vector<Fmpz>> rows;
    for (const auto& r : rows_in) {
        std::vector<Fmpz> z;
        for (size_t n = 0; n < r.size() && static_cast<int>(n) < opt.levels; ++n) z.push_back(as_int(r[n]));
        rows.push_back(std::move(z));
    }
    // L_{-1} and empty rows
    for (size_t r = 0; r < rows.size(); ++r) {
        for (size_t n = r == 0 ? 1 : 0; n + 1 < rows[r].size(); ++n)
            if (fmpz_cmp(rows[r][n + 1].get(), rows[r][n].get()) < 0) {
                out.reasons.push_back("h=" + h[r].str() + ": states fall at level " + std::to_string(n) + " (" + rows[r][n].str() + " -> " +
                                      rows[r][n + 1].str() + ")");
                break;
            }
        // An empty row is only a note: zero on the known levels does not prove the module absent (its lowest
        // weight may lie above them; the Python original excluded on its SDP window, e.g. 497 RH vectors at delta_max = 1).
        if (std::all_of(rows[r].begin(), rows[r].end(), [](const Fmpz& x) { return fmpz_is_zero(x.get()); }))
            out.empty_rows.push_back(static_cast<int>(r));
    }
    const auto& vac = rows[0];
    out.n1 = vac.size() > 1 ? fmpz_get_si(vac[1].get()) : 0;
    if (out.n1 == 0) return out;
    const auto list = candidate_list(out.n1, c, 64, opt.max_candidates);
    const auto& cands = list->cands;
    const bool complete = list->complete;
    out.complete = complete;
    out.n_candidates = static_cast<int>(list->n);
    const int Nv = static_cast<int>(vac.size()) - 1;
    if (!complete) return out;  // a cut list never excludes: the candidates need no test
    for (auto cand : cands) {
        if (!out.verdicts.empty() && (out.verdicts.back().status == "ok" || out.verdicts.back().status == "untested")) break;  // a survivor: no exclusion
        CheapVerdict v;
        if (cand.open()) {
            // resolve_open_tail of the Python original
            std::string how = "open";
            const auto opens = std::count_if(cand.factors.begin(), cand.factors.end(), [](const AffFactor& f) { return f.open; });
            if (opens == 1) {
                auto it = std::find_if(cand.factors.begin(), cand.factors.end(), [](const AffFactor& f) { return f.open; });
                const Fmpq X = c - (cand.c_sug() - it->c());
                if (X - it->c() < Fmpq(1, 2)) {
                    how = "none";
                    if (X < Fmpq(it->dim)) {
                        const Fmpq ks = X * Fmpq(it->h_dual) / (Fmpq(it->dim) - X);
                        if (fmpz_is_one(fmpq_denref(ks.get())) && !(ks < Fmpq(it->k))) {
                            it->k = fmpz_get_si(fmpq_numref(ks.get()));
                            it->open = false;
                            how = "explicit";
                        }
                    }
                }
            }
            if (how == "none") {
                out.verdicts.push_back({cand.label(), c - cand.c_sug(), "central-charge", "no level in the tail leaves a unitary commutant"});
                continue;
            }
        }
        v.algebra = cand.label();
        v.c_prime = c - cand.c_sug();
        const auto kind = commutant_kind(v.c_prime);
        if (!kind) {
            out.verdicts.push_back({v.algebra, v.c_prime, "central-charge", "not a unitary Virasoro central charge"});
            continue;
        }
        // the vacuum test
        const int n = Nv + 1;
        Series need = cand.open() ? ones(n) : commutant_vacuum(*kind, n);
        need = charlib::series_mul(need, charlib::inv_eta_power(cand.n_u1, n), n);
        for (const auto& f : cand.factors) {
            const Series s = (f.open || f.k >= Nv) ? charlib::inv_eta_power(f.dim, n) : wzw_vacuum(f.lie(), f.k, n);
            need = charlib::series_mul(need, s, n);
        }
        bool failed = false;
        for (int i = 0; i < n && !failed; ++i)
            if (fmpz_cmp(vac[static_cast<size_t>(i)].get(), need[static_cast<size_t>(i)].get()) < 0) {
                out.verdicts.push_back({v.algebra, v.c_prime, "vacuum",
                                        "level " + std::to_string(i) + " has " + vac[static_cast<size_t>(i)].str() + " states, needs " +
                                            need[static_cast<size_t>(i)].str()});
                failed = true;
            }
        if (failed) continue;
        if (cand.open()) {
            out.verdicts.push_back({v.algebra, v.c_prime, "untested", "open level tail"});
            continue;
        }
        // the integrable weights of the product, aggregated by (h, dim); counted first
        size_t count = 1;
        bool too_many = false;
        for (const auto& f : cand.factors) {
            count *= count_level_weights(f.lie(), f.k);
            if (count > opt.max_modules) {
                too_many = true;
                break;
            }
        }
        std::map<std::string, std::pair<Fmpq, std::set<long>>> W;
        W["0"] = {Fmpq(0), {1}};
        for (const auto& f : cand.factors) {
            if (too_many) break;
            const std::string lie = f.lie();
            const auto& fw = factor_weights(lie, f.k);
            std::map<std::string, std::pair<Fmpq, std::set<long>>> nw;
            for (const auto& [hk, e] : W)
                for (const auto& [hl, dl] : fw) {
                    const Fmpq hh = e.first + hl;
                    auto& slot = nw[hh.str()];
                    slot.first = hh;
                    for (long d0 : e.second) {
                        Fmpz d;
                        fmpz_mul_si(d.get(), dl.get(), d0);
                        slot.second.insert(fmpz_fits_si(d.get()) ? fmpz_get_si(d.get()) : (1L << 62));
                    }
                }
            W = std::move(nw);
        }
        if (too_many) {
            out.verdicts.push_back({v.algebra, v.c_prime, "untested", "too many modules for the top-space test"});
            continue;
        }
        const bool pinned = cand.n_u1 == 0 && (kind->first == "none" || kind->first == "minimal");
        const std::vector<Fmpq> hcom = kind->first == "minimal" ? minimal_weights(kind->second) : std::vector<Fmpq>{Fmpq(0)};
        for (size_t r = 0; r < rows.size() && !failed; ++r) {
            const auto& row = rows[r];
            const auto it0 = std::find_if(row.begin(), row.end(), [](const Fmpz& x) { return !fmpz_is_zero(x.get()); });
            if (it0 == row.end()) continue;
            const long n0 = it0 - row.begin();
            const long N = static_cast<long>(row.size()) - 1;
            std::set<long> leads;
            bool any = false;
            for (const auto& [key, e] : W) {
                if (pinned) {
                    for (const auto& hc : hcom) {
                        const Fmpq d = e.first + hc - h[r];
                        if (fmpz_is_one(fmpq_denref(d.get())) && fmpq_sgn(d.get()) >= 0 && !(Fmpq(N) < d) && d == Fmpq(n0)) {
                            any = true;
                            leads.insert(e.second.begin(), e.second.end());
                        }
                    }
                } else if (!(h[r] + Fmpq(n0) < e.first)) {  // the free part x = h_r + n0 - h_lambda >= 0
                    any = true;
                    leads.insert(e.second.begin(), e.second.end());
                }
            }
            if (!any) {
                out.verdicts.push_back({v.algebra, v.c_prime, "top", "row h=" + h[r].str() + ": no integrable weight can sit at level " + std::to_string(n0)});
                failed = true;
                break;
            }
            const auto rep = representable(*it0, leads);
            if (rep && !*rep) {
                std::string ds;
                for (long d : leads) ds += (ds.empty() ? "" : ", ") + std::to_string(d);
                out.verdicts.push_back({v.algebra, v.c_prime, "top",
                                        "row h=" + h[r].str() + ": top space of dimension " + it0->str() + " is not a sum of the allowed dimensions [" + ds + "]"});
                failed = true;
            }
        }
        if (!failed) out.verdicts.push_back({v.algebra, v.c_prime, "ok", "vacuum and top-space tests passed (no branching LP)"});
    }
    if (out.verdicts.empty() && complete) {
        out.reasons.push_back(std::to_string(out.n1) + " currents span no reductive algebra with c_Sugawara <= " + c.str());
    } else if (complete && !out.verdicts.empty() &&
               std::all_of(out.verdicts.begin(), out.verdicts.end(), [](const CheapVerdict& x) {
                   return x.status == "vacuum" || x.status == "top" || x.status == "central-charge";
               })) {
        out.reasons.push_back(std::to_string(out.n1) + " currents: every admissible algebra fails the vacuum or top-space test");
    }
    return out;
}

}  // namespace voa::exclude
