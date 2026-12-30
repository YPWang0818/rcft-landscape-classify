#include "core/canonical.hpp"

#include <algorithm>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>

#include "core/sha256.hpp"

namespace voa::core {

using nlohmann::json;

namespace {

// The data of the search, all as small integers.
struct Graph {
    int r = 0;
    std::vector<std::vector<int>> s;  // s[a][b] = id of Ŝ_ab (ids ordered by the exact encoding)
    std::vector<int> hid;             // id of h_a (ids ordered by value)
    std::vector<int> dual;
    std::vector<bool> selfdual;
};

using Coloring = std::vector<int>;  // color per vertex; vertex 0 (vacuum) has color 0

int num_colors(const Coloring& c) { return *std::max_element(c.begin(), c.end()) + 1; }

// Equitable refinement: recolor by (own color, multiset of (neighbour color, Ŝ id)) until stable.
void refine(const Graph& g, Coloring& col) {
    for (;;) {
        const int before = num_colors(col);
        std::vector<std::pair<std::vector<std::pair<int, int>>, int>> sig(static_cast<size_t>(g.r));
        for (int v = 0; v < g.r; ++v) {
            std::vector<std::pair<int, int>> nb;
            nb.reserve(static_cast<size_t>(g.r));
            for (int w = 0; w < g.r; ++w) nb.emplace_back(col[static_cast<size_t>(w)], g.s[v][w]);
            std::sort(nb.begin(), nb.end());
            sig[static_cast<size_t>(v)] = {std::move(nb), v};
        }
        // Rank vertices by (old color, signature).
        std::vector<int> idx(static_cast<size_t>(g.r));
        std::iota(idx.begin(), idx.end(), 0);
        std::sort(idx.begin(), idx.end(), [&](int a, int b) {
            if (col[a] != col[b]) return col[a] < col[b];
            return sig[a].first < sig[b].first;
        });
        Coloring nc(static_cast<size_t>(g.r));
        int c = 0;
        for (size_t k = 0; k < idx.size(); ++k) {
            if (k > 0) {
                const int a = idx[k - 1], b = idx[k];
                if (col[a] != col[b] || sig[a].first != sig[b].first) ++c;
            }
            nc[static_cast<size_t>(idx[k])] = c;
        }
        col = std::move(nc);
        if (num_colors(col) == before) return;
    }
}

// Canonical positions of a discrete coloring: vacuum, self-duals by color, pair representatives
// (the member of smaller color) by color, then the conjugates aligned.
std::vector<int> leaf_order(const Graph& g, const Coloring& col, int& n_sd, int& n_pairs) {
    std::vector<int> sd, reps;
    for (int v = 1; v < g.r; ++v) {
        if (g.selfdual[static_cast<size_t>(v)]) {
            sd.push_back(v);
        } else if (col[static_cast<size_t>(v)] < col[static_cast<size_t>(g.dual[static_cast<size_t>(v)])]) {
            reps.push_back(v);
        }
    }
    auto by_col = [&](int a, int b) { return col[a] < col[b]; };
    std::sort(sd.begin(), sd.end(), by_col);
    std::sort(reps.begin(), reps.end(), by_col);
    std::vector<int> order = {0};
    order.insert(order.end(), sd.begin(), sd.end());
    order.insert(order.end(), reps.begin(), reps.end());
    for (int v : reps) order.push_back(g.dual[static_cast<size_t>(v)]);
    n_sd = static_cast<int>(sd.size());
    n_pairs = static_cast<int>(reps.size());
    return order;
}

std::vector<int> encode(const Graph& g, const std::vector<int>& order) {
    std::vector<int> e;
    e.reserve(static_cast<size_t>(g.r * (g.r + 1)));
    for (int a : order) e.push_back(g.hid[static_cast<size_t>(a)]);
    for (int a : order)
        for (int b : order) e.push_back(g.s[a][b]);
    return e;
}

struct Search {
    const Graph& g;
    uint64_t max_leaves;
    uint64_t leaves = 0;
    bool capped = false;
    std::vector<int> best_enc, best_order;
    int best_sd = 0, best_pairs = 0;
    std::vector<std::vector<int>> best_class;  // orders of the leaves equal to the best encoding

    void run(Coloring col) {
        if (capped) return;
        refine(g, col);
        // First non-singleton cell (smallest color) among the non-vacuum vertices.
        std::map<int, std::vector<int>> cells;
        for (int v = 1; v < g.r; ++v) cells[col[static_cast<size_t>(v)]].push_back(v);
        const std::vector<int>* target = nullptr;
        for (const auto& [c, vs] : cells)
            if (vs.size() > 1) { target = &vs; break; }
        if (target == nullptr) {
            ++leaves;
            int n_sd = 0, n_pairs = 0;
            std::vector<int> order = leaf_order(g, col, n_sd, n_pairs);
            std::vector<int> enc = encode(g, order);
            if (best_enc.empty() || enc < best_enc) {
                best_enc = std::move(enc);
                best_order = order;
                best_sd = n_sd;
                best_pairs = n_pairs;
                best_class = {std::move(order)};
            } else if (enc == best_enc) {
                best_class.push_back(std::move(order));
            }
            if (leaves >= max_leaves) capped = true;
            return;
        }
        const int c = col[static_cast<size_t>((*target)[0])];
        const std::vector<int> cell = *target;
        for (int v : cell) {
            Coloring nc = col;
            for (auto& x : nc)
                if (x > c) ++x;
            for (int u : cell)
                if (u != v) nc[static_cast<size_t>(u)] = c + 1;
            run(std::move(nc));
            if (capped) return;
        }
    }
};

}  // namespace

ModularData relabel(const ModularData& md, const std::vector<int>& order) {
    ModularData out;
    out.source_id = md.source_id;
    out.rank = md.rank;
    out.K = md.K;
    out.c_mod8 = md.c_mod8;
    out.S.resize(order.size());
    for (size_t i = 0; i < order.size(); ++i) {
        out.h.push_back(md.h[static_cast<size_t>(order[i])]);
        for (size_t j = 0; j < order.size(); ++j) out.S[i].push_back(md.S[order[i]][order[j]]);
    }
    return out;
}

CanonicalForm canonical_form(const ModularData& md, uint64_t max_leaves) {
    const int r = md.rank;
    Graph g;
    g.r = r;
    // Ids of the Ŝ values, ordered by their canonical encoding (dump of the power-basis JSON).
    std::map<std::string, int> val;
    std::vector<std::vector<std::string>> skey(static_cast<size_t>(r));
    for (int a = 0; a < r; ++a)
        for (int b = 0; b < r; ++b) {
            skey[static_cast<size_t>(a)].push_back(md.S[a][b].to_json().dump());
            val.emplace(skey[static_cast<size_t>(a)].back(), 0);
        }
    int k = 0;
    for (auto& [key, id] : val) id = k++;
    g.s.assign(static_cast<size_t>(r), std::vector<int>(static_cast<size_t>(r)));
    for (int a = 0; a < r; ++a)
        for (int b = 0; b < r; ++b) g.s[a][b] = val.at(skey[static_cast<size_t>(a)][static_cast<size_t>(b)]);
    // Ids of h by value.
    std::vector<Fmpq> hs = md.h;
    std::sort(hs.begin(), hs.end());
    hs.erase(std::unique(hs.begin(), hs.end()), hs.end());
    for (int a = 0; a < r; ++a)
        g.hid.push_back(static_cast<int>(std::lower_bound(hs.begin(), hs.end(), md.h[static_cast<size_t>(a)]) - hs.begin()));
    // Duals: column b̄ is the complex conjugate of column b (S̄ = S C).
    std::map<int, int> conj_id;
    for (int a = 0; a < r; ++a)
        for (int b = 0; b < r; ++b) {
            const int id = g.s[a][b];
            if (conj_id.count(id)) continue;
            const auto it = val.find(md.S[a][b].conj().to_json().dump());
            if (it == val.end()) throw std::invalid_argument(md.source_id + ": conj(S) has an entry not in S");
            conj_id[id] = it->second;
        }
    g.dual.assign(static_cast<size_t>(r), -1);
    for (int b = 0; b < r; ++b) {
        for (int c = 0; c < r; ++c) {
            bool match = true;
            for (int a = 0; a < r && match; ++a) match = g.s[a][c] == conj_id.at(g.s[a][b]);
            if (match) { g.dual[static_cast<size_t>(b)] = c; break; }
        }
        if (g.dual[static_cast<size_t>(b)] < 0) throw std::invalid_argument(md.source_id + ": no dual found");
    }
    for (int a = 0; a < r; ++a) g.selfdual.push_back(g.dual[static_cast<size_t>(a)] == a);
    if (!g.selfdual[0]) throw std::invalid_argument(md.source_id + ": the vacuum is not self-dual");

    // Initial coloring: vacuum 0; others by (pair member?, h, dimension).
    std::vector<std::tuple<int, int, int>> inv(static_cast<size_t>(r));
    for (int a = 1; a < r; ++a) inv[static_cast<size_t>(a)] = {g.selfdual[static_cast<size_t>(a)] ? 0 : 1, g.hid[static_cast<size_t>(a)], g.s[0][a]};
    std::vector<std::tuple<int, int, int>> distinct(inv.begin() + 1, inv.end());
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    Coloring col(static_cast<size_t>(r), 0);
    for (int a = 1; a < r; ++a)
        col[static_cast<size_t>(a)] = 1 + static_cast<int>(std::lower_bound(distinct.begin(), distinct.end(), inv[static_cast<size_t>(a)]) - distinct.begin());

    Search s{g, max_leaves, 0, false, {}, {}, 0, 0, {}};
    s.run(col);

    CanonicalForm cf;
    cf.order = s.best_order;
    cf.position.assign(static_cast<size_t>(r), -1);
    for (int i = 0; i < r; ++i) cf.position[static_cast<size_t>(cf.order[static_cast<size_t>(i)])] = i;
    cf.dual = g.dual;
    cf.n_selfdual = s.best_sd;
    cf.n_pairs = s.best_pairs;
    cf.leaves = s.leaves;
    cf.aut_complete = !s.capped;
    for (const auto& o : s.best_class) {  // σ maps best_order[i] -> o[i]
        std::vector<int> sigma(static_cast<size_t>(r));
        for (int i = 0; i < r; ++i) sigma[static_cast<size_t>(cf.order[static_cast<size_t>(i)])] = o[static_cast<size_t>(i)];
        cf.automorphisms.push_back(std::move(sigma));
    }
    cf.aut_order = cf.automorphisms.size();

    const ModularData c = relabel(md, cf.order);
    json S = json::array();
    for (int a = 0; a < r; ++a) {
        json row = json::array();
        for (int b = 0; b < r; ++b) row.push_back(c.S[a][b].to_json());
        S.push_back(row);
    }
    json h = json::array();
    for (const auto& x : c.h) h.push_back(x.str());
    cf.canonical = {{"rank", r}, {"N", md.N()}, {"c_mod8", md.c_mod8.str()}, {"h", h}, {"S", S}};
    cf.key = sha256_hex(cf.canonical.dump());
    return cf;
}

}  // namespace voa::core
