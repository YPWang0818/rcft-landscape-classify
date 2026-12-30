// Mirror extensions V = sum_f E_f (x) C^e_f for a dual pair H (x) C in W and a conformal extension E of H, after
// an earlier Python implementation: mirror_extension.py (AffineSource, DiagonalSource, modules) and the kind
// mirror_extension of charlib/kinds/mirror.py.
//   chi(V_w) = sum_f chi(E_f) sum_{eta in M_f} b_{w, eta}(q), b_{w, eta} the branching functions of the W-module w into H;
//   the decomposition E_f = sum_eta H(eta) is solved from the characters (make_solved_rule) and verified.
#include <algorithm>
#include <map>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/branching.hpp"
#include "charlib/work.hpp"

namespace voa::charlib {

using namespace branch;

namespace {

bool is_int(const Fmpq& x) { return fmpz_is_one(fmpq_denref(x.get())) != 0; }
Fmpq parse_q(const json& e) { return e.is_string() ? Fmpq(e.get<std::string>()) : Fmpq(e.get<long>()); }

Factor parse_key(const std::string& key) {
    const auto comma = key.find(',');
    const std::string name = key.substr(0, comma);
    const long k = std::stol(key.substr(comma + 1));
    if (name == "G2" || name == "F4" || name == "E6" || name == "E7" || name == "E8") return bare_factor(name, json(), k);
    return bare_factor(name.substr(0, 1), json(std::stol(name.substr(1))), k);
}

using BranchMap = std::map<std::string, std::pair<json, std::map<Fmpq, Fmpz>>>;  // eta.dump() -> (eta, {L0: mult})

struct Source {
    virtual ~Source() = default;
    std::vector<std::string> children;
    Fmpq c;
    virtual std::vector<json> labels() const = 0;
    virtual Fmpq weight(const json& w) const = 0;
    virtual BranchMap branching(const json& w, long depth) const = 0;
    virtual void check_rule(const Rule&) const {}
};

// W = L_g(k), H = prod sub (coroots as forms on the Dynkin labels of g)
struct AffineSource : Source {
    std::string big;
    Factor fbig;
    std::vector<Factor> sub;
    std::vector<QV> forms;
    explicit AffineSource(const json& src) : big(src.at("big").get<std::string>()), fbig(parse_key(big)) {
        for (const auto& f : src.at("sub")) {
            const long lev = f.at("level").is_string() ? std::stol(f.at("level").get<std::string>()) : f.at("level").get<long>();
            sub.push_back(bare_factor(f.at("series").get<std::string>(), f.contains("n") ? f.at("n") : json(), lev));
            children.push_back(sub.back().name() + "," + std::to_string(lev));
            for (const auto& cr : f.at("coroots")) {
                QV v;
                for (const auto& x : cr) v.push_back(parse_q(x));
                forms.push_back(v);
            }
        }
        c = block(big).c;
    }
    std::vector<json> labels() const override { return block(big).labels(); }
    Fmpq weight(const json& w) const override { return block(big).h(w); }
    BranchMap branching(const json& w, long depth) const override {
        IV lam;
        for (const auto& x : w) lam.push_back(x.get<long>());
        const auto chi = refined_character(fbig, lam, depth);
        const Fmpq h0 = block(big).h(w);
        BranchMap out;
        for (const auto& [eta, acc] : peel_levels(*chi, sub, forms, depth)) {
            json je = json::array();
            for (const auto& l : eta) je.push_back(l);
            auto& e = out[je.dump()];
            e.first = je;
            for (const auto& [g, m] : acc) e.second[h0 + Fmpq(g)] = m;
        }
        return out;
    }
};

// W = Ex_G(blocks), two su(2) blocks combined diagonally, H = the spectators x A1,(ka + kb)
struct DiagonalSource : Source {
    std::vector<std::string> blocks;
    size_t i, j;
    long ka, kb;
    std::vector<size_t> spect;
    std::vector<json> mods;
    std::vector<std::pair<json, bool>> images;  // (spectator components of a current, flips the diagonal su(2))
    explicit DiagonalSource(const json& src) : blocks(src.at("blocks").get<std::vector<std::string>>()) {
        i = src.at("diagonal").at(0).get<size_t>();
        j = src.at("diagonal").at(1).get<size_t>();
        for (size_t t : {i, j})
            if (blocks[t].rfind("A1,", 0) != 0) throw std::invalid_argument("mirror_extension: the diagonal blocks must be su(2)");
        ka = std::stol(blocks[i].substr(3));
        kb = std::stol(blocks[j].substr(3));
        for (size_t t = 0; t < blocks.size(); ++t)
            if (t != i && t != j) {
                spect.push_back(t);
                children.push_back(blocks[t]);
            }
        children.push_back("A1," + std::to_string(ka + kb));
        for (const auto& b : blocks) c = c + block(b).c;
        std::vector<json> gens;
        if (src.contains("generators"))
            for (const auto& g : src.at("generators")) gens.push_back(g);
        for (const auto& m : simple_current_extension(blocks, gens, 2)) {
            if (m.stab != 1) throw std::invalid_argument("mirror_extension: the extension W has fixed points");
            mods.push_back(m.orbit.at(0));
        }
        for (const auto& g : gens) {
            const long a = g[i][0].get<long>(), b = g[j][0].get<long>();
            bool flip;
            if (a == 0 && b == 0) flip = false;
            else if (a == ka && b == kb) flip = true;
            else throw std::invalid_argument("mirror_extension: a current acting on only one of the diagonal blocks");
            json sp = json::array();
            for (size_t t : spect) sp.push_back(g[t]);
            images.push_back({sp, flip});
        }
    }
    std::vector<json> labels() const override { return mods; }
    Fmpq weight(const json& w) const override {
        Fmpq h;
        for (size_t b = 0; b < blocks.size(); ++b) h = h + block(blocks[b]).h(w[b]);
        return h;
    }
    BranchMap branching(const json& w, long depth) const override {
        const auto cs = coset(bare_factor("A", json(1), 1), ka, {w[i][0].get<long>()}, kb, {w[j][0].get<long>()}, depth);
        const Fmpq h0 = weight(w);
        BranchMap out;
        for (const auto& [jj, ser] : cs) {
            json eta = json::array();
            for (size_t t : spect) eta.push_back(w[t]);
            eta.push_back(jj);
            auto& e = out[eta.dump()];
            e.first = eta;
            for (size_t t = 0; t < ser.size(); ++t)
                if (!fmpz_is_zero(ser[t].get())) e.second[h0 + Fmpq(static_cast<long>(t))] = ser[t];
        }
        return out;
    }
    void check_rule(const Rule& rule) const override {
        const long k = ka + kb;
        for (const auto& [sp, flip] : images)
            for (const auto& [f, row] : rule.table) {
                std::map<std::string, std::string> before, after;
                for (const auto& [eta, m] : row) {
                    json e2 = json::array();
                    for (size_t s = 0; s < spect.size(); ++s) e2.push_back(block(blocks[spect[s]]).act(sp[s], eta[s]));
                    const long nu = eta[spect.size()][0].get<long>();
                    e2.push_back(json::array({flip ? k - nu : nu}));
                    before[eta.dump()] = m.str();
                    after[e2.dump()] = m.str();
                }
                if (before != after) throw std::invalid_argument("mirror_extension: an extension module is not invariant under the currents of W");
            }
    }
};

// the source W > H (x) C and the verified rule E = sum H(eta) of a spec
struct Setup {
    std::unique_ptr<Source> source;
    std::unique_ptr<Rule> rule;
    std::vector<std::string> parent;
};

Setup setup(const json& spec, int n) {
    Setup out;
    auto& source = out.source;
    const json& src = spec.at("source");
    const std::string type = src.at("type").get<std::string>();
    if (type == "affine") source = std::make_unique<AffineSource>(src);
    else if (type == "su2_diagonal") source = std::make_unique<DiagonalSource>(src);
    else throw std::invalid_argument("mirror_extension: unknown source type " + type);
    const json& ext = spec.at("extension");
    std::vector<std::pair<json, json>> currents;
    if (ext.contains("currents"))
        for (const auto& c : ext.at("currents")) currents.push_back({json::array({c.at(0)}), c.at(1)});
    out.parent = std::vector<std::string>{ext.at("parent").get<std::string>()};
    const auto& parent = out.parent;
    const auto children = ext.at("children").get<std::vector<std::string>>();
    std::string name = parent[0] + ">";
    for (size_t t = 0; t < children.size(); ++t) name += (t ? "x" : "") + children[t];
    out.rule = make_solved_rule(name, parent, children, currents);
    auto& rule = out.rule;
    rule->verify(std::max(n, 12));
    // as modules() of the Python original
    std::vector<std::string> ck, sk;
    for (const auto& k : rule->children) ck.push_back(block(k).key);
    for (const auto& k : source->children) sk.push_back(block(k).key);
    if (ck != sk) throw std::invalid_argument("mirror_extension: the rule and the source decompose into different children");
    Fmpq cc;
    for (const auto& k : rule->children) cc = cc + block(k).c;
    const Block& E = block(parent[0]);
    if (cc != E.c) throw std::invalid_argument("mirror_extension: the extension is not conformal");
    source->check_rule(*rule);
    return out;
}

CharTable build_mirror(const json& spec, int n) {
    const Setup st = setup(spec, n);
    const auto& source = st.source;
    const auto& rule = st.rule;
    const auto& parent = st.parent;
    const Block& E = block(parent[0]);
    auto hH = [&](const json& eta) {
        Fmpq h;
        for (size_t t = 0; t < rule->children.size(); ++t) h = h + block(rule->children[t]).h(eta[t]);
        return h;
    };
    Fmpq hmax;
    bool first = true;
    for (const auto& [f, row] : rule->table)
        for (const auto& [eta, m] : row)
            if (first || hmax < hH(eta)) {
                hmax = hH(eta);
                first = false;
            }
    struct M {
        Fmpq h;
        Series s;
        json label;
    };
    std::vector<M> out;
    for (const auto& w : source->labels()) {
        const Fmpq hw = source->weight(w);
        long depth = n + 6;
        struct Piece {
            Fmpq h;
            Fmpz m;
            json f;
        };
        std::vector<Piece> pieces;
        bool ok = false;
        for (int pass = 0; pass < 8 && !ok; ++pass) {
            const auto b = source->branching(w, depth);
            pieces.clear();
            for (const auto& [f, row] : rule->table)
                for (const auto& [eta, m] : row) {
                    auto it = b.find(eta.dump());
                    if (it == b.end()) continue;
                    for (const auto& [X, mult] : it->second.second) {
                        Fmpz mm;
                        fmpz_mul(mm.get(), m.get(), mult.get());
                        pieces.push_back({E.h(f[0]) + X - hH(eta), mm, f[0]});
                    }
                }
            if (pieces.empty()) throw std::logic_error("mirror_extension: a W-module meets no module of the extension");
            Fmpq h0 = pieces[0].h;
            for (const auto& p : pieces)
                if (p.h < h0) h0 = p.h;
            const Fmpq need = h0 - hw + Fmpq(n - 1) + hmax;
            if (!(Fmpq(depth) < need)) ok = true;
            else {
                Fmpz fl;
                fmpz_fdiv_q(fl.get(), fmpq_numref(need.get()), fmpq_denref(need.get()));
                depth = fmpz_get_si(fl.get()) + 1;
            }
        }
        if (!ok) throw std::logic_error("mirror_extension: depth not reached");
        Fmpq h0 = pieces[0].h;
        for (const auto& p : pieces)
            if (p.h < h0) h0 = p.h;
        Series ser(static_cast<size_t>(n));
        for (const auto& p : pieces) {
            const Fmpq sh = p.h - h0;
            if (!is_int(sh)) throw std::logic_error("mirror_extension: weights of one module differ by non-integers");
            const long s = fmpz_get_si(fmpq_numref(sh.get()));
            if (s >= n) continue;
            const Series es = E.series(p.f, n - static_cast<int>(s));
            for (long t = 0; t < n - s; ++t) fmpz_addmul(ser[static_cast<size_t>(s + t)].get(), p.m.get(), es[static_cast<size_t>(t)].get());
        }
        out.push_back({h0, ser, json{{"w", w}}});
    }
    std::stable_sort(out.begin(), out.end(), [](const M& a, const M& b) {
        if (a.h != b.h) return a.h < b.h;
        return std::lexicographical_compare(a.s.begin(), a.s.end(), b.s.begin(), b.s.end(), [](const Fmpz& x, const Fmpz& y) { return x < y; });
    });
    CharTable t;
    t.c = source->c;
    for (auto& m : out) t.modules.push_back(Module{m.h, std::move(m.s), std::move(m.label), -1});
    return t;
}

}  // namespace

void register_mirror_kind() { register_kind("mirror_extension", build_mirror); }

json mirror_vacuum_terms(const json& spec, long depth) {
    const Setup st = setup(spec, 12);
    json vac;
    for (const auto& w : st.source->labels())
        if (st.source->weight(w).is_zero()) {
            if (!vac.is_null()) throw std::logic_error("mirror_extension: two modules of W of weight 0");
            vac = w;
        }
    if (vac.is_null()) throw std::logic_error("mirror_extension: no module of W of weight 0");
    const auto b = st.source->branching(vac, depth);
    json terms = json::array();
    for (const auto& [f, row] : st.rule->table)
        for (const auto& [eta, m] : row) {
            const auto it = b.find(eta.dump());
            bool nonzero = false;
            if (it != b.end())
                for (const auto& [X, mult] : it->second.second) nonzero = nonzero || !fmpz_is_zero(mult.get());
            if (!nonzero) continue;
            terms.push_back({{"f", f[0]}, {"eta", eta}, {"mult", m.str()}});
        }
    // W itself and the modules of H in its vacuum module: with them D^2(Com(H, W)) = D^2(W) (sum_eta d_eta^2)^2 / D^2(H)
    json in_w = json::array();
    for (const auto& [k, e] : b) {
        bool nonzero = false;
        for (const auto& [X, mult] : e.second) nonzero = nonzero || !fmpz_is_zero(mult.get());
        if (nonzero) in_w.push_back(e.first);
    }
    const json& src = spec.at("source");
    json wb = json::array();
    long order = 1;
    if (src.at("type") == "affine") {
        wb.push_back(src.at("big"));
    } else {
        wb = src.at("blocks");
        std::vector<json> gens;
        if (src.contains("generators"))
            for (const auto& g : src.at("generators")) gens.push_back(g);
        order = static_cast<long>(current_group(wb.get<std::vector<std::string>>(), gens).size());
    }
    return {{"parent", st.parent[0]}, {"children", st.rule->children}, {"terms", terms}, {"source_blocks", wb}, {"source_order", order}, {"source_vacuum", in_w}};
}

}  // namespace voa::charlib
