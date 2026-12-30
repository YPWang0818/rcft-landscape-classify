// voa-admin rcft groups --rcft rcft.db [--mirror-depth 8] [--dimension LABEL,LABEL]
//     The check of doc/voa-names.md, "The group of an extension", over every VOA of rcft.db (read-only). For every
//     extension Ex(B) or Ex(B; G) in a stored name:
//       - the size sqrt(D^2(B) / D^2(V)) of V over the base B that is written, exactly. D^2(V) is the global dimension
//         of the modular datum of the VOA's row (the sum of the squares of S_{0i} / S_{00}, Anyon Atlas data). D^2(B) is
//         the product over the factors of B: an affine VOA, a minimal model, U1(N) and PF_k by the quantum dimensions of
//         its block (lib/charlib/blocks: Kac-Peterson and the like, cyclotomic numbers), a holomorphic VOA 1, and any
//         other factor (an extension, a commutant, an orbifold, a lattice) by the datum of the row of that name. An
//         extension that is a factor of a product row and has no row of its own gets D^2 from the row and its cofactors.
//       - Ex(B; G): size = |G|, else a failure.
//       - Ex(B): the size is not the number of modules of B that make up V (the count of the spec's vacuum module,
//         charlib::extension_tests), or it is not an integer at all; equal: a failure (a group is missing). Where the
//         size is not available, a module of B in V that is not a simple current, read off the construction, passes it
//         too (for a mirror extension: a term of its vacuum module through --mirror-depth levels).
//       - every group is in standard form: invariant factors, each dividing the next, none equal to 1.
//       - several extensions by groups that are factors of one product and have no rows are checked together: the
//         product of their sizes is the product of the orders of their groups. Under a commutant in a holomorphic VOA
//         the subalgebra has the global dimension of the commutant (a dual pair).
//       - rcft.db 8: construction.current_group, the WHOLE current group of a construction that is a simple-current
//         extension, is the group charlib::current_group_of computes from the spec, is in standard form, and satisfies
//         |G|^2 D^2(V) = D^2(base) where the base is a product of blocks with quantum dimensions (and holomorphic VOAs).
//         It is also checked against the stored NAME, which does not go through that function: the order of the groups
//         the name writes (its extensions, through products and powers) divides the order of the stored group, is that
//         order where no part of the name can hide an extension, and a name with a group has a stored group. A spec
//         whose group cannot be decided (charlib::current_group_status) is listed under current_group.undecided, and
//         fails when its name writes a group: "not decided" is never read as "no group".
//     --dimension: only the exact D^2 of the data of those VOAs.
//     Prints a report (JSON): counts, the extensions without a group one by one, the failures, and what could not be
//     computed with the reason. No floats. Exit 1 on a failure.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <map>
#include <optional>
#include <regex>
#include <set>
#include <string>
#include <vector>

#include "charlib/blocks.hpp"
#include "charlib/naming.hpp"
#include "charlib/work.hpp"
#include "core/cyclotomic.hpp"
#include "engine/sqlite.hpp"
#include "nlohmann/json.hpp"
#include "voas.hpp"

using nlohmann::json;
using voa::core::Cyclo;
using voa::core::Fmpq;
using voa::engine::Db;
using voa::engine::Stmt;

namespace {

std::string opt(int argc, char** argv, const char* name, const std::string& dflt = "") {
    for (int i = 0; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
    return dflt;
}

// ---------------------------------------------------------------- the structure of a plain name (doc/voa-names.md)
struct Node {
    enum Kind { Atom, Prod, Pow, Ext, Com, Orb, Gen } kind = Atom;
    std::string text;  // the part of the name, as written (with its discriminator)
    std::string bare;  // the same without a discriminator at its end
    std::vector<Node> kids;
    std::string group;  // Ext ("" none), Orb
    long power = 1;     // Pow
};

class NameParser {
public:
    explicit NameParser(const std::string& s) : s_(s) {}
    Node run() {
        Node n = name();
        if (i_ != s_.size()) throw std::invalid_argument("trailing text in the name");
        return n;
    }

private:
    const std::string& s_;
    size_t i_ = 0;

    bool at(const char* lit) const { return s_.compare(i_, std::strlen(lit), lit) == 0; }
    void expect(const char* lit) {
        if (!at(lit)) throw std::invalid_argument(std::string("expected '") + lit + "' in the name");
        i_ += std::strlen(lit);
    }
    void balanced(char open, char close) {  // from an opening bracket to past its partner
        int depth = 0;
        for (; i_ < s_.size(); ++i_) {
            if (s_[i_] == open) ++depth;
            else if (s_[i_] == close && --depth == 0) {
                ++i_;
                return;
            }
        }
        throw std::invalid_argument("an open bracket in the name");
    }

    Node name() {
        const size_t start = i_;
        std::vector<Node> t{term()};
        while (at(" x ")) {
            i_ += 3;
            t.push_back(term());
        }
        if (t.size() == 1) return t[0];
        Node p;
        p.kind = Node::Prod;
        p.kids = std::move(t);
        p.text = p.bare = s_.substr(start, i_ - start);
        return p;
    }

    Node term() {
        const size_t start = i_;
        Node p = primary();
        p.text = p.bare = s_.substr(start, i_ - start);
        while (i_ < s_.size()) {
            if (s_[i_] == '^') {
                Node q;
                q.kids.push_back(std::move(p));
                ++i_;
                size_t j = i_;
                while (j < s_.size() && std::isdigit(static_cast<unsigned char>(s_[j]))) ++j;
                if (j > i_) {
                    q.kind = Node::Pow;
                    q.power = std::stol(s_.substr(i_, j - i_));
                    i_ = j;
                } else {
                    static const std::regex g(R"(\+|Z\d+(?:xZ\d+)*|[SA]\d+|D\d+)");
                    std::smatch m;
                    const auto b = s_.begin() + static_cast<std::ptrdiff_t>(i_);
                    if (!std::regex_search(b, s_.end(), m, g, std::regex_constants::match_continuous)) throw std::invalid_argument("expected a group in the name");
                    q.kind = Node::Orb;
                    q.group = m.str(0);
                    i_ += static_cast<size_t>(m.length(0));
                }
                p = std::move(q);
            } else if (s_[i_] == '<') {
                Node q;
                q.kind = Node::Gen;
                q.kids.push_back(std::move(p));
                balanced('<', '>');
                p = std::move(q);
            } else if (s_[i_] == '[') {
                balanced('[', ']');
                p.text = s_.substr(start, i_ - start);
                continue;
            } else {
                break;
            }
            p.text = p.bare = s_.substr(start, i_ - start);
        }
        return p;
    }

    Node primary() {
        Node p;
        if (at("Ex(")) {
            i_ += 3;
            p.kind = Node::Ext;
            p.kids.push_back(name());
            if (at("; ")) {
                i_ += 2;
                const size_t j = s_.find(')', i_);
                if (j == std::string::npos) throw std::invalid_argument("an open extension in the name");
                p.group = s_.substr(i_, j - i_);
                i_ = j;
            }
            expect(")");
            return p;
        }
        if (at("Com(")) {
            i_ += 4;
            p.kind = Node::Com;
            p.kids.push_back(name());
            expect(", ");
            p.kids.push_back(name());
            expect(")");
            return p;
        }
        if (at("(")) {
            ++i_;
            p = name();
            expect(")");
            return p;
        }
        // an atom: to the next separator outside its own brackets
        const size_t start = i_;
        if (at("V_[")) {
            i_ += 2;
            balanced('[', ']');
        } else if (at("V_(")) {
            i_ += 2;
            balanced('(', ')');
            if (i_ < s_.size() && s_[i_] == '[') balanced('[', ']');
        } else if (at("V^natural")) {
            i_ += 9;
        } else {
            while (i_ < s_.size()) {
                const char ch = s_[i_];
                if (ch == '(') {
                    balanced('(', ')');
                    continue;
                }
                if (ch == ')' || ch == '^' || ch == '<' || ch == '>' || ch == '[' || ch == ';' || at(" x ") || at(", ")) break;
                ++i_;
            }
        }
        if (i_ == start) throw std::invalid_argument("an empty atom in the name");
        return p;
    }
};

// ---------------------------------------------------------------- exact global dimensions
// the same number in the smallest cyclotomic field that holds it (global dimensions are mostly rational: products and
// quotients stay in small fields)
Cyclo minimal(const Cyclo& x) {
    const ulong N = x.N();
    for (ulong n = 1; n < N; ++n) {
        if (N % n) continue;
        Cyclo y(voa::core::CycloField::get(n));
        if (x.descend(voa::core::CycloField::get(n), &y)) return y;
    }
    return x;
}
Cyclo mul(const Cyclo& a, const Cyclo& b) {
    const auto K = voa::core::common_field(a.field(), b.field());
    return minimal(a.lift(K) * b.lift(K));
}
Cyclo div(const Cyclo& a, const Cyclo& b) {
    const auto K = voa::core::common_field(a.field(), b.field());
    return minimal(a.lift(K) / b.lift(K));
}
Cyclo one() { return Cyclo(voa::core::CycloField::get(1), 1L); }
std::string exact(const Cyclo& x) {
    Fmpq q;
    return x.is_rational(&q) ? q.str() : x.str();
}
// the non-negative integer n with x = n^2, or -1
long integer_root(const Cyclo& x) {
    Fmpq q;
    if (!x.is_rational(&q) || !fmpz_is_one(fmpq_denref(q.get())) || fmpz_sgn(fmpq_numref(q.get())) < 0) return -1;
    if (!fmpz_is_square(fmpq_numref(q.get()))) return -1;
    voa::core::Fmpz r;
    fmpz_sqrt(r.get(), fmpq_numref(q.get()));
    return fmpz_fits_si(r.get()) ? fmpz_get_si(r.get()) : -1;
}

struct Dims {
    std::map<std::string, std::optional<Cyclo>> rows;  // name of a row -> D^2 of its datum (nullopt: rows of this name differ)
    std::map<std::string, std::optional<Cyclo>> memo;
    std::map<std::string, std::string> why;

    std::optional<Cyclo> row(const Node& n) const {
        for (const auto* t : {&n.text, &n.bare}) {
            const auto it = rows.find(*t);
            if (it != rows.end()) return it->second;
        }
        return std::nullopt;
    }
    std::optional<Cyclo> of(const Node& n) {
        const auto it = memo.find(n.text);
        if (it != memo.end()) return it->second;
        std::optional<Cyclo> d;
        if (n.kind == Node::Prod) {
            d = one();
            for (const auto& k : n.kids) {
                const auto dk = of(k);
                if (!dk) {
                    why[n.text] = why[k.text];
                    d.reset();
                    break;
                }
                d = mul(*d, *dk);
            }
        } else if (n.kind == Node::Pow) {
            const auto db = of(n.kids[0]);
            if (db) {
                d = one();
                for (long i = 0; i < n.power; ++i) d = mul(*d, *db);
            } else {
                why[n.text] = why[n.kids[0].text];
            }
        } else if (n.kind == Node::Atom && atom(n.bare, d)) {
        } else {
            d = row(n);
            if (!d) why[n.text] = "no global dimension for " + n.text + " (not a block with a formula, and no row of rcft.db has this name)";
        }
        memo[n.text] = d;
        return d;
    }

private:
    // the atoms with an exact formula; false: not one of them
    static bool atom(const std::string& t, std::optional<Cyclo>& d) {
        static const std::regex blk(R"([A-G]\d+,\d+|M\(\d+,\d+\)|U1\(\d+\)|PF\d+)"), schell(R"(V\(.*\))");
        if (t == "V_E8" || t == "V_D16+" || t == "V^natural" || t == "V_Leech" || std::regex_match(t, schell)) {
            d = one();  // holomorphic
            return true;
        }
        if (!std::regex_match(t, blk)) return false;
        d = voa::charlib::global_dimension2(voa::charlib::block(t));
        if (d) d = minimal(*d);
        return d.has_value();
    }
};

// the invariant factors of "Z2xZ4": {2, 4}; empty when the text is not of that form
std::vector<long> factors_of(const std::string& g) {
    static const std::regex re(R"(Z\d+(?:xZ\d+)*)");
    std::vector<long> d;
    if (!std::regex_match(g, re)) return d;
    for (size_t pos = 0; pos < g.size();) {
        size_t e = g.find('x', pos);
        if (e == std::string::npos) e = g.size();
        d.push_back(std::stol(g.substr(pos + 1, e - pos - 1)));
        pos = e + 1;
    }
    return d;
}

void specs_of_kind(const json& x, const std::string& kind, std::vector<json>& out) {
    if (x.is_object()) {
        if (x.value("kind", std::string()) == kind) out.push_back(x);
        for (const auto& v : x) specs_of_kind(v, kind, out);
    } else if (x.is_array()) {
        for (const auto& v : x) specs_of_kind(v, kind, out);
    }
}

}  // namespace

int rcft_groups(int argc, char** argv) {
    const std::string path = opt(argc, argv, "--rcft");
    if (path.empty()) throw std::invalid_argument("--rcft is required");
    const long mirror_depth = std::stol(opt(argc, argv, "--mirror-depth", "8"));
    Db db(path, Db::Mode::read_only);
    voa::admin::require_schema8(db, "rcft groups");
    voa::admin::use_identities_of(db);
    // rcft.db 8: every construction is a row of its own (a VOA has any number of them); "label" is the label of the
    // construction's VOA, and a construction is one row here however many vectors it realizes
    struct V {
        std::string label, name;
        json spec;
        Cyclo d2;
        std::optional<std::string> group;  // construction.current_group
        std::string key;
    };
    std::vector<V> vs;
    Dims dims;
    {
        std::map<long, Cyclo> md;  // datum -> D^2
        Stmt q(db, "SELECT v.label, c.name, c.spec, cs.md_id, c.current_group, c.content_key FROM construction c JOIN voa v ON v.id = c.voa_id "
                   "JOIN realization r ON r.construction_id = c.id "
                   "JOIN character_vector cv ON cv.id = r.vector_id JOIN character_space cs ON cs.id = cv.space_id ORDER BY c.id");
        std::set<std::string> seen;
        while (q.step()) {
            const long id = q.col_int(3);
            auto it = md.find(id);
            if (it == md.end()) {
                Stmt s(db, "SELECT s_hat FROM modular_data WHERE id = ?");
                s.bind(1, id);
                if (!s.step()) throw std::logic_error("a datum is missing");
                const json row0 = json::parse(s.col_text(0)).at(0);
                std::optional<Cyclo> sum;
                for (const auto& x : row0) {
                    const Cyclo d = Cyclo::from_json(x);
                    sum = sum ? *sum + d * d : d * d;
                }
                it = md.emplace(id, minimal(*sum)).first;
            }
            const std::string label = q.col_text(0), name = q.col_text(1);
            // a VOA on several vectors: its data must have one global dimension
            const auto r = dims.rows.find(name);
            if (r == dims.rows.end()) dims.rows.emplace(name, it->second);
            else if (r->second && !(*r->second == it->second)) r->second.reset();
            if (seen.insert(q.col_text(5)).second)
                vs.push_back({label, name, json::parse(q.col_text(2)), it->second, q.col_opt_text(4), q.col_text(5)});
        }
    }
    if (const std::string want = opt(argc, argv, "--dimension"); !want.empty()) {  // the exact D^2 of rows, by label
        json out = json::object();
        for (const auto& v : vs)
            if (("," + want + ",").find("," + v.label + ",") != std::string::npos) out[v.label] = {{"name", v.name}, {"D2", exact(v.d2)}};
        std::cout << out.dump(1) << "\n";
        return 0;
    }
    struct Check {
        Node node;
        std::optional<Cyclo> d2;  // of the extension
        std::vector<std::string> voas;
        json spec;  // of the first VOA
        std::string why;
    };
    std::map<std::string, Check> checks;  // by the text of the extension and its D^2
    std::map<std::string, bool> jointly;  // products of extensions checked together
    long joint_passed = 0;
    json fail = {{"size", json::array()}, {"missing_group", json::array()}, {"standard_form", json::array()}, {"construction", json::array()},
                 {"current_group", json::array()}};
    // ---- the whole current group of every construction (construction.current_group; doc/voa-names.md, "The whole group
    // of a construction"): the stored group is the one computed from the spec, it is in standard form, and where the
    // base is a product of blocks with a formula, |G|^2 D^2(V) = D^2(base) exactly
    long cg_stored = 0, cg_checked = 0;
    json cg_not_checked = json::object(), cg_undecided = json::array();
    std::set<std::string> undecided_keys;
    {
        std::map<std::string, std::optional<Cyclo>> block_d2;
        for (const auto& v : vs) {
            const auto status = voa::charlib::current_group_status(v.spec);
            const auto& g = status.group;
            // "no group" and "not decided" are two answers: an undecided one is listed (and fails below when the name
            // writes a group), never taken for "this construction has no group"
            if (!status.undecided.empty()) undecided_keys.insert(v.key);
            if (!status.undecided.empty()) cg_undecided.push_back({{"voa", v.label}, {"construction", v.key}, {"name", v.name}, {"why", status.undecided}});
            const std::optional<std::string> computed = g ? std::optional<std::string>(g->group) : std::nullopt;
            if (computed != v.group) {
                fail["current_group"].push_back({{"voa", v.label}, {"construction", v.key}, {"name", v.name}, {"stored", v.group ? json(*v.group) : json()},
                                                 {"computed", computed ? json(*computed) : json()}, {"why", "the stored group is not the one of the spec"}});
                continue;
            }
            if (!v.group) continue;
            ++cg_stored;
            const auto d = factors_of(*v.group);
            bool std_form = !d.empty() && d[0] > 1;
            long order = 1;
            for (size_t i = 0; i < d.size(); ++i) {
                order *= d[i];
                if (i + 1 < d.size()) std_form = std_form && d[i + 1] % d[i] == 0;
            }
            if (!std_form) {
                fail["current_group"].push_back({{"voa", v.label}, {"construction", v.key}, {"name", v.name}, {"stored", *v.group}, {"why", "not in standard form"}});
                continue;
            }
            if (!g->blocks) {
                cg_not_checked["the base is not a product of blocks of charlib"] = cg_not_checked.value("the base is not a product of blocks of charlib", 0L) + 1;
                continue;
            }
            std::optional<Cyclo> base = one();
            std::string missing;
            for (const auto& key : *g->blocks) {
                auto it = block_d2.find(key);
                if (it == block_d2.end()) {
                    std::optional<Cyclo> x;
                    try {
                        x = voa::charlib::global_dimension2(voa::charlib::block(key));
                        if (x) x = minimal(*x);
                    } catch (const std::exception&) {
                    }
                    it = block_d2.emplace(key, x).first;
                }
                if (!it->second) {
                    missing = key;
                    base.reset();
                    break;
                }
                base = mul(*base, *it->second);
            }
            if (!base) {
                const std::string why = "no quantum dimensions for a block (" + missing + ")";
                cg_not_checked[why] = cg_not_checked.value(why, 0L) + 1;
                continue;
            }
            ++cg_checked;
            if (!(mul(v.d2, Cyclo(voa::core::CycloField::get(1), order * order)) == *base))
                fail["current_group"].push_back({{"voa", v.label}, {"construction", v.key}, {"name", v.name}, {"stored", *v.group}, {"D2_voa", exact(v.d2)},
                                                 {"D2_base", exact(*base)}, {"why", "|G|^2 D^2(V) is not D^2 of the base"}});
        }
    }
    json unparsed = json::array();
    long groups = 0, cg_name_equal = 0, cg_name_divides = 0, cg_name_not_asked = 0;
    for (const auto& v : vs) {
        // every group of an extension in the name, also inside X<...>: "; G)"
        static const std::regex grp(R"(; ([^;()]*)\))");
        for (auto it = std::sregex_iterator(v.name.begin(), v.name.end(), grp); it != std::sregex_iterator(); ++it) {
            ++groups;
            const std::string g = (*it)[1].str();
            const auto d = factors_of(g);
            bool ok = !d.empty() && d[0] > 1;
            for (size_t i = 0; i + 1 < d.size(); ++i) ok = ok && d[i + 1] % d[i] == 0;
            if (!ok) fail["standard_form"].push_back({{"voa", v.label}, {"name", v.name}, {"group", g}});
        }
        Node root;
        try {
            root = NameParser(v.name).run();
        } catch (const std::exception& e) {
            if (v.name.find("Ex(") != std::string::npos) unparsed.push_back({{"voa", v.label}, {"name", v.name}, {"why", e.what()}});
            continue;
        }
        // ---- the stored group against the NAME (a check that does not ask charlib::current_group_of again: the name
        // is what a reader sees, the stored value what the function computed from the spec; the recipe kind that the
        // function forgets gives a name with a group and no stored group). The order the name writes: the product of
        // the orders of the groups of its extensions, through products and powers (not through the base of an
        // extension: of nested extensions the group of the outer one is stored). Then, with o = that order:
        //   o > 1  =>  current_group is stored (a group in the name and NULL in the column is a failure);
        //   o divides the order of the stored group, always;
        //   o = that order when every part of the name is an extension by a group, a power or product of such, or an
        //   atom that is always a block of charlib (an affine VOA, M(p,q), PF_k). U1(N), M(p,q)_D, a lattice or
        //   holomorphic VOA, a commutant, an orbifold and a nested extension can hide a part of the group
        //   (`Ex(U1(16); Z2)` is written `U1(4)`, the Z2 extension of M(6,5) `M(6,5)_D`): there only the first two are asked.
        {
            struct Written {
                long order = 1;
                bool exact = true;   // no part that can hide a group
                bool decided = true; // false: an exotic entry, an extension without a group at the top: nothing is asked
            };
            std::function<Written(const Node&)> written = [&](const Node& n) -> Written {
                Written w;
                switch (n.kind) {
                case Node::Atom: {
                    // an atom that is always a block of charlib: an affine VOA, a minimal model of the A series, a
                    // parafermion VOA. Any other atom can stand for an extension (M(p,q)_D is a block in one spec and
                    // the Z2 extension of M(p,q) in another; U1(4) can be Ex(U1(16); Z2))
                    static const std::regex plain(R"((?:[A-G]\d+,\d+|M\(\d+,\d+\)|PF\d+))");
                    if (!std::regex_match(n.bare, plain)) w.exact = false;
                    return w;
                }
                case Node::Prod:
                    for (const auto& k : n.kids) {
                        const Written x = written(k);
                        w.order *= x.order;
                        w.exact = w.exact && x.exact;
                        w.decided = w.decided && x.decided;
                    }
                    return w;
                case Node::Pow: {
                    const Written x = written(n.kids[0]);
                    for (long i = 0; i < n.power; ++i) w.order *= x.order;
                    w.exact = x.exact;
                    w.decided = x.decided;
                    return w;
                }
                case Node::Ext: {
                    // the group of THIS extension; an extension inside its base is not a part of the stored group (the
                    // group of the outer extension is stored), and a base with anything but blocks can hide a part
                    const Written base = written(n.kids[0]);
                    w.exact = base.exact && base.order == 1;
                    if (n.group.empty()) {  // not by simple currents (or not decided): the column is NULL for it
                        w.decided = false;
                        return w;
                    }
                    for (long d : factors_of(n.group)) w.order *= d;
                    return w;
                }
                default:  // a commutant, an orbifold, X<...>: no group of its own, and what is inside is not the VOA's base
                    w.exact = false;
                    return w;
                }
            };
            const Written w = written(root);
            long stored = v.group ? 1 : 0;
            if (v.group)
                for (long d : factors_of(*v.group)) stored *= d;
            const bool exotic = v.spec.dump().find("\"exotic\"") != std::string::npos;
            json e = {{"voa", v.label}, {"construction", v.key}, {"name", v.name}, {"stored", v.group ? json(*v.group) : json()},
                      {"order_written_in_the_name", w.order}};
            if (!w.decided || exotic) {
                ++cg_name_not_asked;
            } else if (w.order > 1 && !v.group) {
                e["why"] = undecided_keys.count(v.key) ? "the name writes a group and the group of the spec is not decided"
                                                       : "the name writes a group and no group is stored";
                fail["current_group"].push_back(e);
            } else if (v.group && stored % w.order != 0) {
                e["why"] = "the order of the groups the name writes does not divide the order of the stored group";
                fail["current_group"].push_back(e);
            } else if (v.group && w.exact && stored != w.order) {
                e["why"] = "the name writes every extension, and the order of its groups is not the order of the stored group";
                fail["current_group"].push_back(e);
            } else {
                ++(w.exact ? cg_name_equal : cg_name_divides);
            }
        }
        // the extensions of the name with their own D^2: the row's for the root; for a factor of a product of known D^2,
        // by its cofactors; under a commutant in a holomorphic VOA of known D^2, the commutant's (a dual pair: Rep(Com)
        // is Rep(U) with the braiding reversed); else the row of that name
        std::function<void(const Node&, const std::optional<Cyclo>&)> visit = [&](const Node& n, const std::optional<Cyclo>& known) {
            if (n.kind == Node::Ext) {
                std::optional<Cyclo> d2 = known ? known : dims.row(n);
                const std::string key = n.text + " | " + (d2 ? d2->to_json().dump() : "?");
                auto it = checks.find(key);
                if (it == checks.end()) it = checks.emplace(key, Check{n, d2, {}, v.spec, ""}).first;
                it->second.voas.push_back(v.label);
            }
            if (n.kind == Node::Prod && known) {
                std::vector<size_t> unknown;
                Cyclo rest = *known;  // D^2 of the product of the factors without a D^2 of their own
                for (size_t i = 0; i < n.kids.size(); ++i) {
                    const auto di = dims.of(n.kids[i]);
                    if (di) rest = div(rest, *di);
                    else unknown.push_back(i);
                }
                bool joint = unknown.size() > 1;
                for (size_t i : unknown) joint = joint && n.kids[i].kind == Node::Ext && !n.kids[i].group.empty() && dims.of(n.kids[i].kids[0]);
                if (joint) {
                    // several extensions by groups, none a row: D^2 of their product against the product of the sizes
                    Cyclo lhs = rest, rhs = one();
                    std::string key;
                    for (size_t i : unknown) {
                        long order = 1;
                        for (long d : factors_of(n.kids[i].group)) order *= d;
                        lhs = mul(lhs, Cyclo(voa::core::CycloField::get(1), order * order));
                        rhs = mul(rhs, *dims.of(n.kids[i].kids[0]));
                        key += (key.empty() ? "" : " x ") + n.kids[i].text;
                    }
                    if (jointly.emplace(key + " | " + rest.to_json().dump(), lhs == rhs).second) {
                        if (lhs == rhs) joint_passed += static_cast<long>(unknown.size());
                        else fail["size"].push_back({{"extensions", key}, {"first", v.label}, {"why", "the product of the sizes is not the product of the group orders"}});
                    }
                }
                for (size_t i = 0; i < n.kids.size(); ++i) {
                    const bool is_unknown = std::find(unknown.begin(), unknown.end(), i) != unknown.end();
                    if (joint && is_unknown) visit(n.kids[i].kids[0], std::nullopt);
                    else visit(n.kids[i], unknown.size() == 1 && is_unknown ? std::optional<Cyclo>(rest) : std::nullopt);
                }
                return;
            }
            if (n.kind == Node::Com && known) {
                const auto amb = dims.of(n.kids[1]);
                visit(n.kids[0], amb && amb->is_one() ? known : std::nullopt);
                visit(n.kids[1], std::nullopt);
                return;
            }
            for (const auto& k : n.kids) visit(k, std::nullopt);
        };
        visit(root, v.d2);
    }
    // an extension seen both with and without its own D^2 is checked where it has one
    for (auto it = checks.begin(); it != checks.end();) {
        bool better = false;
        if (!it->second.d2)
            for (const auto& [k, c] : checks) better = better || (c.d2 && c.node.text == it->second.node.text);
        it = better ? checks.erase(it) : std::next(it);
    }
    json without = json::array(), not_computed = json::array();
    long with_group = 0, passed = 0;
    const bool progress = std::getenv("VOA_GROUPS_PROGRESS") != nullptr;
    for (auto& [key, c] : checks) {
        const Node& n = c.node;
        if (progress) std::fprintf(stderr, "groups: %s\n", n.text.c_str());
        json e = {{"extension", n.text}, {"voas", c.voas.size()}, {"first", c.voas[0]}};
        std::optional<Cyclo> size2;
        std::string why;
        if (!c.d2) why = "the extension has no row of its own and its cofactors have no global dimension";
        else if (const auto db2 = dims.of(n.kids[0])) size2 = div(*db2, *c.d2);
        else why = dims.why[n.kids[0].text];
        if (size2) e["size_squared"] = exact(*size2);
        // the test of the construction for this extension (the same base; the group may differ from the stored name's)
        auto base_of = [](const std::string& name, const std::string& group) {
            return group.empty() ? name : name.substr(0, name.size() - group.size() - 3) + ")";
        };
        std::optional<voa::charlib::ExtensionTest> test;
        try {
            for (const auto& t : voa::charlib::extension_tests(c.spec))
                if (base_of(t.name, t.group) == base_of(n.bare, n.group)) test = t;
        } catch (const std::exception& ex) {
            fail["construction"].push_back({{"extension", n.text}, {"first", c.voas[0]}, {"why", ex.what()}});
        }
        if (test && test->group != n.group)
            fail["construction"].push_back({{"extension", n.text}, {"first", c.voas[0]}, {"why", "the construction gives " + (test->group.empty() ? "no group" : "the group " + test->group) + ": " + test->reason}});
        if (!n.group.empty()) {
            ++with_group;
            long order = 1;
            for (long d : factors_of(n.group)) order *= d;
            e["group"] = n.group;
            if (!size2) {
                e["why"] = why;
                not_computed.push_back(e);
            } else if (integer_root(*size2) == order) {
                ++passed;
            } else {
                fail["size"].push_back(e);
            }
            continue;
        }
        // Ex(B): the modules of B in V from the construction
        long modules = -1;
        std::string witness;
        if (test) {
            modules = test->modules;
            if (test->group.empty()) witness = test->reason;
        }
        try {
            std::vector<json> mirrors;
            specs_of_kind(c.spec, "mirror_extension", mirrors);
            for (const auto& ms : mirrors) {
                if (voa::charlib::voa_name(ms).name != n.bare) continue;
                const json mv = voa::charlib::mirror_vacuum_terms(ms, mirror_depth);
                const std::string parent = mv.at("parent").get<std::string>();
                const auto& E = voa::charlib::block(parent);
                long found = 0;
                std::optional<Cyclo> sum = Cyclo(voa::core::CycloField::get(1), 0L);
                for (const auto& t : mv.at("terms")) {
                    const long mult = std::stol(t.at("mult").get<std::string>());
                    found += mult;
                    auto d = E.qdim(t.at("f"));
                    for (size_t k = 0; k < mv.at("children").size() && d; ++k) {
                        const auto dk = voa::charlib::block(mv.at("children")[k].get<std::string>()).qdim(t.at("eta")[k]);
                        if (dk) d = mul(*d, *dk);
                        else d.reset();
                    }
                    if (d && (!d->is_one() || mult != 1) && witness.empty())
                        witness = "the module E(" + t.at("f").dump() + ") (x) C(" + t.at("eta").dump() + ") of the base has multiplicity " + std::to_string(mult) +
                                  " and quantum dimension " + exact(*d);
                    if (d && sum) {
                        const auto K = voa::core::common_field(sum->field(), d->field());
                        sum = sum->lift(K) + d->lift(K) * Cyclo(K, mult);
                    } else {
                        sum.reset();
                    }
                }
                e["modules_through_depth"] = {{"depth", mirror_depth}, {"modules", found}};
                if (sum) e["size_through_depth"] = exact(*sum);
                // the size from the datum too: H (x) C is a dual pair in W, so D^2(C) = D^2(W) (sum d_eta^2)^2 / D^2(H),
                // the sum over the modules of H in the vacuum module of W; the base is E (x) C
                std::optional<Cyclo> d2w = one(), d2h = one(), s2 = Cyclo(voa::core::CycloField::get(1), 0L), d2e = voa::charlib::global_dimension2(E);
                for (const auto& k : mv.at("source_blocks")) {
                    const auto x = voa::charlib::global_dimension2(voa::charlib::block(k.get<std::string>()));
                    d2w = d2w && x ? std::optional<Cyclo>(mul(*d2w, *x)) : std::nullopt;
                }
                const long ord = mv.at("source_order").get<long>();
                if (d2w) d2w = div(*d2w, Cyclo(voa::core::CycloField::get(1), ord * ord));
                for (const auto& k : mv.at("children")) {
                    const auto x = voa::charlib::global_dimension2(voa::charlib::block(k.get<std::string>()));
                    d2h = d2h && x ? std::optional<Cyclo>(mul(*d2h, *x)) : std::nullopt;
                }
                for (const auto& eta : mv.at("source_vacuum")) {
                    std::optional<Cyclo> d = one();
                    for (size_t k = 0; k < mv.at("children").size() && d; ++k) {
                        const auto dk = voa::charlib::block(mv.at("children")[k].get<std::string>()).qdim(eta[k]);
                        d = dk ? std::optional<Cyclo>(mul(*d, *dk)) : std::nullopt;
                    }
                    if (d && s2) {
                        const Cyclo dd = mul(*d, *d);
                        const auto K = voa::core::common_field(s2->field(), dd.field());
                        s2 = minimal(s2->lift(K) + dd.lift(K));
                    } else {
                        s2.reset();
                    }
                }
                if (c.d2 && d2w && d2h && s2 && d2e && sum) {
                    const Cyclo d2b = mul(*d2e, div(mul(*d2w, mul(*s2, *s2)), *d2h));
                    size2 = div(d2b, *c.d2);
                    e["size_squared"] = exact(*size2);
                    // The modules found are over E (x) C_0, C_0 the commutant of H in the product of the blocks of W.
                    // The base's commutant Com(H, W) is C_0 when W is that product; when W is its extension by a group,
                    // Com(H, W) may hold C_0 with the index of the group, and the sum is that multiple of the size.
                    const Cyclo sum2 = mul(*sum, *sum);
                    if (sum2 == *size2) {
                        e["size_squared_is"] = "the square of the sum over the modules found";
                        modules = found;
                    } else if (sum2 == mul(*size2, Cyclo(voa::core::CycloField::get(1), ord * ord))) {
                        e["size_squared_is"] = "the square of the sum over the modules found, divided by " + std::to_string(ord * ord) +
                                               ": the modules found are over a subalgebra of index " + std::to_string(ord) + " of the base";
                    } else {
                        fail["construction"].push_back({{"extension", n.text}, {"first", c.voas[0]}, {"why", "the size of a mirror extension by its datum does not agree with the modules found through the depth"}});
                    }
                }
            }
        } catch (const std::exception& ex) {
            fail["construction"].push_back({{"extension", n.text}, {"first", c.voas[0]}, {"why", ex.what()}});
        }
        if (modules >= 0) e["modules"] = modules;
        if (!witness.empty()) e["construction"] = witness;
        const long root = size2 ? integer_root(*size2) : -1;
        if (size2 && root < 0) {
            e["verdict"] = "the size is not an integer";
            ++passed;
        } else if (size2 && modules >= 0 && root != modules) {
            e["verdict"] = "the size " + std::to_string(root) + " is not the number of modules";
            ++passed;
        } else if (size2 && modules >= 0) {
            e["verdict"] = "the size is the number of modules: a group is missing";
            fail["missing_group"].push_back(e);
        } else if (!witness.empty()) {
            e["verdict"] = "by the construction only" + std::string(size2 ? "" : ": " + why);
            ++passed;
        } else {
            e["verdict"] = "not computed";
            e["why"] = size2 ? "the size is the integer " + std::to_string(root) + " and the construction does not give the number of modules" : why;
            not_computed.push_back(e);
        }
        without.push_back(e);
    }
    long nfail = 0;
    for (const auto& [k, v] : fail.items()) nfail += static_cast<long>(v.size());
    const json out = {{"rcft", path},
                      {"voas", [&] {
                           std::set<std::string> l;
                           for (const auto& v : vs) l.insert(v.label);
                           return l.size();
                       }()},
                      {"constructions", vs.size()},
                      {"groups_in_names", groups},
                      {"current_group", {{"stored", cg_stored}, {"checked_by_dimensions", cg_checked}, {"not_checked", cg_not_checked},
                                         {"against_the_name", {{"order_equal", cg_name_equal}, {"order_divides", cg_name_divides},
                                                               {"not_asked", cg_name_not_asked}}},
                                         {"undecided", cg_undecided}}},
                      {"extensions", {{"distinct", checks.size()}, {"with_group", with_group}, {"without_group", without.size()}}},
                      {"passed", passed + joint_passed},
                      {"passed_jointly", joint_passed},
                      {"without_group", without},
                      {"not_computed", not_computed},
                      {"unparsed", unparsed},
                      {"failures", fail},
                      {"failed", nfail},
                      {"ok", nfail == 0}};
    std::cout << out.dump(1) << "\n";
    return nfail == 0 ? 0 : 1;
}
