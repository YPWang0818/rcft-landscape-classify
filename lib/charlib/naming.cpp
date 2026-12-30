// VOA names and families from construction specs: doc/voa-names.md (the style guide). See naming.hpp.
//
// A spec is turned into a name tree (atoms, products, extensions, orbifolds, commutants); the plain name is the tree
// written in the grammar of the guide, the TeX form is computed from the plain name by a parser of that grammar
// (tex_of), and the family is the kind of the root of the tree. Discriminators are carried by the tree as candidates
// and shown only where two different specs of a set get the same name (voa_names).
#include "charlib/naming.hpp"

#include <algorithm>
#include <cctype>
#include <functional>
#include <map>
#include <numeric>
#include <regex>
#include <set>
#include <stdexcept>

#include "charlib/blocks.hpp"
#include "charlib/branching.hpp"
#include "charlib/families.hpp"
#include "charlib/holomorphic.hpp"
#include "charlib/lie.hpp"
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"  // __int128 in the vendored enumerator
#include "charlib/native.hpp"
#pragma GCC diagnostic pop
#include "charlib/work.hpp"
#include "charlib_data.hpp"
#include "core/sha256.hpp"

namespace voa::charlib {

namespace {

// ================================================================ the name tree
struct Node {
    enum Kind { Atom, Prod, Ext, Orb, Com, Text } kind = Atom;
    std::string text;              // Atom: the plain atom; Text: a description
    std::string fam;               // Atom, Text: the family
    int cls = 5;                   // factor order: 0 affine, 1 minimal, 2 U1, 3 PF, 4 other atoms, 5 composite, 6 holomorphic
    std::vector<long> nums;        // factor order within the class
    std::vector<Node> kids;        // Prod: the factors; Ext, Orb: [base]; Com: [subalgebra, ambient]
    std::vector<long> pows;        // Prod: the power of each factor
    std::string group;             // Ext (empty: not by simple currents), Orb
    std::string disc;              // the candidate discriminator ("" none)
    bool show = false;             // the discriminator is shown
    std::string ident;             // canonical form only: the sha256 of the spec part of a construction that the name and
                                   // the discriminator do not determine ("" where they do); never shown
    std::vector<std::pair<std::string, long>> cfac;  // Prod: the canonical forms of the factors with their powers, sorted
};

Node atom(std::string text, std::string fam, int cls, std::vector<long> nums = {}) {
    Node n;
    n.text = std::move(text);
    n.fam = std::move(fam);
    n.cls = cls;
    n.nums = std::move(nums);
    return n;
}

Node make(Node::Kind k, std::vector<Node> kids, std::string group = "", std::string disc = "") {
    Node n;
    n.kind = k;
    n.nums = {k == Node::Ext ? 0L : k == Node::Orb ? 1L : 2L};  // composite factors: extensions, orbifolds, commutants
    n.kids = std::move(kids);
    n.group = std::move(group);
    n.disc = std::move(disc);
    return n;
}

std::string str(long x) { return std::to_string(x); }

// n with the identity of the spec part it was made from (Node::ident): for a construction whose name and
// discriminator do not determine it (an embedding, a list of modules, an automorphism)
Node with_ident(Node n, const json& part) {
    n.ident = core::sha256_hex(part.dump());
    return n;
}

// ---------------------------------------------------------------- rendering
std::string plain(const Node& n, bool all_discs = false);

bool needs_paren(const Node& n, bool all_discs) {  // as the base of ^ (a power or an orbifold)
    if (n.kind == Node::Prod || n.kind == Node::Orb) return true;
    if (n.kind == Node::Atom && n.text.find('^') != std::string::npos) return true;
    return !n.disc.empty() && (n.show || all_discs);
}

std::string disc_of(const Node& n, bool all_discs) { return !n.disc.empty() && (n.show || all_discs) ? "[" + n.disc + "]" : ""; }

std::string plain(const Node& n, bool all_discs) {
    switch (n.kind) {
        case Node::Atom:
        case Node::Text:
            return n.text;
        case Node::Prod: {
            std::string s;
            for (size_t i = 0; i < n.kids.size(); ++i) {
                std::string f = plain(n.kids[i], all_discs);
                if (n.pows[i] > 1) f = (needs_paren(n.kids[i], all_discs) ? "(" + f + ")" : f) + "^" + str(n.pows[i]);
                s += (i ? " x " : "") + f;
            }
            return s;
        }
        case Node::Ext:
            return "Ex(" + plain(n.kids[0], all_discs) + (n.group.empty() ? "" : "; " + n.group) + ")" + disc_of(n, all_discs);
        case Node::Orb: {
            const std::string b = plain(n.kids[0], all_discs);
            return (needs_paren(n.kids[0], all_discs) ? "(" + b + ")" : b) + "^" + n.group + disc_of(n, all_discs);
        }
        case Node::Com:
            return "Com(" + plain(n.kids[0], all_discs) + ", " + plain(n.kids[1], all_discs) + ")" + disc_of(n, all_discs);
    }
    return "";
}

std::string family_of(const Node& n) {
    switch (n.kind) {
        case Node::Atom:
        case Node::Text:
            return n.fam;
        case Node::Prod:
            return "product";
        case Node::Ext:
            return n.kids[0].kind == Node::Atom && n.kids[0].fam == "affine" && !n.group.empty() ? "affine-ext" : "extension";
        case Node::Orb:
            return "orbifold";
        case Node::Com:
            return "commutant";
    }
    return "";
}

// The canonical form of a construction: the name with every candidate discriminator and every identity, the factors
// of a product as a sorted multiset. Two specs with the same canonical form are one construction, hence one VOA: the
// form identifies only what is an isomorphism of VOAs by construction (the tensor product is commutative and
// associative; a catalogue model, a recipe and a manual theory are their lowered constructions; isomorphic Lie
// algebras; a simple-current extension whose group splits over the blocks is the product of the parts' extensions)
// and keeps everything else apart (the generators of an extension as the spec gives them; any other construction by
// the sha256 of its own spec). It is never shown and never stored.
std::string canon(const Node& n);

std::string canon_power(const std::string& c, long p) {
    if (p == 1) return c;
    const bool simple = c.find_first_of(" ^[#(") == std::string::npos;
    return (simple ? c : "(" + c + ")") + "^" + str(p);
}

std::string canon(const Node& n) {
    const std::string id = n.ident.empty() ? "" : "#" + n.ident;
    const std::string disc = n.disc.empty() ? "" : "[" + n.disc + "]";
    switch (n.kind) {
        case Node::Atom:
            return n.text + id;
        case Node::Text:
            return "";  // a described construction has no canonical form
        case Node::Prod: {
            std::string s;
            for (const auto& [c, p] : n.cfac) s += (s.empty() ? "" : " x ") + canon_power(c, p);
            return s;
        }
        case Node::Ext:
            return "Ex(" + canon(n.kids[0]) + (n.group.empty() ? "" : "; " + n.group) + ")" + disc + id;
        case Node::Orb:
            return "(" + canon(n.kids[0]) + ")^" + n.group + disc + id;
        case Node::Com:
            return "Com(" + canon(n.kids[0]) + ", " + canon(n.kids[1]) + ")" + disc + id;
    }
    return "";
}

// the canonical factors of f^p, added to cf
void canon_factors(const Node& f, long p, std::map<std::string, long>& cf) {
    if (f.kind == Node::Prod) {
        for (const auto& [c, m] : f.cfac) cf[c] += m * p;
    } else if (f.kind == Node::Atom && f.text == "V_E8^2" && f.ident.empty()) {
        cf["V_E8"] += 2 * p;
    } else {
        cf[canon(f)] += p;
    }
}

// factor order (doc/voa-names.md, "tensor product"): the class, its numbers, then the name with every candidate
// discriminator (equal keys = equal factors)
struct Key {
    int cls;
    std::vector<long> nums;
    std::string sig;
    bool operator<(const Key& o) const { return std::tie(cls, nums, sig) < std::tie(o.cls, o.nums, o.sig); }
    bool operator==(const Key& o) const { return cls == o.cls && nums == o.nums && sig == o.sig; }
};
Key key_of(const Node& n) { return {n.cls, n.nums, plain(n, true)}; }

// a flattened, ordered product; a single factor is returned as itself
Node product(const std::vector<Node>& factors, const std::vector<long>& powers = {}) {
    std::vector<std::pair<Node, long>> flat;
    std::function<void(const Node&, long)> add = [&](const Node& f, long p) {
        if (f.kind == Node::Prod) {
            for (size_t i = 0; i < f.kids.size(); ++i) add(f.kids[i], p * f.pows[i]);
        } else if (f.kind == Node::Atom && f.text == "V_E8^2") {
            add(atom("V_E8", "holomorphic", 6, {0}), 2 * p);
        } else {
            flat.emplace_back(f, p);
        }
    };
    for (size_t i = 0; i < factors.size(); ++i) add(factors[i], powers.empty() ? 1 : powers[i]);
    std::stable_sort(flat.begin(), flat.end(), [](const auto& a, const auto& b) { return key_of(a.first) < key_of(b.first); });
    Node p;
    p.kind = Node::Prod;
    {
        std::map<std::string, long> cf;  // from the factors as given: equal names with different identities stay apart
        for (size_t i = 0; i < factors.size(); ++i) canon_factors(factors[i], powers.empty() ? 1 : powers[i], cf);
        p.cfac.assign(cf.begin(), cf.end());
    }
    for (auto& [f, k] : flat) {
        if (!p.kids.empty() && key_of(p.kids.back()) == key_of(f)) p.pows.back() += k;
        else {
            p.kids.push_back(f);
            p.pows.push_back(k);
        }
    }
    if (p.kids.empty()) throw std::invalid_argument("naming: an empty product");
    if (p.kids.size() == 1 && p.pows[0] == 1) return p.kids[0];
    p.cls = 5;
    return p;
}

// ================================================================ atoms
const std::string LIE = "ABCDEFG";

// an affine atom from a Lie type and level, the Lie type normalised (A1 for B1, C1; B2 for C2; A3 for D3)
struct LieType {
    char X;
    long n;
};
LieType normal_type(char X, long n) {
    if ((X == 'C' || X == 'B') && n == 1) return {'A', 1};
    if (X == 'C' && n == 2) return {'B', 2};
    if (X == 'D' && n == 3) return {'A', 3};
    if (X == 'D' && n < 3) throw std::invalid_argument("naming: the Lie type D" + str(n));
    return {X, n};
}
std::string type_str(LieType t) { return std::string(1, t.X) + str(t.n); }
Node v_e8();
Node affine_atom(LieType t, long k) {
    if (t.X == 'E' && t.n == 8 && k == 1) return v_e8();  // L_1(E8) is the holomorphic V_E8 (doc/voa-names.md, atoms)
    return atom(type_str(t) + "," + str(k), "affine", 0, {static_cast<long>(LIE.find(t.X)), t.n, k});
}
Node minimal_atom(long p, long q, int variant = 0) {  // M(p,q), p > q; variant 0, 1 = _D, 2 = _E6, 3 = _E8
    if (p < q) std::swap(p, q);
    static const char* suffix[] = {"", "_D", "_E6", "_E8"};
    static const char* fams[] = {"minimal", "minimal-D", "minimal-E", "minimal-E"};
    return atom("M(" + str(p) + "," + str(q) + ")" + suffix[variant], fams[variant], 1, {q, variant});
}
Node u1_atom(long N) { return atom("U1(" + str(N) + ")", "lattice", 2, {N, 0}); }
Node u1_plus(long N) {
    Node n = make(Node::Orb, {u1_atom(N)}, "+");
    n.cls = 2;
    n.nums = {N, 1};
    return n;
}
Node pf_atom(long k) {
    if (k == 2) return minimal_atom(4, 3);
    if (k == 3) return minimal_atom(6, 5, 1);
    return atom("PF" + str(k), "parafermion", 3, {0, k});
}
Node v_e8() { return atom("V_E8", "holomorphic", 6, {0}); }
Node v_e8_2() { return atom("V_E8^2", "holomorphic", 6, {1}); }
Node v_d16() { return atom("V_D16+", "holomorphic", 6, {2}); }

// a label as text: integer tuples as their digits (separated by commas when one has two digits), strings as they are
std::string lab_str(const json& x) {
    if (x.is_string()) return x.get<std::string>();
    if (x.is_number_integer()) return str(x.get<long>());
    if (x.is_array()) {
        bool digits = true;
        for (const auto& e : x) digits = digits && e.is_number_integer() && e.get<long>() >= 0 && e.get<long>() <= 9;
        std::string s;
        for (const auto& e : x) s += (digits || s.empty() ? "" : ",") + lab_str(e);
        return s;
    }
    return x.dump();
}
std::string digits(const std::vector<long>& v) { return lab_str(json(v)); }

// ---------------------------------------------------------------- block keys
// The atoms of a block key of charlib (blocks.hpp) and the labels of a block label on each of them (Dynkin labels of the
// atom where the key is a free-fermion or a renamed Lie type).
struct BlockAtoms {
    std::vector<Node> atoms;
    std::function<std::vector<std::string>(const json&)> labels;
};

BlockAtoms block_atoms(const std::string& key0) {
    std::string key;
    for (char ch : key0)
        if (ch != ' ') key += ch;
    auto raw = [](const json& l) { return std::vector<std::string>{lab_str(l)}; };
    std::smatch m;
    static const std::regex aff(R"(([A-G])(\d+),(\d+))"), so(R"(SO\((\d+)\)_1)"), mm(R"(M\((\d+),(\d+)\))"), u1(R"(U1\((\d+)\))"),
        u1p(R"(U1\+\((\d+)\))"), pf(R"(PF(\d+))");
    if (std::regex_match(key, m, aff)) {
        const char X = m[1].str()[0];
        const long n = std::stol(m[2]), k = std::stol(m[3]);
        const LieType t = normal_type(X, n);
        std::function<std::vector<std::string>(const json&)> f = raw;
        if (X == 'C' && n == 2)
            f = [](const json& l) { return std::vector<std::string>{digits({l.at(1).get<long>(), l.at(0).get<long>()})}; };
        if (X == 'D' && n == 3)
            f = [](const json& l) {
                return std::vector<std::string>{digits({l.at(1).get<long>(), l.at(0).get<long>(), l.at(2).get<long>()})};
            };
        return {{affine_atom(t, k)}, f};
    }
    if (std::regex_match(key, m, so)) {
        const long nf = std::stol(m[1]);
        // O, V, S, C as Dynkin labels of the atom
        auto table = [](std::map<std::string, std::vector<std::string>> t) {
            return [t](const json& l) { return t.at(l.get<std::string>()); };
        };
        if (nf == 1) return {{minimal_atom(4, 3)}, table({{"O", {"11"}}, {"V", {"13"}}, {"S", {"12"}}})};
        if (nf == 2) return {{u1_atom(4)}, table({{"O", {"0"}}, {"V", {"2"}}, {"S", {"1"}}, {"C", {"3"}}})};
        if (nf == 3) return {{affine_atom({'A', 1}, 2)}, table({{"O", {"0"}}, {"V", {"2"}}, {"S", {"1"}}})};
        if (nf == 4)
            return {{affine_atom({'A', 1}, 1), affine_atom({'A', 1}, 1)},
                    table({{"O", {"0", "0"}}, {"V", {"1", "1"}}, {"S", {"1", "0"}}, {"C", {"0", "1"}}})};
        if (nf == 6) return {{affine_atom({'A', 3}, 1)}, table({{"O", {"000"}}, {"V", {"010"}}, {"S", {"100"}}, {"C", {"001"}}})};
        const long r = nf / 2;
        std::vector<long> z(static_cast<size_t>(r), 0), v = z, s = z, c = z;
        v[0] = 1;
        s[static_cast<size_t>(r - 1)] = 1;
        if (nf % 2 == 0) c[static_cast<size_t>(r - 2)] = 1;
        std::map<std::string, std::vector<std::string>> t = {{"O", {digits(z)}}, {"V", {digits(v)}}, {"S", {digits(s)}}};
        if (nf % 2 == 0) t["C"] = {digits(c)};
        return {{affine_atom({nf % 2 ? 'B' : 'D', r}, 1)}, table(t)};
    }
    if (key == "Ising") return {{minimal_atom(4, 3)}, raw};
    if (key == "Potts3") return {{minimal_atom(6, 5, 1)}, raw};
    if (key == "TriPotts3") return {{minimal_atom(7, 6, 1)}, raw};
    if (std::regex_match(key, m, mm)) return {{minimal_atom(std::stol(m[1]), std::stol(m[2]))}, raw};
    if (std::regex_match(key, m, u1p)) return {{u1_plus(std::stol(m[1]))}, raw};
    if (std::regex_match(key, m, u1)) return {{u1_atom(std::stol(m[1]))}, raw};
    if (std::regex_match(key, m, pf)) return {{pf_atom(std::stol(m[1]))}, raw};
    throw std::invalid_argument("naming: no atom for the block '" + key0 + "'");
}

Node block_node(const std::string& key) { return product(block_atoms(key).atoms); }

// the Lie types of a block key (for the steps of a commutant); none for blocks that are not affine or lattice
std::vector<std::string> lie_types(const std::string& key) {
    try {
        const BlockAtoms b = block_atoms(key);
        std::vector<std::string> out;
        for (const auto& a : b.atoms) {
            if (a.fam == "affine") out.push_back(a.text.substr(0, a.text.find(',')));
            else if (a.fam == "lattice" && a.text.rfind("U1(", 0) == 0) out.push_back("U1");
        }
        return out;
    } catch (const std::invalid_argument&) {
        return {};
    }
}

// ================================================================ finite abelian groups
// the structure of a finite abelian group from the orders of its elements: "Z2", "Z2xZ4", ... (invariant factors)
std::string group_structure(const std::vector<long>& orders) {
    const long N = static_cast<long>(orders.size());
    if (N <= 1) return "";
    std::vector<std::vector<long>> exps;  // per prime: the exponents of its cyclic factors, largest first
    std::vector<long> primes;
    long rest = N;
    for (long p = 2; p <= rest; ++p) {
        if (rest % p) continue;
        while (rest % p == 0) rest /= p;
        primes.push_back(p);
        std::vector<long> s{0};  // s_k: log_p #{x : x^(p^k) = 1}
        long pk = 1;
        for (int k = 1; k < 64; ++k) {
            pk *= p;
            long cnt = 0;
            for (long o : orders) cnt += pk % o == 0;
            long e = 0;
            for (long x = cnt; x > 1; x /= p) ++e;
            s.push_back(e);
            if (s.back() == s[s.size() - 2]) break;
        }
        std::vector<long> ex;
        for (size_t k = 1; k + 1 < s.size() + 1 && k < s.size(); ++k) {
            const long ge = s[k] - s[k - 1], ge1 = k + 1 < s.size() ? s[k + 1] - s[k] : 0;
            for (long j = 0; j < ge - ge1; ++j) ex.push_back(static_cast<long>(k));
        }
        std::sort(ex.rbegin(), ex.rend());
        exps.push_back(ex);
    }
    size_t nf = 0;
    for (const auto& e : exps) nf = std::max(nf, e.size());
    std::vector<long> d(nf, 1);
    for (size_t i = 0; i < primes.size(); ++i)
        for (size_t j = 0; j < exps[i].size(); ++j)
            for (long t = 0; t < exps[i][j]; ++t) d[j] *= primes[i];
    std::sort(d.begin(), d.end());
    std::string s;
    for (long x : d) s += (s.empty() ? "Z" : "xZ") + str(x);
    return s;
}

// ================================================================ simple-current extensions
// Ex(blocks; G): the blocks on which the current group splits off are factored out (an untouched block is a factor of
// the product), each part with a non-trivial group is an extension named by its group's structure; the discriminator of
// a part lists the spec's generators on its blocks.
Node sce_node(const std::vector<std::string>& keys, const std::vector<json>& gens) {
    const size_t n = keys.size();
    std::vector<BlockAtoms> ba;
    for (const auto& k : keys) ba.push_back(block_atoms(k));
    json vac = json::array();
    for (const auto& k : keys) vac.push_back(block(k).vacuum());
    if (gens.empty()) {
        std::vector<Node> fs;
        for (const auto& b : ba)
            for (const auto& a : b.atoms) fs.push_back(a);
        return product(fs);
    }
    const std::vector<json> G = current_group(keys, gens);
    std::set<std::string> in_G;
    for (const auto& g : G) in_G.insert(g.dump());
    auto proj = [&](const json& g, unsigned long mask) {
        json x = vac;
        for (size_t i = 0; i < n; ++i)
            if (mask >> i & 1UL) x[i] = g[i];
        return x;
    };
    const unsigned long full = n >= 64 ? ~0UL : (1UL << n) - 1;
    std::vector<unsigned long> part(n, full);
    if (n <= 12)
        for (unsigned long mask = 1; mask < full; ++mask) {
            bool splits = true;
            for (const auto& g : G) splits = splits && in_G.count(proj(g, mask).dump());
            if (!splits) continue;
            for (size_t i = 0; i < n; ++i) part[i] &= (mask >> i & 1UL) ? mask : ~mask;
        }
    std::vector<Node> factors;
    std::set<unsigned long> done;
    for (size_t i0 = 0; i0 < n; ++i0) {
        const unsigned long P = part[i0];
        if (!done.insert(P).second) continue;
        std::vector<size_t> idx;
        for (size_t i = 0; i < n; ++i)
            if (P >> i & 1UL) idx.push_back(i);
        // the group on the part
        std::vector<std::string> pk;
        json pv = json::array();
        for (size_t i : idx) {
            pk.push_back(keys[i]);
            pv.push_back(vac[i]);
        }
        auto restrict = [&](const json& g) {
            json x = json::array();
            for (size_t i : idx) x.push_back(g[i]);
            return x;
        };
        std::set<std::string> seen;
        std::vector<json> GP;
        for (const auto& g : G)
            if (seen.insert(restrict(g).dump()).second) GP.push_back(restrict(g));
        // the atoms of the part in factor order, with (block, atom) positions for the discriminator
        std::vector<std::tuple<Node, size_t, size_t>> at;
        for (size_t i : idx)
            for (size_t j = 0; j < ba[i].atoms.size(); ++j) at.emplace_back(ba[i].atoms[j], i, j);
        std::stable_sort(at.begin(), at.end(), [](const auto& a, const auto& b) { return key_of(std::get<0>(a)) < key_of(std::get<0>(b)); });
        std::vector<Node> atoms;
        for (const auto& t : at) atoms.push_back(std::get<0>(t));
        if (GP.size() <= 1) {
            for (auto& a : atoms) factors.push_back(a);
            continue;
        }
        std::vector<long> orders;
        for (const auto& x : GP) {
            json y = x;
            long o = 1;
            while (y != pv) {
                json z = json::array();
                for (size_t q = 0; q < pk.size(); ++q) z.push_back(block(pk[q]).act(x[q], y[q]));
                y = z;
                if (++o > static_cast<long>(GP.size())) throw std::logic_error("naming: an element of the current group has no finite order");
            }
            orders.push_back(o);
        }
        // a minimal model extended by its simple current is its D-type extension (an atom)
        if (atoms.size() == 1 && atoms[0].kind == Node::Atom && atoms[0].fam == "minimal") {
            const std::string& t = atoms[0].text;  // M(p,q)
            factors.push_back(minimal_atom(std::stol(t.substr(2)), std::stol(t.substr(t.find(',') + 1)), 1));
            continue;
        }
        std::string disc;
        for (const auto& g : gens) {
            if (restrict(g) == pv) continue;
            std::string s;
            for (const auto& [a, i, j] : at) s += (s.empty() ? "" : "|") + ba[i].labels(g[i])[j];
            disc += (disc.empty() ? "(" : ",(") + s + ")";
        }
        factors.push_back(make(Node::Ext, {product(atoms)}, group_structure(orders), disc));
    }
    return product(factors);
}

// ================================================================ lattices
using IMat = std::vector<std::vector<long>>;

// Gauss-Jordan rank over Q
size_t qrank(std::vector<std::vector<Fmpq>> M) {
    size_t r = 0;
    const size_t cols = M.empty() ? 0 : M[0].size();
    for (size_t c = 0; c < cols && r < M.size(); ++c) {
        size_t p = r;
        while (p < M.size() && M[p][c] == Fmpq(0)) ++p;
        if (p == M.size()) continue;
        std::swap(M[p], M[r]);
        for (size_t i = 0; i < M.size(); ++i) {
            if (i == r || M[i][c] == Fmpq(0)) continue;
            const Fmpq f = M[i][c] / M[r][c];
            for (size_t j = c; j < cols; ++j) M[i][j] = M[i][j] - f * M[r][j];
        }
        ++r;
    }
    return r;
}

std::vector<std::vector<Fmpq>> qinv(const std::vector<std::vector<Fmpq>>& A) {
    const size_t n = A.size();
    std::vector<std::vector<Fmpq>> M(n, std::vector<Fmpq>(2 * n));
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) M[i][j] = A[i][j];
        M[i][n + i] = Fmpq(1);
    }
    for (size_t c = 0; c < n; ++c) {
        size_t p = c;
        while (p < n && M[p][c] == Fmpq(0)) ++p;
        if (p == n) throw std::logic_error("naming: a singular Cartan matrix");
        std::swap(M[p], M[c]);
        const Fmpq inv = Fmpq(1) / M[c][c];
        for (auto& x : M[c]) x = x * inv;
        for (size_t i = 0; i < n; ++i) {
            if (i == c || M[i][c] == Fmpq(0)) continue;
            const Fmpq f = M[i][c];
            for (size_t j = 0; j < 2 * n; ++j) M[i][j] = M[i][j] - f * M[c][j];
        }
    }
    std::vector<std::vector<Fmpq>> out(n, std::vector<Fmpq>(n));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) out[i][j] = M[i][n + j];
    return out;
}

Fmpq frac(const Fmpq& x) {
    fmpq_t fl;
    fmpq_init(fl);
    fmpz_fdiv_q(fmpq_numref(fl), fmpq_numref(x.get()), fmpq_denref(x.get()));
    const Fmpq f(fl);
    fmpq_clear(fl);
    return x - f;
}

// an irreducible root system of a lattice: its simple roots in Bourbaki order (as integer vectors in the lattice basis)
struct Component {
    char X;
    long n;
    std::vector<std::vector<long>> simple;
};

// The Dynkin diagram of simple roots `s` (adjacency by the Cartan matrix C) in Bourbaki order; ADE only.
Component bourbaki(const std::vector<std::vector<long>>& s, const IMat& C, size_t nroots) {
    const size_t m = s.size();
    std::vector<std::vector<size_t>> adj(m);
    for (size_t i = 0; i < m; ++i)
        for (size_t j = 0; j < m; ++j)
            if (i != j && C[i][j] != 0) adj[i].push_back(j);
    auto walk = [&](size_t from, size_t prev) {  // the chain from `from` away from `prev`, to a leaf
        std::vector<size_t> out{from};
        size_t cur = from, p = prev;
        for (;;) {
            size_t nx = m;
            for (size_t j : adj[cur])
                if (j != p) {
                    nx = j;
                    break;
                }
            if (nx == m) break;
            out.push_back(nx);
            p = cur;
            cur = nx;
        }
        return out;
    };
    Component c{'A', static_cast<long>(m), {}};
    size_t branch = m;
    for (size_t i = 0; i < m; ++i)
        if (adj[i].size() == 3) branch = i;
    std::vector<size_t> order;
    if (branch == m) {  // A_m
        size_t end = 0;
        for (size_t i = 0; i < m; ++i)
            if (adj[i].size() <= 1) {
                end = i;
                break;
            }
        order = walk(end, m);
        if (nroots != m * (m + 1)) throw std::logic_error("naming: a root system that is not of type A");
    } else {
        std::vector<std::vector<size_t>> arms;  // from the branch node outwards
        for (size_t j : adj[branch]) arms.push_back(walk(j, branch));
        std::sort(arms.begin(), arms.end(), [](const auto& a, const auto& b) { return a.size() < b.size(); });
        const size_t a0 = arms[0].size(), a1 = arms[1].size(), a2 = arms[2].size();
        if (a0 == 1 && a1 == 1) {  // D_m: alpha_1 .. alpha_{m-2} the long arm and the branch, alpha_{m-1}, alpha_m the two leaves
            c.X = 'D';
            for (auto it = arms[2].rbegin(); it != arms[2].rend(); ++it) order.push_back(*it);
            order.push_back(branch);
            order.push_back(arms[0][0]);
            order.push_back(arms[1][0]);
        } else if (a0 == 1 && a1 == 2 && a2 >= 2 && a2 <= 4) {  // E_m: alpha_1 alpha_3 alpha_4 alpha_5 ..., alpha_2 the short arm
            c.X = 'E';
            order = {arms[1][1], arms[0][0], arms[1][0], branch};
            for (size_t j : arms[2]) order.push_back(j);
        } else {
            throw std::logic_error("naming: an unknown Dynkin diagram");
        }
    }
    for (size_t i : order) c.simple.push_back(s[i]);
    return c;
}

std::vector<long> mul(const IMat& G, const std::vector<long>& x) {
    std::vector<long> y(G.size(), 0);
    for (size_t i = 0; i < G.size(); ++i)
        for (size_t j = 0; j < G.size(); ++j) y[i] += G[i][j] * x[j];
    return y;
}
long ip(const IMat& G, const std::vector<long>& x, const std::vector<long>& y) {
    const auto gy = mul(G, y);
    long s = 0;
    for (size_t i = 0; i < x.size(); ++i) s += x[i] * gy[i];
    return s;
}

// the lattice VOA of an even lattice given by its Gram matrix: a product of level-one affine VOAs (a root lattice), V_D16+,
// V_(R)[glue] (a root lattice R of full rank with glue), else V_[[gram]]
Node lattice_node(const IMat& gram) {
    const size_t r = gram.size();
    auto by_gram = [&] {
        std::string s = "V_[";
        for (size_t i = 0; i < r; ++i) {
            s += (i ? ",[" : "[");
            for (size_t j = 0; j < r; ++j) s += (j ? "," : "") + str(gram[i][j]);
            s += "]";
        }
        return atom(s + "]", "lattice", 4);
    };
    // the roots
    native::ShiftedLattice L;
    L.r = static_cast<int>(r);
    for (size_t i = 0; i < r; ++i)
        for (size_t j = 0; j < r; ++j) L.G.push_back(gram[i][j]);
    L.A.assign(r, 0);
    L.B.assign(r, 1);
    std::vector<std::vector<long>> roots;
    native::enumerate(L, 2, [&](const std::vector<int64_t>& pt, auto q) {
        if (q == 2) roots.emplace_back(pt.begin(), pt.end());
    });
    if (roots.empty()) return by_gram();
    {
        std::vector<std::vector<Fmpq>> M;
        for (const auto& x : roots) {
            std::vector<Fmpq> row;
            for (long v : x) row.emplace_back(v);
            M.push_back(row);
        }
        if (qrank(M) < r) return by_gram();
    }
    // components (roots joined by a non-zero inner product), positive roots (first non-zero coordinate > 0), simple roots
    const size_t R = roots.size();
    std::vector<size_t> comp(R);
    std::iota(comp.begin(), comp.end(), 0);
    std::function<size_t(size_t)> find = [&](size_t x) { return comp[x] == x ? x : comp[x] = find(comp[x]); };
    for (size_t i = 0; i < R; ++i)
        for (size_t j = i + 1; j < R; ++j)
            if (ip(gram, roots[i], roots[j]) != 0) comp[find(i)] = find(j);
    auto positive = [](const std::vector<long>& x) {
        for (long v : x)
            if (v) return v > 0;
        return false;
    };
    std::map<size_t, std::vector<std::vector<long>>> pos;
    std::map<size_t, size_t> count;
    for (size_t i = 0; i < R; ++i) {
        ++count[find(i)];
        if (positive(roots[i])) pos[find(i)].push_back(roots[i]);
    }
    std::vector<Component> comps;
    for (auto& [k, P] : pos) {
        std::set<std::vector<long>> Ps(P.begin(), P.end());
        std::vector<std::vector<long>> simple;
        for (const auto& a : P) {
            bool decomposable = false;
            for (const auto& b : P) {
                std::vector<long> d(r);
                for (size_t q = 0; q < r; ++q) d[q] = a[q] - b[q];
                decomposable = decomposable || Ps.count(d);
            }
            if (!decomposable) simple.push_back(a);
        }
        IMat C(simple.size(), std::vector<long>(simple.size()));
        for (size_t i = 0; i < simple.size(); ++i)
            for (size_t j = 0; j < simple.size(); ++j) C[i][j] = ip(gram, simple[i], simple[j]);
        comps.push_back(bourbaki(simple, C, count[k]));
    }
    std::stable_sort(comps.begin(), comps.end(), [](const Component& a, const Component& b) {
        return std::make_pair(LIE.find(a.X), a.n) < std::make_pair(LIE.find(b.X), b.n);
    });
    // the class of every basis vector of L on every component (it generates L/R)
    auto classes_of = [&](const std::vector<long>& v) {
        std::vector<std::string> out;
        for (const auto& c : comps) {
            const size_t m = c.simple.size();
            std::vector<long> lam(m);
            for (size_t j = 0; j < m; ++j) lam[j] = ip(gram, c.simple[j], v);
            if (c.X == 'A') {
                long t = 0;
                for (size_t j = 0; j < m; ++j) t += static_cast<long>(j + 1) * lam[j];
                const long M1 = static_cast<long>(m) + 1;
                out.push_back(str(((t % M1) + M1) % M1));
                continue;
            }
            std::vector<std::vector<Fmpq>> C(m, std::vector<Fmpq>(m));
            for (size_t i = 0; i < m; ++i)
                for (size_t j = 0; j < m; ++j) C[i][j] = Fmpq(ip(gram, c.simple[i], c.simple[j]));
            const auto Ci = qinv(C);
            std::vector<Fmpq> co(m);
            for (size_t i = 0; i < m; ++i) {
                Fmpq s(0);
                for (size_t j = 0; j < m; ++j) s = s + Ci[i][j] * Fmpq(lam[j]);
                co[i] = frac(s);
            }
            if (c.X == 'D') {
                const Fmpq a = co[m - 2], b = co[m - 1], nn(static_cast<long>(m));
                auto eq = [](const Fmpq& x, const Fmpq& y) { return frac(x - y) == Fmpq(0); };
                if (eq(a, Fmpq(0)) && eq(b, Fmpq(0))) out.push_back("0");
                else if (eq(a, Fmpq(1, 2)) && eq(b, Fmpq(1, 2))) out.push_back("v");
                else if (eq(a, (nn - Fmpq(2)) / Fmpq(4)) && eq(b, nn / Fmpq(4))) out.push_back("s");
                else out.push_back("c");
            } else if (c.n == 6) {
                out.push_back(co[0] == Fmpq(0) ? "0" : co[0] == Fmpq(1, 3) ? "1" : "2");
            } else {
                bool z = true;
                for (const auto& x : co) z = z && x == Fmpq(0);
                out.push_back(z ? "0" : "1");
            }
        }
        return out;
    };
    // the glue group as label tuples
    auto add1 = [&](const Component& c, const std::string& a, const std::string& b) -> std::string {
        if (c.X == 'A') return str((std::stol(a) + std::stol(b)) % (c.n + 1));
        if (c.X == 'E') return c.n == 6 ? str((std::stol(a) + std::stol(b)) % 3) : str((std::stol(a) + std::stol(b)) % 2);
        // D_n: odd n Z4 (s 1, v 2, c 3), even n Z2 x Z2 (s + c = v)
        static const std::map<std::string, int> z4 = {{"0", 0}, {"s", 1}, {"v", 2}, {"c", 3}};
        static const char* z4n[] = {"0", "s", "v", "c"};
        if (c.n % 2) return z4n[(z4.at(a) + z4.at(b)) % 4];
        if (a == "0") return b;
        if (b == "0") return a;
        if (a == b) return "0";
        std::set<std::string> t = {"s", "v", "c"};
        t.erase(a);
        t.erase(b);
        return *t.begin();
    };
    auto add = [&](const std::vector<std::string>& x, const std::vector<std::string>& y) {
        std::vector<std::string> z;
        for (size_t i = 0; i < comps.size(); ++i) z.push_back(add1(comps[i], x[i], y[i]));
        return z;
    };
    const std::vector<std::string> zero(comps.size(), "0");
    auto closure = [&](const std::vector<std::vector<std::string>>& gs) {
        std::set<std::vector<std::string>> S{zero};
        std::vector<std::vector<std::string>> fr{zero};
        while (!fr.empty()) {
            std::vector<std::vector<std::string>> nx;
            for (const auto& x : fr)
                for (const auto& g : gs) {
                    auto y = add(x, g);
                    if (S.insert(y).second) nx.push_back(y);
                }
            fr = std::move(nx);
        }
        return S;
    };
    std::vector<std::vector<std::string>> basis_classes;
    for (size_t i = 0; i < r; ++i) {
        std::vector<long> e(r, 0);
        e[i] = 1;
        basis_classes.push_back(classes_of(e));
    }
    const auto code = closure(basis_classes);
    auto type_of = [](const Component& c) { return std::string(1, c.X) + str(c.n); };
    if (code.size() == 1) {  // a root lattice: level-one affine VOAs, V_E8 for E8
        std::vector<Node> fs;
        for (const auto& c : comps) fs.push_back(c.X == 'E' && c.n == 8 ? v_e8() : affine_atom({c.X, c.n}, 1));
        return product(fs);
    }
    if (comps.size() == 1 && comps[0].X == 'D' && comps[0].n == 16 && code.size() == 2) return v_d16();
    // canonical form: the least sorted code over the diagram automorphisms of the components and the permutations of
    // equal components
    auto lab_key = [](const std::string& s) { return s == "s" ? 1 : s == "v" ? 2 : s == "c" ? 3 : std::stoi(s); };
    auto code_key = [&](const std::set<std::vector<std::string>>& S) {
        std::vector<std::vector<int>> v;
        for (const auto& x : S) {
            std::vector<int> k;
            for (const auto& l : x) k.push_back(lab_key(l));
            v.push_back(k);
        }
        std::sort(v.begin(), v.end());
        return v;
    };
    std::vector<std::vector<std::function<std::string(const std::string&)>>> auts(comps.size());
    for (size_t i = 0; i < comps.size(); ++i) {
        const Component& c = comps[i];
        auts[i].push_back([](const std::string& s) { return s; });
        if (c.X == 'A' && c.n > 1) auts[i].push_back([n1 = c.n + 1](const std::string& s) { return str((n1 - std::stol(s)) % n1); });
        if (c.X == 'E' && c.n == 6) auts[i].push_back([](const std::string& s) { return s == "1" ? std::string("2") : s == "2" ? std::string("1") : s; });
        if (c.X == 'D') {
            std::vector<std::vector<std::string>> perms = {{"s", "v", "c"}};
            if (c.n == 4) perms = {{"s", "v", "c"}, {"s", "c", "v"}, {"v", "s", "c"}, {"v", "c", "s"}, {"c", "s", "v"}, {"c", "v", "s"}};
            else perms.push_back({"c", "v", "s"});
            auts[i].clear();
            for (const auto& p : perms)
                auts[i].push_back([p](const std::string& s) {
                    return s == "s" ? p[0] : s == "v" ? p[1] : s == "c" ? p[2] : s;
                });
        }
    }
    std::vector<size_t> perm(comps.size());
    std::iota(perm.begin(), perm.end(), 0);
    std::set<std::vector<std::string>> best = code;
    auto best_key = code_key(code);
    long tried = 0;
    do {
        bool ok = true;  // permute only equal components
        for (size_t i = 0; i < perm.size(); ++i) ok = ok && type_of(comps[perm[i]]) == type_of(comps[i]);
        if (!ok) continue;
        std::vector<size_t> choice(comps.size(), 0);
        for (;;) {
            if (++tried > 200000) break;
            std::set<std::vector<std::string>> S;
            for (const auto& x : code) {
                std::vector<std::string> y(comps.size());
                for (size_t i = 0; i < comps.size(); ++i) y[i] = auts[i][choice[i]](x[perm[i]]);
                S.insert(y);
            }
            const auto k = code_key(S);
            if (k < best_key) {
                best_key = k;
                best = S;
            }
            size_t q = 0;
            while (q < choice.size() && ++choice[q] == auts[q].size()) choice[q++] = 0;
            if (q == choice.size()) break;
        }
    } while (tried <= 200000 && std::next_permutation(perm.begin(), perm.end()));
    // generators: greedily the least code words not yet generated
    std::vector<std::vector<std::string>> words(best.begin(), best.end());
    std::sort(words.begin(), words.end(), [&](const auto& a, const auto& b) {
        std::vector<int> ka, kb;
        for (const auto& l : a) ka.push_back(lab_key(l));
        for (const auto& l : b) kb.push_back(lab_key(l));
        return ka < kb;
    });
    std::vector<std::vector<std::string>> gens;
    std::set<std::vector<std::string>> span{zero};
    for (const auto& w : words) {
        if (span.count(w)) continue;
        gens.push_back(w);
        span = closure(gens);
        if (span.size() == best.size()) break;
    }
    std::string s = "V_(";
    for (size_t i = 0; i < comps.size(); ++i) s += (i ? " " : "") + type_of(comps[i]);
    s += ")[";
    for (size_t g = 0; g < gens.size(); ++g) {
        s += g ? ", " : "";
        for (size_t i = 0; i < gens[g].size(); ++i) s += (i ? " " : "") + gens[g][i];
    }
    return atom(s + "]", "lattice", 4);
}

// ================================================================ fixed points of inner automorphisms
// the type of the subalgebra of g fixed by exp(2 pi i h): roots with (h, alpha) integral, plus the Cartan algebra
std::string fixed_type(const std::vector<std::string>& keys, const json& h) {
    std::vector<std::pair<LieType, long>> simple_parts;  // (type, rank)
    long abelian = 0;
    static const std::regex aff(R"(([A-G])(\d+),(\d+))");
    for (const auto& key : keys) {
        std::smatch m;
        if (!std::regex_match(key, m, aff)) continue;
        const std::string g = m[1].str() + m[2].str();
        const RootData& rd = root_data(g);
        std::vector<long> lab(static_cast<size_t>(rd.rank), 0);
        long ord = 1;
        if (h.contains(key)) {
            lab = h.at(key).at(0).get<std::vector<long>>();
            ord = h.at(key).at(1).get<long>();
        }
        std::vector<std::vector<long>> F;
        for (const auto& a : rd.pos_roots) {
            long v = 0;
            for (size_t j = 0; j < a.size(); ++j) v += a[j] * lab[j];
            if (v % ord == 0) F.push_back(a);
        }
        std::set<std::vector<long>> Fs(F.begin(), F.end());
        std::vector<std::vector<long>> S;
        for (const auto& a : F) {
            bool dec = false;
            for (const auto& b : F) {
                std::vector<long> d(a.size());
                for (size_t q = 0; q < a.size(); ++q) d[q] = a[q] - b[q];
                dec = dec || Fs.count(d);
            }
            if (!dec) S.push_back(a);
        }
        auto inner = [&](const std::vector<long>& x, const std::vector<long>& y) {
            Fmpq s(0);
            for (size_t i = 0; i < x.size(); ++i)
                for (size_t j = 0; j < y.size(); ++j) s = s + Fmpq(x[i] * y[j]) * rd.gram[i][j];
            return s;
        };
        // components of S
        const size_t ns = S.size();
        std::vector<size_t> comp(ns);
        std::iota(comp.begin(), comp.end(), 0);
        std::function<size_t(size_t)> find = [&](size_t x) { return comp[x] == x ? x : comp[x] = find(comp[x]); };
        for (size_t i = 0; i < ns; ++i)
            for (size_t j = i + 1; j < ns; ++j)
                if (inner(S[i], S[j]) != Fmpq(0)) comp[find(i)] = find(j);
        std::map<size_t, std::vector<size_t>> cs;
        for (size_t i = 0; i < ns; ++i) cs[find(i)].push_back(i);
        long used = 0;
        for (const auto& [k, idx] : cs) {
            const long n = static_cast<long>(idx.size());
            used += n;
            std::vector<Fmpq> norms;
            for (size_t i : idx) norms.push_back(inner(S[i], S[i]));
            const Fmpq mx = *std::max_element(norms.begin(), norms.end(), [](const Fmpq& a, const Fmpq& b) { return a < b; });
            long nshort = 0;
            for (const auto& x : norms) nshort += x < mx;
            std::vector<long> deg(idx.size(), 0);
            long triple = 0;
            for (size_t a = 0; a < idx.size(); ++a)
                for (size_t b = 0; b < idx.size(); ++b)
                    if (a != b && inner(S[idx[a]], S[idx[b]]) != Fmpq(0)) {
                        ++deg[a];
                        const Fmpq x = inner(S[idx[a]], S[idx[b]]);
                        if (x * x * Fmpq(4) == Fmpq(3) * norms[a] * norms[b]) triple = 1;
                    }
            char X = 'A';
            if (nshort == 0) {
                // A_n without a branch node; D_n has two leaves at its branch node, E_n one
                for (size_t q = 0; q < idx.size(); ++q) {
                    if (deg[q] != 3) continue;
                    long leaves = 0;
                    for (size_t b = 0; b < idx.size(); ++b)
                        if (b != q && deg[b] == 1 && inner(S[idx[q]], S[idx[b]]) != Fmpq(0)) ++leaves;
                    X = leaves >= 2 ? 'D' : 'E';
                }
            } else if (triple) {
                X = 'G';
            } else if (n == 4 && nshort == 2) {
                X = 'F';
            } else {
                X = nshort == 1 ? 'B' : 'C';
            }
            simple_parts.push_back({normal_type(X, n), n});
        }
        abelian += rd.rank - used;
    }
    std::sort(simple_parts.begin(), simple_parts.end(), [](const auto& a, const auto& b) {
        return std::make_pair(LIE.find(a.first.X), a.first.n) < std::make_pair(LIE.find(b.first.X), b.first.n);
    });
    std::string s;
    for (const auto& [t, n] : simple_parts) s += (s.empty() ? "" : " x ") + type_str(t);
    if (abelian) s += (s.empty() ? "" : " x ") + std::string("U1") + (abelian > 1 ? "^" + str(abelian) : "");
    return s.empty() ? "0" : s;
}

// ================================================================ ambient VOAs
Node schellekens_node(const std::string& v1) {
    const auto& L = schellekens_list();
    const auto it = std::find(L.begin(), L.end(), v1);
    if (it == L.end()) throw std::invalid_argument("naming: '" + v1 + "' is not on Schellekens' list");
    const long i = static_cast<long>(it - L.begin());
    if (i == 0) return atom("V^natural", "holomorphic", 6, {3});
    if (i == 1) return atom("V_Leech", "holomorphic", 6, {4});
    std::string s;
    static const std::regex f(R"(([A-G])(\d+),(\d+)(\^\d+)?)");
    size_t pos = 0;
    while (pos < v1.size()) {
        size_t e = v1.find(' ', pos);
        if (e == std::string::npos) e = v1.size();
        const std::string tok = v1.substr(pos, e - pos);
        pos = e + 1;
        std::smatch m;
        if (!std::regex_match(tok, m, f)) throw std::invalid_argument("naming: cannot read the V_1 factor '" + tok + "'");
        const LieType t = normal_type(m[1].str()[0], std::stol(m[2]));
        s += (s.empty() ? "" : " ") + type_str(t) + "," + m[3].str() + m[4].str();
    }
    return atom("V(" + s + ")", "holomorphic", 6, {5, i});
}

Node ambient_node(const std::string& a) {
    if (a == "E8") return v_e8();
    if (a == "E8^2") return v_e8_2();
    if (a == "D16+") return v_d16();
    static const std::map<std::string, std::string> v1 = {
        {"E8^3", "E8,1^3"},          {"D10E7^2", "D10,1 E7,1^2"}, {"A15D9", "A15,1 D9,1"}, {"D8^3", "D8,1^3"},
        {"A11D7E6", "A11,1 D7,1 E6,1"}, {"E6^4", "E6,1^4"},     {"D12^2", "D12,1^2"},    {"D6^4", "D6,1^4"}};
    if (const auto it = v1.find(a); it != v1.end()) return schellekens_node(it->second);
    if (a == "No.62xE8") return product({ambient_node("No.62"), v_e8()});
    if (a.rfind("No.", 0) == 0) return schellekens_node(schellekens_list().at(static_cast<size_t>(std::stol(a.substr(3)))));
    throw std::invalid_argument("naming: unknown ambient '" + a + "'");
}

// ================================================================ commutants
std::string step_text(const std::vector<std::string>& parents, const std::vector<std::string>& children) {
    std::string p, c;
    for (const auto& k : parents)
        for (const auto& t : lie_types(k)) p += (p.empty() ? "" : " ") + t;
    for (const auto& k : children)
        for (const auto& t : lie_types(k)) c += (c.empty() ? "" : " ") + t;
    return p + ">" + c;
}

// the slots of an ambient after the steps (name -> block key), and the text of the steps (the discriminator)
std::pair<std::map<std::string, std::string>, std::string> run_steps(const std::string& amb, const json& steps) {
    std::map<std::string, std::string> slot;
    for (const auto& s : ambient_slots(amb)) slot[s.first] = s.second;
    std::string text;
    for (const auto& st : steps) {
        std::vector<std::string> parents, children;
        for (const auto& nm : st.at(1)) {
            const auto it = slot.find(nm.get<std::string>());
            if (it == slot.end()) throw std::invalid_argument("naming: no slot " + nm.get<std::string>());
            parents.push_back(it->second);
            slot.erase(it);
        }
        const json& rule = st.at(0);
        if (rule.is_string()) children = rule_children(rule.get<std::string>());
        else if (rule.contains("solve")) children = rule.at("solve").at("children").get<std::vector<std::string>>();
        else if (rule.contains("diagonal")) {
            const auto a = rule.at("diagonal").at(0).get<std::string>(), b = rule.at("diagonal").at(1).get<std::string>();
            const long ka = std::stol(a.substr(a.find(',') + 1)), kb = std::stol(b.substr(b.find(',') + 1));
            children = {a.substr(0, a.find(',')) + "," + str(ka + kb), "W(" + a + ";" + b + ")"};
        } else throw std::invalid_argument("naming: unknown step " + rule.dump());
        const auto names = st.at(2).get<std::vector<std::string>>();
        for (size_t i = 0; i < names.size() && i < children.size(); ++i) slot[names[i]] = children[i];
        text += (text.empty() ? "" : ", ") + step_text(parents, children);
    }
    return {slot, text};
}

// The frame shape of an automorphism g of finite order of a lattice (integer matrix): det(x - g) = prod_d (x^d - 1)^a_d,
// written "1^-1 2^4" (d^a, a = 1 left out), from tr(g^j) = sum_{d | j} d a_d by Moebius inversion.
std::string frame_shape(const IMat& g) {
    const size_t r = g.size();
    IMat id(r, std::vector<long>(r, 0));
    for (size_t i = 0; i < r; ++i) id[i][i] = 1;
    auto mm = [&](const IMat& a, const IMat& b) {
        IMat c(r, std::vector<long>(r, 0));
        for (size_t i = 0; i < r; ++i)
            for (size_t k = 0; k < r; ++k)
                for (size_t j = 0; j < r; ++j) c[i][j] += a[i][k] * b[k][j];
        return c;
    };
    std::vector<long> tr{0};
    IMat p = g;
    long N = 0;
    for (long j = 1; j <= 1000; ++j) {
        long t = 0;
        for (size_t i = 0; i < r; ++i) t += p[i][i];
        tr.push_back(t);
        if (p == id) {
            N = j;
            break;
        }
        p = mm(p, g);
    }
    if (!N) throw std::invalid_argument("naming: a lattice automorphism of infinite order");
    auto mu = [](long n) {
        int k = 0;
        for (long q = 2; q * q <= n; ++q)
            if (n % q == 0) {
                n /= q;
                if (n % q == 0) return 0;
                ++k;
            }
        if (n > 1) ++k;
        return k % 2 ? -1 : 1;
    };
    std::string out;
    for (long d = 1; d <= N; ++d) {
        if (N % d) continue;
        long da = 0;
        for (long j = 1; j <= d; ++j)
            if (d % j == 0) da += mu(d / j) * tr[static_cast<size_t>(j)];
        if (da % d) throw std::logic_error("naming: no frame shape");
        const long a = da / d;
        if (a) out += (out.empty() ? "" : " ") + str(d) + (a == 1 ? "" : "^" + str(a));
    }
    return out;
}

// a lifted lattice automorphism as a discriminator: its frame shape, then its shift if it has one
std::string lift_text(const json& r, const char* mat, const char* shift) {
    std::string s = frame_shape(r.at(mat).get<IMat>()), v;
    bool nonzero = false;
    if (r.contains(shift) && r.at(shift).is_array())
        for (const auto& b : r.at(shift)) {
            const Fmpq x = b.is_string() ? Fmpq(b.get<std::string>().empty() ? std::string("0") : b.get<std::string>()) : Fmpq(b.get<long>());
            nonzero = nonzero || !(x == Fmpq(0));
            v += (v.empty() ? "" : ",") + x.str();
        }
    return nonzero ? s + " (" + v + ")" : s;
}

std::vector<json> label_tuples(const json& gens) {
    std::vector<json> out;
    if (gens.is_array())
        for (const auto& g : gens) out.push_back(g);
    return out;
}

// the block key of an embedded simple factor {series, n, level}
std::string factor_key(const json& f) {
    const std::string s = f.at("series").get<std::string>();
    return (f.at("n").is_null() ? s : s + str(f.at("n").get<long>())) + "," + str(f.at("level").get<long>());
}

// the Dynkin indices of the simple factors in the two copies of E8 (an e16_commutant's discriminator)
std::string e16_indices(const json& factors) {
    const auto G = branch::e8_gram();
    std::string out;
    for (const auto& f : factors) {
        const std::string key = factor_key(f);
        const std::string g = key.substr(0, key.find(','));
        const RootData& rd = root_data(g);
        size_t i = 0;
        while (i < static_cast<size_t>(rd.rank) && !(rd.gram[i][i] == Fmpq(2))) ++i;
        const json& cr = f.at("coroots").at(i);
        std::string idx;
        for (int half = 0; half < 2; ++half) {
            std::vector<Fmpq> x;
            for (size_t q = 0; q < 8; ++q) {
                const json& v = cr.at(static_cast<size_t>(8 * half) + q);
                x.push_back(v.is_string() ? Fmpq(v.get<std::string>()) : Fmpq(v.get<long>()));
            }
            Fmpq s(0);
            for (size_t a = 0; a < 8; ++a)
                for (size_t b = 0; b < 8; ++b) s = s + x[a] * Fmpq(G[a][b]) * x[b];
            idx += (half ? "+" : "") + (s / Fmpq(2)).str();
        }
        out += (out.empty() ? "" : ", ") + type_str(normal_type(g[0], std::stol(g.substr(1)))) + " " + idx;
    }
    return out;
}

// ================================================================ specs
Node from_spec(const json& s);

const json& model_table() {
    static const json t = [] {
        json by = json::object();
        const json all = json::parse(data::catalogue_models);  // a local: the loop must not run over a temporary
        for (const auto& m : all.at("models")) by[m.at("name").get<std::string>()] = m;
        return by;
    }();
    return t;
}

Node explicit_node(const json& blocks, const json& modules) {
    if (blocks.size() == 1 && blocks[0].is_string()) {
        const std::string key = blocks[0].get<std::string>();
        // the block itself: every module one label of the block, each label once
        std::set<std::string> labs;
        bool single = true;
        for (const auto& m : modules) {
            single = single && m.size() == 1 && m[0].at(1) == 1 && m[0].at(0).size() == 1;
            if (single) labs.insert(m[0].at(0).at(0).dump());
        }
        if (single) {
            std::set<std::string> all;
            for (const auto& l : block(key).labels()) all.insert(l.dump());
            if (all == labs && labs.size() == modules.size()) return block_node(key);
        }
        // the E6 / E8 extensions of a minimal model
        static const std::regex mm(R"(M\((\d+),(\d+)\))");
        std::smatch m;
        if (std::regex_match(key, m, mm)) {
            const long p = std::stol(m[1]), q = std::stol(m[2]);
            const json e = minimal_e_extension(p, q);
            if (!e.is_null() && canonical_spec(e) == canonical_spec({{"kind", "explicit"}, {"blocks", blocks}, {"modules", modules}}))
                return minimal_atom(p, q, p >= 30 ? 3 : 2);
        }
    }
    std::vector<Node> fs;
    static const json refs = json::parse(data::ledger_refs).at("refs");
    for (const auto& b : blocks) {
        if (b.is_string()) fs.push_back(block_node(b.get<std::string>()));
        else if (b.is_object() && b.value("kind", std::string()) == "ref") fs.push_back(from_spec(refs.at(b.at("table").get<std::string>()).at("spec")));
        else throw std::invalid_argument("naming: an explicit block " + b.dump());
    }
    return with_ident(make(Node::Ext, {product(fs)}), {{"blocks", blocks}, {"modules", modules}});
}

Node manual_node(const json& spec) {
    static const json recipes = json::parse(data::manual_recipes).at("recipes");
    const std::string id = spec_id(spec);
    if (!recipes.contains(id)) throw std::invalid_argument("naming: no recipe for the manual theory " + spec.value("theory", std::string("?")));
    return from_spec(recipes.at(id).at("lowered"));
}

Node from_recipe(const json& r) {
    const std::string k = r.at("kind").get<std::string>();
    auto gram = [&] { return r.at("gram").get<IMat>(); };
    if (k == "sce") return sce_node(r.at("blocks").get<std::vector<std::string>>(), label_tuples(r.value("generators", json::array())));
    if (k == "product") {
        std::vector<Node> fs;
        for (const auto& f : r.at("factors")) fs.push_back(from_recipe(f));
        return product(fs);
    }
    if (k == "explicit") return explicit_node(r.at("blocks"), r.at("modules"));
    if (k == "lattice") return lattice_node(gram());
    if (k == "vl_plus") return make(Node::Orb, {lattice_node(gram())}, "+");
    if (k == "lattice_orbifold") {
        const IMat g0 = r.at("g0").get<IMat>();
        bool minus = true, shift = false;
        for (size_t i = 0; i < g0.size(); ++i)
            for (size_t j = 0; j < g0.size(); ++j) minus = minus && g0[i][j] == (i == j ? -1 : 0);
        if (r.contains("beta"))
            for (const auto& b : r.at("beta")) shift = shift || !(b.is_string() ? Fmpq(b.get<std::string>().empty() ? "0" : b.get<std::string>()) == Fmpq(0) : b.get<long>() == 0);
        return with_ident(make(Node::Orb, {lattice_node(gram())}, minus && !shift ? "+" : "Z2", lift_text(r, "g0", "beta")), r);
    }
    if (k == "lattice_s3")
        return with_ident(make(Node::Orb, {lattice_node(gram())}, "S3", lift_text(r, "sigma", "beta_sigma") + ", " + lift_text(r, "tau", "beta_tau")), r);
    if (k == "e8_s3")
        return with_ident(make(Node::Orb, {v_e8()}, "S3", r.at("sigma").get<std::string>() + "," + r.at("tau").get<std::string>()), r);
    if (k == "haagerup") return atom("V_Haagerup", "exotic", 4);
    if (k == "e8_commutant") {
        std::vector<std::string> keys;
        for (const auto& f : r.at("factors")) keys.push_back(factor_key(f));
        std::vector<json> gens;
        if (r.contains("currents"))
            for (const auto& c : r.at("currents")) {
                json g = json::array();
                for (const auto& x : c) g.push_back(x.is_number() ? json::array({x}) : x);
                gens.push_back(g);
            }
        return with_ident(make(Node::Com, {sce_node(keys, gens), v_e8()}), r);
    }
    if (k == "coset") {
        const std::string amb = r.at("ambient").get<std::string>();
        const auto [slot, text] = run_steps(amb, r.at("steps"));
        std::vector<std::string> keys;
        for (const auto& nm : r.at("sub")) keys.push_back(slot.at(nm.get<std::string>()));
        return with_ident(make(Node::Com, {sce_node(keys, r.contains("ext") ? label_tuples(r.at("ext")) : std::vector<json>{}), ambient_node(amb)}, "", text), r);
    }
    if (k == "product_manual") {
        const json& m = r.at("manual");
        const std::string src = m.at(0).get<std::string>();
        json ms = {{"kind", "manual"}, {"source", src}, {"c", m.at(2).get<std::string>()}, {"n1", std::stol(m.at(3).get<std::string>())},
                   {"theory", m.at(4).get<std::string>()}};
        if (src == "isolated") {
            ms["id"] = std::stol(m.at(1).get<std::string>());
            ms["family"] = nullptr;
        } else {
            ms["id"] = nullptr;
            ms["family"] = m.at(1).get<std::string>();
        }
        std::vector<Node> fs{manual_node(ms)};
        if (r.contains("blocks"))
            for (const auto& b : r.at("blocks")) fs.push_back(block_node(b.get<std::string>()));
        return product(fs);
    }
    throw std::invalid_argument("naming: no name for the c8 recipe kind '" + k + "'");
}

long lcm_of_orders(const json& h) {
    long N = 1;
    for (auto it = h.begin(); it != h.end(); ++it) N = std::lcm(N, it.value().at(1).get<long>());
    return N;
}

Node from_spec(const json& s) {
    const std::string k = s.at("kind").get<std::string>();
    auto blocks = [&] {
        std::vector<std::string> b;
        for (const auto& x : s.at("blocks")) b.push_back(x.get<std::string>());
        return b;
    };
    auto gens = [&] { return label_tuples(s.value("generators", json::array())); };
    if (k == "affine") {
        const std::string g = s.at("g").get<std::string>();
        return block_node(g + "," + str(s.at("k").get<long>()));
    }
    if (k == "holomorphic") {
        const std::string v1 = s.at("V1").get<std::string>();
        const json& cj = s.at("c");
        const long c = cj.is_string() ? std::stol(cj.get<std::string>()) : cj.get<long>();
        if (c == 8 && v1 == "E8,1") return v_e8();
        if (c == 16 && v1 == "E8,1^2") return v_e8_2();
        if (c == 16 && v1 == "D16,1") return v_d16();
        if (c == 24) return schellekens_node(v1);
        throw std::invalid_argument("naming: a holomorphic VOA of c = " + str(c) + " with V_1 = " + v1);
    }
    if (k == "product") {
        std::vector<Node> fs;
        for (const auto& f : s.at("factors")) fs.push_back(from_spec(f));
        return product(fs);
    }
    if (k == "c8") return from_recipe(s.at("recipe"));
    if (k == "catalogue") {
        std::vector<Node> fs;
        for (const auto& m : s.at("models")) {
            const json& t = model_table().at(m.get<std::string>());
            if (t.contains("leaf") && t.at("leaf").is_string()) fs.push_back(block_node(t.at("leaf").get<std::string>()));
            else if (t.contains("spec") && t.at("spec").is_object()) fs.push_back(from_spec(t.at("spec")));
            else throw std::invalid_argument("naming: the catalogue model " + m.get<std::string>() + " has no construction");
        }
        return product(fs);
    }
    if (k == "manual") return manual_node(s);
    if (k == "explicit") return explicit_node(s.at("blocks"), s.at("modules"));
    // an exotic VOA known by theorem (kind_exotic.cpp): its
    // name is a proper name fixed in its entry, in the grammar with X<G> and Vir(c) (doc/voa-names.md)
    if (k == "exotic") {
        const std::string id = s.at("id").get<std::string>();
        const json& e = exotic_entry(id);
        return with_ident(atom(e.at("name").get<std::string>(), "exotic", 4, {e.at("paper").get<long>()}), canonical_spec(s));
    }
    // The constructions from here on are not determined by their name and discriminator (an embedding, an
    // automorphism, a list of modules): each keeps the identity of its own spec in the canonical form.
    const json self = canonical_spec(s);
    if (k == "e8_commutant") return with_ident(make(Node::Com, {sce_node(blocks(), gens()), v_e8()}), self);
    if (k == "e16_commutant") return with_ident(make(Node::Com, {sce_node(blocks(), gens()), v_e8_2()}, "", e16_indices(s.at("factors"))), self);
    if (k == "d16_commutant") return with_ident(make(Node::Com, {sce_node(blocks(), gens()), v_d16()}), self);
    if (k == "ambient_commutant") {
        const std::string amb = s.at("ambient").get<std::string>();
        return with_ident(make(Node::Com, {sce_node(blocks(), gens()), ambient_node(amb)}, "", run_steps(amb, s.at("steps")).second), self);
    }
    if (k == "orbifold_commutant") {
        const std::string base = s.at("base").get<std::string>();
        const long N = s.at("h").at(1).get<long>();
        std::vector<Node> sub;
        for (const auto& f : s.at("sub")) sub.push_back(block_node(factor_key(f)));
        Node orb = make(Node::Orb, {block_node(base)}, "Z" + str(N), fixed_type({base}, json{{base, s.at("h")}}));
        return with_ident(make(Node::Com, {product(sub), orb}), self);
    }
    if (k == "u1_coset_extension") {
        const Node com = make(Node::Com, {u1_atom(s.at("lattice").get<long>()), block_node(s.at("block").get<std::string>())});
        return with_ident(make(Node::Ext, {com}, "Z" + str(static_cast<long>(s.at("extension").size()))), self);
    }
    if (k == "inner_orbifold") {
        const json& h = s.at("h");
        return with_ident(make(Node::Orb, {sce_node(blocks(), gens())}, "Z" + str(lcm_of_orders(h)), fixed_type(blocks(), h)), self);
    }
    if (k == "so3_orbifold") {
        const std::string g = s.at("group").get<std::string>();
        return with_ident(make(Node::Orb, {sce_node(blocks(), gens())}, g == "K" ? "Z2xZ2" : g), self);
    }
    if (k == "fixed_point_subalgebra") return with_ident(make(Node::Orb, {sce_node(blocks(), gens())}, "Z2"), self);
    if (k == "mirror_extension") {
        const json& e = s.at("extension");
        const json& src = s.at("source");
        Node W;
        const std::string type = src.at("type").get<std::string>();
        if (type == "affine") W = block_node(src.at("big").get<std::string>());
        else if (type == "su2_diagonal") W = sce_node(src.at("blocks").get<std::vector<std::string>>(), label_tuples(src.value("generators", json::array())));
        else throw std::invalid_argument("naming: a mirror extension of source type " + type);
        std::vector<Node> H;
        for (const auto& c : e.at("children")) H.push_back(block_node(c.get<std::string>()));
        const Node C = make(Node::Com, {product(H), W});
        return with_ident(make(Node::Ext, {product({block_node(e.at("parent").get<std::string>()), C})}), self);
    }
    if (k == "sl3_parafermion_extension") {
        const long kk = s.at("k").get<long>();
        long g = kk;
        for (const auto& b : s.at("beta")) g = std::gcd(g, std::labs(b.get<long>()));
        return with_ident(make(Node::Ext, {atom("PF(A2," + str(kk) + ")", "parafermion", 3, {1, 0, 2, kk})}, "Z" + str(kk / g)), self);
    }
    throw std::invalid_argument("naming: no name for the construction kind '" + k + "'");
}

// ================================================================ TeX from the plain name
struct Parsed {
    std::string tex;
    bool sup = false;  // ends in a superscript at the top level
};

std::string group_tex(const std::string& g) {
    if (g == "+") return "+";
    if (g[0] == 'Z') {
        std::string out;
        size_t pos = 0;
        while (pos < g.size()) {
            size_t e = g.find('x', pos);
            if (e == std::string::npos) e = g.size();
            out += (out.empty() ? "" : "\\times") + std::string("\\mathbb{Z}_{") + g.substr(pos + 1, e - pos - 1) + "}";
            pos = e + 1;
        }
        return out;
    }
    return g.substr(0, 1) + "_{" + g.substr(1) + "}";
}

std::string disc_tex(const std::string& d) {
    for (char ch : d)
        if (ch == '\\' || ch == '{' || ch == '}' || ch == '$' || ch == '[' || ch == ']' || ch == '&' || ch == '%' || ch == '#' || ch == '_')
            throw std::invalid_argument("a discriminator with '" + std::string(1, ch) + "'");
    std::string out;
    for (size_t i = 0; i < d.size();) {
        if (d.compare(i, 3, " x ") == 0) {
            out += " \\times ";
            i += 3;
        } else if (d[i] == '>') {
            out += " \\supset ";
            ++i;
        } else if (d.compare(i, 2, ", ") == 0) {
            out += ",\\ ";
            i += 2;
        } else if ((LIE.find(d[i]) != std::string::npos || d[i] == 'U') && (i == 0 || !std::isalnum(static_cast<unsigned char>(d[i - 1]))) &&
                   i + 1 < d.size() && std::isdigit(static_cast<unsigned char>(d[i + 1]))) {
            size_t j = i + 1;
            while (j < d.size() && std::isdigit(static_cast<unsigned char>(d[j]))) ++j;
            if (j < d.size() && std::isalpha(static_cast<unsigned char>(d[j]))) {
                out += d.substr(i, j - i);
            } else {
                out += std::string(1, d[i]) + "_{" + d.substr(i + 1, j - i - 1) + "}";
            }
            i = j;
        } else if (d[i] == '^') {
            size_t j = i + 1;
            if (j < d.size() && d[j] == '-') ++j;
            while (j < d.size() && std::isdigit(static_cast<unsigned char>(d[j]))) ++j;
            out += "^{" + d.substr(i + 1, j - i - 1) + "}";
            i = j;
        } else if (d[i] == ' ') {
            out += "\\ ";
            ++i;
        } else {
            out += d[i++];
        }
    }
    return out;
}

class Parser {
public:
    explicit Parser(const std::string& s) : s_(s) {}
    std::string run() {
        const Parsed p = name();
        if (i_ != s_.size()) throw std::invalid_argument("trailing text");
        return p.tex;
    }

private:
    const std::string& s_;
    size_t i_ = 0;
    int gen_ = 0;  // inside X<G>: a bare U1 is a Heisenberg current, "n Y" is n copies of Y

    bool at(const char* lit) const { return s_.compare(i_, std::char_traits<char>::length(lit), lit) == 0; }
    void expect(const char* lit) {
        if (!at(lit)) throw std::invalid_argument(std::string("expected '") + lit + "'");
        i_ += std::char_traits<char>::length(lit);
    }
    bool match(const std::regex& re, std::smatch& m) {
        const auto b = s_.begin() + static_cast<std::ptrdiff_t>(i_);
        if (!std::regex_search(b, s_.end(), m, re, std::regex_constants::match_continuous)) return false;
        i_ += static_cast<size_t>(m.length(0));
        return true;
    }

    Parsed name() {
        std::vector<Parsed> t{counted_term()};
        while (at(" x ")) {
            i_ += 3;
            t.push_back(counted_term());
        }
        if (t.size() == 1) return t[0];
        Parsed p;
        for (size_t k = 0; k < t.size(); ++k) p.tex += (k ? " \\otimes " : "") + t[k].tex;
        return p;
    }

    Parsed counted_term() {  // inside X<G> a factor may be "n Y", n copies of Y
        static const std::regex count(R"((\d+) )");
        std::smatch m;
        if (gen_ > 0 && match(count, m)) {
            Parsed p = term();
            p.tex = m.str(1) + "\\," + p.tex;
            p.sup = false;
            return p;
        }
        return term();
    }

    std::string group() {
        static const std::regex g(R"(\+|Z\d+(?:xZ\d+)*|[SA]\d+|D\d+)");
        std::smatch m;
        if (!match(g, m)) throw std::invalid_argument("expected a group");
        return m.str(0);
    }

    Parsed term() {
        Parsed p = primary();
        static const std::regex power(R"(\^(\d+))");
        while (i_ < s_.size()) {
            std::smatch m;
            if (s_[i_] == '^') {
                const std::string base = p.sup ? "{" + p.tex + "}" : p.tex;
                if (match(power, m)) p.tex = base + "^{\\otimes " + m.str(1) + "}";
                else {
                    ++i_;
                    const std::string g = group();
                    p.tex = base + (g == "+" ? "^+" : "^{" + group_tex(g) + "}");
                }
                p.sup = true;
            } else if (s_[i_] == '<') {  // X<G>: the subalgebra of X generated by G (and the theorem's explicit vectors)
                ++i_;
                ++gen_;
                const Parsed g = name();
                --gen_;
                expect(">");
                p.tex += "\\langle " + g.tex + "\\rangle";
                p.sup = false;
            } else if (s_[i_] == '[') {
                const size_t j = s_.find(']', i_);
                if (j == std::string::npos) throw std::invalid_argument("an open discriminator");
                p.tex += "\\,[" + disc_tex(s_.substr(i_ + 1, j - i_ - 1)) + "]";
                p.sup = false;
                i_ = j + 1;
            } else {
                break;
            }
        }
        return p;
    }

    Parsed primary() {
        Parsed p;
        if (at("Ex(")) {
            i_ += 3;
            const Parsed in = name();
            std::string g;
            if (at("; ")) {
                i_ += 2;
                g = group();
            }
            expect(")");
            p.tex = (g.empty() ? "\\mathrm{Ex}(" : "\\mathrm{Ex}_{" + group_tex(g) + "}(") + in.tex + ")";
            return p;
        }
        if (at("Com(")) {
            i_ += 4;
            const Parsed a = name();
            expect(", ");
            const Parsed b = name();
            expect(")");
            p.tex = "\\mathrm{Com}(" + a.tex + ", " + b.tex + ")";
            return p;
        }
        if (at("(")) {
            ++i_;
            const Parsed in = name();
            expect(")");
            p.tex = "(" + in.tex + ")";
            return p;
        }
        return atom_tex();
    }

    static std::string lie_tex(const std::string& t) { return t.substr(0, 1) + "_{" + t.substr(1) + "}"; }

    Parsed atom_tex() {
        static const std::regex natural(R"(V\^natural)"), leech(R"(V_Leech)"), hg(R"(V_Haagerup)"), e8(R"(V_E8)"), d16(R"(V_D16\+)"),
            glue(R"(V_\(((?:[ADE]\d+)(?: [ADE]\d+)*)\)\[([0-9svc]+(?: [0-9svc]+)*(?:, [0-9svc]+(?: [0-9svc]+)*)*)\])"),
            gram(R"(V_\[(\[-?\d+(?:,-?\d+)*\](?:,\[-?\d+(?:,-?\d+)*\])*)\])"),
            schell(R"(V\(([A-G]\d+,\d+(?:\^\d+)?(?: [A-G]\d+,\d+(?:\^\d+)?)*)\))"), minimal(R"(M\((\d+),(\d+)\)(_D|_E6|_E7|_E8)?)"),
            u1(R"(U1\((\d+)\))"), vir(R"(Vir\((\d+(?:/\d+)?)\))"), heis(R"(U1(?![(\d]))"), pfg(R"(PF\(([A-G])(\d+),(\d+)\))"), pf(R"(PF(\d+))"), aff(R"(([A-G])(\d+),(\d+))");
        std::smatch m;
        Parsed p;
        if (match(natural, m)) {
            p.tex = "V^{\\natural}";
            p.sup = true;
        } else if (match(leech, m)) p.tex = "V_{\\Lambda}";
        else if (match(hg, m)) p.tex = "V_{\\mathrm{Hg}}";
        else if (match(d16, m)) p.tex = "V_{D_{16}^+}";
        else if (match(glue, m)) {
            std::string comps, gl;
            const std::string c = m.str(1), g = m.str(2);
            for (size_t pos = 0; pos < c.size();) {
                size_t e = c.find(' ', pos);
                if (e == std::string::npos) e = c.size();
                comps += lie_tex(c.substr(pos, e - pos));
                pos = e + 1;
            }
            for (size_t pos = 0; pos < g.size();) {
                size_t e = g.find(", ", pos);
                if (e == std::string::npos) e = g.size();
                std::string v = g.substr(pos, e - pos), vt;
                for (size_t q = 0; q < v.size();) {
                    size_t f = v.find(' ', q);
                    if (f == std::string::npos) f = v.size();
                    vt += (vt.empty() ? "" : "\\,") + v.substr(q, f - q);
                    q = f + 1;
                }
                gl += (gl.empty() ? "" : ",\\ ") + vt;
                pos = e + 2;
            }
            p.tex = "V_{(" + comps + ")[" + gl + "]}";
        } else if (match(e8, m)) p.tex = "V_{E_8}";
        else if (match(gram, m)) {
            std::string body;
            const std::string rows = m.str(1);
            static const std::regex row(R"(\[(-?\d+(?:,-?\d+)*)\])");
            for (auto it = std::sregex_iterator(rows.begin(), rows.end(), row); it != std::sregex_iterator(); ++it) {
                std::string r = (*it)[1].str();
                std::replace(r.begin(), r.end(), ',', '&');
                body += (body.empty() ? "" : "\\\\") + r;
            }
            p.tex = "V_{\\left(\\begin{smallmatrix}" + body + "\\end{smallmatrix}\\right)}";
        } else if (match(schell, m)) {
            std::string body;
            const std::string f = m.str(1);
            static const std::regex fac(R"(([A-G])(\d+),(\d+)(?:\^(\d+))?)");
            for (auto it = std::sregex_iterator(f.begin(), f.end(), fac); it != std::sregex_iterator(); ++it)
                body += (*it)[1].str() + "_{" + (*it)[2].str() + "," + (*it)[3].str() + "}" + ((*it)[4].matched ? "^{" + (*it)[4].str() + "}" : "");
            p.tex = "V(" + body + ")";
        } else if (match(minimal, m)) {
            const std::string sfx = m.str(3);
            p.tex = "\\mathcal{M}(" + m.str(1) + "," + m.str(2) + ")" + (sfx == "_D" ? "_D" : sfx.empty() ? "" : "_{E_" + sfx.substr(2) + "}");
        } else if (match(u1, m)) p.tex = "V_{\\sqrt{" + m.str(1) + "}\\mathbb{Z}}";
        else if (match(vir, m)) p.tex = "\\mathrm{Vir}_{" + m.str(1) + "}";
        else if (gen_ > 0 && match(heis, m)) p.tex = "\\mathfrak{u}(1)";
        else if (match(pfg, m)) p.tex = "\\mathrm{PF}(" + m.str(1) + "_{" + m.str(2) + "," + m.str(3) + "})";
        else if (match(pf, m)) p.tex = "\\mathrm{PF}_{" + m.str(1) + "}";
        else if (match(aff, m)) p.tex = m.str(1) + "_{" + m.str(2) + "," + m.str(3) + "}";
        else throw std::invalid_argument("no atom at '" + s_.substr(i_, 12) + "'");
        return p;
    }
};

// ================================================================ discriminators
// the nodes that carry a candidate discriminator, by their place in the tree (child indices and kinds from the root)
void slots(Node& n, const std::string& path, std::map<std::string, Node*>& out) {
    const std::string here = path + "/" + str(static_cast<long>(n.kind));
    if (!n.disc.empty()) out[here] = &n;
    for (size_t i = 0; i < n.kids.size(); ++i) slots(n.kids[i], here + "." + str(static_cast<long>(i)), out);
}

VoaName finish(const Node& n) {
    VoaName v;
    v.name = plain(n);
    v.family = family_of(n);
    if (n.kind == Node::Text) return v;
    const auto t = tex_of(v.name);
    if (!t) throw std::logic_error("naming: the name '" + v.name + "' does not parse");
    v.tex = *t;
    v.canonical = canon(n);
    return v;
}

VoaName described(const json& spec, const std::string& why) {
    VoaName v;
    v.name = "a construction the naming code does not cover yet (kind " + spec.value("kind", std::string("?")) + ")";
    if (v.name.size() > 80) v.name = "a construction the naming code does not cover yet";
    v.family = "";
    v.error = why;
    return v;
}

}  // namespace

const std::vector<std::string>& voa_families() {
    static const std::vector<std::string> f = {"holomorphic", "exotic",     "minimal", "minimal-D", "minimal-E", "affine",   "affine-ext",
                                               "lattice",     "parafermion", "product", "extension", "orbifold",  "commutant"};
    return f;
}

std::optional<std::string> tex_of(const std::string& plain) {
    try {
        return Parser(plain).run();
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    }
}

VoaName voa_name(const json& spec) {
    try {
        return finish(from_spec(spec));
    } catch (const std::exception& e) {
        return described(spec, e.what());
    }
}

NameSet voa_names(const std::vector<json>& specs) {
    NameSet out;
    const size_t n = specs.size();
    std::vector<std::optional<Node>> nodes(n);
    out.names.resize(n);
    for (size_t i = 0; i < n; ++i) {
        try {
            nodes[i] = from_spec(specs[i]);
        } catch (const std::exception& e) {
            out.names[i] = described(specs[i], e.what());
        }
    }
    auto collisions = [&] {
        std::map<std::string, std::vector<size_t>> by;
        for (size_t i = 0; i < n; ++i)
            if (nodes[i]) by[plain(*nodes[i])].push_back(i);
        std::vector<std::vector<size_t>> g;
        for (auto& [k, v] : by)
            if (v.size() > 1) g.push_back(v);
        return g;
    };
    // a discriminator is shown where every VOA of the group has one at the same place of its name and they differ
    for (const auto& grp : collisions()) {
        std::vector<std::map<std::string, Node*>> sl(grp.size());
        for (size_t q = 0; q < grp.size(); ++q) slots(*nodes[grp[q]], "", sl[q]);
        for (const auto& [path, x] : sl[0]) {
            std::set<std::string> cands;
            bool everywhere = true;
            for (const auto& m : sl) {
                const auto it = m.find(path);
                everywhere = everywhere && it != m.end();
                if (it != m.end()) cands.insert(it->second->disc);
            }
            if (everywhere && cands.size() > 1)
                for (auto& m : sl) m.at(path)->show = true;
        }
    }
    out.unresolved = collisions();
    for (size_t i = 0; i < n; ++i) {
        if (!nodes[i]) continue;
        try {
            out.names[i] = finish(*nodes[i]);
        } catch (const std::exception& e) {
            out.names[i] = described(specs[i], e.what());
        }
    }
    return out;
}

std::string description_problem(const std::string& text) {
    if (text.empty()) return "empty";
    if (text.size() > 80) return "longer than 80 characters";
    for (char ch : text) {
        if (ch == '\\' || ch == '$' || ch == '{' || ch == '}') return std::string("contains '") + ch + "'";
        if (ch == '\n' || ch == '\r' || ch == '\t') return "not one line";
        if (static_cast<unsigned char>(ch) < 0x20) return "a control character";
    }
    if (has_forbidden_token(text)) return "names a key of another database or a code path";
    return "";
}

bool has_forbidden_token(const std::string& name) {
    static const std::vector<std::string> bad = {"nrw:", "freec:", "family:", "isolated:", "vl_plus", "lattice_orbifold", "lattice_s3",
                                                 "e8_s3", "e8_commutant", "e16_commutant", "d16_commutant", "ambient_commutant",
                                                 "orbifold_commutant", "u1_coset_extension", "inner_orbifold", "so3_orbifold",
                                                 "fixed_point_subalgebra", "mirror_extension", "sl3_parafermion_extension", "calG_",
                                                 "calE_", "calL_", "calM_", "calA_", "calB_", "calL'_", "Schellekens"};
    for (const auto& b : bad)
        if (name.find(b) != std::string::npos) return true;
    return false;
}

}  // namespace voa::charlib
