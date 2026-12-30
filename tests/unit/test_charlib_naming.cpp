// lib/charlib/naming: the names of doc/voa-names.md (its examples), the TeX parser, the families.
#include <algorithm>
#include <optional>
#include <set>

#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"
#include "charlib/families.hpp"
#include "charlib/naming.hpp"
#include "charlib/work.hpp"
#include "doctest/doctest.h"

using namespace voa::charlib;

namespace {

json sce(std::vector<std::string> blocks, json gens = json::array()) {
    return {{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", blocks}, {"generators", gens}}}};
}
json affine(const char* g, long k) { return {{"kind", "affine"}, {"g", g}, {"k", k}}; }
json lattice(std::vector<std::vector<long>> gram) { return {{"kind", "c8"}, {"recipe", {{"kind", "lattice"}, {"gram", gram}}}}; }
std::string nm(const json& s) { return voa_name(s).name; }

}  // namespace

TEST_CASE("naming: atoms (doc/voa-names.md, table Atoms)") {
    CHECK(nm(affine("A1", 3)) == "A1,3");
    CHECK(voa_name(affine("A1", 3)).tex == "A_{1,3}");
    CHECK(nm(affine("C2", 1)) == "B2,1");  // so(5) is B2
    CHECK(nm(affine("E8", 1)) == "V_E8");  // L_1(E8) is the holomorphic V_E8
    CHECK(voa_name(affine("E8", 1)).family == "holomorphic");
    CHECK(nm(sce({"M(4,3)"})) == "M(4,3)");
    CHECK(voa_name(sce({"M(4,3)"})).tex == "\\mathcal{M}(4,3)");
    CHECK(nm(sce({"Ising"})) == "M(4,3)");
    const auto d = voa_name(sce({"M(6,5)"}, json::array({json::array({json::array({4, 1})})})));
    CHECK(d.name == "M(6,5)_D");
    CHECK(d.family == "minimal-D");
    CHECK(nm(sce({"Potts3"})) == "M(6,5)_D");
    CHECK(nm(sce({"U1(14)"})) == "U1(14)");
    CHECK(voa_name(sce({"U1(14)"})).tex == "V_{\\sqrt{14}\\mathbb{Z}}");
    CHECK(nm(sce({"PF7"})) == "PF7");
    CHECK(voa_name(sce({"PF7"})).tex == "\\mathrm{PF}_{7}");
    CHECK(nm(sce({"SO(9)_1", "SO(16)_1", "SO(2)_1", "SO(1)_1", "SO(3)_1"})) == "A1,2 x B4,1 x D8,1 x M(4,3) x U1(4)");
    CHECK(nm(sce({"SO(4)_1"})) == "A1,1^2");  // so(4) is A1,1 x A1,1
    // the E6 extension of M(12,11) and U1(6)^+ as the series list them
    for (const auto& e : series_families(FamilyOptions{}))
        if (e.spec.value("kind", "") == "explicit") {
            const bool atom_like = e.name.find('^') != std::string::npos || e.name.find("_E") != std::string::npos;
            CHECK_MESSAGE(atom_like, e.name);
        }
    const auto e6 = minimal_e_extension(12, 11);
    CHECK(voa_name(e6).name == "M(12,11)_E6");
    CHECK(voa_name(e6).tex == "\\mathcal{M}(12,11)_{E_6}");
    CHECK(voa_name(e6).family == "minimal-E");
}

TEST_CASE("naming: proper names") {
    auto holo = [](long c, const char* v1) { return voa_name({{"kind", "holomorphic"}, {"c", c}, {"V1", v1}}); };
    CHECK(holo(8, "E8,1").name == "V_E8");
    CHECK(holo(16, "E8,1^2").name == "V_E8^2");
    CHECK(holo(16, "E8,1^2").tex == "V_{E_8}^{\\otimes 2}");
    CHECK(holo(16, "D16,1").tex == "V_{D_{16}^+}");
    CHECK(holo(24, "").name == "V^natural");
    CHECK(holo(24, "").tex == "V^{\\natural}");
    CHECK(holo(24, "U1^24").name == "V_Leech");
    CHECK(holo(24, "A8,2 F4,2").name == "V(A8,2 F4,2)");  // not "Schellekens 36: ..."
    CHECK(holo(24, "A8,2 F4,2").tex == "V(A_{8,2}F_{4,2})");
    CHECK(holo(24, "D4,2^2 C2,1^4").name == "V(D4,2^2 B2,1^4)");
    CHECK(holo(24, "A1,4^12").tex == "V(A_{1,4}^{12})");
    const auto hg = voa_name({{"kind", "c8"}, {"recipe", {{"kind", "haagerup"}, {"gamma", 0}}}});
    CHECK(hg.name == "V_Haagerup");
    CHECK(hg.tex == "V_{\\mathrm{Hg}}");
    CHECK(hg.family == "exotic");
}

TEST_CASE("naming: constructions (products, extensions, orbifolds, commutants)") {
    // products: factor order, powers, V_E8 last
    const json p = {{"kind", "product"}, {"factors", {sce({"M(4,3)"}), affine("E7", 1), {{"kind", "holomorphic"}, {"c", 8}, {"V1", "E8,1"}}, affine("A1", 1)}}};
    CHECK(nm(p) == "A1,1 x E7,1 x M(4,3) x V_E8");
    CHECK(voa_name(p).tex == "A_{1,1} \\otimes E_{7,1} \\otimes \\mathcal{M}(4,3) \\otimes V_{E_8}");
    CHECK(nm({{"kind", "product"}, {"factors", {affine("E6", 1), affine("E6", 1)}}}) == "E6,1^2");
    // a simple-current extension: the group by its structure
    const auto ex = voa_name(sce({"A1,2", "A15,1"}, json::parse("[[[2],[0,0,0,1,0,0,0,0,0,0,0,0,0,0,0]]]")));
    CHECK(ex.name == "Ex(A1,2 x A15,1; Z4)");
    CHECK(ex.tex == "\\mathrm{Ex}_{\\mathbb{Z}_{4}}(A_{1,2} \\otimes A_{15,1})");
    CHECK(ex.family == "extension");
    const auto ae = voa_name(sce({"A1,44"}, json::parse("[[[44]]]")));
    CHECK(ae.name == "Ex(A1,44; Z2)");
    CHECK(ae.family == "affine-ext");
    // a block untouched by the currents is a factor: the guide's (B4,1 x Ex(A1,1 x A1,7; Z2))^Z2
    const json inner = json::parse(R"({"blocks":["B4,1","A1,7","A1,1"],"generators":[[[0,0,0,0],[7],[1]]],
        "h":{"A1,1":[[1],2],"A1,7":[[1],2],"B4,1":[[0,0,0,1],2]},"kind":"inner_orbifold"})");
    CHECK(nm(inner) == "(B4,1 x Ex(A1,1 x A1,7; Z2))^Z2");
    CHECK(voa_name(inner).family == "orbifold");
    CHECK(nm(json::parse(R"({"blocks":["G2,3"],"generators":[],"h":{"G2,3":[[1,0],3]},"kind":"inner_orbifold"})")) == "G2,3^Z3");
    // the earlier catalogue's models by their constructions
    CHECK(nm({{"kind", "catalogue"}, {"models", {"calG_11"}}}) == "Ex(A1,3 x B5,1 x E7,1; Z2)");
    CHECK(nm({{"kind", "catalogue"}, {"models", {"SU(3)_1", "SO(9)_1"}}}) == "A2,1 x B4,1");
    CHECK(nm({{"kind", "catalogue"}, {"models", {"[SU(2)_7 x SU(2)_1]/Z_2"}}}) == "Ex(A1,1 x A1,7; Z2)");
    CHECK(nm({{"kind", "catalogue"}, {"models", {"Lattice[[2,1],[1,4]]"}}}) == "V_[[2,1],[1,4]]");
    CHECK(voa_name({{"kind", "catalogue"}, {"models", {"Lattice[[2,1],[1,4]]"}}}).tex ==
          "V_{\\left(\\begin{smallmatrix}2&1\\\\1&4\\end{smallmatrix}\\right)}");
    // U1(N)^+ (explicit, the block itself) is an orbifold
    json mods = json::array();
    for (const auto& l : block("U1+(6)").labels()) mods.push_back(json::array({json::array({json::array({l}), 1})}));
    const auto up = voa_name({{"kind", "explicit"}, {"blocks", {"U1+(6)"}}, {"modules", mods}});
    CHECK(up.name == "U1(6)^+");
    CHECK(up.tex == "V_{\\sqrt{6}\\mathbb{Z}}^+");
    CHECK(up.family == "orbifold");
    // a commutant: the subalgebra first, the ambient second
    const json com = json::parse(R"({"kind":"c8","recipe":{"ambient":"E8^2","ext":[[[0,0,0,0,0,0,1],[17]]],"kind":"coset","steps":[
        ["E8>E7A1",["E8a"],["E7a","a1"]],["E8>E7A1",["E8b"],["E7b","b1"]],["E7>A13F4",["E7b"],["b3","F4"]],["F4>G2A18",["F4"],["G2","b8"]],
        ["G2>A1A13",["G2"],["c1","c3"]],["A1,1xA1,3",["b1","b3"],["d4","W1"]],["A1,4xA1,8",["d4","b8"],["d12","W2"]],
        ["A1,1xA1,12",["c1","d12"],["d13","W3"]],["A1,3xA1,13",["c3","d13"],["d16","W4"]],["A1,1xA1,16",["a1","d16"],["d17","W5"]]],
        "sub":["E7a","d17"]}})");
    CHECK(nm(com) == "Com(Ex(A1,17 x E7,1; Z2), V_E8^2)");
    CHECK(voa_name(com).family == "commutant");
    // a manual theory by its lowered recipe; a holomorphic ambient of Schellekens' list
    const json man = {{"kind", "manual"}, {"source", "isolated"}, {"id", 681}, {"family", nullptr}, {"c", "160/11"}, {"n1", 136},
                      {"theory", "Ex(C8,1 L52/55)"}};
    CHECK(nm(man) == "Com(F4,2, V(C8,1 F4,1^2))");
    // the sl3 parafermions and V_E8^S3
    CHECK(nm(json::parse(R"({"beta":[1,3],"k":7,"kind":"sl3_parafermion_extension"})")) == "Ex(PF(A2,7); Z7)");
    CHECK(voa_name(json::parse(R"({"beta":[1,3],"k":7,"kind":"sl3_parafermion_extension"})")).tex ==
          "\\mathrm{Ex}_{\\mathbb{Z}_{7}}(\\mathrm{PF}(A_{2,7}))");
}

TEST_CASE("naming: lattice VOAs by root system and glue") {
    // E8 (Cartan matrix) is V_E8; A2 is A2,1; A1 + A1 is A1,1^2; [[2,1],[1,4]] has roots of rank 1: by its Gram matrix
    CHECK(nm(lattice({{2, -1, 0, 0, 0, 0, 0, 0}, {-1, 2, -1, 0, 0, 0, 0, 0}, {0, -1, 2, -1, 0, 0, 0, -1}, {0, 0, -1, 2, -1, 0, 0, 0},
                      {0, 0, 0, -1, 2, -1, 0, 0}, {0, 0, 0, 0, -1, 2, -1, 0}, {0, 0, 0, 0, 0, -1, 2, 0}, {0, 0, -1, 0, 0, 0, 0, 2}})) == "V_E8");
    CHECK(nm(lattice({{2, -1}, {-1, 2}})) == "A2,1");
    CHECK(nm(lattice({{2, 0}, {0, 2}})) == "A1,1^2");
    CHECK(nm(lattice({{2, 1}, {1, 4}})) == "V_[[2,1],[1,4]]");
    // A1 + A13 glued by (1, 7): the basis g = (omega_1, omega_7), the simple roots of A13 (the guide's example)
    std::vector<std::vector<long>> G(14, std::vector<long>(14, 0));
    G[0][0] = 4;
    G[0][7] = G[7][0] = 1;
    for (int i = 1; i <= 13; ++i) {
        G[static_cast<size_t>(i)][static_cast<size_t>(i)] = 2;
        if (i < 13) G[static_cast<size_t>(i)][static_cast<size_t>(i + 1)] = G[static_cast<size_t>(i + 1)][static_cast<size_t>(i)] = -1;
    }
    const auto g = voa_name(lattice(G));
    CHECK(g.name == "V_(A1 A13)[1 7]");
    CHECK(g.tex == "V_{(A_{1}A_{13})[1\\,7]}");
    CHECK(g.family == "lattice");
    // the -1 involution of a lattice VOA is ^+
    CHECK(nm({{"kind", "c8"}, {"recipe", {{"kind", "vl_plus"}, {"gram", {{2, -1}, {-1, 6}}}}}}) == "V_[[2,-1],[-1,6]]^+");
}

TEST_CASE("naming: discriminators only where two constructions share a name (doc/voa-names.md, V94o5.9)") {
    const json a = sce({"A1,1", "A1,3", "D6,1", "D10,1"}, json::parse("[[[0],[3],[0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,1]],"
                                                                     "[[1],[0],[1,0,0,0,0,0],[0,0,0,0,0,0,0,0,1,0]]]"));
    const json b = sce({"A1,1", "A1,3", "D6,1", "D10,1"}, json::parse("[[[0],[3],[0,0,0,0,0,1],[0,0,0,0,0,0,0,0,0,1]],"
                                                                     "[[1],[0],[1,0,0,0,0,0],[0,0,0,0,0,0,0,0,1,0]]]"));
    CHECK(nm(a) == "Ex(A1,1 x A1,3 x D6,1 x D10,1; Z2xZ2)");
    const auto alone = voa_names({a, affine("A1", 1)});
    CHECK(alone.names[0].name == "Ex(A1,1 x A1,3 x D6,1 x D10,1; Z2xZ2)");  // no collision: no discriminator
    const auto both = voa_names({a, b});
    CHECK(both.unresolved.empty());
    CHECK(both.names[0].name == "Ex(A1,1 x A1,3 x D6,1 x D10,1; Z2xZ2)[(0|3|000000|0000000001),(1|0|100000|0000000010)]");
    CHECK(both.names[0].tex ==
          "\\mathrm{Ex}_{\\mathbb{Z}_{2}\\times\\mathbb{Z}_{2}}(A_{1,1} \\otimes A_{1,3} \\otimes D_{6,1} \\otimes D_{10,1})"
          "\\,[(0|3|000000|0000000001),(1|0|100000|0000000010)]");
    CHECK(both.names[1].name != both.names[0].name);
    // V_E8^S3 by the classes of the generators
    auto s3 = [](const char* s, const char* t) { return json{{"kind", "c8"}, {"recipe", {{"kind", "e8_s3"}, {"sigma", s}, {"tau", t}}}}; };
    const auto e = voa_names({s3("3B", "2A"), s3("3C", "2A")});
    CHECK(e.names[0].name == "V_E8^S3[3B,2A]");
    CHECK(e.names[0].tex == "V_{E_8}^{S_{3}}\\,[3B,2A]");
    // the same construction twice (two specs of one VOA) keeps one name: unresolved
    const auto dup = voa_names({{{"kind", "catalogue"}, {"models", {"SU(2)_1", "SU(2)_2"}}}, {{"kind", "product"}, {"factors", {affine("A1", 1), affine("A1", 2)}}}});
    CHECK(dup.names[0].name == "A1,1 x A1,2");
    CHECK(dup.names[1].name == "A1,1 x A1,2");
    CHECK(dup.unresolved.size() == 1);
}

TEST_CASE("naming: the canonical form identifies only what is equal by construction (doc/voa-names.md, One VOA, one row)") {
    const json prod = {{"kind", "product"}, {"factors", json::array({affine("A1", 1), affine("A1", 2)})}};
    const json swapped = {{"kind", "product"}, {"factors", json::array({affine("A1", 2), affine("A1", 1)})}};
    const json cat = {{"kind", "catalogue"}, {"models", json::array({"SU(2)_1", "SU(2)_2"})}};  // V5o2.1 of rcft.db
    CHECK(voa_name(prod).canonical == "A1,1 x A1,2");
    CHECK(voa_name(swapped).canonical == voa_name(prod).canonical);
    CHECK(voa_name(cat).canonical == voa_name(prod).canonical);
    CHECK(voa_name(affine("G2", 4)).canonical == voa_name(sce({"G2,4"})).canonical);  // V7.13 and V7.16
    CHECK(voa_name(affine("A1", 1)).canonical != voa_name(affine("A1", 2)).canonical);
    CHECK(voa_name(affine("C2", 1)).canonical == voa_name(affine("B2", 1)).canonical);
    // an extension: its generators as the spec gives them (a discriminator is part of the form even where not shown)
    const json ex1 = sce({"A1,1", "A1,7"}, json::array({json::array({json::array({1}), json::array({7})})}));
    CHECK(voa_name(ex1).canonical == "Ex(A1,1 x A1,7; Z2)[(1|7)]");
    // V472o65.3 and V472o65.4: one name, one vector, equal characters; two descriptions of the embedding (a chain of
    // maximal subalgebras, explicit coroots), which the form does not identify: a person decides
    const json coset = json::parse(R"({"kind":"c8","recipe":{"factors":[{"ambient":"E8","ext":[[[11],[1]]],"kind":"coset","steps":[["E8>E7A1",["E8a"],["s1","s2"]],["E7>A13F4",["s1"],["s13","s14"]],["F4>G2A18",["s14"],["s47","s48"]],["A1,3xA1,8",["s13","s48"],["s161","s162"]]],"sub":["s161","s2"]},{"blocks":["G2,1"],"generators":[],"kind":"sce"}],"kind":"product"}})");
    const json coroots = json::parse(R"({"factors":[{"g":"G2","k":1,"kind":"affine"},{"kind":"c8","recipe":{"currents":[[1,11]],"factors":[{"coroots":[["0","0","0","0","0","0","1","0"]],"level":1,"n":1,"series":"A"},{"coroots":[["8","12","16","24","20","16","11","6"]],"level":11,"n":1,"series":"A"}],"kind":"e8_commutant"}}],"kind":"product"})");
    CHECK(voa_name(coset).name == voa_name(coroots).name);
    CHECK(voa_name(coset).canonical != voa_name(coroots).canonical);
    // the form of a product does not depend on the discriminators shown in a set
    const auto set = voa_names({prod, cat, swapped});
    CHECK(set.names[0].canonical == set.names[1].canonical);
    CHECK(set.names[1].canonical == set.names[2].canonical);
    CHECK(voa_name(json{{"kind", "nonsense"}}).canonical.empty());
}

TEST_CASE("naming: the grammar and its TeX form") {
    CHECK(tex_of("Com(Ex(A1,2 x A1,7 x E7,1; Z2), V_E8^2)") ==
          std::optional<std::string>("\\mathrm{Com}(\\mathrm{Ex}_{\\mathbb{Z}_{2}}(A_{1,2} \\otimes A_{1,7} \\otimes E_{7,1}), V_{E_8}^{\\otimes 2})"));
    CHECK(tex_of("G2,3^Z3[A2]") == std::optional<std::string>("G_{2,3}^{\\mathbb{Z}_{3}}\\,[A_{2}]"));
    CHECK(tex_of("Com(U, V_E8)[E8>E7 A1, E7>A1 F4]") == std::nullopt);  // U is not an atom
    CHECK(tex_of("Com(A1,1, V_E8)[E8>E7 A1, E7>A1 F4]") ==
          std::optional<std::string>("\\mathrm{Com}(A_{1,1}, V_{E_8})\\,[E_{8} \\supset E_{7}\\ A_{1},\\ E_{7} \\supset A_{1}\\ F_{4}]"));
    CHECK(tex_of("(B4,1 x Ex(A1,1 x A1,7; Z2))^Z2") ==
          std::optional<std::string>("(B_{4,1} \\otimes \\mathrm{Ex}_{\\mathbb{Z}_{2}}(A_{1,1} \\otimes A_{1,7}))^{\\mathbb{Z}_{2}}"));
    CHECK(tex_of("V_E8^S3[3B,2A]").has_value());
    CHECK(tex_of("U1(6)^+") == std::optional<std::string>("V_{\\sqrt{6}\\mathbb{Z}}^+"));
    // names of the earlier databases do not parse
    for (const char* bad : {"SU(3)_1 x SO(9)_1", "Ex(A1,2 x A15,1)/4", "A1,44/<(44,)>", "Schellekens 36: A8,2 F4,2", "M(6,5) D", "U1+(6)",
                            "nrw:12.41.1@23/6", "calG_11", "G2,3 / Z3 (inner, centralizer A2)"})
        CHECK_MESSAGE(!tex_of(bad).has_value(), bad);
}

TEST_CASE("naming: pure-text descriptions and forbidden tokens") {
    CHECK(description_problem("an extension of A1,1 x M(4,3) by a list of modules") == "");
    CHECK(description_problem("") != "");
    CHECK(description_problem("V_{E_8}") != "");
    CHECK(description_problem("$x$") != "");
    CHECK(description_problem("two\nlines") != "");
    CHECK(description_problem(std::string(81, 'a')) != "");
    CHECK(description_problem("the VOA nrw:12.41.1@23/6") != "");
    CHECK(has_forbidden_token("vl_plus of a lattice"));
    CHECK(!has_forbidden_token("Ex(A1,3 x B5,1 x E7,1; Z2)"));
}

TEST_CASE("naming: the families are the 13 of the scheme, and every series entry is named") {
    CHECK(voa_families().size() == 13);
    const auto fam = series_families(FamilyOptions{});
    std::set<std::string> seen;
    for (const auto& e : fam) {
        CHECK_MESSAGE(!e.name_tex.empty(), e.name);
        CHECK_MESSAGE(std::find(voa_families().begin(), voa_families().end(), e.family) != voa_families().end(), e.family);
        seen.insert(e.family);
    }
    for (const char* f : {"holomorphic", "minimal", "minimal-D", "minimal-E", "affine", "affine-ext", "lattice", "orbifold", "parafermion"})
        CHECK_MESSAGE(seen.count(f), f);
}

TEST_CASE("naming: rule_children agrees with the built rules") {
    // the cheap ones here; the solved conformal embeddings verify at their own depth when built
    for (const char* r : {"E8>E7A1", "E8>E6A2", "E8>D8", "E7>A1D6", "E7>A2A5", "E7>E6U1", "E6>D5U1", "SO8>Spin7I", "SO8>A3U1", "SO4=A1A1",
                          "SO6=A3", "SO3=A12", "A3>A2U1", "A15>A1A13U1", "E6>A2A2A2", "E7>A7", "E8>A8", "E8>A4A4", "SO(20)>SO(19)",
                          "A1,1xA1,3"})
        CHECK_MESSAGE(rule(r, 2).children == rule_children(r), r);
    for (const auto& r : rule_names()) CHECK_NOTHROW(rule_children(r));
}

TEST_CASE("naming: the exotic VOAs known by theorem (kind exotic)") {
    auto ex = [](const char* id) { return voa_name({{"kind", "exotic"}, {"id", id}}); };
    CHECK(ex("ex300").name == "A6,1<A1,56>");
    CHECK(ex("ex300").tex == "A_{6,1}\\langle A_{1,56}\\rangle");
    CHECK(ex("ex300").family == "exotic");
    CHECK(ex("ex336").tex == "A_{5,1}\\langle 15\\,\\mathcal{M}(4,3)\\rangle");
    CHECK(ex("ex272").tex ==
          "(A_{1,1} \\otimes E_{7,1})\\langle \\mathrm{Ex}_{\\mathbb{Z}_{3}}(A_{2,1} \\otimes V_{\\left(\\begin{smallmatrix}10&5\\\\5&10\\end{smallmatrix}\\right)})\\rangle");
    CHECK(ex("ex163").name == "Ex(E7,1 x U1(10); Z2)<Ex(D4,1 x U1(12); Z2)>");
    // a bare U1 (one Heisenberg current) still parses inside X<G>
    CHECK(tex_of("A6,1<A2,1 x U1^2>") == std::optional<std::string>("A_{6,1}\\langle A_{2,1} \\otimes \\mathfrak{u}(1)^{\\otimes 2}\\rangle"));
    CHECK(ex("ex344").tex == "\\mathrm{Com}(\\mathrm{Vir}_{48/5}, V_{E_8}^{\\otimes 2})");
    CHECK(ex("ex412").tex ==
          "\\mathrm{Ex}(\\mathrm{Ex}_{\\mathbb{Z}_{4}}(D_{7,1} \\otimes V_{\\sqrt{36}\\mathbb{Z}})\\langle A_{1,4} \\otimes A_{1,3} \\otimes A_{1,1}\\rangle^{\\mathbb{Z}_{2}})");
    for (const char* id : {"ex300", "ex413", "ex163", "ex411", "ex412", "ex272", "ex336", "ex301", "ex362", "ex365", "ex344"}) {
        const auto v = ex(id);
        CHECK_MESSAGE(!v.described(), id);
        CHECK_MESSAGE(!v.canonical.empty(), id);
        CHECK_MESSAGE(!has_forbidden_token(v.name), id);
    }
    // the grammar additions only inside X<G>: a bare U1 and "n Y" are not names on their own
    CHECK(!tex_of("U1").has_value());
    CHECK(!tex_of("15 M(4,3)").has_value());
    CHECK(tex_of("Vir(48/5)") == std::optional<std::string>("\\mathrm{Vir}_{48/5}"));
}

TEST_CASE("charlib: kind exotic gives the characters of its entry") {
    const auto t = build({{"kind", "exotic"}, {"id", "ex300"}}, 30);
    CHECK(t.c == Fmpq(6));
    CHECK(t.modules.size() == 10);
    CHECK(t.modules[0].h == Fmpq(0));
    CHECK(t.modules[0].coeffs[1] == Fmpz(3));  // n_1 = dim V_1 = dim A1 = 3
    CHECK_THROWS(build({{"kind", "exotic"}, {"id", "ex300"}}, 31));
    CHECK_THROWS(build({{"kind", "exotic"}, {"id", "nope"}}, 5));
}
