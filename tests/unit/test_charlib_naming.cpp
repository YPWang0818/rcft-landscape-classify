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
    // a rank-one lattice VOA extended by its currents is the lattice VOA of the larger lattice (doc/voa-names.md, "The
    // group of an extension", rule 7)
    CHECK(nm(sce({"U1(16)"}, json::array({json::array({8})}))) == "U1(4)");
    CHECK(voa_name(sce({"U1(16)"}, json::array({json::array({8})}))).family == "lattice");
    CHECK(nm(sce({"U1(8)"}, json::array({json::array({4})}))) == "U1(2)");
    CHECK(nm(sce({"U1(36)"}, json::array({json::array({12})}))) == "U1(4)");  // three currents: the lattice 2Z
    // V55o7.2: one generator of order 6 splits into Z3 on E6,1 x M(7,6)_D and Z2 on U1(16)
    CHECK(nm(sce({"TriPotts3", "U1(16)", "E6,1"}, json::array({json::array({json::array({0, 1}), 8, json::array({0, 0, 0, 0, 0, 1})})}))) ==
          "U1(4) x Ex(E6,1 x M(7,6)_D; Z3)");  // atoms first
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
    CHECK(ex("ex412").name == "Ex(Ex(D7,1 x U1(36); Z4)<A1,4 x A1,3 x A1,1>^Z2; Z2)");  // "; Z2": the fixed points plus one module of the twisted sector
    CHECK(ex("ex412").tex ==
          "\\mathrm{Ex}_{\\mathbb{Z}_{2}}(\\mathrm{Ex}_{\\mathbb{Z}_{4}}(D_{7,1} \\otimes V_{\\sqrt{36}\\mathbb{Z}})\\langle A_{1,4} \\otimes A_{1,3} \\otimes A_{1,1}\\rangle^{\\mathbb{Z}_{2}})");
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

TEST_CASE("naming: a standard VOA known by theorem has the family of its entry (no374; data/charlib/exotic.json)") {
    const json s3 = {{"kind", "exotic"}, {"id", "no374"}};
    const auto v = voa_name(s3);
    CHECK(v.name == "(A1,1 x G2,3)^S3");
    CHECK(v.tex == "(A_{1,1} \\otimes G_{2,3})^{S_{3}}");
    CHECK(v.family == "orbifold");
    CHECK(!v.described());
    CHECK(!v.canonical.empty());
    const auto p = voa_name({{"kind", "product"}, {"factors", {s3, {{"kind", "holomorphic"}, {"c", 8}, {"V1", "E8,1"}}}}});
    CHECK(p.name == "(A1,1 x G2,3)^S3 x V_E8");
    CHECK(p.family == "product");
    const auto t = build(s3, 30);
    CHECK(t.c == Fmpq(7));
    CHECK(t.modules.size() == 12);
    CHECK(t.modules[0].coeffs[1] == Fmpz(24));   // 24 currents
    CHECK(t.modules[0].coeffs[2] == Fmpz(211));  // 211 states of weight two
}

TEST_CASE("naming: A1,1^A4, the tetrahedral orbifold at c = 1 (a1a4; data/charlib/exotic.json)") {
    const json a4 = {{"kind", "exotic"}, {"id", "a1a4"}};
    const auto v = voa_name(a4);
    CHECK(v.name == "A1,1^A4");
    CHECK(v.tex == "A_{1,1}^{A_{4}}");
    CHECK(tex_of("A1,1^A4") == std::optional<std::string>("A_{1,1}^{A_{4}}"));
    CHECK(v.family == "orbifold");
    CHECK(!v.described());
    CHECK(!v.canonical.empty());
    CHECK(!has_forbidden_token(v.name));
    // not a candidate of Part II: no number ("paper" is null), and the name is still an atom of a product
    CHECK(exotic_entry("a1a4").at("paper").is_null());
    CHECK(exotic_entry("a1a4").at("atlas_id") == "B21-01928");
    CHECK(exotic_entry("a1a4").at("a") == json::array({1}));
    const auto p = voa_name({{"kind", "product"}, {"factors", {{{"kind", "holomorphic"}, {"c", 8}, {"V1", "E8,1"}}, a4}}});
    CHECK(p.name == "A1,1^A4 x V_E8");
    CHECK(p.family == "product");
    const auto t = build(a4, 30);
    CHECK(t.c == Fmpq(1));
    CHECK(t.modules.size() == 21);  // Dong-Jiang, J. Algebra 377 (2013), Theorem 5.9
    // the vacuum: sum over integer spins j of dim (V_j)^{A4} chi^Vir_{j^2}; no current, one state of weight two (omega)
    const long vac[13] = {1, 0, 1, 1, 2, 2, 4, 4, 7, 9, 13, 16, 24};
    for (size_t k = 0; k < 13; ++k) CHECK(t.modules[0].coeffs[k] == Fmpz(vac[k]));
    // the lowest weights of the theorem: 0, 4, 4, 1, 1/16, 9/16, 1/4, 9/4, 9/4 and 1/36, 25/36, 49/36, 1/9, 4/9, 16/9 twice
    std::multiset<std::string> hs;
    for (const auto& m : t.modules) hs.insert(m.h.str());
    CHECK(hs == std::multiset<std::string>{"0", "4", "4", "1", "1/16", "9/16", "1/4", "9/4", "9/4", "1/36", "1/36", "25/36", "25/36", "49/36",
                                           "49/36", "1/9", "1/9", "4/9", "4/9", "16/9", "16/9"});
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

// ---------------------------------------------------------------------------------------------------------------
// Proven identities (doc/voa-names.md, "Proven identities"; data/voa/identities.json): a character vector does not
// determine a VOA, and two constructions are one VOA only by construction or by an identity with a reference.
namespace {
json product_spec(std::vector<json> fs) { return {{"kind", "product"}, {"factors", fs}}; }
json manual(long id, const char* c, long n1, const char* theory) {
    return {{"kind", "manual"}, {"source", "isolated"}, {"id", id}, {"family", nullptr}, {"c", c}, {"n1", n1}, {"theory", theory}};
}
struct DefaultIdentities {  // a test that replaces the table puts the built-in one back
    ~DefaultIdentities() { set_identities(json()); }
};
bool has(const std::vector<std::string>& v, const char* x) { return std::find(v.begin(), v.end(), x) != v.end(); }
// V45o7.1 and the factor of V45o7.3 (rcft.db): E7 in one copy of E8 and A1,12 in the other; the commutant in V_E8 with
// A1,12 in the other so(8) of so(16)
const char* V45O7_1 = R"J({"kind":"c8","recipe":{"ambient":"E8^2","ext":[[[0,0,0,0,0,0,0],[12]]],"kind":"coset","steps":[["E8>E7A1",["E8a"],["s1","s2"]],["E8>D8",["E8b"],["s29"]],["SO(16)>SO(8)",["s29"],["s227","s228"]],["SO8>A112",["s227"],["s1943","s1944"]]],"sub":["s1","s1943"]}})J";
const char* COM_A112 = R"J({"kind":"c8","recipe":{"kind":"coset","ambient":"E8","steps":[["E8>D8",["E8a"],["D8"]],["SO(16)>SO(8)",["D8"],["D4a","D4b"]],["SO8>A112",["D4b"],["A12","C"]]],"sub":["A12"],"ext":[[[12]]]}})J";
}  // namespace

TEST_CASE("naming: the proven identities are applied to factors, with their ids, and change no name") {
    // Ex(U1(16); Z2) = U1(4) and Part II's Candidate No. 6, both inside products (V55o7.2 and V55o7.7 of rcft.db)
    const json v2 = sce({"TriPotts3", "U1(16)", "E6,1"}, json::array({json::array({json::array({0, 1}), 8, json::array({0, 0, 0, 0, 0, 1})})}));
    const json v7 = product_spec({sce({"U1(4)"}), manual(197, "48/7", 78, "Ex(E6,1 L6/7)")});
    const auto a = voa_name(v2), b = voa_name(v7);
    // By the naming rule of doc/voa-names.md ("The group of an extension", rule 7) a single U1(N) extended by m
    // currents is the atom U1(N / m^2): Ex(U1(16); Z2) is U1(4) by construction, so the identity lattice-u1-16-z2 is
    // not needed here (it stays in the table: it is true, and a spec outside that rule may still need it). Part II's
    // Candidate No. 6 is what joins the two constructions.
    CHECK(a.name == "U1(4) x Ex(E6,1 x M(7,6)_D; Z3)");  // the names are the constructions
    CHECK(b.name == "U1(4) x Com(Ex(A1,5 x E7,1; Z2), V_E8^2)");
    CHECK(a.canonical == b.canonical);
    CHECK(a.construction_form != b.construction_form);  // not one construction: one VOA by identity
    CHECK(has(b.identities, "paper2-no6"));
    const auto need = identities_needed({v2, v7});
    CHECK(need == std::vector<std::string>{"paper2-no6"});
    // Part II's Candidate No. 38 under three different factors: a product inherits the identity of a factor
    for (const char* g : {"A1", "G2", "F4"}) {
        const json x = product_spec({affine(g, 1), sce({"PF9"}, json::array({json::array({json::array({0, 6})})}))});
        const json y = product_spec({affine(g, 1), manual(676, "16/11", 0, "E8,1^3/(E8)_3")});
        CHECK_MESSAGE(voa_name(x).canonical == voa_name(y).canonical, g);
        CHECK(identities_needed({x, y}) == std::vector<std::string>{"paper2-no38"});
    }
    // constructions that no identity joins stay apart, and what is equal by construction needs no identity
    CHECK(voa_name(affine("A1", 2)).canonical != voa_name(sce({"U1(4)"})).canonical);
    CHECK(identities_needed({affine("G2", 4), sce({"G2,4"})}).empty());
    CHECK(voa_name(affine("G2", 4)).identities.empty());
}

TEST_CASE("naming: an identity has any number of sides (three constructions of V_D16+, three of A1,1)") {
    std::vector<long> s(16, 0), c(16, 0);
    s[15] = 1;
    c[14] = 1;
    const json d16 = {{"kind", "holomorphic"}, {"c", 16}, {"V1", "D16,1"}};
    const json by_s = sce({"D16,1"}, json::array({json::array({s})})), by_c = sce({"D16,1"}, json::array({json::array({c})}));
    CHECK(voa_name(by_s).canonical == voa_name(d16).canonical);
    CHECK(voa_name(by_c).canonical == voa_name(d16).canonical);
    CHECK(voa_name(by_s).construction_form != voa_name(by_c).construction_form);
    CHECK(voa_name(d16).canonical == "V_D16+");
    CHECK(voa_name(d16).canonical != voa_name(json{{"kind", "holomorphic"}, {"c", 16}, {"V1", "E8,1^2"}}).canonical);  // never by characters
    // A1,1 = U1(2) = Com(E7,1, V_E8): two identities that share a side make one class of three
    const json com = json::parse(R"J({"kind":"c8","recipe":{"kind":"coset","ambient":"E8","steps":[["E8>E7A1",["E8a"],["x","y"]]],"sub":["x"],"ext":null}})J");
    CHECK(voa_name(com).name == "Com(E7,1, V_E8)");
    CHECK(voa_name(com).canonical == "A1,1");
    CHECK(voa_name(sce({"U1(2)"})).canonical == "A1,1");
    CHECK(voa_name(product_spec({affine("G2", 1), com})).canonical == voa_name(product_spec({sce({"U1(2)"}), affine("G2", 1)})).canonical);
    CHECK(identities_needed({com, sce({"U1(2)"})}).size() == 2);
}

TEST_CASE("naming: a commutant in V_E8^2 splits when the subalgebra's factors lie in different copies (rule e8-split)") {
    const json whole = json::parse(V45O7_1);
    const json parts = product_spec({affine("A1", 1), json::parse(COM_A112)});  // V45o7.3 with its manual theory lowered
    const auto a = voa_name(whole), b = voa_name(parts);
    CHECK(a.name == "Com(E7,1 x Ex(A1,12; Z2), V_E8^2)");
    CHECK(a.canonical == b.canonical);
    const auto need = identities_needed({whole, parts});  // the rule, Com(E7,1, V_E8) = A1,1, and the swap of the two so(8)
    CHECK(need.size() == 3);
    CHECK(has(need, "e8-split"));
    CHECK(has(need, "com-e7-e8"));
    CHECK(has(need, "so16-so8-so8"));
    const auto sp = split_spec(whole);
    REQUIRE(sp.has_value());
    CHECK(voa_name(*sp).name == "Com(E7,1, V_E8) x Com(Ex(A1,12; Z2), V_E8)");
    // a subalgebra that is diagonal in the two copies does not split (V7.32: A1,4 = the diagonal of A1,3 and A1,1)
    const json diag = json::parse(R"J({"kind":"c8","recipe":{"ambient":"E8^2","ext":null,"kind":"coset","steps":[["E8>E7A1",["E8a"],["s1","s2"]],["E8>E7A1",["E8b"],["s17","s18"]],["E7>A13F4",["s1"],["s70","s71"]],["A1,1xA1,3",["s18","s70"],["s318","s319"]]],"sub":["s17","s318"]}})J");
    CHECK_FALSE(split_spec(diag).has_value());
    CHECK(voa_name(diag).name == "Com(A1,4 x E7,1, V_E8^2)");
    // an extension that joins the two copies does not split either: here the current (56 of E7, spin 6 of A1,12) is
    // not a product of currents of the parts
    json joined = whole;
    joined["recipe"]["ext"] = json::parse("[[[0,0,0,0,0,0,1],[12]]]");
    CHECK_FALSE(split_spec(joined).has_value());
    // the copy that holds nothing of the subalgebra gives the factor V_E8
    const json one = json::parse(R"J({"kind":"c8","recipe":{"ambient":"E8^2","ext":null,"kind":"coset","steps":[["E8>E7A1",["E8b"],["p","q"]]],"sub":["p"]}})J");
    CHECK(voa_name(one).canonical == "A1,1 x V_E8");
    // the same rule for a commutant given by coroots (kind e16_commutant): each factor's coroots in one copy
    auto pad = [](std::vector<std::string> v, bool second) {
        std::vector<std::string> z(8, "0");
        if (second) z.insert(z.end(), v.begin(), v.end());
        else z.insert(z.begin(), v.begin(), v.end());
        return z;
    };
    const std::vector<std::string> c24 = {"12", "18", "24", "36", "30", "24", "16", "8"}, c9 = {"8", "11", "15", "22", "18", "14", "10", "5"};
    const json e16 = {{"kind", "e16_commutant"}, {"blocks", {"A1,24", "A1,9"}}, {"generators", json::array({json::array({json::array({24}), json::array({0})})})},
                      {"factors", json::array({json{{"series", "A"}, {"n", 1}, {"level", 24}, {"coroots", json::array({pad(c24, false)})}},
                                               json{{"series", "A"}, {"n", 1}, {"level", 9}, {"coroots", json::array({pad(c9, true)})}}})}};
    const json e8a = {{"kind", "e8_commutant"}, {"blocks", {"A1,24"}}, {"generators", json::array({json::array({json::array({24})})})},
                      {"factors", json::array({json{{"series", "A"}, {"n", 1}, {"level", 24}, {"coroots", json::array({c24})}}})}};
    const json e8b = {{"kind", "c8"}, {"recipe", {{"kind", "e8_commutant"}, {"factors", json::array({json{{"series", "A"}, {"n", 1}, {"level", 9}, {"coroots", json::array({c9})}}})}}}};
    CHECK(voa_name(e16).canonical == voa_name(product_spec({e8a, e8b})).canonical);  // also: the c8 recipe and the native spec of one embedding
    CHECK(identities_needed({e16, product_spec({e8a, e8b})}) == std::vector<std::string>{"e8-split"});
}

TEST_CASE("naming: the normal form of a coset recipe (slot names, unused steps, declared symmetries)") {
    const json a = json::parse(COM_A112);
    json renamed = json::parse(R"J({"kind":"c8","recipe":{"kind":"coset","ambient":"E8","steps":[["E8>D8",["E8a"],["p"]],["SO(16)>SO(8)",["p"],["q","r"]],["SO8>A112",["r"],["u","w"]]],"sub":["u"],"ext":[[[12]]]}})J");
    CHECK(voa_name(a).canonical == voa_name(renamed).canonical);            // the names of the slots do not matter
    CHECK(voa_name(a).construction_form != voa_name(renamed).construction_form);  // (the form by construction is the spec's)
    CHECK(identities_needed({a, renamed}).empty());
    json other = renamed;  // A1,12 in the first so(8) instead of the second: one VOA only by the declared symmetry
    other["recipe"]["steps"][2][1] = json::array({"q"});
    CHECK(voa_name(a).canonical == voa_name(other).canonical);
    CHECK(identities_needed({a, other}) == std::vector<std::string>{"so16-so8-so8"});
    json unused = renamed;  // a step that the subalgebra does not depend on
    unused["recipe"]["steps"].push_back(json::parse(R"J(["SO8>A112",["q"],["u2","w2"]])J"));
    CHECK(voa_name(a).canonical == voa_name(unused).canonical);
    json no_ext = renamed;  // another subalgebra: A1,12 without its extension
    no_ext["recipe"]["ext"] = nullptr;
    CHECK(voa_name(a).canonical != voa_name(no_ext).canonical);
}

TEST_CASE("naming: the identity table as data (a class of any size, products, switching ids off, a broken table)") {
    DefaultIdentities back;
    // a made-up table, for the mechanics only: three constructions declared one VOA, one of them a product
    const json fake = {{"identities",
                        json::array({json{{"id", "t1"}, {"sides", json::array({json{{"spec", affine("A2", 1)}}, json{{"spec", affine("G2", 1)}},
                                                                             json{{"spec", product_spec({affine("A1", 1), affine("A1", 3)})}}})}},
                                     json{{"id", "t2"}, {"sides", json::array({json{{"spec", product_spec({affine("A1", 2), affine("A1", 5)})}},
                                                                             json{{"spec", product_spec({affine("A1", 1), affine("A1", 6)})}}})}}})}};
    set_identities(fake);
    // the representative is the side with the most factors: the others become its factors, also inside a product
    CHECK(voa_name(affine("A2", 1)).canonical == "A1,1 x A1,3");
    CHECK(voa_name(affine("G2", 1)).canonical == "A1,1 x A1,3");
    CHECK(voa_name(product_spec({affine("G2", 1), affine("E7", 1), affine("A2", 1)})).canonical == "A1,1^2 x A1,3^2 x E7,1");
    CHECK(voa_name(affine("A2", 1)).name == "A2,1");
    // two sides that are products: the factors of the one that is not the representative are replaced where they occur
    CHECK(voa_name(product_spec({affine("A1", 6), affine("E6", 1), affine("A1", 1)})).canonical ==
          voa_name(product_spec({affine("A1", 5), affine("A1", 2), affine("E6", 1)})).canonical);
    CHECK(voa_name(product_spec({affine("A1", 6), affine("E6", 1)})).canonical == "A1,6 x E6,1");  // only one of the two factors: nothing
    CHECK(identities_needed({affine("A2", 1), affine("G2", 1)}) == std::vector<std::string>{"t1"});
    json off = fake;
    off["off"] = json::array({"t1"});
    set_identities(off);
    CHECK(voa_name(affine("A2", 1)).canonical == "A2,1");
    set_identities(json{{"off", json::array({"e8-split"})}});
    CHECK(voa_name(json::parse(V45O7_1)).canonical.rfind("Com(", 0) == 0);  // without the rule the commutant stays whole
    // a table with a side that cannot be named is an error of every naming call, never a silent "described"
    set_identities(json{{"identities", json::array({json{{"id", "bad"}, {"sides", json::array({json{{"spec", affine("A1", 1)}}, json{{"spec", json{{"kind", "nonsense"}}}}})}}})}});
    CHECK_THROWS(voa_name(affine("A1", 1)));
    set_identities(json());
    CHECK(voa_name(affine("A1", 1)).canonical == "A1,1");
}

TEST_CASE("naming: every identity of data/voa/identities.json has a reference, a basis and sides with one canonical form") {
    const json t = identities();
    REQUIRE(t.at("identities").size() >= 8);
    for (const auto& e : t.at("identities")) {
        const std::string id = e.at("id").get<std::string>();
        CHECK_MESSAGE(!e.at("reference").get<std::string>().empty(), id);
        CHECK_MESSAGE((e.at("basis") == "theorem" || e.at("basis") == "standard"), id);
        REQUIRE_MESSAGE(e.at("sides").size() >= 2, id);
        std::set<std::string> forms;
        for (const auto& sd : e.at("sides")) forms.insert(voa_name(sd.at("spec")).canonical);
        CHECK_MESSAGE(forms.size() == 1, id);
        CHECK_MESSAGE(!forms.begin()->empty(), id);
    }
    // the characters of the cheap ones (voa-admin charlib identities checks all of them to depth 30)
    for (const auto& e : t.at("identities")) {
        const std::string id = e.at("id").get<std::string>();
        if (id != "lattice-u1-16-z2" && id != "lattice-u1-2-a1" && id != "com-e7-e8") continue;
        std::set<std::string> tables;
        for (const auto& sd : e.at("sides")) {
            const auto tb = build(sd.at("spec"), 8);
            std::vector<std::string> rows;
            for (const auto& m : tb.modules) {
                std::string r = m.h.str() + ":";
                for (const auto& x : m.coeffs) r += x.str() + ",";
                rows.push_back(r);
            }
            std::sort(rows.begin(), rows.end());
            std::string key = tb.c.str();
            for (const auto& r : rows) key += "|" + r;
            tables.insert(key);
        }
        CHECK_MESSAGE(tables.size() == 1, id);
    }
}

// Identities that are redundant. Two identities with the same sides (two proofs), and
// a triangle A = B, B = C, C = A, are one class of the table; the class id joins their ids with '+', which is no id.
// The identities two constructions need are a SMALLEST set of table ids that suffices (fewest ids, then the first in
// lexicographic order): a deterministic answer, and any other sufficient set is accepted by identities_suffice.
TEST_CASE("naming: two identities that each suffice, and a triangle (identities_sufficient, identities_suffice)") {
    DefaultIdentities back;
    const json a = affine("A2", 1), b = affine("G2", 1), c = affine("F4", 1), other = affine("E7", 1);
    auto id = [](const char* name, const json& x, const json& y) {
        return json{{"id", name}, {"sides", json::array({json{{"spec", x}}, json{{"spec", y}}})}};
    };
    // ---- two proofs of one identity
    set_identities(json{{"identities", json::array({id("t1", a, b), id("t1-second-proof", a, b)})}});
    CHECK(voa_name(a).canonical == voa_name(b).canonical);
    CHECK(identities_needed({a, b}) == std::vector<std::string>{"t1"});  // one id of the table, never "t1+t1-second-proof"
    CHECK(identities_suffice({a, b}, {"t1"}));
    CHECK(identities_suffice({a, b}, {"t1-second-proof"}));  // the other proof is as good: a row that lists it is right
    CHECK(identities_suffice({a, b}, {"t1", "t1-second-proof"}));
    CHECK(!identities_suffice({a, b}, {}));
    CHECK(!identities_suffice({a, b}, {"no-such-identity"}));
    const auto none = identities_sufficient({a, other});  // not one VOA by the table: no set at all
    CHECK(!none);
    const auto by_form = identities_sufficient({a, a});  // one construction: the empty set
    REQUIRE(by_form);
    CHECK(by_form->empty());
    // ---- a triangle: any two of the three identities join all three constructions
    set_identities(json{{"identities", json::array({id("ab", a, b), id("bc", b, c), id("ca", c, a)})}});
    CHECK(identities_needed({a, b}) == std::vector<std::string>{"ab"});
    // (the forms of B and C meet at A, through A = B and C = A: the direct identity B = C is found all the same)
    CHECK(identities_needed({b, c}) == std::vector<std::string>{"bc"});
    CHECK(identities_needed({a, c}) == std::vector<std::string>{"ca"});
    CHECK(identities_needed({a, b, c}) == std::vector<std::string>{"ab", "bc"});  // two suffice; the first pair in order
    CHECK(identities_suffice({a, b}, {"bc", "ca"}));  // the other way round the triangle
    CHECK(!identities_suffice({a, b}, {"bc"}));
    CHECK(identities_suffice({a, b, c}, {"bc", "ca"}));
    CHECK(!identities_suffice({a, b, c}, {"ca"}));
    for (const auto& x : identities_needed({a, b, c})) CHECK(x.find('+') == std::string::npos);
    // the table is put back as it was by every question (ids switched off for the question do not stay off)
    CHECK(voa_name(a).canonical == voa_name(c).canonical);
    // ---- seven constructions in one class by a chain of six identities: all six are needed, each exactly once
    std::vector<json> seven;
    for (int k = 1; k <= 7; ++k) seven.push_back(affine("A1", k));
    json chain = json::array();
    for (int k = 0; k + 1 < 7; ++k) chain.push_back(id(("s" + std::to_string(k)).c_str(), seven[static_cast<size_t>(k)], seven[static_cast<size_t>(k) + 1]));
    set_identities(json{{"identities", chain}});
    CHECK(identities_needed(seven).size() == 6);
    CHECK(identities_needed({seven[0], seven[6]}).size() == 6);
    CHECK(identities_needed({seven[2], seven[3]}) == std::vector<std::string>{"s2"});
}
