// The group in the name of an extension (doc/voa-names.md, "The group of an extension"): exact quantum dimensions of
// the blocks, the decision for an extension given by its modules (kind explicit), u1_coset_extension.
#include <optional>

#include "charlib/blocks.hpp"
#include "charlib/charlib.hpp"
#include "charlib/naming.hpp"
#include "charlib/work.hpp"
#include "doctest/doctest.h"

using namespace voa::charlib;
using voa::core::Cyclo;
using voa::core::Fmpq;

namespace {

json expl(json blocks, json modules) { return {{"kind", "explicit"}, {"blocks", blocks}, {"modules", modules}}; }
json term(json labels, long mult = 1) { return json::array({labels, mult}); }
// the square of a quantum dimension as a rational, when it is one
std::optional<Fmpq> d2(const std::string& key, const json& lab) {
    const auto d = block(key).qdim(lab);
    if (!d) return std::nullopt;
    Fmpq q;
    return (*d * *d).is_rational(&q) ? std::optional<Fmpq>(q) : std::nullopt;
}
json ref_block(const std::string& table) { return {{"kind", "ref"}, {"table", table}}; }  // an identified table of the ledger
const char* const kRefCom = "96eadd2d07c8bf2873ee3291c0f5c703597e0ce3";  // Com(A1,2 x Ex(A1,1 x A1,7; Z2), V_E8), c = 19/6
const char* const kRefSce = "73cd3d9349e33292d027a541192b943bb31499ef";  // Ex(A2,1 x U1(66) x PF11; Z33), c = 59/13

}  // namespace

TEST_CASE("blocks: exact quantum dimensions (Kac-Peterson, minimal models, parafermions, free fermions)") {
    // su(2)_2 is the Ising category: 1, sqrt 2, 1
    CHECK(block("A1,2").invertible(json::array({0})) == 1);
    CHECK(block("A1,2").invertible(json::array({1})) == 0);
    CHECK(d2("A1,2", json::array({1})) == Fmpq(2));
    CHECK(block("A1,2").invertible(json::array({2})) == 1);
    // su(2)_4: the spin-1 module has dimension 2; su(2)_8: [4] is no simple current, [8] is
    CHECK(d2("A1,4", json::array({2})) == Fmpq(4));
    CHECK(block("A1,8").invertible(json::array({4})) == 0);
    CHECK(block("A1,8").invertible(json::array({8})) == 1);
    // F4,1 and G2,1 are Fibonacci: d^2 = d + 1
    CHECK(block("F4,1").invertible({0, 0, 0, 1}) == 0);
    for (const char* key : {"F4,1", "G2,1"}) {
        REQUIRE(block(key).labels().size() == 2);
        for (const auto& lab : block(key).labels()) {
            if (lab == block(key).vacuum()) continue;
            const auto d = block(key).qdim(lab);
            REQUIRE(d);
            CHECK(*d * *d == *d + Cyclo(d->field(), 1L));
            CHECK(block(key).invertible(lab) == 0);
        }
    }
    // level one, simply laced: every module is a simple current, and the block's fusion knows it
    for (const char* key : {"A3,1", "D4,1", "D5,1", "E6,1", "E7,1"})
        for (const auto& lab : block(key).labels()) {
            CHECK(block(key).invertible(lab) == 1);
            CHECK_NOTHROW(block(key).act(lab, block(key).vacuum()));
        }
    // on every affine block here, a module with a simple-current action has dimension 1, and no other has
    for (const char* key : {"A1,5", "A2,4", "B4,1", "B2,1", "C3,3", "G2,2", "A1,16", "D7,1"})
        for (const auto& lab : block(key).labels()) {
            bool act = true;
            try {
                block(key).act(lab, block(key).vacuum());
            } catch (const std::invalid_argument&) {
                act = false;
            }
            CHECK_MESSAGE(block(key).invertible(lab) == (act ? 1 : 0), key << " " << lab.dump());
        }
    // E8 at level 2: the module of weight 3/2 is a simple current that is no diagram automorphism (the one exception)
    long currents = 0;
    for (const auto& lab : block("E8,2").labels()) currents += block("E8,2").invertible(lab) == 1;
    CHECK(block("E8,2").labels().size() == 3);
    CHECK(currents == 2);
    // minimal models: M(4,3) = 1, sigma, epsilon; the current of M(5,4) is (1,4) = (3,1)
    CHECK(d2("M(4,3)", {1, 2}) == Fmpq(2));
    CHECK(block("M(4,3)").invertible({2, 1}) == 1);
    CHECK(block("M(4,3)").invertible({1, 3}) == 1);
    CHECK(block("M(5,4)").invertible({1, 4}) == 1);
    CHECK(block("M(5,4)").invertible({3, 1}) == 1);
    CHECK(d2("M(5,4)", {2, 1}) == Fmpq(2));
    CHECK(block("M(6,5)").invertible({3, 1}) == 0);
    CHECK(block("M(18,17)").invertible({1, 17}) == 1);
    CHECK(block("M(18,17)").invertible({1, 9}) == 0);
    // U1, parafermions, free fermions
    CHECK(block("U1(4)").invertible(2) == 1);
    CHECK(block("PF11").invertible({0, 4}) == 1);
    CHECK(block("PF11").invertible({2, 0}) == 0);
    CHECK(block("SO(17)_1").invertible("V") == 1);
    CHECK(block("SO(17)_1").invertible("S") == 0);
    CHECK(d2("SO(17)_1", "S") == Fmpq(2));
    CHECK(d2("SO(1)_1", "S") == Fmpq(2));
    CHECK(d2("SO(3)_1", "S") == Fmpq(2));
    CHECK(block("SO(16)_1").invertible("S") == 1);
    CHECK(block("U1+(6)").invertible("r1") == -1);  // no formula: not decided by the block
    // global dimensions
    auto D2 = [](const char* key) { return *global_dimension2(block(key)); };
    auto is = [](const Cyclo& x, long n) {
        Fmpq q;
        return x.is_rational(&q) && q == Fmpq(n);
    };
    CHECK(is(D2("A1,1"), 2));
    CHECK(is(D2("A1,2"), 4));
    CHECK(is(D2("M(4,3)"), 4));
    CHECK(is(D2("U1(6)"), 6));
    CHECK(is(D2("D4,1"), 4));
    CHECK(is(D2("E8,1"), 1));
    CHECK(is(D2("SO(17)_1"), 4));
    CHECK(is(D2("B8,1"), 4));
    CHECK(D2("Potts3") == D2("PF3"));               // the three-state Potts model, twice
    CHECK(D2("M(6,5)") == D2("Potts3") * Cyclo(D2("Potts3").field(), 4L));  // a Z2 extension divides D^2 by 4
    CHECK_FALSE(global_dimension2(block("U1+(6)")).has_value());
}

TEST_CASE("naming: the group of an extension given by its modules (doc/voa-names.md, The group of an extension)") {
    // a Z2 extension: two simple currents with a known fusion
    const json z2 = expl({"A1,2", "A1,2"}, {json::array({term({{0}, {0}}), term({{2}, {2}})}), json::array({term({{1}, {1}})})});
    CHECK(voa_name(z2).name == "Ex(A1,2^2; Z2)");
    CHECK(voa_name(z2).tex == "\\mathrm{Ex}_{\\mathbb{Z}_{2}}(A_{1,2}^{\\otimes 2})");
    CHECK(voa_name(z2).family == "extension");
    {
        const auto t = extension_tests(z2);
        REQUIRE(t.size() == 1);
        CHECK(t[0].name == "Ex(A1,2^2; Z2)");
        CHECK(t[0].modules == 2);
        CHECK(t[0].group == "Z2");
    }
    // not by simple currents: two modules, but F4,1 [0001] has the dimension of the golden ratio (V6.8); A1,10 in B2,1
    const json f4 = expl({"F4,1", "M(6,5)"}, {json::array({term({{0, 0, 0, 0}, {1, 1}}), term({{0, 0, 0, 1}, {3, 1}})})});
    CHECK(voa_name(f4).name == "Ex(F4,1 x M(6,5))");
    CHECK(extension_tests(f4).at(0).group.empty());
    CHECK(extension_tests(f4).at(0).modules == 2);
    CHECK(voa_name(expl({"A1,10"}, {json::array({term({{0}}), term({{6}})}), json::array({term({{3}}), term({{7}})})})).name == "Ex(A1,10)");
    // three modules of size 4: the spinor of B8,1 is no simple current (the catalogue's calB models; V36o5.1)
    CHECK(voa_name({{"kind", "catalogue"}, {"models", {"calB_1"}}}).name == "Ex(B8,1 x M(4,3) x M(5,4))");
    CHECK(extension_tests({{"kind", "catalogue"}, {"models", {"calB_1"}}}).at(0).modules == 3);
    // a module of the base twice: no group, whatever the modules are
    CHECK(voa_name(expl({"A1,2", "A1,2"}, {json::array({term({{0}, {0}}), term({{2}, {2}}, 2)})})).name == "Ex(A1,2^2)");
    // a group that is not cyclic, and the standard form (invariant factors): Z2xZ2, Z6 (never Z2xZ3)
    const json v = {0, 0, 0, 0}, a = {1, 0, 0, 0}, s = {0, 0, 1, 0}, c = {0, 0, 0, 1};
    CHECK(voa_name(expl({"D4,1", "D4,1"}, {json::array({term({v, v}), term({a, a}), term({s, s}), term({c, c})})})).name == "Ex(D4,1^2; Z2xZ2)");
    {
        json vac = json::array();
        for (long x = 0; x < 3; ++x)
            for (long y = 0; y < 2; ++y) {
                const json w = x == 0 ? json{0, 0} : x == 1 ? json{1, 0} : json{0, 1};
                vac.push_back(term({w, w, w, {y}, {y}, {y}, {y}}));
            }
        CHECK(voa_name(expl({"A2,1", "A2,1", "A2,1", "A1,1", "A1,1", "A1,1", "A1,1"}, {vac})).name == "Ex(A1,1^4 x A2,1^3; Z6)");
    }
    // Z4: the spinor classes of D5,1 against U1(4)... the group comes from the orders of the elements, not from their number
    CHECK(voa_name(expl({"A3,1", "A3,1"}, {json::array({term({{0, 0, 0}, {0, 0, 0}}), term({{1, 0, 0}, {0, 0, 1}}), term({{0, 1, 0}, {0, 1, 0}}),
                                                         term({{0, 0, 1}, {1, 0, 0}})})}))
              .name == "Ex(A3,1^2; Z4)");
    // currents that are not closed under fusion: not an extension, the construction is refused (described)
    CHECK(voa_name(expl({"A3,1", "A3,1"}, {json::array({term({{0, 0, 0}, {0, 0, 0}}), term({{1, 0, 0}, {0, 0, 1}})})})).described());
    // the vacuum module is the vacuum of the base: V is the base, a product (the trivial group is not written)
    CHECK(voa_name(expl({"A1,1", "A1,2"}, {json::array({term({{0}, {0}})}), json::array({term({{1}, {0}})})})).name == "A1,1 x A1,2");
    CHECK(voa_name(expl({"A1,1", "A1,2"}, {json::array({term({{0}, {0}})})})).family == "product");
}

TEST_CASE("naming: the group of an extension with a ref block (V25o6.1, V412o65.2)") {
    // U1(4) x Com(A1,2 x Ex(A1,1 x A1,7; Z2), V_E8) extended by (2, the primary of weight 1/2): the charge of the second
    // module against the current 1 of U1(4) is 1/2, so it is taken as a simple current of order 2 (the charge
    // criterion, under review: doc/voa-names.md, "The group of an extension")
    const json mods = {json::array({term({0, 0}), term({2, 1})}), json::array({term({0, 1}), term({2, 0})})};
    const json v25 = expl({"U1(4)", ref_block(kRefCom)}, mods);
    CHECK(voa_name(v25).name == "Ex(U1(4) x Com(A1,2 x Ex(A1,1 x A1,7; Z2), V_E8); Z2)");
    CHECK(voa_name(v25).family == "extension");
    CHECK(extension_tests(v25).at(0).group == "Z2");
    // the group is relative to the base that is written: the inner Z33 does not enter
    const json v412 = expl({"A1,3", ref_block(kRefSce)}, {json::array({term({{0}, 0}), term({{3}, 1})})});
    CHECK(voa_name(v412).name == "Ex(A1,3 x Ex(A2,1 x U1(66) x PF11; Z33); Z2)");
    // a product with a holomorphic VOA keeps it
    CHECK(voa_name({{"kind", "product"}, {"factors", {v25, {{"kind", "holomorphic"}, {"V1", "E8,1"}, {"c", 8}}}}}).name ==
          "Ex(U1(4) x Com(A1,2 x Ex(A1,1 x A1,7; Z2), V_E8); Z2) x V_E8");
    // a module that is no simple current of a plain block decides it without the ref block
    CHECK(voa_name(expl({"A1,8", ref_block(kRefCom)}, {json::array({term({{0}, 0}), term({{4}, 1})})})).name ==
          "Ex(A1,8 x Com(A1,2 x Ex(A1,1 x A1,7; Z2), V_E8))");
    // undecided: the current [2] of A1,2 has charge 0 against every current of A1,2, so nothing separates the two
    // modules, and the fusion rules of the ref block are not known. No guess: the construction is described, with the
    // reason. (The weights are integral: 1/2 + 1/2. A1,4 with [4] would have the weight 3/2 and be no VOA: see the
    // test of the non-integral weight below.)
    const auto und = voa_name(expl({"A1,2", ref_block(kRefCom)}, {json::array({term({{0}, 0}), term({{2}, 1})})}));
    CHECK(und.described());
    CHECK(und.family.empty());
    CHECK(und.error.find("not decided") != std::string::npos);
    CHECK_THROWS_AS(extension_tests(expl({"A1,2", ref_block(kRefCom)}, {json::array({term({{0}, 0}), term({{2}, 1})})})), std::invalid_argument);
}

TEST_CASE("naming: u1_coset_extension takes the group of its charges (V8.16)") {
    json s = {{"kind", "u1_coset_extension"}, {"block", "C3,3"}, {"lattice", 18}, {"h", {{0, 0, 2}, 1}}, {"extension", {0, 6, 12}}};
    CHECK(voa_name(s).name == "Ex(Com(U1(18), C3,3); Z3)");
    s["extension"] = {0, 9};
    CHECK(voa_name(s).name == "Ex(Com(U1(18), C3,3); Z2)");
    s["extension"] = {0, 6, 12, 18, 24};  // the same charges mod 18: three elements, not five
    CHECK(voa_name(s).name == "Ex(Com(U1(18), C3,3); Z3)");
    s["extension"] = {0, 6};  // not a subgroup of Z18: refused
    CHECK(voa_name(s).described());
    CHECK(voa_name(s).error.find("not a subgroup") != std::string::npos);
}

TEST_CASE("charlib: the vacuum module of a mirror extension over its base (V70o9.3)") {
    const json spec = {{"kind", "mirror_extension"},
                       {"extension", {{"parent", "A5,1"}, {"children", {"A2,5"}}, {"currents", {{{0, 1, 0, 0, 0}, {{5, 0}}}}}}},
                       {"source", {{"type", "affine"}, {"big", "G2,5"}, {"sub", {{{"series", "A"}, {"n", 2}, {"level", 5}, {"coroots", {{0, 1}, {1, 1}}}}}}}}};
    CHECK(voa_name(spec).name == "Ex(A5,1 x Com(A2,5, G2,5))");
    const json mv = mirror_vacuum_terms(spec, 6);
    CHECK(mv.at("parent") == "A5,1");
    // the adjoint of A5 is 8 + 27 over A2: the vacuum module of A5,1 holds the module [2,2] of A2,5 (weight 1), and so
    // does the vacuum module of G2,5. A module of the base that is no simple current: the name has no group
    bool found = false;
    for (const auto& t : mv.at("terms"))
        found = found || (t.at("f") == json{0, 0, 0, 0, 0} && t.at("eta") == json::array({json{2, 2}}));
    CHECK(found);
    CHECK(block("A2,5").invertible({2, 2}) == 0);
}

// rcft.db 8, construction.current_group (doc/voa-names.md, "The whole group of a construction"): the WHOLE group of
// the stored generators of a simple-current extension, in standard form, whatever the name shows. The specs are
// stored ones (the label of the VOA in the comment).
TEST_CASE("naming: the whole current group of a construction (construction.current_group)") {
    const auto sce = [](json blocks, json generators) {
        return json{{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", blocks}, {"generators", generators}}}};
    };
    // V55o7.2: the name writes the parts as atoms, U1(4) x Ex(E6,1 x M(7,6)_D; Z3); the spec is one extension of
    // TriPotts3 x U1(16) x E6,1 by one generator of order 6
    const json v55 = sce({"TriPotts3", "U1(16)", "E6,1"}, json::array({json::array({json::array({0, 1}), 8, json::array({0, 0, 0, 0, 0, 1})})}));
    CHECK(voa_name(v55).name == "U1(4) x Ex(E6,1 x M(7,6)_D; Z3)");
    auto g = current_group_of(v55);
    REQUIRE(g);
    CHECK(g->group == "Z6");
    REQUIRE(g->blocks);
    CHECK(*g->blocks == std::vector<std::string>{"TriPotts3", "U1(16)", "E6,1"});
    // invariant factors, not the generators as stored: Z2 x Z4 (V12o5.4), Z12 from one generator (V54o19.1)
    g = current_group_of(sce({"U1(16)", "PF8"}, json::array({json::array({0, json::array({0, 8})}), json::array({4, json::array({0, 4})})})));
    REQUIRE(g);
    CHECK(g->group == "Z2xZ4");
    g = current_group_of(sce({"A1,1", "PF36"}, json::array({json::array({json::array({1}), json::array({0, 6})})})));
    REQUIRE(g);
    CHECK(g->group == "Z12");
    // a product of two extensions: the product of their groups in standard form (Z3 x Z2 = Z6, Z2 x Z2 stays)
    const json z3 = {{"kind", "sl3_parafermion_extension"}, {"k", 7}, {"beta", {1, 3}}};  // Ex(PF(A2,7); Z7), V18o5.1
    g = current_group_of(z3);
    REQUIRE(g);
    CHECK(g->group == "Z7");
    CHECK(!g->blocks);  // the base is no product of blocks: no dimension check
    const json z12 = sce({"A1,1", "PF36"}, json::array({json::array({json::array({1}), json::array({0, 6})})}));
    g = current_group_of({{"kind", "product"}, {"factors", {z3, z12}}});
    REQUIRE(g);
    CHECK(g->group == "Z84");
    g = current_group_of({{"kind", "product"}, {"factors", {z12, z12}}});
    REQUIRE(g);
    CHECK(g->group == "Z12xZ12");
    // u1_coset_extension: the group of its charges (V8.16)
    g = current_group_of({{"kind", "u1_coset_extension"}, {"block", "C3,3"}, {"lattice", 18}, {"extension", {0, 6, 12}},
                          {"h", json::array({json::array({0, 0, 2}), 1})}});
    REQUIRE(g);
    CHECK(g->group == "Z3");
    // not a simple-current extension: no group (NULL in the table), also for an extension with no generator
    CHECK(!current_group_of({{"kind", "affine"}, {"g", "A1"}, {"k", 1}}));
    CHECK(!current_group_of({{"kind", "holomorphic"}, {"c", 24}, {"V1", "A1,4^12"}}));
    CHECK(!current_group_of(sce({"A1,1"}, json::array())));
    CHECK(!current_group_of({{"kind", "product"}, {"factors", {json{{"kind", "affine"}, {"g", "A1"}, {"k", 1}}, json{{"kind", "affine"}, {"g", "G2"}, {"k", 1}}}}}));
}

// Names over a set are names of constructions: a VOA has any number of them, so a spec can occur again under
// another key (schema 8: `voa-admin charlib names` over the table `construction`). Equal forms get equal names and are
// reported as one unresolved group; nothing here says they are one VOA or two.
TEST_CASE("naming: several constructions of one VOA in one set (1 and 3 constructions)") {
    const json a11 = {{"kind", "affine"}, {"g", "A1"}, {"k", 1}};
    const json sce = {{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"A1,1"}}, {"generators", json::array()}}}};
    const json u12 = {{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", {"U1(2)"}}, {"generators", json::array()}}}};
    const json g21 = {{"kind", "affine"}, {"g", "G2"}, {"k", 1}};
    const auto one = voa_names({g21});
    CHECK(one.names[0].name == "G2,1");
    CHECK(one.unresolved.empty());
    const auto set = voa_names({a11, sce, u12, g21});
    CHECK(set.names[0].name == "A1,1");
    CHECK(set.names[1].name == "A1,1");
    CHECK(set.names[2].name == "U1(2)");
    CHECK(set.names[0].construction_form == set.names[1].construction_form);  // one VOA by construction
    CHECK(set.names[0].construction_form != set.names[2].construction_form);  // not by construction ...
    CHECK(set.names[0].canonical == set.names[2].canonical);                  // ... but by the identity lattice-u1-2-a1
    CHECK(identities_needed({a11, u12}) == std::vector<std::string>{"lattice-u1-2-a1"});
    CHECK(identities_needed({a11, sce}).empty());
    REQUIRE(set.unresolved.size() == 1);
    CHECK(set.unresolved[0] == std::vector<size_t>{0, 1});
}

// The whole group for every recipe kind whose name can write a group. A manual theory
// times blocks (product_manual) is named `A1,1 x Ex(A3,3 x D7,1; Z4)`; its group is the one of the same VOA written as
// a product, not NULL.
TEST_CASE("naming: the whole current group of a manual theory times blocks (recipe product_manual)") {
    const json pm = json::parse(R"J({"kind":"c8","recipe":{"kind":"product_manual","manual":["isolated","683","94/7","106","Ex(A3,3 D7,1)"],"blocks":["A1,1"]}})J");
    CHECK(voa_name(pm).name == "A1,1 x Ex(A3,3 x D7,1; Z4)");
    const auto st = current_group_status(pm);
    REQUIRE(st.group);
    CHECK(st.group->group == "Z4");
    CHECK(st.undecided.empty());
    // the same VOA as a product of the manual theory and the block: the same group
    const json manual = {{"kind", "manual"}, {"source", "isolated"}, {"id", 683}, {"family", nullptr}, {"c", "94/7"}, {"n1", 106}, {"theory", "Ex(A3,3 D7,1)"}};
    const auto as_product = current_group_of({{"kind", "product"}, {"factors", {json{{"kind", "affine"}, {"g", "A1"}, {"k", 1}}, manual}}});
    REQUIRE(as_product);
    CHECK(as_product->group == "Z4");
    // with a second block that is itself no extension the group stays; with none it is the manual theory's
    json two = pm;
    two["recipe"]["blocks"] = {"A1,1", "G2,1"};
    REQUIRE(current_group_of(two));
    CHECK(current_group_of(two)->group == "Z4");
}

// "No group" and "not decided" are two answers: a spec whose name is refused has
// no group AND says why; it is never NULL by accident, and never a group for a spec that has no name.
TEST_CASE("naming: a group that cannot be decided is said, not NULL by accident (current_group_status)") {
    const auto sce = [](json blocks, json generators) {
        return json{{"kind", "c8"}, {"recipe", {{"kind", "sce"}, {"blocks", blocks}, {"generators", generators}}}};
    };
    // decided, and none: an affine VOA, an extension without a generator
    auto st = current_group_status({{"kind", "affine"}, {"g", "A1"}, {"k", 1}});
    CHECK(!st.group);
    CHECK(st.undecided.empty());
    st = current_group_status(sce({"A1,1"}, json::array()));
    CHECK(!st.group);
    CHECK(st.undecided.empty());
    // the refused U1 case: sce(U1(16); [4]) has no name (the current 4 has weight 1/2: no VOA), and no group (not Z4)
    const json refused = sce({"U1(16)"}, json::array({json::array({4})}));
    CHECK(voa_name(refused).described());
    st = current_group_status(refused);
    CHECK(!st.group);
    CHECK(!st.undecided.empty());
    CHECK(!current_group_of(refused));
    // a spec the naming code does not know at all: undecided with the reason, no exception swallowed into "no group"
    st = current_group_status({{"kind", "c8"}, {"recipe", {{"kind", "no-such-recipe"}}}});
    CHECK(!st.group);
    CHECK(!st.undecided.empty());
    // an extension whose group is not decided (the test above: A1,2 with a ref block)
    st = current_group_status(expl({"A1,2", ref_block(kRefCom)}, {json::array({term({{0}, 0}), term({{2}, 1})})}));
    CHECK(!st.group);
    CHECK(st.undecided.find("not decided") != std::string::npos);
}

// Case (c) of the decision for an extension given by its modules uses a criterion (under review) about VOAs. A spec
// whose vacuum module has a term of non-integral weight is no VOA: no group is written for it.
TEST_CASE("naming: no group from the charges when the vacuum module has a term of non-integral weight") {
    // the current [4] of A1,4 (weight 1) with the primary of weight 1/2 of the ref block: weight 3/2. The charges are
    // not asked about this spec as if it were a VOA
    const json bad = expl({"A1,4", ref_block(kRefCom)}, {json::array({term({{0}, 0}), term({{4}, 1})})});
    const auto n = voa_name(bad);
    CHECK(n.described());
    CHECK(n.error.find("no integer") != std::string::npos);
    CHECK_THROWS_AS(extension_tests(bad), std::invalid_argument);
    const auto st = current_group_status(bad);
    CHECK(!st.group);
    CHECK(!st.undecided.empty());
}
