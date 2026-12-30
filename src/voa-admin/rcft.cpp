// voa-admin rcft ...: the exact side of the rcft.db merge (doc/db-schema.md).
//
//   voa-admin rcft import-mtc --rcft rcft.db --mtc db/mtc.json [--report FILE]
//       Every normalised record of db/mtc.json into modular_data (+ modular_data_ref and the md_* tables of
//       doc/atlas-fields.md), Atlas object indices relabelled to canonical positions, float fields dropped. Labels
//       rank.ordT.letters are append-only: a datum already present is left alone, new data get the next letters of
//       their (rank, ord T), in Atlas-id order. Every computable Atlas field is cross-checked exactly first
//       (invertible objects = {d = 1}, subcategories closed under fusion and Tannakian ones with θ = 1 (±1 super),
//       condensable algebras with θ = 1 on the support, z commuting with S and T, |A|² = D² for Lagrangian ones,
//       prime factors = the restricted data by content key, symmetry generators in Aut, the property flags); a
//       failing field is reported and not stored. Prints the report (JSON).
//
//   voa-admin rcft check --snapshot S.db [--catalogue C.db] [--archive archive.db] [--depth 30] [--skip-target T,...]
//       [--charlib-cache DIR]
//       --charlib-cache: identifications are rebuilt through the charlib build cache (lib/charlib/charlib.hpp), so a
//       heavy construction is built once, not at every merge.
//       --skip-target leaves the results of the targets T (`<atlas id>@<c>`, e.g. B12-00632@253/13) out of the plan:
//       they are listed under "skipped" and stay in the working database, unmerged (a probe run that is not a merge target).
//       The merge plan of one bootstrap_data.db snapshot (read-only): per result the space data, whether it
//       may merge (complete, Λ found, every vector through mlde → exclusion → identification, no blocking flag, the
//       Ξ certificate passes, every consistent vector verified exactly, the soundness check), and per vector its
//       verdict, the exact re-verification (Part I, Sec. 2.6: Ξ P(a) to `depth`, integral and
//       non-negative, Virasoro multiplicities non-negative), the identified VOA with its rebuilt characters and row
//       map, or the exclusion with its certificate. Prints the plan (JSON); scripts/update-rcft-db.py applies it.
//       Counted results (rcft schema 3): a result the snapshot's meta row `omitted_vectors` lists (over the vector
//       limit, parked in the working database, its vectors left out of the snapshot) gets "counted": its number of candidates, the space data and the Ξ
//       certificate as above, no vectors and no soundness check (the catalogue theories of its datum and c are
//       listed); it merges as a `counted` space. A parked vector in a snapshot that holds them blocks its result.
//
//   voa-admin rcft seed --catalogue C.db [--mtc db/mtc.json] [--depth 30] [--shard K/N] [--no-classification]
//       --no-classification: only the spaces of the catalogue's theories, not the classification spaces of every datum
//       (a catalogue of its own: the exotic VOAs known by theorem, data/charlib/exotic.json). A VOA of kind exotic carries
//       the reference text of its entry. A classification space whose datum and c carry an entry of
//       data/charlib/exotic.json (a1a4 = A1,1^A4 on B21-01928 at c = 1) is blocked unless the catalogue holds that entry.
//       The known VOAs as a merge plan: every catalogue theory with 0 < c <= 24 on
//       an in-scope datum, grouped by (datum, c), plus the classification spaces (the rung c in (0, 1] of every datum,
//       the rank-one datum at c = 8, 16, 24, possibly empty). Per space Xi from the exact S, the Xi certificate; per
//       theory a read off its characters through its row map, C a + c0 = 0, and Xi P(a) = the characters exactly to
//       `depth`; theories with equal a are one vector with several VOAs: all of them are in the plan ("voas"), and the
//       merge decides nothing by the characters (a further one is stored, called the same VOA, or left pending by
//       what is recorded).
//
//   voa-admin rcft names --rcft rcft.db
//       (rcft.db 8: a name belongs to a construction; every construction is checked, a VOA shows the name of its
//       primary construction, and "no two VOAs share a name" is over the names of all their constructions. Also:
//       construction.current_group is the group computed from the spec.)
//       The checks of doc/voa-names.md on the VOAs of rcft.db (read-only): (1) name_tex is set exactly when the name
//       parses by the grammar, and is its TeX form; (3) a described VOA's name is pure text; (4) no two VOAs of one
//       character space share a name; (5) the family is one of the 13 and the one of the construction; and every
//       stored name is the one lib/charlib/naming gives over the whole table (discriminators included). Check (2), that
//       every name_tex compiles, is tests/e2e/voa-names.sh (pdflatex). Prints a report (JSON): the families, the
//       named and described VOAs, the names with a discriminator and every failure. A failure since rcft
//       schema 5: VOAs stored twice, i.e. rows with one name on the same vectors ("stored_twice", each with
//       "same_construction": do the specs have one canonical form, lib/charlib/naming.hpp), and rows with one
//       canonical construction anywhere ("same_construction"). Exit 1 on a failure.
//
//   voa-admin rcft groups --rcft rcft.db [--mirror-depth 8]
//       The group of every extension in a stored name against the size of the extension, exactly (read-only;
//       doc/voa-names.md, "The group of an extension"; src/voa-admin/groups.cpp). Exit 1 on a failure.
//
//   voa-admin rcft twice --rcft rcft.db [--depth 30] [--charlib-cache DIR] [--pairs KEEP=MERGE,...]
//       rcft.db 8 (same_characters.cpp, twice8_cmd): the VOAs of one vector that are ONE VOA by construction or by a
//       proven identity (they must be merged: one keeps its label, the constructions of the others become its
//       constructions). Per set "keep" (the VOA with the smallest id), "merge" (each with "how": construction |
//       identity and the identities), "characters" and "mergeable"; scripts/update-rcft-db.py --merge-stored-twice
//       applies it. --pairs: two VOAs of one vector that a person calls one VOA ("pair": true, "how" empty: the merge
//       writes 'decision' with its --reason); equal characters through the row maps are still required.
//       Below: the same on a database at schema 7.
//       The VOAs stored twice with the proof that they are one VOA (read-only): for every set of rows with one name
//       on the same vectors, (a) the canonical forms of the specs agree (one construction by lowering: products
//       reordered, catalogue models, recipes and manual theories lowered, simple-current extensions split over their
//       blocks; nothing else is identified), and (b) the characters built from each spec agree exactly, weight and
//       `depth` coefficients, module by module through the stored row maps, on every vector. The row that stays is
//       the one whose construction is not of an earlier kind (catalogue, c8, manual: specs of the earlier databases);
//       no such row, or several: no rule. Prints the plan (JSON): per set "keep", "retire", "same_construction",
//       "characters", "mergeable" and "why"; scripts/update-rcft-db.py --merge-stored-twice applies it.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <string>

#include "charlib/charlib.hpp"
#include "charlib/naming.hpp"
#include "core/canonical.hpp"
#include "core/md_ops.hpp"
#include "core/modular_data.hpp"
#include "core/sha256.hpp"
#include "engine/schema.hpp"
#include "engine/sqlite.hpp"
#include "exclude/exclude.hpp"
#include "ident/search.hpp"
#include "mlde/mlde.hpp"
#include "nlohmann/json.hpp"
#include "vvmf/certificate.hpp"
#include "vvmf/orbits.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"
#include "voas.hpp"

using nlohmann::json;
using voa::core::Cyclo;
using voa::core::Fmpq;
using voa::core::Fmpz;
using voa::core::ModularData;
using voa::engine::Db;
using voa::engine::Stmt;
using voa::engine::Transaction;

namespace {

std::string opt(int argc, char** argv, const char* name, const std::string& dflt = "") {
    for (int i = 0; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
    return dflt;
}

// ------------------------------------------------------------------------------------------- import-mtc
// JSON without its float members (the Atlas floats are never stored, doc/atlas-fields.md)
json strip_floats(const json& x) {
    if (x.is_object()) {
        json o = json::object();
        for (auto it = x.begin(); it != x.end(); ++it)
            if (!it.value().is_number_float()) o[it.key()] = strip_floats(it.value());
        return o;
    }
    if (x.is_array()) {
        json a = json::array();
        for (const auto& v : x)
            if (!v.is_number_float()) a.push_back(strip_floats(v));
        return a;
    }
    return x;
}

std::string letters(long i) {  // 0 -> a, 25 -> z, 26 -> aa (bijective base 26)
    std::string s;
    for (long n = i + 1; n > 0; n = (n - 1) / 26) s.insert(s.begin(), static_cast<char>('a' + (n - 1) % 26));
    return s;
}

struct Relabel {
    std::vector<int> pos;  // Atlas index -> canonical position
    int idx(const json& a) const { return pos.at(a.get<size_t>()); }
    json list(const json& v) const {  // a list of object indices
        json o = json::array();
        for (const auto& a : v) o.push_back(idx(a));
        return o;
    }
    json sorted_list(const json& v) const {
        std::vector<int> o;
        for (const auto& a : v) o.push_back(idx(a));
        std::sort(o.begin(), o.end());
        return o;
    }
    json vec(const json& v) const {  // a vector indexed by objects
        json o = json::array();
        for (size_t i = 0; i < v.size(); ++i) o.push_back(nullptr);
        for (size_t i = 0; i < v.size(); ++i) o[static_cast<size_t>(pos.at(i))] = v[i];
        return o;
    }
    json perm(const json& p) const {  // a -> p[a] in Atlas labels, as canonical sigma
        std::vector<int> s(pos.size());
        for (size_t a = 0; a < p.size(); ++a) s[static_cast<size_t>(pos.at(a))] = idx(p[a]);
        return s;
    }
    json matrix(const json& z) const {
        json o = json::array();
        for (size_t i = 0; i < z.size(); ++i) o.push_back(json::array());
        for (auto& r : o)
            for (size_t j = 0; j < z.size(); ++j) r.push_back(0);
        for (size_t i = 0; i < z.size(); ++i)
            for (size_t j = 0; j < z[i].size(); ++j) o[static_cast<size_t>(pos.at(i))][static_cast<size_t>(pos.at(j))] = z[i][j];
        return o;
    }
};

struct Ctx {
    const json& rec;
    const ModularData& md;  // canonical order
    std::vector<int> N;     // N[(a*r+b)*r+c]
    int r = 0;
    Relabel L;
    json failures = json::array();
    int nab(int a, int b, int c) const { return N[static_cast<size_t>((a * r + b) * r + c)]; }
    bool h0(int a) const { return md.h[static_cast<size_t>(a)] == Fmpq(0); }
    void fail(const std::string& field, const std::string& why) { failures.push_back({{"field", field}, {"why", why}}); }
};

bool closed(const Ctx& x, const std::vector<int>& objs) {
    std::set<int> s(objs.begin(), objs.end());
    if (!s.count(0)) return false;
    for (int a : objs)
        for (int b : objs)
            for (int c = 0; c < x.r; ++c)
                if (x.nab(a, b, c) && !s.count(c)) return false;
    return true;
}

Cyclo dim_sum(const Ctx& x, const std::vector<int>& objs) {
    Cyclo t(x.md.K);
    for (int a : objs) t += x.md.d(a) * x.md.d(a);
    return t;
}

int import_mtc(int argc, char** argv) {
    const std::string rpath = opt(argc, argv, "--rcft"), mpath = opt(argc, argv, "--mtc", "db/mtc.json"), report_path = opt(argc, argv, "--report");
    if (rpath.empty()) throw std::invalid_argument("--rcft is required");
    std::ifstream in(mpath);
    const json doc = json::parse(in);
    std::vector<const json*> recs;
    std::map<std::string, const json*> by_atlas;
    for (const auto& r : doc.at("records")) {
        recs.push_back(&r);
        by_atlas[r.at("atlas_id").get<std::string>()] = &r;
    }
    std::sort(recs.begin(), recs.end(), [](const json* a, const json* b) { return a->at("atlas_id").get<std::string>() < b->at("atlas_id").get<std::string>(); });
    Db db(rpath);
    voa::engine::init_database(db, "rcft");
    Transaction tx(db);
    std::set<std::string> have;
    std::map<std::pair<long, long>, long> next;  // (rank, ord T) -> letters used
    {
        Stmt s(db, "SELECT content_key, rank, conductor FROM modular_data");
        while (s.step()) {
            have.insert(s.col_text(0));
            ++next[{s.col_int(1), s.col_int(2)}];
        }
    }
    json report = {{"records", recs.size()}, {"present", 0}, {"added", 0}, {"fields_rejected", json::array()}};
    long present = 0, added = 0;
    for (const json* rp : recs) {
        const json& rec = *rp;
        const std::string key = rec.at("content_key").get<std::string>();
        if (have.count(key)) {
            ++present;
            continue;
        }
        const ModularData md = voa::core::modular_data_from_normalised(rec);
        Ctx x{rec, md, {}, md.rank, {}};
        x.N.assign(static_cast<size_t>(x.r * x.r * x.r), 0);
        for (const auto& f : rec.at("fusion")) {
            const int i = f[0], j = f[1], k = f[2], n = f[3];
            x.N[static_cast<size_t>((i * x.r + j) * x.r + k)] = n;
            x.N[static_cast<size_t>((j * x.r + i) * x.r + k)] = n;
        }
        for (const auto& p : rec.at("atlas_to_canonical")) x.L.pos.push_back(p.get<int>());
        const json& A = rec.at("atlas");
        const json& PR = A.at("propertiesAndRealizations");
        const json& IS = A.at("invertibleObjectsAndSymmetryGroups");
        const json& FS = A.at("fusionSubcategories");
        const json& CO = A.at("condensations");
        const json cond = CO.value("condensation", json::object());
        const Cyclo one(md.K, 1L);
        // ---- modular_data + ref
        const long rank = rec.at("rank").get<long>(), ordT = rec.at("ord_T").get<long>();
        const std::string label = std::to_string(rank) + "." + std::to_string(ordT) + "." + letters(next[{rank, ordT}]++);
        Stmt(db, "INSERT INTO modular_data (label, content_key, rank, conductor, c_mod8, h, s_hat, dual, n_selfdual, n_pairs) "
                 "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)")
            .bind(1, label).bind(2, key).bind(3, static_cast<std::int64_t>(rank)).bind(4, static_cast<std::int64_t>(rec.at("N").get<long>()))
            .bind(5, rec.at("c_mod8").get<std::string>()).bind(6, rec.at("h").dump()).bind(7, rec.at("S").dump()).bind(8, rec.at("dual").dump())
            .bind(9, rec.at("n_selfdual").get<int>()).bind(10, rec.at("n_pairs").get<int>())
            .run();
        const std::int64_t id = db.last_insert_rowid();
        Stmt(db, "INSERT INTO modular_data_ref (md_id, source, ref, object_map) VALUES (?, 'anyon-atlas', ?, ?)")
            .bind(1, id).bind(2, rec.at("atlas_id").get<std::string>()).bind(3, rec.at("atlas_to_canonical").dump()).run();
        {
            Stmt f(db, "INSERT INTO md_fusion (md_id, i, j, k, n) VALUES (?, ?, ?, ?, ?)");
            for (const auto& e : rec.at("fusion")) {
                f.bind(1, id).bind(2, e[0].get<int>()).bind(3, e[1].get<int>()).bind(4, e[2].get<int>()).bind(5, e[3].get<int>()).run();
                f.reset();
            }
        }
        // ---- md_property, with the computable flags checked
        {
            bool pointed = true, integer = true;
            int nmax = 0;
            for (int a = 0; a < x.r; ++a) {
                pointed = pointed && md.d(a) == one;
                Fmpq q;
                integer = integer && md.d(a).is_rational(&q) && fmpz_is_one(fmpq_denref(q.get()));
            }
            for (int v : x.N) nmax = std::max(nmax, v);
            bool selfdual = true;
            for (size_t a = 0; a < rec.at("dual").size(); ++a) selfdual = selfdual && rec.at("dual")[a].get<size_t>() == a;
            Fmpq D2q;
            const bool weakly = md.D2().is_rational(&D2q) && fmpz_is_one(fmpq_denref(D2q.get()));
            bool ok = true;
            auto want = [&](const char* f, bool ours) {
                if (PR.contains(f) && PR.at(f).is_boolean() && PR.at(f).get<bool>() != ours) {
                    x.fail(std::string("md_property.") + f, "Atlas " + PR.at(f).dump() + ", computed " + (ours ? "true" : "false"));
                    ok = false;
                }
            };
            want("pointed", pointed);
            want("integerDimensions", integer);
            want("selfDual", selfdual);
            want("multiplicityFree", nmax <= 1);
            want("weaklyIntegral", weakly);
            want("positiveDimensions", true);
            if (PR.value("largestFusionCoefficient", nmax) != nmax) {
                x.fail("md_property.largestFusionCoefficient", "Atlas " + PR.at("largestFusionCoefficient").dump() + ", computed " + std::to_string(nmax));
                ok = false;
            }
            if (PR.value("frobeniusSchurExponent", ordT) != ordT) {
                x.fail("md_property.frobeniusSchurExponent", "Atlas " + PR.at("frobeniusSchurExponent").dump() + ", ord T " + std::to_string(ordT));
                ok = false;
            }
            if (ok) {
                json flags = {{"prime", PR.value("prime", false)}, {"pointed", pointed}, {"self_dual", selfdual}, {"spin", PR.value("spin", false)},
                              {"multiplicity_free", nmax <= 1}, {"integer_dimensions", integer}, {"weakly_integral", weakly},
                              {"pseudo_unitary", true}, {"completely_anisotropic", cond.value("completelyAnisotropic", false)},
                              {"fusion_simple", PR.value("fusionSimple", false)}, {"prime_product", PR.value("primeProduct", json())},
                              {"based_fusion_ring_generated", PR.value("basedFusionRingGenerated", false)},
                              {"complex_fusion_ring_generated", PR.value("complexFusionRingGenerated", false)},
                              {"atlas_flags", PR.value("flags", json::array())},
                              {"subcategory_ids", {{"fusion", FS.value("fusionSubcategoryIds", json::array())},
                                                   {"bosonic", FS.value("bosonicSubcategoryIds", json::array())},
                                                   {"fermionic", FS.value("fermionicSubcategoryIds", json::array())}}}};
                const json nu2 = A.at("identifiers").value("secondFrobeniusSchurIndicators", json::array());
                Stmt(db, "INSERT INTO md_property (md_id, tags, flags, second_fs_indicators, fs_exponent, largest_fusion_coefficient, "
                         "chern_simons_eligibility) VALUES (?, ?, ?, ?, ?, ?, ?)")
                    .bind(1, id).bind(2, PR.value("propertyTags", json::array()).dump()).bind(3, flags.dump())
                    .bind(4, (nu2.size() == static_cast<size_t>(x.r) ? x.L.vec(nu2) : json::array()).dump())
                    .bind(5, static_cast<std::int64_t>(ordT)).bind(6, nmax)
                    .bind(7, PR.contains("chernSimonsEligibility") ? std::optional<std::string>(strip_floats(PR.at("chernSimonsEligibility")).dump()) : std::nullopt)
                    .run();
            }
        }
        // ---- md_symmetry: |Aut| ours; the Atlas generators must lie in our Aut
        {
            const json mds = IS.value("modularDataSymmetryGroup", json::object());
            std::set<std::vector<int>> aut;
            if (rec.contains("automorphisms"))
                for (const auto& p : rec.at("automorphisms")) aut.insert(p.get<std::vector<int>>());
            json grp = strip_floats(mds);
            bool ok = true;
            if (mds.contains("generators")) {
                json gens = json::array();
                for (const auto& g : mds.at("generators")) {
                    const json s = x.L.perm(g);
                    if (!aut.empty() && !aut.count(s.get<std::vector<int>>())) {
                        x.fail("md_symmetry.generators", "an Atlas symmetry generator is not in Aut(MTC)");
                        ok = false;
                    }
                    gens.push_back(s);
                }
                grp["generators"] = gens;
            }
            if (mds.contains("order") && mds.at("order").get<std::uint64_t>() != rec.at("aut_order").get<std::uint64_t>()) {
                x.fail("md_symmetry.order", "Atlas " + mds.at("order").dump() + ", |Aut| " + rec.at("aut_order").dump());
                ok = false;
            }
            json frg = json::array();
            for (const auto& g : IS.value("fusionRingSymmetryGroups", json::array())) {
                json e = strip_floats(g);
                if (g.contains("generators")) {
                    json gens = json::array();
                    for (const auto& p : g.at("generators")) gens.push_back(x.L.perm(p));
                    e["generators"] = gens;
                }
                frg.push_back(e);
            }
            if (ok)
                Stmt(db, "INSERT INTO md_symmetry (md_id, aut_order, automorphisms, atlas_group, fusion_ring_groups) VALUES (?, ?, ?, ?, ?)")
                    .bind(1, id).bind(2, static_cast<std::int64_t>(rec.at("aut_order").get<std::uint64_t>()))
                    .bind(3, rec.contains("automorphisms") && rec.at("aut_order").get<std::uint64_t>() <= 5040
                                 ? std::optional<std::string>(rec.at("automorphisms").dump()) : std::nullopt)
                    .bind(4, grp.dump()).bind(5, frg.dump())
                    .run();
        }
        // ---- md_invertible: the objects are exactly those with d = 1
        {
            std::vector<int> inv;
            for (int a = 0; a < x.r; ++a)
                if (md.d(a) == one) inv.push_back(a);
            for (const auto& g : IS.value("invertibleObjectGroups", json::array())) {
                const json objs = x.L.sorted_list(g.value("objectIndices", json::array()));
                const json grp = strip_floats(g.value("group", json::object()));
                if (objs.get<std::vector<int>>() != inv) {
                    x.fail("md_invertible", "objects " + objs.dump() + " are not the d = 1 objects " + json(inv).dump());
                    continue;
                }
                if (grp.contains("order") && grp.at("order").get<size_t>() != inv.size()) {
                    x.fail("md_invertible", "group order " + grp.at("order").dump() + " != " + std::to_string(inv.size()));
                    continue;
                }
                Stmt(db, "INSERT OR IGNORE INTO md_invertible (md_id, objects, generators, grp) VALUES (?, ?, ?, ?)")
                    .bind(1, id).bind(2, objs.dump()).bind(3, x.L.list(g.value("generators", json::array())).dump()).bind(4, grp.dump()).run();
            }
        }
        // ---- md_fusion_subcategory
        {
            auto add = [&](const json& e, const std::string& kind) {
                const std::vector<int> objs = x.L.sorted_list(e.value("objectIndices", json::array())).get<std::vector<int>>();
                if (!closed(x, objs)) {
                    x.fail("md_fusion_subcategory", kind + " " + json(objs).dump() + " is not closed under fusion");
                    return;
                }
                for (int a : objs) {
                    const Fmpq& h = md.h[static_cast<size_t>(a)];
                    if (kind == "tannakian" && h != Fmpq(0)) {
                        x.fail("md_fusion_subcategory", "Tannakian " + json(objs).dump() + " has a twist " + h.str());
                        return;
                    }
                    if (kind == "super-tannakian" && h != Fmpq(0) && h != Fmpq(1, 2)) {
                        x.fail("md_fusion_subcategory", "super-Tannakian " + json(objs).dump() + " has a twist " + h.str());
                        return;
                    }
                }
                if (e.contains("globalDimension") && e.at("globalDimension").is_number_integer() &&
                    dim_sum(x, objs) != Cyclo(md.K, e.at("globalDimension").get<long>())) {
                    x.fail("md_fusion_subcategory", kind + " " + json(objs).dump() + ": global dimension " + e.at("globalDimension").dump());
                    return;
                }
                Stmt(db, "INSERT INTO md_fusion_subcategory (md_id, kind, objects, generators, groups, ref) VALUES (?, ?, ?, ?, ?, NULL)")
                    .bind(1, id).bind(2, kind).bind(3, json(objs).dump()).bind(4, x.L.list(e.value("generators", json::array())).dump())
                    .bind(5, e.contains("groups") ? std::optional<std::string>(strip_floats(e.at("groups")).dump()) : std::nullopt)
                    .run();
            };
            for (const auto& e : FS.value("fusionSubcategories", json::array())) add(e, "fusion");
            for (const auto& e : FS.value("tannakianSubcategories", json::array())) add(e, "tannakian");
            for (const auto& e : FS.value("superTannakianSubcategories", json::array())) add(e, "super-tannakian");
        }
        // ---- md_condensable_algebra
        {
            auto add = [&](const json& e, const std::string& state, bool check) {
                const json mult = e.contains("multiplicities") ? x.L.vec(e.at("multiplicities")) : json::array();
                bool lag = false;
                json crefs = json::array();
                for (const auto& c : e.value("condensates", json::array())) {
                    crefs.push_back(c.value("id", std::string()));
                    lag = lag || (c.value("id", std::string()) == "B01-00000" && c.value("rank", 0) == 1);
                }
                if (e.contains("condensateIds")) crefs = e.at("condensateIds");
                json mis = json::array();
                for (const auto& m : e.value("modularInvariants", json::array())) {
                    json o = strip_floats(m);
                    if (m.contains("z")) o["z"] = x.L.matrix(m.at("z"));
                    mis.push_back(o);
                }
                json conds = json::array();
                for (const auto& c : e.value("condensates", json::array())) {
                    json o = strip_floats(c);
                    if (c.contains("z")) o["z"] = x.L.matrix(c.at("z"));
                    conds.push_back(o);
                }
                if (check) {
                    if (mult.size() != static_cast<size_t>(x.r) || mult[0] != 1) {
                        x.fail("md_condensable_algebra", "n_0 != 1");
                        return;
                    }
                    Cyclo dimA(md.K);
                    for (int a = 0; a < x.r; ++a) {
                        const long n = mult[static_cast<size_t>(a)].get<long>();
                        if (n && !x.h0(a)) {
                            x.fail("md_condensable_algebra", "theta != 1 on the support (object " + std::to_string(a) + ")");
                            return;
                        }
                        dimA += Cyclo(md.K, n) * md.d(a);
                    }
                    if (lag && dimA * dimA != md.D2()) {
                        x.fail("md_condensable_algebra", "a Lagrangian algebra with |A|^2 != D^2");
                        return;
                    }
                    for (const json* zs : {&mis, &conds})
                        for (const auto& m : *zs) {
                            if (!m.contains("z")) continue;
                            const json& z = m.at("z");
                            if (z.size() != static_cast<size_t>(x.r)) continue;  // a condensate's branching z (not a modular invariant of this datum)
                            bool ok = z[0][0] == 1;
                            for (int a = 0; a < x.r && ok; ++a)
                                for (int b = 0; b < x.r && ok; ++b) {
                                    if (z[static_cast<size_t>(a)][static_cast<size_t>(b)].get<long>() && md.h[static_cast<size_t>(a)] != md.h[static_cast<size_t>(b)]) ok = false;
                                    Cyclo zs_ab(md.K), sz_ab(md.K);
                                    for (int k = 0; k < x.r; ++k) {
                                        zs_ab += Cyclo(md.K, z[static_cast<size_t>(a)][static_cast<size_t>(k)].get<long>()) * md.S[static_cast<size_t>(k)][static_cast<size_t>(b)];
                                        sz_ab += md.S[static_cast<size_t>(a)][static_cast<size_t>(k)] * Cyclo(md.K, z[static_cast<size_t>(k)][static_cast<size_t>(b)].get<long>());
                                    }
                                    ok = ok && zs_ab == sz_ab;
                                }
                            if (!ok) {
                                x.fail("md_condensable_algebra", "a modular invariant z does not commute with S and T (or z_00 != 1)");
                                return;
                            }
                        }
                }
                json flags = strip_floats(e.value("flags", json::object()));
                for (const char* k : {"condensateIdentification", "fusionLifts", "rankBounds"})
                    if (e.contains(k)) flags[k] = strip_floats(e.at(k));
                if (!conds.empty()) flags["condensates"] = conds;
                Stmt(db, "INSERT INTO md_condensable_algebra (md_id, state, guaranteed, lagrangian, multiplicities, h_a, condensate_refs, "
                         "modular_invariants, flags) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)")
                    .bind(1, id).bind(2, state).bind(3, e.value("flags", json::object()).value("guaranteed", false) ? 1 : 0).bind(4, lag ? 1 : 0)
                    .bind(5, mult.dump()).bind(6, e.contains("hA") ? std::optional<std::string>(x.L.list(e.at("hA")).dump()) : std::nullopt)
                    .bind(7, crefs.dump()).bind(8, mis.dump()).bind(9, flags.dump())
                    .run();
            };
            for (const auto& e : cond.value("algebras", json::array())) add(e, e.value("state", std::string("matched")), true);
            for (const auto& e : cond.value("rejectedCandidates", json::array())) add(e, e.value("state", std::string("rejected")), false);
            for (const auto& e : cond.value("unresolvedCandidates", json::array())) add(e, e.value("state", std::string("unresolved")), false);
        }
        // ---- md_fermionic_sector
        for (const auto& e : CO.value("fermionicNeutralSectors", json::array()))
            Stmt(db, "INSERT OR IGNORE INTO md_fermionic_sector (md_id, fermion, rank, supermodular_refs) VALUES (?, ?, ?, ?)")
                .bind(1, id).bind(2, x.L.idx(e.at("fermionIndex"))).bind(3, e.value("rank", 0)).bind(4, e.value("superModularIds", json::array()).dump()).run();
        // ---- md_decomposition: each factor = the datum restricted to its objects (content key), c additive mod 8
        {
            json decs = json::array();
            if (!PR.value("primeFactors", json::array()).empty()) decs.push_back(PR.at("primeFactors"));
            for (const auto& d : PR.value("primeDecompositions", json::array()))
                if (decs.empty() || strip_floats(d) != strip_floats(decs[0])) decs.push_back(d);
            for (size_t k = 0; k < decs.size(); ++k) {
                bool ok = true;
                Fmpq csum(0);
                std::vector<std::pair<std::string, json>> rows;
                for (const auto& f : decs[k]) {
                    const std::string fid = f.at("id").get<std::string>();
                    const json objs = x.L.sorted_list(f.at("objectIndices"));
                    rows.push_back({fid, objs});
                    auto it = by_atlas.find(fid);
                    if (it == by_atlas.end()) {
                        ok = false;  // not checkable: the factor is outside db/mtc.json
                        x.fail("md_decomposition", "factor " + fid + " is not an in-scope record (not checked)");
                        break;
                    }
                    const json& fr = *it->second;
                    ModularData sub;
                    sub.rank = static_cast<int>(objs.size());
                    sub.K = md.K;
                    for (const auto& a : objs) {
                        std::vector<Cyclo> row;
                        for (const auto& b : objs) row.push_back(md.S[a.get<size_t>()][b.get<size_t>()]);
                        sub.S.push_back(row);
                        sub.h.push_back(md.h[a.get<size_t>()]);
                    }
                    sub.c_mod8 = Fmpq(fr.at("c_mod8").get<std::string>());
                    csum = csum + sub.c_mod8;
                    if (voa::core::canonical_after_descent(sub).key != fr.at("content_key").get<std::string>()) {
                        x.fail("md_decomposition", "factor " + fid + " is not the restriction to " + objs.dump());
                        ok = false;
                        break;
                    }
                }
                if (ok && (csum - Fmpq(rec.at("c_mod8").get<std::string>())).mod(Fmpq(8)) != Fmpq(0)) {
                    x.fail("md_decomposition", "the central charges of the factors do not add up mod 8");
                    ok = false;
                }
                if (!ok) continue;
                for (size_t f = 0; f < rows.size(); ++f)
                    Stmt(db, "INSERT INTO md_decomposition (md_id, decomposition, factor, factor_ref, factor_md_id, objects) VALUES "
                             "(?, ?, ?, ?, (SELECT md_id FROM modular_data_ref WHERE source = 'anyon-atlas' AND ref = ?), ?)")
                        .bind(1, id).bind(2, static_cast<std::int64_t>(k)).bind(3, static_cast<std::int64_t>(f)).bind(4, rows[f].first)
                        .bind(5, rows[f].first).bind(6, rows[f].second.dump())
                        .run();
            }
        }
        // ---- md_realization (as given: the algebra of a known product realization lives in the ambient product, its
        //      multiplicities are indexed by the product's objects, not by this datum's)
        {
            auto add = [&](const json& e, const std::string& kind) {
                const json d = strip_floats(e);
                Stmt(db, "INSERT INTO md_realization (md_id, kind, latex, data) VALUES (?, ?, ?, ?)")
                    .bind(1, id).bind(2, kind).bind(3, e.contains("latex") ? std::optional<std::string>(e.at("latex").get<std::string>()) : std::nullopt)
                    .bind(4, d.dump()).run();
            };
            for (const auto& e : PR.value("realizations", json::array())) add(e, e.value("type", std::string("realization")));
            if (PR.contains("knownProductRealization") && !PR.at("knownProductRealization").is_null()) add(PR.at("knownProductRealization"), "known-product");
            for (const auto& e : PR.value("whitelistedRealizations", json::array())) add(e, "whitelist");
        }
        ++added;
        if (!x.failures.empty()) report["fields_rejected"].push_back({{"atlas_id", rec.at("atlas_id")}, {"label", label}, {"failures", x.failures}});
    }
    if (added == 0) {  // nothing new: no write at all (the file stays byte-identical)
        std::cout << json{{"records", recs.size()}, {"present", present}, {"added", 0}, {"records_with_rejected_fields", 0}}.dump() << "\n";
        return 0;
    }
    // decomposition factors imported later in the same run: resolve the links
    db.exec("UPDATE md_decomposition SET factor_md_id = (SELECT md_id FROM modular_data_ref r WHERE r.source = 'anyon-atlas' AND r.ref = factor_ref) "
            "WHERE factor_md_id IS NULL");
    Stmt(db, "INSERT OR REPLACE INTO meta (key, value) VALUES ('atlas_sha256', ?)")
        .bind(1, doc.at("meta").at("source").at("files").at(0).value("sha256", std::string())).run();
    Stmt(db, "INSERT OR REPLACE INTO meta (key, value) VALUES ('atlas_generated_at', ?)")
        .bind(1, doc.at("meta").at("source").at("files").at(0).value("generatedAt", std::string())).run();
    tx.commit();
    report["present"] = present;
    report["added"] = added;
    if (!report_path.empty()) std::ofstream(report_path) << report.dump(1) << "\n";
    std::cout << json{{"records", recs.size()}, {"present", present}, {"added", added}, {"records_with_rejected_fields", report["fields_rejected"].size()}}.dump() << "\n";
    return 0;
}

// ------------------------------------------------------------------------------------------- check
voa::vvmf::QVec parse_qvec(const json& v) {
    voa::vvmf::QVec o;
    for (const auto& x : v) o.emplace_back(x.is_string() ? Fmpq(x.get<std::string>()) : Fmpq(x.get<long>()));
    return o;
}

// (h mod 1, the series with h - (h mod 1) leading zeros), as lib/ident compares rows
std::pair<std::string, std::vector<Fmpz>> on_grid(const Fmpq& h, const std::vector<Fmpz>& s) {
    const Fmpq g = h.mod(Fmpq(1));
    const Fmpq sh = h - g;
    std::vector<Fmpz> out(static_cast<size_t>(fmpz_get_si(fmpq_numref(sh.get()))), Fmpz(0));
    out.insert(out.end(), s.begin(), s.end());
    return {g.str(), out};
}

struct Space {
    json record;
    ModularData md;
    voa::vvmf::ReducedData R;
    voa::vvmf::FundamentalMatrix fm;
    voa::vvmf::CharacterSpace cs;
};

// The rows of a vector as ident::Target (true weights, conjugate pairs counted twice) and its verification.
struct VectorRows {
    voa::ident::Target t;
    json verified;  // {"ok", "depth", "why"}
};

VectorRows vector_rows(const Space& sp, const voa::vvmf::QVec& a, int depth) {
    VectorRows out;
    voa::mlde::VectorOptions vo;
    vo.ladder = {};
    vo.depth = depth;
    // The merge verifies Xi P exactly (integral, non-negative, Virasoro multiplicities). The numerical S check of
    // mlde-extensions is not part of it and its result was never read here: it cost ~95% of the check.
    vo.s_check = false;
    std::string why;
    if (!sp.cs.unknowns(a)) why = "a violates the constraints C a + c0 = 0";
    voa::mlde::VectorCheck vc;
    if (why.empty()) vc = voa::mlde::check_vector(sp.cs, sp.R, a, vo);
    out.t.h = sp.R.h;
    out.t.w2 = sp.R.w2;
    for (size_t r = 0; why.empty() && r < vc.states.size(); ++r) {
        Fmpz s;
        fmpz_fdiv_q(s.get(), fmpq_numref(sp.R.h[r].get()), fmpq_denref(sp.R.h[r].get()));
        std::vector<Fmpz> row;
        for (size_t n = 0; n < vc.states[r].size(); ++n) {
            const Fmpq& x = vc.states[r][n];
            if (!fmpz_is_one(fmpq_denref(x.get())) || fmpq_sgn(x.get()) < 0) {
                why = "row " + std::to_string(r) + " coefficient " + std::to_string(n) + " = " + x.str() + " is not a non-negative integer";
                break;
            }
            if (static_cast<long>(n) >= fmpz_get_si(s.get())) row.emplace_back(fmpq_numref(x.get()));
        }
        // generic Virasoro characters (c > 1 only: at c <= 1 they overcount the null vectors)
        for (const auto& m : vc.multiplicities[r])
            if (why.empty() && Fmpq(1) < sp.R.c && (!fmpz_is_one(fmpq_denref(m.get())) || fmpq_sgn(m.get()) < 0))
                why = "row " + std::to_string(r) + ": a Virasoro multiplicity " + m.str() + " is not a non-negative integer";
        out.t.rows.push_back(row);
    }
    out.verified = {{"ok", why.empty()}, {"depth", depth}};
    if (!why.empty()) out.verified["why"] = why;
    return out;
}

// canonical primaries of the reduced rows: row r -> [r] or, for a pair representative, [r, r + n_pairs]
std::vector<std::vector<int>> row_primaries(const json& record) {
    const int nsd = record.at("n_selfdual").get<int>(), np = record.at("n_pairs").get<int>();
    std::vector<std::vector<int>> o;
    for (int r = 0; r <= nsd; ++r) o.push_back({r});
    for (int r = nsd + 1; r <= nsd + np; ++r) o.push_back({r, r + np});
    return o;
}

// module -> canonical primary from the characters (classes of equal (weight, character) are assigned in order)
std::optional<std::vector<int>> character_row_map(const std::vector<Fmpq>& h, const std::vector<std::vector<Fmpz>>& rows,
                                                  const voa::ident::Target& t, const json& record) {
    const auto prim = row_primaries(record);
    size_t L = 1u << 30;
    std::vector<std::pair<std::string, std::vector<Fmpz>>> mk, rk;
    for (size_t m = 0; m < rows.size(); ++m) mk.push_back(on_grid(h[m], rows[m]));
    for (size_t r = 0; r < t.rows.size(); ++r) rk.push_back(on_grid(t.h[r], t.rows[r]));
    for (const auto& e : mk) L = std::min(L, e.second.size());
    for (const auto& e : rk) L = std::min(L, e.second.size());
    for (auto* v : {&mk, &rk})
        for (auto& e : *v) e.second.resize(L);
    std::vector<std::vector<int>> free(prim);
    std::vector<int> out;
    for (const auto& e : mk) {
        bool hit = false;
        for (size_t r = 0; r < rk.size() && !hit; ++r)
            if (!free[r].empty() && rk[r] == e) {
                out.push_back(free[r].front());
                free[r].erase(free[r].begin());
                hit = true;
            }
        if (!hit) return std::nullopt;
    }
    for (const auto& f : free)
        if (!f.empty()) return std::nullopt;
    return out;
}

int check(int argc, char** argv) {
    const std::string snap = opt(argc, argv, "--snapshot"), cat_path = opt(argc, argv, "--catalogue"), arch_path = opt(argc, argv, "--archive");
    const int depth = std::stoi(opt(argc, argv, "--depth", "30"));
    if (snap.empty()) throw std::invalid_argument("--snapshot is required");
    if (const std::string cdir = opt(argc, argv, "--charlib-cache"); !cdir.empty()) voa::charlib::set_cache_dir(cdir);
    std::set<std::string> skip;  // targets left out of the plan, as <atlas id>@<c>
    {
        const std::string list = opt(argc, argv, "--skip-target");
        for (size_t b = 0; b < list.size();) {
            const size_t e = std::min(list.find(',', b), list.size());
            if (e > b) skip.insert(list.substr(b, e - b));
            b = e + 1;
        }
    }
    // --shard K/N: this process checks the K-th of N parts of the results; the parts together are the whole plan
    // (scripts/update-rcft-db.py runs them in parallel and joins the "results" and "skipped" lists).
    int shard_k = 0, shard_n = 1;
    if (const std::string sh = opt(argc, argv, "--shard"); !sh.empty()) {
        const auto slash = sh.find('/');
        if (slash == std::string::npos) throw std::invalid_argument("--shard K/N");
        shard_k = std::stoi(sh.substr(0, slash));
        shard_n = std::stoi(sh.substr(slash + 1));
        if (shard_n < 1 || shard_k < 0 || shard_k >= shard_n) throw std::invalid_argument("--shard K/N with 0 <= K < N");
    }
    Db db(snap, Db::Mode::read_only);
    std::optional<Db> cat, arch;
    if (!cat_path.empty()) cat.emplace(cat_path, Db::Mode::read_only);
    if (!arch_path.empty()) arch.emplace(arch_path, Db::Mode::read_only);
    json out = {{"snapshot", snap}, {"depth", depth}, {"host", db.meta("host").value_or("")}, {"code_version", db.meta("code_version").value_or("")},
                {"results", json::array()}, {"skipped", json::array()}};
    struct Res {
        std::int64_t id, target;
        std::string method, lambda, chi, resonant, a_to_p, principal, params_hash, tkey, c, mkey;
        std::int64_t algo, complete, job, finished;
        bool has_lambda;
    };
    // the results whose vectors the snapshot leaves out (meta omitted_vectors): result id -> candidates
    std::map<std::int64_t, std::int64_t> omitted;
    if (const auto ov = db.meta("omitted_vectors"))
        for (const auto& o : json::parse(*ov)) omitted[o.at("result_id").get<std::int64_t>()] = o.at("vectors").get<std::int64_t>();
    std::vector<Res> rs;
    {
        Stmt s(db, "SELECT r.id, r.target_id, r.method, r.algo_version, r.complete, r.lambda, r.chi, r.resonant, r.a_to_p, r.principal, "
                   "r.params_hash, COALESCE(r.job_id, 0), r.finished_at, t.content_key, t.c, m.content_key FROM result r "
                   "JOIN target t ON t.id = r.target_id JOIN mtc m ON m.id = t.mtc_id ORDER BY r.id");
        while (s.step())
            rs.push_back({s.col_int(0), s.col_int(1), s.col_text(2), s.col_opt_text(5).value_or(""), s.col_opt_text(6).value_or(""),
                          s.col_opt_text(7).value_or("[]"), s.col_opt_text(8).value_or(""), s.col_opt_text(9).value_or(""), s.col_text(10),
                          s.col_text(13), s.col_text(14), s.col_text(15), s.col_int(3), s.col_int(4), s.col_int(11), s.col_int(12), !s.col_null(5)});
    }
    // The parts of --shard: the cost of a result is its number of vectors, so the results are dealt, largest first,
    // to the part with the fewest vectors so far (ties: the lowest part). Every process computes the same deal.
    // A skipped target costs nothing: it is listed by part 0 and left out of the deal.
    std::set<std::int64_t> mine;
    std::map<std::int64_t, std::int64_t> n_vec;  // vectors per result in the snapshot
    {
        {
            Stmt s(db, "SELECT result_id, count(*) FROM vector GROUP BY result_id");
            while (s.step()) n_vec[s.col_int(0)] = s.col_int(1);
        }
        std::set<std::int64_t> skipped;
        if (!skip.empty()) {
            Stmt s(db, "SELECT r.id, m.atlas_id, t.c FROM result r JOIN target t ON t.id = r.target_id JOIN mtc m ON m.id = t.mtc_id");
            while (s.step())
                if (skip.count(s.col_text(1) + "@" + s.col_text(2))) skipped.insert(s.col_int(0));
        }
        std::vector<std::pair<std::int64_t, std::int64_t>> order;  // (-vectors, id): largest first, then by id
        for (const auto& r : rs) {
            if (skipped.count(r.id)) {
                if (shard_k == 0) mine.insert(r.id);
                continue;
            }
            order.push_back({-(n_vec.count(r.id) ? n_vec[r.id] : 0), r.id});
        }
        std::sort(order.begin(), order.end());
        std::vector<std::int64_t> load(static_cast<size_t>(shard_n), 0);
        for (const auto& [neg, id] : order) {
            const size_t part = static_cast<size_t>(std::min_element(load.begin(), load.end()) - load.begin());
            load[part] += 1 - neg;  // one for the space itself
            if (static_cast<int>(part) == shard_k) mine.insert(id);
        }
    }
    using clk = std::chrono::steady_clock;
    const auto secs = [](clk::time_point t0) { return std::chrono::duration<double>(clk::now() - t0).count(); };
    for (const auto& r : rs) {
        if (!mine.count(r.id)) continue;
        // timings on stderr, one line per result (a merge prints nothing else until the plan is complete)
        const auto t_res = clk::now();
        double t_cert = 0, t_rows = 0, t_build = 0, t_sound = 0;
        long n_build = 0;
        json res = {{"result_id", r.id}, {"method", r.method}, {"algo_version", r.algo}, {"complete", r.complete != 0}, {"target_key", r.tkey},
                    {"md_key", r.mkey}, {"c", r.c}, {"params_hash", r.params_hash}, {"job_id", r.job}, {"finished_at", r.finished}};
        json blocked = json::array();
        if (!r.complete) blocked.push_back("incomplete");
        if (!r.has_lambda) blocked.push_back("no bijective exponent");
        // the target's modular datum, as the modules read it
        json record;
        {
            Stmt s(db, "SELECT atlas_id, rank, conductor, c_mod8, h, s_hat, dual, automorphisms FROM mtc WHERE content_key = ?");
            s.bind(1, r.mkey);
            if (!s.step()) throw std::runtime_error("no mtc row " + r.mkey);
            const json dual = json::parse(s.col_text(6));
            int nsd = 0;
            for (size_t a = 1; a < dual.size(); ++a) nsd += dual[a].get<size_t>() == a;
            const int rank = static_cast<int>(s.col_int(1));
            record = {{"content_key", r.mkey}, {"atlas_id", s.col_text(0)}, {"rank", rank}, {"N", s.col_int(2)}, {"c_mod8", s.col_text(3)},
                      {"h", json::parse(s.col_text(4))}, {"S", json::parse(s.col_text(5))}, {"dual", dual}, {"n_selfdual", nsd},
                      {"n_pairs", (rank - 1 - nsd) / 2}};
            if (!s.col_null(7)) record["automorphisms"] = json::parse(s.col_text(7));
        }
        res["atlas_id"] = record.at("atlas_id");
        std::fprintf(stderr, "check: result %lld %s@%s (rank %d) ...\n", static_cast<long long>(r.id), record.at("atlas_id").get<std::string>().c_str(),
                     r.c.c_str(), record.at("rank").get<int>());
        if (skip.count(record.at("atlas_id").get<std::string>() + "@" + r.c)) {
            out["skipped"].push_back({{"result_id", r.id}, {"atlas_id", record.at("atlas_id")}, {"c", r.c}, {"target_key", r.tkey}});
            continue;
        }
        std::optional<Space> sp;
        if (r.has_lambda) {
            Space s{record, voa::core::modular_data_from_normalised(record), {}, {}, {}};
            s.R = voa::vvmf::reduced_from_modular(s.md, record.at("n_selfdual").get<int>(), record.at("n_pairs").get<int>(), Fmpq(r.c));
            s.fm.Lam = parse_qvec(json::parse(r.lambda));
            const auto Delta = s.R.Delta();
            for (size_t j = 0; j < s.fm.Lam.size(); ++j) {
                const Fmpq sj = Delta[j] - s.fm.Lam[j];  // row j starts at q^{Lambda_j + s_j} = q^{Delta_j}
                if (!fmpz_is_one(fmpq_denref(sj.get()))) throw std::runtime_error("Delta - Lambda is not integral");
                s.fm.s.push_back(fmpz_get_si(fmpq_numref(sj.get())));
            }
            for (const auto& row : json::parse(r.chi)) s.fm.chi.push_back(parse_qvec(row));
            for (const auto& e : json::parse(r.resonant)) s.fm.resonant[{e[0].get<int>(), e[1].get<int>(), e[2].get<int>()}] = Fmpq(e[3].get<std::string>());
            voa::mlde::VectorOptions vo;
            vo.ladder = {};
            vo.depth = depth;
            s.cs = voa::vvmf::character_space(s.fm, Delta, voa::mlde::required_space_depth(vo));
            if (!r.a_to_p.empty() && json::parse(r.a_to_p) != s.cs.a_to_p_json()) blocked.push_back("the stored a -> P map differs from the recomputed one");
            json principal = json::array();  // the coordinates of a, recomputed (as the seed does): never taken from the host
            for (const auto& [j, tt] : s.cs.coords) principal.push_back({j, tt});
            res["space"] = {{"content_key", r.tkey}, {"lambda", json::parse(r.lambda)}, {"chi", json::parse(r.chi)}, {"resonant", json::parse(r.resonant)},
                            {"a_to_p", s.cs.a_to_p_json()}, {"principal", principal}};
            // the Xi certificate (archive.db holds a passing one already: not recomputed)
            bool have = false;
            if (arch) {
                Stmt q(*arch, "SELECT certificate FROM xi_certificate WHERE space_key = ?");
                q.bind(1, r.tkey);
                if (q.step() && json::parse(q.col_text(0)).value("pass", false)) have = true;
            }
            if (!have && r.complete) {
                const auto t0 = clk::now();
                const auto cert = voa::vvmf::xi_certificate(s.R, s.fm);
                t_cert = secs(t0);
                res["xi_certificate"] = cert.to_json();
                res["xi_rigid"] = s.R.d() <= 5;
                if (!cert.pass) blocked.push_back("the Xi certificate fails");
            }
            sp = std::move(s);
        }
        // a counted space: the number of candidates, no vectors, no soundness check (the seed brings the known VOAs)
        if (const auto it = omitted.find(r.id); it != omitted.end()) {
            res["counted"] = it->second;
            if (it->second < 0) blocked.push_back("a negative number of candidates");
            if (n_vec.count(r.id) && n_vec[r.id] > 0)
                blocked.push_back("the snapshot lists the result in omitted_vectors but holds vectors of it");
            json names = json::array();
            if (cat) {
                Stmt q(*cat, "SELECT name FROM theory WHERE md_content_key = ? AND c = ? ORDER BY name");
                q.bind(1, r.mkey).bind(2, r.c);
                while (q.step()) names.push_back(q.col_text(0));
            }
            res["catalogue_theories"] = names;
            res["vectors"] = json::array();
            res["orbit_duplicates"] = 0;
            res["blocked"] = blocked;
            res["mergeable"] = blocked.empty();
            std::fprintf(stderr, "check: result %lld: counted, %lld candidates, certificate %.1f s, total %.1f s\n", static_cast<long long>(r.id),
                         static_cast<long long>(it->second), t_cert, secs(t_res));
            out["results"].push_back(res);
            continue;
        }
        // One vector per orbit of Aut (Part I, Sec. 2.6): a vector that is not the smallest of its orbit
        // is the same candidate as its representative and is left out (a snapshot from before `db orbit-reduce`).
        voa::vvmf::OrbitMaps om;
        om.maps.push_back({});
        if (sp) {
            std::vector<std::vector<int>> auts;
            if (record.contains("automorphisms"))
                for (const auto& x : record.at("automorphisms")) auts.push_back(x.get<std::vector<int>>());
            om = voa::vvmf::orbit_maps(auts, record.at("n_selfdual").get<int>(), record.at("n_pairs").get<int>(), sp->cs.coords);
        }
        long orbit_duplicates = 0;
        // vectors
        json vecs = json::array();
        // soundness (below): the catalogue theories of this datum at this c, each compared with every vector as it
        // is verified (the rows of a vector are not kept: 195,698 vectors of rank 12 to depth 30 are several GB)
        struct Known {
            voa::ident::Construction k;
            bool consistent = false, excluded = false;
        };
        std::vector<Known> known;
        if (cat && sp) {
            Stmt q(*cat, "SELECT id, name FROM theory WHERE md_content_key = ? AND c = ?");
            q.bind(1, r.mkey).bind(2, r.c);
            while (q.step()) {
                Known kn;
                kn.k.name = q.col_text(1);
                Stmt mc(*cat, "SELECT h, series FROM module_character WHERE theory_id = ? ORDER BY module");
                mc.bind(1, q.col_int(0));
                while (mc.step()) {
                    kn.k.h.emplace_back(mc.col_text(0));
                    std::vector<Fmpz> s;
                    for (const auto& x : json::parse(mc.col_text(1))) s.push_back(x.is_string() ? Fmpz(x.get<std::string>()) : Fmpz(x.get<long>()));
                    kn.k.rows.push_back(s);
                }
                known.push_back(std::move(kn));
            }
        }
        long n_seen = 0;
        Stmt v(db, "SELECT content_key, a, mlde_status, excl_status, ident_status, verdict, flags, excl_output, ident_output, mlde_output, "
                   "mlde_version, excl_version, ident_version FROM vector WHERE result_id = ? ORDER BY id");
        v.bind(1, r.id);
        long n_pending = 0, n_parked = 0;
        while (v.step()) {
            if (v.col_text(2) == "parked" || v.col_text(3) == "parked" || v.col_text(4) == "parked") ++n_parked;
            if (++n_seen % 20000 == 0)
                std::fprintf(stderr, "check: result %lld: %ld vectors read, %.0f s\n", static_cast<long long>(r.id), n_seen, secs(t_res));
            const json a = json::parse(v.col_text(1));
            long orbit_size = 1;
            if (sp && !om.trivial()) {
                const auto aq = parse_qvec(a);
                const auto o = voa::vvmf::orbit_of(om, aq);
                if (!(o.representative == aq)) {
                    ++orbit_duplicates;
                    continue;
                }
                orbit_size = o.size;
            }
            const std::string want = voa::core::sha256_hex(r.tkey + "|" + a.dump());
            const json flags = v.col_null(6) ? json::array() : json::parse(v.col_text(6));
            json e = {{"content_key", want}, {"a", a}, {"verdict", v.col_text(5)}, {"flags", flags},
                      {"versions", {{"mlde", v.col_null(10) ? json() : json(v.col_int(10))}, {"exclude", v.col_null(11) ? json() : json(v.col_int(11))},
                                    {"ident", v.col_null(12) ? json() : json(v.col_int(12))}}}};
            e["orbit_size"] = orbit_size;
            if (v.col_text(0) != want) e["snapshot_key"] = v.col_text(0);
            const std::string verdict = v.col_text(5);
            bool done = v.col_text(2) == "done" && v.col_text(3) == "done" && v.col_text(4) == "done";
            if (verdict == "excluded" && v.col_text(2) == "done" && v.col_text(3) == "done") done = true;  // identification skips them
            if (verdict == "excluded" && v.col_text(2) == "done" && json::parse(v.col_opt_text(9).value_or("{}")).value("excluded", false)) done = true;
            if (!done || verdict == "pending") {
                ++n_pending;
                e["pending"] = true;
            }
            for (const auto& f : flags) {
                const std::string fs = f.get<std::string>();
                if (fs == "mlde:s_check_failed" && verdict == "consistent") blocked.push_back("a consistent vector has the flag mlde:s_check_failed");
            }
            if (verdict == "excluded") {
                std::string test = "unknown";
                for (const auto& f : flags) {
                    const std::string fs = f.get<std::string>();
                    const auto p = fs.find(":excluded:");
                    if (p != std::string::npos) test = fs.substr(p + 10);
                }
                const json eo = json::parse(v.col_opt_text(7).value_or("{}"));
                const json mo = json::parse(v.col_opt_text(9).value_or("{}"));
                e["exclusion"] = {{"test", test}, {"reason", eo.value("reason", mo.value("detail", std::string()))},
                                  {"certificate", voa::exclude::compact(eo.contains("certificate") ? eo.at("certificate") : mo.value("certificate", json()))},
                                  {"algo_version", v.col_null(11) ? json() : json(v.col_int(11))}};
                if (sp && !known.empty()) {  // only the soundness check reads the rows of an excluded vector
                    const auto t0 = clk::now();
                    const VectorRows xr = vector_rows(*sp, parse_qvec(a), depth);
                    for (auto& kn : known) kn.excluded = kn.excluded || voa::ident::matches(kn.k, xr.t);
                    t_rows += secs(t0);
                }
            } else if (verdict == "consistent" && sp) {
                const auto t0 = clk::now();
                VectorRows vr = vector_rows(*sp, parse_qvec(a), depth);
                t_rows += secs(t0);
                e["verified"] = vr.verified;
                if (!vr.verified.at("ok").get<bool>()) blocked.push_back("a consistent vector fails the exact verification");
                const json io = json::parse(v.col_opt_text(8).value_or("{}"));
                e["status"] = "open";
                if (io.value("identified", false) && io.contains("construction") && !io.at("construction").is_null()) {
                    const json& k = io.at("construction");
                    const json spec = k.at("spec");
                    // the name, its TeX form and the family come from the spec (doc/voa-names.md), never from the host:
                    // identifications stored on a host before the guide carry the old names. The merge then adds the
                    // discriminators over the whole of rcft.db (scripts/update-rcft-db.py, voa-admin charlib names).
                    const auto nm = voa::charlib::voa_name(spec);
                    json voa = {{"content_key", voa::charlib::spec_id(spec)}, {"name", nm.name}, {"c", r.c}, {"construction", spec},
                                {"md_check", k.value("md_check", std::string())}, {"family", nm.family}};
                    voa["name_tex"] = nm.described() ? json() : json(nm.tex);
                    std::string why;
                    const auto tb0 = clk::now();
                    ++n_build;
                    try {
                        const auto tb = voa::charlib::build(spec, depth + 1);
                        std::vector<Fmpq> hs;
                        std::vector<std::vector<Fmpz>> rows;
                        for (const auto& m : tb.modules) {
                            hs.push_back(m.h);
                            rows.push_back(m.coeffs);
                        }
                        if (tb.c != Fmpq(r.c)) why = "the construction has c = " + tb.c.str();
                        std::optional<std::vector<int>> rm;
                        if (why.empty()) rm = character_row_map(hs, rows, vr.t, record);
                        if (why.empty() && !rm) why = "the rebuilt characters differ from the vector's";
                        // a catalogue theory with this spec and an exact row map on this datum: its row map, if consistent
                        if (why.empty() && cat) {
                            Stmt q(*cat, "SELECT md_content_key, row_map FROM theory WHERE content_key = ?");
                            q.bind(1, voa["content_key"].get<std::string>());
                            if (q.step()) {
                                if (q.col_opt_text(0).value_or("") == r.mkey && !q.col_null(1)) {
                                    const auto crm = json::parse(q.col_text(1)).get<std::vector<int>>();
                                    // consistent: every module's character is that of its primary's row
                                    const auto prim = row_primaries(record);
                                    bool ok = crm.size() == rows.size();
                                    for (size_t m = 0; ok && m < crm.size(); ++m) {
                                        size_t row = prim.size();
                                        for (size_t q2 = 0; q2 < prim.size(); ++q2)
                                            for (int p : prim[q2])
                                                if (p == crm[m]) row = q2;
                                        ok = row < prim.size() && (*rm)[m] >= 0;
                                        if (ok) {
                                            auto x = on_grid(hs[m], rows[m]), y = on_grid(vr.t.h[row], vr.t.rows[row]);
                                            const size_t L = std::min(x.second.size(), y.second.size());
                                            x.second.resize(L);
                                            y.second.resize(L);
                                            ok = x == y;
                                        }
                                    }
                                    if (ok) {
                                        rm = crm;
                                        voa["row_map_source"] = "catalogue";
                                    }
                                }
                            }
                        }
                        if (why.empty()) {
                            voa["row_map"] = *rm;
                            if (!voa.contains("row_map_source")) voa["row_map_source"] = "characters";
                        }
                    } catch (const std::exception& ex) {
                        why = ex.what();
                    }
                    t_build += secs(tb0);
                    if (!why.empty()) {
                        blocked.push_back("an identification does not rebuild: " + why);
                        voa["rebuild_error"] = why;
                    } else
                        e["status"] = "identified";
                    e["voa"] = voa;
                    // The identification returns groups, not a winner (lib/ident/search.hpp): the stored construction
                    // is the representative of one group; the others are passed on, with the truncation, so that the
                    // merge reports them and nothing is dropped silently. An identification made by an earlier version
                    // has no groups: then only the number of matches is known.
                    if (io.contains("groups")) {
                        json other = json::array();
                        for (const auto& g : io.at("groups"))
                            if (!g.value("chosen", false))
                                other.push_back({{"name", g.value("name", std::string())}, {"canonical", g.value("canonical", std::string())},
                                                 {"kind", g.value("kind", std::string())}, {"md_check", g.value("md_check", std::string())},
                                                 {"rebuilt", g.contains("rebuilt") ? g.at("rebuilt") : json()},
                                                 {"n_constructions", g.value("n_constructions", 1)}});  // its spec: the host's ident_output
                        e["ident_groups"] = {{"n_matches", io.value("n_matches", 0)}, {"n_groups", io.value("n_groups", 0)},
                                             {"listed", io.value("listed", json::object())}, {"truncated", io.value("truncated", false)},
                                             {"other", other}};
                    } else if (io.value("n_matches", 0) > 1) {
                        e["ident_groups"] = {{"n_matches", io.value("n_matches", 0)}, {"n_groups", nullptr}, {"other", json::array()},
                                             {"note", "identified before the identification returned groups: the other matches are not known here"}};
                    }
                }
                for (auto& kn : known) kn.consistent = kn.consistent || voa::ident::matches(kn.k, vr.t);
            }
            vecs.push_back(e);
        }
        if (n_pending) blocked.push_back(std::to_string(n_pending) + " vectors have not passed mlde -> exclusion -> identification");
        if (n_parked)
            blocked.push_back(std::to_string(n_parked) + " vectors are parked (over the vector limit): take the snapshot without "
                              "the parked vectors (listed in meta omitted_vectors) so that the result merges as a counted space");
        // soundness: every catalogue theory of this datum at this c is among the consistent vectors
        const auto ts0 = clk::now();
        if (cat && sp) {
            json sound = {{"theories", known.size()}, {"missing", json::array()}, {"excluded", json::array()}};
            for (const auto& kn : known)
                if (!kn.consistent) sound[kn.excluded ? "excluded" : "missing"].push_back(kn.k.name);
            if (!sound["missing"].empty() || !sound["excluded"].empty()) blocked.push_back("soundness: a catalogue theory of this datum is not among the consistent vectors");
            res["soundness"] = sound;
        }
        t_sound = secs(ts0);
        std::fprintf(stderr, "check: result %lld: %zu vectors, certificate %.1f s, characters %.1f s, %ld rebuilds %.1f s, soundness %.1f s, total %.1f s\n",
                     static_cast<long long>(r.id), vecs.size(), t_cert, t_rows, n_build, t_build, t_sound, secs(t_res));
        res["vectors"] = vecs;
        res["orbit_duplicates"] = orbit_duplicates;
        res["blocked"] = blocked;
        res["mergeable"] = blocked.empty();
        out["results"].push_back(res);
    }
    if (!voa::charlib::cache_dir().empty()) {
        const auto cs = voa::charlib::cache_stats();
        std::fprintf(stderr, "check: charlib cache %s: %ld hits, %ld builds, %ld written\n", voa::charlib::cache_dir().c_str(), cs.hits, cs.misses, cs.writes);
    }
    std::cout << out.dump() << "\n";
    return 0;
}

// ------------------------------------------------------------------------------------------- orbits
// voa-admin rcft orbits --rcft rcft.db [--points FILE]
//   The Aut(datum) orbit of character vectors of rcft.db spaces (Part I, Sec. 2.6), for the scripts
//   (which do no arithmetic of their own). Without --points: every character_vector, as {id, label, space_key, a,
//   representative, is_representative, orbit_size, sigma}; sigma (non-representatives only) is an automorphism,
//   as a permutation of the canonical positions, that sends a to its representative. With --points (JSON [{space_key, a}, ...]): the same for those
//   points ({space_key, a, representative, is_representative, orbit_size}; "unknown_space" when rcft.db has no such
//   space).
int orbits_cmd(int argc, char** argv) {
    const std::string rpath = opt(argc, argv, "--rcft"), points = opt(argc, argv, "--points");
    if (rpath.empty()) throw std::invalid_argument("--rcft is required");
    Db db(rpath, Db::Mode::read_only);
    struct SpaceOrbits {
        voa::vvmf::OrbitMaps om;
        std::vector<std::vector<int>> auts;        // the automorphisms (canonical positions)
        std::vector<std::vector<int>> aut_maps;    // the coordinate permutation of each ({} if it has none)
    };
    std::map<std::string, SpaceOrbits> maps;  // space content key -> maps
    auto maps_of = [&](const std::string& key) -> const SpaceOrbits* {
        const auto it = maps.find(key);
        if (it != maps.end()) return &it->second;
        Stmt s(db, "SELECT s.a_to_p, m.n_selfdual, m.n_pairs, y.automorphisms FROM character_space s JOIN modular_data m ON m.id = s.md_id "
                   "LEFT JOIN md_symmetry y ON y.md_id = m.id WHERE s.content_key = ?");
        s.bind(1, key);
        if (!s.step()) return nullptr;
        const json a_to_p = json::parse(s.col_text(0));
        std::vector<std::pair<int, int>> coords;
        for (const auto& x : a_to_p.at("coords")) coords.emplace_back(x[0].get<int>(), x[1].get<int>());
        std::vector<std::vector<int>> auts;
        if (!s.col_null(3)) {
            const json aj = json::parse(s.col_text(3));
            for (const auto& x : aj) auts.push_back(x.get<std::vector<int>>());
        }
        SpaceOrbits so;
        const int nsd = static_cast<int>(s.col_int(1)), np = static_cast<int>(s.col_int(2));
        so.om = voa::vvmf::orbit_maps(auts, nsd, np, coords);
        so.auts = auts;
        for (const auto& sigma : auts) {
            const auto one = voa::vvmf::orbit_maps({sigma}, nsd, np, coords);
            so.aut_maps.push_back(one.maps.back());  // the identity map when sigma acts trivially on the coordinates
        }
        return &maps.emplace(key, std::move(so)).first->second;
    };
    auto describe = [&](const std::string& key, const json& a) {
        json e = {{"space_key", key}, {"a", a}};
        const auto* so = maps_of(key);
        if (!so) {
            e["unknown_space"] = true;
            return e;
        }
        const auto aq = parse_qvec(a);
        const auto o = voa::vvmf::orbit_of(so->om, aq);
        if (!(o.representative == aq))  // sigma with sigma(a) = the representative: a row map r becomes sigma o r
            for (size_t k = 0; k < so->auts.size(); ++k)
                if (voa::vvmf::orbit_image(so->aut_maps[k], aq) == o.representative) {
                    e["sigma"] = so->auts[k];
                    break;
                }
        json rep = json::array();
        for (const auto& x : o.representative) {
            const Fmpz z(fmpq_numref(x.get()));
            rep.push_back(fmpz_fits_si(z.get()) ? json(fmpz_get_si(z.get())) : json(z.str()));
        }
        e["representative"] = rep;
        e["is_representative"] = o.representative == aq;
        e["orbit_size"] = o.size;
        return e;
    };
    json out = json::array();
    if (!points.empty()) {
        std::ifstream f(points);
        if (!f) throw std::runtime_error("cannot read " + points);
        const json pts = json::parse(f);
        for (const auto& p : pts) out.push_back(describe(p.at("space_key").get<std::string>(), p.at("a")));
    } else {
        Stmt v(db, "SELECT v.id, v.label, s.content_key, v.a FROM character_vector v JOIN character_space s ON s.id = v.space_id ORDER BY v.id");
        while (v.step()) {
            json e = describe(v.col_text(2), json::parse(v.col_text(3)));
            e["id"] = v.col_int(0);
            e["label"] = v.col_text(1);
            out.push_back(e);
        }
    }
    std::cout << out.dump() << "\n";
    return 0;
}

// ------------------------------------------------------------------------------------------- seed
// does every module's character (to the common depth) equal the row of the primary the row map sends it to?
bool row_map_consistent(const std::vector<int>& rm, const std::vector<Fmpq>& hs, const std::vector<std::vector<Fmpz>>& rows,
                        const voa::ident::Target& t, const json& record) {
    const auto prim = row_primaries(record);
    if (rm.size() != rows.size()) return false;
    std::vector<int> seen(static_cast<size_t>(record.at("rank").get<int>()), 0);
    for (size_t m = 0; m < rm.size(); ++m) {
        if (rm[m] < 0 || rm[m] >= static_cast<int>(seen.size()) || seen[static_cast<size_t>(rm[m])]++) return false;
        size_t row = prim.size();
        for (size_t r = 0; r < prim.size(); ++r)
            for (int q : prim[r])
                if (q == rm[m]) row = r;
        auto x = on_grid(hs[m], rows[m]), y = on_grid(t.h[row], t.rows[row]);
        const size_t L = std::min(x.second.size(), y.second.size());
        x.second.resize(L);
        y.second.resize(L);
        if (x != y) return false;
    }
    return true;
}

int seed(int argc, char** argv) {
    const std::string cat_path = opt(argc, argv, "--catalogue"), mpath = opt(argc, argv, "--mtc", "db/mtc.json"), shard = opt(argc, argv, "--shard", "0/1");
    const int depth = std::stoi(opt(argc, argv, "--depth", "30"));
    bool with_classification = true;
    for (int i = 0; i < argc; ++i)
        if (std::strcmp(argv[i], "--no-classification") == 0) with_classification = false;
    if (cat_path.empty()) throw std::invalid_argument("--catalogue is required");
    const long sk = std::stol(shard.substr(0, shard.find('/'))), sn = std::stol(shard.substr(shard.find('/') + 1));
    std::ifstream in(mpath);
    const json doc = json::parse(in);
    std::map<std::string, const json*> recs;
    for (const auto& r : doc.at("records")) recs[r.at("content_key").get<std::string>()] = &r;
    Db cat(cat_path, Db::Mode::read_only);
    struct Theory {
        std::string key, name, name_tex, family;
        json spec;
        std::vector<int> row_map;
        std::vector<Fmpq> h;
        std::vector<std::vector<Fmpz>> rows;
    };
    using Group = std::pair<std::string, std::string>;  // (md key, c)
    std::map<Group, std::vector<Theory>> groups;
    {
        Stmt q(cat, "SELECT id, content_key, name, name_tex, c, family, spec, md_content_key, row_map FROM theory "
                    "WHERE md_content_key IS NOT NULL AND row_map IS NOT NULL ORDER BY id");
        while (q.step()) {
            const Fmpq c(q.col_text(4));
            if (fmpq_sgn(c.get()) <= 0 || Fmpq(24) < c || !recs.count(q.col_text(7))) continue;
            const json spec = json::parse(q.col_text(6));
            const auto nm = voa::charlib::voa_name(spec);  // doc/voa-names.md; the merge adds the discriminators
            Theory t{q.col_text(1), nm.name, nm.described() ? std::string() : nm.tex, nm.family, spec,
                     json::parse(q.col_text(8)).get<std::vector<int>>(), {}, {}};
            Stmt mc(cat, "SELECT h, series FROM module_character WHERE theory_id = ? ORDER BY module");
            mc.bind(1, q.col_int(0));
            while (mc.step()) {
                t.h.emplace_back(mc.col_text(0));
                std::vector<Fmpz> sr;
                for (const auto& x : json::parse(mc.col_text(1))) sr.push_back(x.is_string() ? Fmpz(x.get<std::string>()) : Fmpz(x.get<long>()));
                t.rows.push_back(sr);
            }
            groups[{q.col_text(7), c.str()}].push_back(std::move(t));
        }
    }
    // the classification spaces: the rung c in (0, 1] of every datum, the rank-one datum at c = 8, 16, 24
    for (const auto& [key, r] : recs) {
        if (!with_classification) break;
        const Fmpq c0(r->at("c_mod8").get<std::string>());
        if (fmpq_sgn(c0.get()) > 0 && !(Fmpq(1) < c0)) groups[{key, c0.str()}];
        if (r->at("rank").get<int>() == 1)
            for (long c : {8L, 16L, 24L}) groups[{key, Fmpq(c).str()}];
    }
    json out = {{"seed", true}, {"catalogue", cat_path}, {"catalogue_version", cat.meta("catalogue_version").value_or("")}, {"depth", depth},
                {"shard", shard}, {"host", "seed"}, {"code_version", ""}, {"results", json::array()}};
    for (const auto& [g, theories] : groups) {
        const std::string space_key_src = g.first + "@" + g.second;
        if (static_cast<long>(std::stoul(voa::core::sha256_hex(space_key_src).substr(0, 8), nullptr, 16) % static_cast<unsigned long>(sn)) != sk) continue;
        const json& record = *recs.at(g.first);
        const Fmpq c(g.second);
        const int rank = record.at("rank").get<int>();
        // c <= 1 and rank one: classification theorems list every VOA. At c = 1 and rank 21 the list holds A1,1^A4, the
        // entry a1a4 of data/charlib/exotic.json: its catalogue must be seeded too
        const bool classification = !(Fmpq(1) < c) || rank == 1;
        json res = {{"method", "seed"}, {"algo_version", 1}, {"complete", true}, {"target_key", voa::core::sha256_hex(space_key_src)},
                    {"md_key", g.first}, {"c", g.second}, {"atlas_id", record.at("atlas_id")}, {"params_hash", "catalogue"},
                    {"result_id", 0}, {"job_id", 0}, {"finished_at", 0},
                    {"completeness", classification ? "classification" : "partial"}};
        json blocked = json::array(), rejected = json::array();
        Space sp{record, voa::core::modular_data_from_normalised(record), {}, {}, {}};
        sp.R = voa::vvmf::reduced_from_modular(sp.md, record.at("n_selfdual").get<int>(), record.at("n_pairs").get<int>(), c);
        sp.fm = voa::vvmf::fundamental_matrix(sp.R);
        if (!sp.fm.ok()) {
            blocked.push_back("no bijective exponent: " + sp.fm.failure);
            res["blocked"] = blocked;
            res["mergeable"] = false;
            res["vectors"] = json::array();
            res["theories"] = theories.size();
            out["results"].push_back(res);
            continue;
        }
        voa::mlde::VectorOptions vo;
        vo.ladder = {};
        vo.depth = depth;
        sp.cs = voa::vvmf::character_space(sp.fm, sp.R.Delta(), voa::mlde::required_space_depth(vo));
        json lam = json::array(), chi = json::array(), resn = json::array(), principal = json::array();
        for (const auto& x : sp.fm.Lam) lam.push_back(x.str());
        for (const auto& row : sp.fm.chi) {
            json r = json::array();
            for (const auto& x : row) r.push_back(x.str());
            chi.push_back(r);
        }
        for (const auto& [k, v] : sp.fm.resonant) resn.push_back({std::get<0>(k), std::get<1>(k), std::get<2>(k), v.str()});
        for (const auto& [j, t] : sp.cs.coords) principal.push_back({j, t});
        res["space"] = {{"content_key", res["target_key"]}, {"lambda", lam}, {"chi", chi}, {"resonant", resn},
                        {"a_to_p", sp.cs.a_to_p_json()}, {"principal", principal}};
        const auto cert = voa::vvmf::xi_certificate(sp.R, sp.fm);
        res["xi_certificate"] = cert.to_json();
        res["xi_rigid"] = sp.R.d() <= 5;
        const auto prim = row_primaries(record);
        // Aut(datum): a VOA gives one vector per identification Rep V = C, i.e. per row map s o (the catalogue row map),
        // s in Aut; images that move rows of different characters are different vectors
        std::vector<std::vector<int>> auts;
        if (record.contains("automorphisms") && record.at("automorphisms").is_array())
            for (const auto& x : record.at("automorphisms")) auts.push_back(x.get<std::vector<int>>());
        if (auts.empty()) {
            auts.emplace_back(static_cast<size_t>(rank));
            for (int i = 0; i < rank; ++i) auts[0][static_cast<size_t>(i)] = i;
        }
        // one vector per orbit of Aut (Part I, Sec. 2.6): of the images s o r only the one whose a is
        // the smallest of its orbit is kept, with the orbit size
        const voa::vvmf::OrbitMaps om = voa::vvmf::orbit_maps(auts, record.at("n_selfdual").get<int>(), record.at("n_pairs").get<int>(), sp.cs.coords);
        std::map<std::string, json> vecs;  // a -> vector
        for (const auto& t : theories) {
          std::set<std::vector<int>> tried;
          for (const auto& sigma : auts) {
            std::vector<int> rm(t.row_map.size());
            for (size_t k = 0; k < rm.size(); ++k)
                rm[k] = t.row_map[k] >= 0 && t.row_map[k] < static_cast<int>(sigma.size()) ? sigma[static_cast<size_t>(t.row_map[k])] : -1;
            if (!tried.insert(rm).second) continue;
            std::string why;
            json a = json::array();
            voa::vvmf::QVec aq;
            // a_{j,t}: the coefficient of q^{Delta_j + t} of the module the row map sends to row j
            for (const auto& [j, tt] : sp.cs.coords) {
                long m = -1;
                for (size_t k = 0; k < rm.size() && m < 0; ++k)
                    for (int p : prim[static_cast<size_t>(j)])
                        if (rm[k] == p) m = static_cast<long>(k);
                if (m < 0) {
                    why = "no module on row " + std::to_string(j);
                    break;
                }
                const Fmpq off = sp.R.h[static_cast<size_t>(j)] + Fmpq(tt) - t.h[static_cast<size_t>(m)];
                if (!fmpz_is_one(fmpq_denref(off.get()))) {
                    why = "the module of row " + std::to_string(j) + " has weight " + t.h[static_cast<size_t>(m)].str();
                    break;
                }
                const long idx = fmpz_get_si(fmpq_numref(off.get()));
                Fmpz v(0);
                if (idx >= 0 && idx < static_cast<long>(t.rows[static_cast<size_t>(m)].size())) v = t.rows[static_cast<size_t>(m)][static_cast<size_t>(idx)];
                else if (idx >= 0) {
                    why = "the characters are too short for the coordinates";
                    break;
                }
                Fmpq vq;
                fmpq_set_fmpz_frac(vq.get(), v.get(), Fmpz(1).get());
                aq.push_back(vq);
                a.push_back(fmpz_fits_si(v.get()) ? json(fmpz_get_si(v.get())) : json(v.str()));
            }
            if (why.empty() && !voa::vvmf::is_orbit_representative(om, aq)) continue;  // another s gives the representative
            VectorRows vr;
            if (why.empty()) {
                vr = vector_rows(sp, aq, depth);
                if (!vr.verified.at("ok").get<bool>()) why = vr.verified.value("why", std::string("verification failed"));
            }
            if (why.empty() && !row_map_consistent(rm, t.h, t.rows, vr.t, record)) why = "Xi P(a) differs from the characters (through the row map)";
            if (!why.empty()) {
                rejected.push_back({{"name", t.name}, {"why", why}, {"row_map", rm}});
                continue;
            }
            const std::string ak = a.dump();
            bool again = false;  // this VOA already realizes this vector (another s gives the same a)
            if (vecs.count(ak))
                for (const auto& x : vecs[ak]["voas"]) again = again || x.at("content_key") == voa::charlib::spec_id(t.spec);
            if (again) continue;
            if (!vecs.count(ak)) {
                std::string status = "identified";
                if (classification) status = (c == Fmpq(24) && rank == 1 && a == json::array({0})) ? "identified" : "classified";
                vecs[ak] = {{"content_key", voa::core::sha256_hex(res["target_key"].get<std::string>() + "|" + a.dump())}, {"a", a},
                            {"verdict", "consistent"}, {"status", status}, {"flags", json::array()}, {"verified", vr.verified},
                            {"versions", json::object()}, {"voas", json::array()}, {"orbit_size", voa::vvmf::orbit_of(om, aq).size}};
            }
            vecs[ak]["voas"].push_back({{"content_key", voa::charlib::spec_id(t.spec)}, {"name", t.name}, {"name_tex", t.name_tex.empty() ? json() : json(t.name_tex)}, {"c", g.second},
                                        {"family", t.family}, {"construction", t.spec}, {"row_map", rm},
                                        {"row_map_source", rm == t.row_map ? "catalogue" : "catalogue+aut"},
                                        {"md_check", "numeric"}, {"catalogue_key", t.key}});
            if (t.spec.value("kind", std::string()) == "exotic")  // the theorem and its status (data/charlib/exotic.json)
                vecs[ak]["voas"].back()["reference"] = voa::charlib::exotic_entry(t.spec.at("id").get<std::string>()).at("reference");
          }
        }
        // Every theory of a vector is passed on ("voas", in catalogue order). A character vector does not determine a
        // VOA, so nothing is decided here: the merge takes the first as a row when the vector is free, and each further
        // one is a stored VOA only by its content key, a retired key or its canonical form (one construction, or a
        // proven identity); otherwise it is stored when data/voa/same-characters.json records it as a different VOA
        // (the holomorphic VOAs of equal dim V_1) and is pending when nothing is recorded (scripts/update-rcft-db.py;
        // doc/voa-names.md, "Several VOAs on one character vector").
        json vv = json::array();
        for (auto& [k, v] : vecs) {
            v["voa"] = v["voas"][0];
            vv.push_back(v);
        }
        if (!cert.pass) blocked.push_back("the Xi certificate fails");
        if (classification && !rejected.empty()) blocked.push_back("a theory of a classification space fails the exact verification");
        // A classification space lists every VOA of its theorem. One that charlib does not build is an entry of
        // data/charlib/exotic.json on this datum at this c (a1a4 = A1,1^A4 at c = 1, rank 21) and comes from a catalogue
        // of its own: without it the space would be called complete without that VOA, so it does not merge.
        if (classification)
            for (const auto& e : voa::charlib::exotic_entries()) {
                const std::string eid = e.at("id").get<std::string>();
                if (e.at("atlas_id") != record.at("atlas_id") || !(Fmpq(e.at("c").get<std::string>()) == c)) continue;
                bool have = false;
                for (const auto& t : theories) have = have || (t.spec.value("kind", std::string()) == "exotic" && t.spec.value("id", std::string()) == eid);
                if (!have)
                    blocked.push_back("the classification lists " + e.at("name").get<std::string>() + " (the entry " + eid +
                                      " of data/charlib/exotic.json), which this catalogue does not hold");
            }
        res["vectors"] = vv;
        res["rejected"] = rejected;
        res["theories"] = theories.size();
        res["blocked"] = blocked;
        res["mergeable"] = blocked.empty();
        out["results"].push_back(res);
    }
    std::cout << out.dump() << "\n";
    return 0;
}

}  // namespace

int rcft_groups(int argc, char** argv);  // src/voa-admin/groups.cpp

int names_cmd(int argc, char** argv) {
    const std::string path = opt(argc, argv, "--rcft");
    if (path.empty()) throw std::invalid_argument("--rcft is required");
    Db db(path, Db::Mode::read_only);
    voa::admin::require_schema8(db, "rcft names");
    voa::admin::use_identities_of(db);
    // rcft.db 8: a name belongs to a construction, and a VOA shows the name of its primary construction. Every
    // construction is checked; "voa" in an entry is the label of the construction's VOA.
    struct V {
        std::string label, name, family, key;
        std::optional<std::string> tex, group;
        json spec;
        bool primary = false;
        std::int64_t id = 0, voa = 0;
    };
    std::vector<V> vs;
    {
        Stmt q(db, "SELECT v.label, c.name, c.name_tex, c.family, c.spec, c.content_key, c.current_group, c.id = v.primary_construction, c.id, v.id "
                   "FROM construction c JOIN voa v ON v.id = c.voa_id ORDER BY c.id");
        while (q.step())
            vs.push_back({q.col_text(0), q.col_text(1), q.col_text(3), q.col_text(5), q.col_opt_text(2), q.col_opt_text(6), json::parse(q.col_text(4)),
                          q.col_int(7) != 0, q.col_int(8), q.col_int(9)});
    }
    std::vector<json> specs;
    for (const auto& v : vs) specs.push_back(v.spec);
    const auto set = voa::charlib::voa_names(specs);
    const auto& fams = voa::charlib::voa_families();
    json fail = {{"tex", json::array()}, {"description", json::array()}, {"family", json::array()}, {"name", json::array()},
                 {"shared_in_space", json::array()}, {"stored_twice", json::array()}, {"same_construction", json::array()},
                 {"current_group", json::array()}};
    json families = json::object(), described = json::array(), group_undecided = json::array();
    long named = 0, with_disc = 0, with_group = 0;
    std::set<std::int64_t> voa_ids;
    auto who = [](const V& v) { return json{{"voa", v.label}, {"construction", v.key}, {"primary", v.primary}}; };
    for (size_t i = 0; i < vs.size(); ++i) {
        const auto& v = vs[i];
        voa_ids.insert(v.voa);
        families[v.family] = families.value(v.family, 0L) + 1;
        // (1) a TeX form exactly when the name parses, and the TeX form of the name
        const auto t = voa::charlib::tex_of(v.name);
        if (t.has_value() != v.tex.has_value() || (t && *t != *v.tex)) {
            json e = who(v);
            e.update({{"name", v.name}, {"name_tex", v.tex ? json(*v.tex) : json()}});
            fail["tex"].push_back(e);
        }
        if (v.tex) {
            ++named;
            with_disc += v.tex->find("\\,[") != std::string::npos;
        } else {
            described.push_back({{"voa", v.label}, {"name", v.name}});
            // (3) pure text
            if (const auto why = voa::charlib::description_problem(v.name); !why.empty()) {
                json e = who(v);
                e.update({{"name", v.name}, {"why", why}});
                fail["description"].push_back(e);
            }
        }
        if (voa::charlib::has_forbidden_token(v.name)) {
            json e = who(v);
            e.update({{"name", v.name}, {"why", "a key or a code path"}});
            fail["name"].push_back(e);
        }
        // (5) the family of the construction, one of the 13
        const auto& w = set.names[i];
        if (std::find(fams.begin(), fams.end(), v.family) == fams.end() || v.family != w.family) {
            json e = who(v);
            e.update({{"family", v.family}, {"computed", w.family}});
            fail["family"].push_back(e);
        }
        // the stored name is the naming function's
        if (v.name != w.name || (v.tex ? *v.tex : std::string()) != w.tex) {
            json e = who(v);
            e.update({{"name", v.name}, {"computed", w.name}});
            if (!w.error.empty()) e["error"] = w.error;  // why the naming code gives no name (an undecided group, ...)
            fail["name"].push_back(e);
        }
        // the whole current group is the one computed from the spec
        const auto status = voa::charlib::current_group_status(v.spec);
        const auto& g = status.group;
        with_group += v.group.has_value();
        if ((g ? std::optional<std::string>(g->group) : std::nullopt) != v.group) {
            json e = who(v);
            e.update({{"name", v.name}, {"current_group", v.group ? json(*v.group) : json()}, {"computed", g ? json(g->group) : json()}});
            fail["current_group"].push_back(e);
        }
        // a group that cannot be decided is said (it is not "no group"); `voa-admin rcft groups` fails on it where the
        // name writes a group
        if (!status.undecided.empty()) {
            json e = who(v);
            e.update({{"name", v.name}, {"why", status.undecided}});
            group_undecided.push_back(e);
        }
    }
    // (4) no two VOAs of one character space share a name (the names of all their constructions); two VOAs with one
    // name on the same vectors are a VOA stored twice. Two constructions of ONE VOA may share a name: they are the
    // same construction under two specs, or two constructions that the name does not tell apart.
    std::map<std::string, std::map<std::string, std::set<std::string>>> space_names;  // space -> name -> VOAs
    std::map<std::string, std::set<std::string>> vectors_of;                            // VOA -> its vectors
    {
        Stmt q(db, "SELECT v.label, c.name, cv.label, cs.label FROM realization r JOIN construction c ON c.id = r.construction_id "
                   "JOIN voa v ON v.id = c.voa_id JOIN character_vector cv ON cv.id = r.vector_id JOIN character_space cs ON cs.id = cv.space_id");
        while (q.step()) {
            space_names[q.col_text(3)][q.col_text(1)].insert(q.col_text(0));
            vectors_of[q.col_text(0)].insert(q.col_text(2));
        }
    }
    std::map<std::string, std::vector<size_t>> rows_of;  // VOA -> its constructions
    for (size_t i = 0; i < vs.size(); ++i) rows_of[vs[i].label].push_back(i);
    for (const auto& [space, names] : space_names)
        for (const auto& [name, voas] : names) {
            if (voas.size() < 2) continue;
            bool same = true;
            for (const auto& l : voas) same = same && vectors_of[l] == vectors_of[*voas.begin()];
            json e = {{"space", space}, {"name", name}, {"voas", voas}};
            if (!same) {
                fail["shared_in_space"].push_back(e);
                continue;
            }
            // one name on the same vectors in several VOAs: a VOA stored twice. One construction when the forms agree
            // (voa-admin rcft twice has the proof and the plan); else a person decides: one VOA, or a discriminator
            std::set<std::string> forms, with_identities;
            for (const auto& l : voas)
                for (size_t i : rows_of[l])
                    if (vs[i].name == name) {
                        forms.insert(set.names[i].construction_form);
                        with_identities.insert(set.names[i].canonical);
                    }
            e["same_construction"] = forms.size() == 1 && !forms.begin()->empty();
            e["same_voa_by_identity"] = with_identities.size() == 1 && !with_identities.begin()->empty();
            fail["stored_twice"].push_back(e);
        }
    // (VOAs with DIFFERENT names on one vector are not seen here: `voa-admin rcft same-characters` lists every vector
    // with several VOAs and fails unless every pair of them is covered by a relation)
    {  // one canonical form (one VOA, by construction or by a proven identity) in constructions of several VOAs: on the
       // same vectors they must be merged (same-characters says so too); on different vectors it is never expected,
       // and with an identity it means that the identity is wrong
        std::map<std::string, std::set<std::string>> by_form;
        for (size_t i = 0; i < vs.size(); ++i)
            if (!set.names[i].canonical.empty()) by_form[set.names[i].canonical].insert(vs[i].label);
        for (const auto& [form, labels] : by_form) {
            if (labels.size() < 2) continue;
            bool together = true;
            for (const auto& l : labels) together = together && vectors_of[l] == vectors_of[*labels.begin()];
            json e = {{"voas", labels}, {"on_the_same_vectors", together}};
            fail["same_construction"].push_back(e);
        }
    }
    // the names that constructions of different VOAs still share after the discriminators (anywhere in the table)
    json shared = json::array();
    for (const auto& g : set.unresolved) {
        std::set<std::string> labels;
        for (size_t i : g) labels.insert(vs[i].label);
        if (labels.size() > 1) shared.push_back({{"name", set.names[g[0]].name}, {"voas", labels}});
    }
    const json twice = fail["stored_twice"];
    long nfail = 0;
    for (const auto& [k, v] : fail.items()) nfail += static_cast<long>(v.size());
    const json out = {{"rcft", path}, {"voas", voa_ids.size()}, {"constructions", vs.size()}, {"named", named}, {"described", described},
                      {"with_discriminator", with_disc}, {"with_current_group", with_group},
                      {"current_group_undecided", group_undecided}, {"families", families},
                      {"shared_names", shared}, {"failures", fail}, {"failed", nfail}, {"stored_twice", twice}, {"ok", nfail == 0}};
    std::cout << out.dump(1) << "\n";
    return nfail == 0 ? 0 : 1;
}

// do the characters of two constructions agree through their row maps (module -> canonical primary): the same weight
// and the same `depth` coefficients on every primary? "" when they do, else the first difference
std::string same_characters(const voa::charlib::CharTable& A, const std::vector<int>& ra, const voa::charlib::CharTable& B,
                            const std::vector<int>& rb, int depth) {
    if (A.c != B.c) return "the central charges differ: " + A.c.str() + " and " + B.c.str();
    if (ra.size() != A.modules.size() || rb.size() != B.modules.size()) return "a row map does not have one entry for every module";
    std::map<int, size_t> pa, pb;  // primary -> module
    for (size_t m = 0; m < ra.size(); ++m)
        if (!pa.emplace(ra[m], m).second) return "a row map sends two modules to the primary " + std::to_string(ra[m]);
    for (size_t m = 0; m < rb.size(); ++m)
        if (!pb.emplace(rb[m], m).second) return "a row map sends two modules to the primary " + std::to_string(rb[m]);
    if (pa.size() != pb.size()) return "the constructions have " + std::to_string(pa.size()) + " and " + std::to_string(pb.size()) + " modules";
    for (const auto& [p, ma] : pa) {
        const auto it = pb.find(p);
        if (it == pb.end()) return "the primary " + std::to_string(p) + " is realized by one construction only";
        const auto& x = A.modules[ma];
        const auto& y = B.modules[it->second];
        if (!(x.h == y.h)) return "the weights on the primary " + std::to_string(p) + " differ: " + x.h.str() + " and " + y.h.str();
        if (static_cast<int>(x.coeffs.size()) < depth || static_cast<int>(y.coeffs.size()) < depth) return "a character is shorter than the depth";
        for (int n = 0; n < depth; ++n)
            if (!(x.coeffs[static_cast<size_t>(n)] == y.coeffs[static_cast<size_t>(n)]))
                return "coefficient " + std::to_string(n) + " on the primary " + std::to_string(p) + " differs: " +
                       x.coeffs[static_cast<size_t>(n)].str() + " and " + y.coeffs[static_cast<size_t>(n)].str();
    }
    return "";
}

int twice8_cmd(Db& db, int argc, char** argv);  // same_characters.cpp: rcft.db 8

// twice on a database at schema 7 (kept for a file that is not migrated; rcft.db 8: twice8_cmd)
int twice_cmd(int argc, char** argv) {
    const std::string path = opt(argc, argv, "--rcft");
    const int depth = std::stoi(opt(argc, argv, "--depth", "30"));
    if (path.empty()) throw std::invalid_argument("--rcft is required");
    if (const std::string cdir = opt(argc, argv, "--charlib-cache"); !cdir.empty()) voa::charlib::set_cache_dir(cdir);
    Db db(path, Db::Mode::read_only);
    if (voa::admin::schema_version(db) >= 8) return twice8_cmd(db, argc, argv);
    struct V {
        std::int64_t id;
        std::string label, name, key, c;
        json spec;
        std::map<std::string, std::pair<std::int64_t, std::vector<int>>> real;  // vector label -> (vector id, row map)
        std::string space;
    };
    std::vector<V> vs;
    std::map<std::int64_t, size_t> by_id;
    {
        Stmt q(db, "SELECT id, label, name, content_key, c, construction FROM voa ORDER BY id");
        while (q.step()) {
            by_id[q.col_int(0)] = vs.size();
            vs.push_back({q.col_int(0), q.col_text(1), q.col_text(2), q.col_text(3), q.col_text(4), json::parse(q.col_text(5)), {}, ""});
        }
    }
    {
        Stmt q(db, "SELECT r.voa_id, cv.label, cv.id, r.row_map, cs.label FROM voa_realization r JOIN character_vector cv ON cv.id = r.vector_id "
                   "JOIN character_space cs ON cs.id = cv.space_id");
        while (q.step()) {
            V& v = vs[by_id.at(q.col_int(0))];
            v.real[q.col_text(1)] = {q.col_int(2), json::parse(q.col_text(3)).get<std::vector<int>>()};
            v.space = q.col_text(4);
        }
    }
    std::vector<json> specs;
    for (const auto& v : vs) specs.push_back(v.spec);
    const auto set = voa::charlib::voa_names(specs);
    // the sets: one name, the same vectors (at least one)
    std::map<std::pair<std::string, std::string>, std::vector<size_t>> groups;  // (vectors, name) -> rows
    for (size_t i = 0; i < vs.size(); ++i) {
        if (vs[i].real.empty()) continue;
        std::string vk;
        for (const auto& [l, x] : vs[i].real) vk += l + "|";
        groups[{vk, vs[i].name}].push_back(i);
    }
    auto earlier_kind = [](const json& spec) {
        const std::string k = spec.value("kind", std::string());
        return k == "catalogue" || k == "c8" || k == "manual";
    };
    auto row = [&](size_t i) {
        json vecs = json::array();
        for (const auto& [l, x] : vs[i].real) vecs.push_back({{"label", l}, {"id", x.first}, {"row_map", x.second}});
        return json{{"label", vs[i].label},       {"id", vs[i].id},           {"content_key", vs[i].key}, {"kind", vs[i].spec.value("kind", std::string())},
                    {"construction", vs[i].spec}, {"canonical", set.names[i].construction_form}, {"vectors", vecs}};
    };
    std::map<size_t, voa::charlib::CharTable> tables;
    auto table = [&](size_t i) -> const voa::charlib::CharTable& {
        auto it = tables.find(i);
        if (it == tables.end()) it = tables.emplace(i, voa::charlib::build(vs[i].spec, depth + 1)).first;
        return it->second;
    };
    json out = {{"rcft", path}, {"depth", depth}, {"voas", vs.size()}, {"sets", json::array()}};
    long mergeable = 0, retire_n = 0;
    for (const auto& [gk, rows] : groups) {
        if (rows.size() < 2) continue;
        json e = {{"space", vs[rows[0]].space}, {"name", gk.second}, {"c", vs[rows[0]].c}};
        json why = json::array();
        // the row that stays: the only one whose construction is not of an earlier kind
        std::vector<size_t> native;
        for (size_t i : rows)
            if (!earlier_kind(vs[i].spec)) native.push_back(i);
        const size_t keep = native.size() == 1 ? native[0] : rows[0];
        if (native.size() != 1)
            why.push_back(native.empty() ? "no survivor rule: every construction is of an earlier kind" : "no survivor rule: several constructions are not of an earlier kind");
        e["keep"] = row(keep);
        e["retire"] = json::array();
        // by construction alone (construction_form): a proven identity is a reason to call two rows one VOA, not to
        // merge them here (their names differ, so they are not a stored-twice set anyway)
        bool same = !set.names[keep].construction_form.empty();
        std::string cwhy;
        for (size_t i : rows) {
            if (i == keep) continue;
            e["retire"].push_back(row(i));
            same = same && set.names[i].construction_form == set.names[keep].construction_form;
            if (vs[i].c != vs[keep].c && cwhy.empty()) cwhy = "the stored central charges differ";
            for (const auto& [l, x] : vs[i].real) {
                if (!cwhy.empty()) break;
                try {
                    cwhy = same_characters(table(keep), vs[keep].real.at(l).second, table(i), x.second, depth);
                    if (cwhy.empty() && !(table(keep).c == Fmpq(vs[keep].c))) cwhy = "the built central charge is not the stored one";
                } catch (const std::exception& ex) {
                    cwhy = std::string("a construction does not build: ") + ex.what();
                }
                if (!cwhy.empty()) cwhy = vs[i].label + " on " + l + ": " + cwhy;
            }
        }
        e["same_construction"] = same;
        e["characters"] = {{"ok", cwhy.empty()}, {"depth", depth}};
        if (!cwhy.empty()) e["characters"]["why"] = cwhy;
        if (!same) why.push_back("the constructions do not lower to one canonical form");
        if (!cwhy.empty()) why.push_back("the characters differ");
        e["mergeable"] = why.empty();
        e["why"] = why;
        mergeable += why.empty();
        retire_n += why.empty() ? static_cast<long>(rows.size()) - 1 : 0;
        out["sets"].push_back(e);
    }
    out["mergeable"] = mergeable;
    out["to_retire"] = retire_n;
    std::cout << out.dump(1) << "\n";
    return 0;
}

int same_characters_cmd(int argc, char** argv);  // src/voa-admin/same_characters.cpp
int decide_cmd(int argc, char** argv);
int rcft_migrate_voas(int argc, char** argv);  // src/voa-admin/voas.cpp
int rcft_counts(int argc, char** argv);
int rcft_identities(int argc, char** argv);

int rcft_command(int argc, char** argv) {
    try {
        if (argc < 1) {
            std::fprintf(stderr, "usage: voa-admin rcft import-mtc|check|seed|orbits|names|twice|groups|same-characters|decide|chain|counts|"
                                 "identities|migrate-voas ... (src/voa-admin/rcft.cpp, same_characters.cpp, voas.cpp, groups.cpp)\n");
            return 2;
        }
        const std::string sub = argv[0];
        if (sub == "groups") return rcft_groups(argc - 1, argv + 1);  // src/voa-admin/groups.cpp
        if (sub == "import-mtc") return import_mtc(argc - 1, argv + 1);
        if (sub == "check") return check(argc - 1, argv + 1);
        if (sub == "seed") return seed(argc - 1, argv + 1);
        if (sub == "orbits") return orbits_cmd(argc - 1, argv + 1);
        if (sub == "names") return names_cmd(argc - 1, argv + 1);
        if (sub == "twice") return twice_cmd(argc - 1, argv + 1);
        if (sub == "same-characters") return same_characters_cmd(argc - 1, argv + 1);
        if (sub == "decide") return decide_cmd(argc - 1, argv + 1);
        if (sub == "chain") return rcft_chain(argc - 1, argv + 1);
        if (sub == "migrate-voas") return rcft_migrate_voas(argc - 1, argv + 1);
        if (sub == "counts") return rcft_counts(argc - 1, argv + 1);
        if (sub == "identities") return rcft_identities(argc - 1, argv + 1);
        std::fprintf(stderr, "voa-admin rcft: unknown subcommand '%s'\n", sub.c_str());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin rcft: %s\n", e.what());
        return 1;
    }
}
