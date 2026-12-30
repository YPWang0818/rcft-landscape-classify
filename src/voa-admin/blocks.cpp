// voa-admin blocks: candidate sets as compressed blocks (doc/candidate-blocks.md, schema/candidates.sql).
//   blocks init --db candidates.db
//   blocks glue --db candidates.db --rcft rcft.db --mtc db/mtc.json --catalogue CAT.db [--space LABEL,...]
//                 [--cmin C --cmax C] [--depth 30] [--jobs 3] [--verify N] [--skip-family FAMILY] [--self-gluing 1] [--codec bz2]
//                 [--redo 1] [--shard K/N]   (exotic VOAs are partners by default; at c = 12 a candidate must also glue
//                 with itself, as in test 1 of the pipeline)
//                 the population 'viable' of each space (gluing part): the candidates that glue with every catalogue
//                 partner (an alias of the candidate set where no partner can exclude anything)
//                 (catalogue::find_partners, families --skip-family left out; the test of catalogue::glue as exact
//                 linear conditions, lib/catalogue/glue_forms.hpp), at --depth levels of the candidate's characters.
//                 Spaces in the window cmin < c < cmax. --verify N: about N points per space also tested by
//                 catalogue::glue on the exact characters; any disagreement and the space is not written. Spaces
//                 that already have a viable set are skipped unless --redo 1. One JSON line per space.
//   blocks identify --db candidates.db --rcft rcft.db --mtc db/mtc.json --catalogue CAT.db --out FILE.jsonl
//                 [--space LABEL,...] [--shard K/N] [--max-assignments 100000] [--order asc|desc] [--also-done FILE]
//                 reverse identification: the constructions of each datum (ident::candidates) give the points a they
//                 realise (every assignment of their modules to the datum's rows); those in the candidate set are
//                 identified by ident::identify, as the forward pipeline would. Resumable (spaces in --out skipped).
//   blocks recount --db candidates.db --rcft rcft.db --space-key K [--population P] [--write 1]
//   blocks migrate-archive --archive archive.db [--codec bz2] [--drop 1] [--rcft rcft.db]
//                 archive.db 2 -> 3: every (space, test) of excluded_vector as an excluded set (blocks with the
//                 certificate line of each point), read back and compared row by row before each space commits;
//                 resumable. --drop 1: when every row is converted, drop excluded_vector (then VACUUM the file).
//                 --rcft: also fold the per-vector provenance rows of vectors that are not identified or classified
//                 in that rcft.db into one row per (result, merge): object_kind 'vectors', content_key = sha256 of
//                 their sorted content keys, algo_versions with "n_vectors".
//   blocks put-set --db candidates.db [--codec bz2] < {"space_key", "population", "source", "d", "points",
//                 "orbit_sizes" | "one_by_one", "provenance"}
//                 writes (replaces) one set; the points need not be sorted (they are sorted, and must be distinct)
//   blocks add-excluded --archive archive.db [--codec bz2] < {"space_key", "test", "provenance", "rows": [{"a", "reason",
//                 "certificate", "algo_version", "host", "job_ref", "excluded_at"}, ...]}
//                 one new excluded set (archive.db 3), read back before commit
//   blocks exclude --db candidates.db --archive archive.db [--codec bz2] < (as add-excluded; rows may carry "orbit_size")
//                 [--populations candidates,viable]  the points leave the space's candidate and viable sets (default
//                 both; 'viable' alone: only the viable set, e.g. the commutant test; each must be a candidate) and become one
//                 excluded set in archive.db (written first; not again for the same space, test and job_ref)
//   blocks excluded --archive archive.db [--test T] [--host H] [--space-key K] [--certificates 1]
//                 the excluded points of archive.db 3, one JSON line each: {space_key, test, a, host, job_ref[, certificate]}
//   blocks alias --db candidates.db --space-key K      the viable set of K := its candidate set (same_as, no blocks)
//   blocks upgrade --db candidates.db                  candidates.db 1 -> 2: populations candidates / viable (a
//                 'gluable' set becomes 'viable'), same_as; viable sets equal to their candidate set become aliases
//   blocks why --db candidates.db --rcft rcft.db --mtc db/mtc.json --catalogue CAT.db --space-key K [--archive A]
//                 [--depth 30] < [[a...], ...]   per point: candidate?, viable?, the partners it fails to glue with
//                 (recomputed), the archived exclusions holding it (gluing failures are not archived per point)
//   blocks list --db candidates.db [--space-key K]          the sets (JSON lines)
//   blocks dump --db candidates.db --space-key K [--population candidates] [--from 0] [--n 10]
//   blocks contains --db candidates.db --space-key K [--population candidates] < [[a...], ...]
//                 the index of each point in the set, or -1
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <functional>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <mutex>
#include <numeric>
#include <optional>
#include <queue>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "blocks/blocks.hpp"
#include "catalogue/glue.hpp"
#include "catalogue/glue_forms.hpp"
#include "catalogue/partners.hpp"
#include "core/md_ops.hpp"
#include "core/modular_data.hpp"
#include "exclude/exclude.hpp"
#include "ident/search.hpp"
#include "mlde/mlde.hpp"
#include "core/sha256.hpp"
#include "engine/sqlite.hpp"
#include "nlohmann/json.hpp"
#include "engine/schema.hpp"
#include "vvmf/characters.hpp"
#include "vvmf/fundamental.hpp"
#include "vvmf/orbits.hpp"

__extension__ using i128 = __int128;

namespace {

using nlohmann::json;
using voa::blocks::Block;
using voa::blocks::Row;
using voa::blocks::Vec;
using voa::engine::Db;
using voa::engine::Stmt;
using voa::engine::Transaction;

constexpr int kMaxD = 12;
using P = std::array<std::int64_t, kMaxD>;  // a point, padded with zeros beyond d (lexicographic order unchanged)

std::string now_iso() {
    const auto t = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", std::localtime(&t));
    return buf;
}

std::string opt(int argc, char** argv, const char* name, const std::string& dflt = "") {
    for (int i = 1; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
    return dflt;
}

std::vector<std::string> opts(int argc, char** argv, const char* name) {
    std::vector<std::string> out;
    for (int i = 1; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], name) == 0) {
            std::string v = argv[i + 1];  // comma-separated values allowed
            for (size_t p = 0, q; p <= v.size(); p = q + 1) {
                q = v.find(',', p);
                if (q == std::string::npos) q = v.size();
                if (q > p) out.push_back(v.substr(p, q - p));
            }
        }
    return out;
}

void ensure_schema(Db& db) { voa::engine::init_database(db, "candidates"); }

// ---- orbit representatives (lib/vvmf/orbits.hpp maps: image[m[i]] = a[i])
struct Canon {
    std::vector<std::vector<int>> maps;  // without the identity
    int d = 0;
    P image(const std::vector<int>& m, const P& a) const {
        P w{};
        for (int i = 0; i < d; ++i) w[static_cast<size_t>(m[static_cast<size_t>(i)])] = a[static_cast<size_t>(i)];
        return w;
    }
    bool is_rep(const P& a) const {
        for (const auto& m : maps)
            if (image(m, a) < a) return false;
        return true;
    }
    P rep(const P& a, std::int64_t& size) const {
        std::vector<P> imgs{a};
        for (const auto& m : maps) imgs.push_back(image(m, a));
        std::sort(imgs.begin(), imgs.end());
        size = static_cast<std::int64_t>(std::unique(imgs.begin(), imgs.end()) - imgs.begin());
        return imgs.front();
    }
};

struct SetInfo {
    std::int64_t id = 0;
    int d = 0;
    std::string codec;
    std::int64_t orbits = 0;  // a set with d = 0 is its one point (orbits = 1, no blocks) or empty
};

// The set (space, population); a set with same_as = 'candidates' is read as the space's candidate set.
SetInfo set_of(Db& db, const std::string& key, const std::string& pop) {
    Stmt q(db, "SELECT id, d, codec, same_as, orbits FROM cand_set WHERE space_key = ?1 AND population = ?2");
    q.bind(1, key).bind(2, pop);
    if (!q.step()) throw std::runtime_error("no set " + pop + " of space " + key);
    if (!q.col_null(3)) return set_of(db, key, q.col_text(3));
    return SetInfo{q.col_int(0), static_cast<int>(q.col_int(1)), q.col_text(2), q.col_int(4)};
}

std::vector<Block> block_index(Db& db, const SetInfo& s) {
    std::vector<Block> out;
    Stmt q(db, "SELECT first, points, rows, width, first_row FROM cand_block WHERE set_id = ?1 ORDER BY block");
    q.bind(1, s.id);
    while (q.step()) {
        Block b;
        b.first = q.col_int(0);
        b.points = q.col_int(1);
        b.rows = static_cast<int>(q.col_int(2));
        b.width = static_cast<int>(q.col_int(3));
        b.first_row = json::parse(q.col_text(4)).get<Vec>();
        b.codec = s.codec;
        out.push_back(std::move(b));
    }
    return out;
}

std::vector<Row> rows_of(Db& db, const SetInfo& s, std::vector<Block>& idx, size_t i) {
    Stmt q(db, "SELECT data FROM cand_block WHERE set_id = ?1 AND block = ?2");
    q.bind(1, s.id).bind(2, static_cast<std::int64_t>(i));
    if (!q.step()) throw std::runtime_error("missing block");
    idx[i].data = q.col_blob(0);
    auto rows = voa::blocks::decode_block(idx[i], s.d);
    idx[i].data.clear();
    return rows;
}


// ---- gluing (blocks glue; lib/catalogue/glue_forms.hpp)
std::vector<Row> rows_of_copy(Db& db, const SetInfo& s, Block b, size_t i) {
    Stmt q(db, "SELECT data FROM cand_block WHERE set_id = ?1 AND block = ?2");
    q.bind(1, s.id).bind(2, static_cast<std::int64_t>(i));
    if (!q.step()) throw std::runtime_error("missing block");
    b.data = q.col_blob(0);
    return voa::blocks::decode_block(b, s.d);
}

struct GlueOpts {
    int depth = 30, jobs = 3;
    std::int64_t verify = 0;  // points per space also tested by catalogue::glue (the reference)
    std::string codec = "bz2";
    // exotic VOAs are partners too (the viable list assumes their hypotheses implicitly); --skip-family exotic leaves
    // them out
    std::vector<std::string> skip_families{};
    bool self_gluing = true;  // c = 12: a candidate must glue with itself (as test 1 of the pipeline)
};

struct GlueSpace {
    std::string key, label, c, md_key;
    std::vector<std::pair<int, int>> coords;
    std::vector<std::vector<int>> autos;  // md_symmetry
    int nsd = 0, npr = 0;
};

json glue_space(Db& out, const std::string& dbp, const GlueSpace& gs, const json& rec, Db& cat, const GlueOpts& o) {
    using voa::core::Fmpq;
    using voa::core::Fmpz;
    const auto t0 = std::chrono::steady_clock::now();
    json rep = {{"space", gs.label}, {"c", gs.c}, {"depth", o.depth}};
    const auto md = voa::core::modular_data_from_normalised(rec);
    const Fmpq c(gs.c);
    voa::catalogue::PartnerOptions po;
    po.skip_families = o.skip_families;
    const auto partners = voa::catalogue::find_partners(cat, md, c, po);
    json timing = {{"partners_s", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()}};
    // self-gluing: at c = 12 on a datum equal to its own conjugate (exclude::self_partner)
    const bool self_conj = o.self_gluing && c == Fmpq(12) &&
                           voa::core::canonical_after_descent(md).key == voa::core::canonical_after_descent(voa::core::conjugate(md)).key;
    rep["self_gluing"] = self_conj;
    // the character space (seconds for rank 12: Ξ) only when some partner can exclude
    const auto R = voa::vvmf::reduced_from_modular(md, gs.nsd, gs.npr, c);
    std::optional<voa::vvmf::CharacterSpace> csp;
    if (!partners.empty() || self_conj) {
        const auto fm = voa::vvmf::fundamental_matrix(R);
        if (!fm.ok()) throw std::runtime_error(gs.label + ": no fundamental matrix: " + fm.failure);
        csp = voa::vvmf::character_space(fm, R.Delta(), o.depth);
        if (csp->coords != gs.coords) throw std::runtime_error(gs.label + ": the character space's coordinates differ from a_to_p");
    }
    auto lap = [t = std::chrono::steady_clock::now()]() mutable {
        const auto n = std::chrono::steady_clock::now();
        const double s = std::chrono::duration<double>(n - t).count();
        t = n;
        return s;
    };
    timing["space_s"] = lap();
    const int na = static_cast<int>(gs.coords.size());
    voa::catalogue::GlueTarget shape;
    shape.h = R.h;
    shape.n_selfdual = gs.nsd;
    shape.n_pairs = gs.npr;
    if (rec.contains("automorphisms") && rec.at("automorphisms").is_array())
        for (const auto& s : rec.at("automorphisms")) shape.automorphisms.push_back(s.get<std::vector<int>>());
    else
        shape.automorphisms = gs.autos;
    rep["automorphisms_agree"] = shape.automorphisms == gs.autos;
    const auto S = csp ? voa::catalogue::state_forms(*csp, o.depth) : voa::catalogue::StateForms{};
    std::vector<voa::catalogue::GlueForms> forms;
    json pj = json::array();
    std::vector<size_t> active;  // partners that can exclude
    for (size_t i = 0; i < partners.size(); ++i) {
        forms.push_back(voa::catalogue::glue_forms(S, shape, partners[i]));
        const auto& f = forms.back();
        pj.push_back({{"partner", f.name}, {"total", f.total}, {"tested", f.tested}, {"alternatives", f.alts.size()}, {"always", f.always}});
        if (f.tested && !f.always) active.push_back(i);
    }
    timing["forms_s"] = lap();
    Canon canon;
    canon.d = na;
    {
        const auto om = voa::vvmf::orbit_maps(gs.autos, gs.nsd, gs.npr, gs.coords);
        for (size_t i = 1; i < om.maps.size(); ++i) canon.maps.push_back(om.maps[i]);
    }
    const SetInfo cand = set_of(out, gs.key, "candidates");
    std::int64_t cand_orbits = 0, cand_obo = 0;
    {
        Stmt q(out, "SELECT orbits, one_by_one FROM cand_set WHERE id = ?1");
        q.bind(1, cand.id);
        q.step();
        cand_orbits = q.col_int(0);
        cand_obo = q.col_null(1) ? -1 : q.col_int(1);
    }
    rep["candidates"] = cand_orbits;
    std::vector<std::atomic<std::int64_t>> fails(partners.size() + 1);  // the last: itself (self-gluing)
    std::atomic<std::int64_t> v_points{0}, v_mismatch{0}, v_skipped{0};
    // the reference: catalogue::glue on the exact state counts of a
    auto verify_point = [&](const std::int64_t* a) {
        voa::vvmf::QVec qa;
        for (int i = 0; i < na; ++i) qa.push_back(Fmpq(static_cast<long>(a[i])));
        const auto rows = csp->rows(qa);
        voa::catalogue::GlueTarget T = shape;
        for (const auto& r : rows) {
            std::vector<Fmpz> z;
            for (const auto& x : r) {
                if (!fmpz_is_one(fmpq_denref(x.get()))) {
                    ++v_skipped;
                    return;
                }
                z.emplace_back(fmpq_numref(x.get()));
            }
            T.rows.push_back(std::move(z));
        }
        ++v_points;
        for (size_t i = 0; i < partners.size(); ++i) {
            const bool ref = voa::catalogue::glue(T, partners[i]) != voa::catalogue::GlueStatus::not_modular;
            if (ref != voa::catalogue::glues(forms[i], a)) ++v_mismatch;
        }
    };
    // self-gluing of one point (quadratic in a: catalogue::glue on its exact characters, the pipeline's test 1)
    auto self_ok = [&](const std::int64_t* a) -> bool {
        voa::vvmf::QVec qa;
        for (int i = 0; i < na; ++i) qa.push_back(Fmpq(static_cast<long>(a[i])));
        const auto rows = csp->rows(qa);
        voa::catalogue::GlueTarget T = shape;
        for (const auto& r : rows) {
            std::vector<Fmpz> z;
            for (const auto& x : r) {
                if (!fmpz_is_one(fmpq_denref(x.get()))) return true;  // not integral at this depth: not tested here
                z.emplace_back(fmpq_numref(x.get()));
            }
            T.rows.push_back(std::move(z));
        }
        const auto p = voa::exclude::self_partner(md, T, c);
        return !p || voa::catalogue::glue(T, *p) != voa::catalogue::GlueStatus::not_modular;
    };
    auto first_failure = [&](const std::int64_t* a) -> long {
        for (size_t i : active)
            if (!voa::catalogue::glues(forms[i], a)) return static_cast<long>(i);
        if (self_conj && !self_ok(a)) return static_cast<long>(partners.size());
        return -1;
    };
    Transaction tx(out);
    Stmt(out, "DELETE FROM cand_block WHERE set_id IN (SELECT id FROM cand_set WHERE space_key = ?1 AND population = 'viable')").bind(1, gs.key).run();
    Stmt(out, "DELETE FROM cand_set WHERE space_key = ?1 AND population = 'viable'").bind(1, gs.key).run();
    std::int64_t orbits = 0, one_by_one = 0, nblocks = 0;
    std::string blocks_hashes, codec = o.codec;
    std::int64_t set_id = 0;
    auto insert_set = [&](const std::string& cdc) {
        // the viable set takes the source of the space's candidate set
        Stmt ins(out, "INSERT INTO cand_set (space_key, population, source, d, orbits, one_by_one, codec, blocks, blocks_sha256, provenance, made_at) "
                      "VALUES (?1, 'viable', COALESCE((SELECT source FROM cand_set WHERE space_key = ?1 AND population = 'candidates'), "
                      "'pipeline'), ?2, 0, 0, ?3, 0, '', '{}', ?4)");
        ins.bind(1, gs.key).bind(2, na).bind(3, cdc).bind(4, now_iso()).run();
        set_id = out.last_insert_rowid();
    };
    if ((active.empty() && !self_conj) || na == 0) {
        if (na == 0) {  // one point, no coordinates
            const bool keep = cand_orbits > 0 && first_failure(nullptr) < 0;
            if (cand_orbits > 0 && !keep) ++fails[static_cast<size_t>(first_failure(nullptr))];
            orbits = keep ? cand_orbits : 0;
            one_by_one = keep ? cand_obo : 0;
        } else {  // nothing can exclude: the candidates' blocks as they are
            codec = cand.codec;
            orbits = cand_orbits;
            one_by_one = cand_obo;
        }
        insert_set(codec);
        if (na > 0)  // no partner can exclude anything: the viable set is the candidate set (an alias, no blocks)
            Stmt(out, "UPDATE cand_set SET same_as = 'candidates' WHERE id = ?1").bind(1, set_id).run();
        if (o.verify > 0 && na == 0 && cand_orbits > 0 && csp) verify_point(nullptr);
    } else {
        insert_set(codec);
        const auto idx = block_index(out, cand);
        // workers test blocks; the main thread writes the kept points in block order
        std::atomic<size_t> next{0};
        std::mutex mu;
        std::condition_variable cv;
        std::map<size_t, std::vector<P>> done;
        size_t written = 0;
        std::string err;
        const size_t window = static_cast<size_t>(std::max(1, o.jobs)) * 2;
        const std::int64_t verify_every = o.verify > 0 ? std::max<std::int64_t>(1, cand_orbits / o.verify) : 0;
        auto worker = [&]() {
            try {
                Db rd(dbp, Db::Mode::read_only);
                for (;;) {
                    const size_t i = next++;
                    if (i >= idx.size()) return;
                    {
                        std::unique_lock<std::mutex> lk(mu);
                        cv.wait(lk, [&] { return i < written + window || !err.empty(); });
                        if (!err.empty()) return;
                    }
                    const auto rows = rows_of_copy(rd, cand, idx[i], i);
                    std::vector<P> kept;
                    std::int64_t pos = idx[i].first;
                    std::vector<std::int64_t> lfails(partners.size() + 1, 0);
                    for (const auto& row : rows) {
                        P a{};
                        for (int t = 0; t < na; ++t) a[static_cast<size_t>(t)] = row.a[static_cast<size_t>(t)];
                        for (std::int64_t j = 0; j < row.n; ++j, ++pos) {
                            a[static_cast<size_t>(na - 1)] = row.a[static_cast<size_t>(na - 1)] + j;
                            if (verify_every > 0 && pos % verify_every == 0) verify_point(a.data());
                            const long f = first_failure(a.data());
                            if (f < 0) kept.push_back(a);
                            else ++lfails[static_cast<size_t>(f)];
                        }
                    }
                    for (size_t p = 0; p <= partners.size(); ++p) fails[p] += lfails[p];
                    {
                        std::lock_guard<std::mutex> lk(mu);
                        done.emplace(i, std::move(kept));
                    }
                    cv.notify_all();
                }
            } catch (const std::exception& e) {
                {
                    std::lock_guard<std::mutex> lk(mu);
                    if (err.empty()) err = e.what();
                }
                cv.notify_all();
            }
        };
        std::vector<std::thread> th;
        for (int t = 0; t < std::max(1, o.jobs); ++t) th.emplace_back(worker);
        Stmt bi(out, "INSERT INTO cand_block (set_id, block, first, points, rows, width, first_row, data) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)");
        voa::blocks::Writer w(na, [&](Block&& b) {
            json fr = b.first_row;
            bi.reset();
            bi.bind(1, set_id).bind(2, nblocks).bind(3, b.first).bind(4, b.points).bind(5, b.rows).bind(6, b.width)
                .bind(7, fr.dump()).bind_blob(8, b.data).run();
            blocks_hashes += voa::core::sha256_hex(b.data);
            ++nblocks;
        }, voa::blocks::kMaxRows, codec);
        Vec v(static_cast<size_t>(na));
        try {
            while (written < idx.size()) {
                std::vector<P> kept;
                {
                    std::unique_lock<std::mutex> lk(mu);
                    cv.wait(lk, [&] { return done.count(written) || !err.empty(); });
                    if (!err.empty()) break;
                    kept = std::move(done[written]);
                    done.erase(written);
                    ++written;
                }
                cv.notify_all();
                for (const auto& a : kept) {
                    std::copy(a.begin(), a.begin() + na, v.begin());
                    w.add(v);
                    std::int64_t sz = 1;
                    canon.rep(a, sz);
                    ++orbits;
                    one_by_one += sz;
                }
            }
        } catch (const std::exception& e) {
            std::lock_guard<std::mutex> lk(mu);
            if (err.empty()) err = e.what();
        }
        cv.notify_all();
        for (auto& t : th) t.join();
        if (!err.empty()) throw std::runtime_error(gs.label + ": " + err);
        w.finish();
    }
    json fj = json::object();
    for (size_t i = 0; i < partners.size(); ++i)
        if (fails[i] > 0) fj[forms[i].name + " @" + std::to_string(forms[i].total)] = fails[i].load();
    if (fails[partners.size()] > 0) fj["itself @24"] = fails[partners.size()].load();
    timing["points_s"] = lap();
    rep["timing"] = timing;
    rep["partners"] = pj;
    rep["excluded_by_first_failing_partner"] = fj;
    rep["viable"] = orbits;
    rep["viable_one_by_one"] = one_by_one;
    rep["blocks"] = nblocks;
    if (o.verify > 0) rep["verify"] = {{"points", v_points.load()}, {"mismatches", v_mismatch.load()}, {"not_integral", v_skipped.load()}};
    const bool ok = v_mismatch == 0;
    rep["ok"] = ok;
    rep["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!ok) return rep;  // rolls back
    const json prov = {{"tool", "voa-admin blocks glue"}, {"test", "glue with every catalogue partner (lib/catalogue/glue_forms)"},
                       {"catalogue", cat.path()}, {"depth", o.depth}, {"skip_families", o.skip_families}, {"partners", pj},
                       {"excluded_by_first_failing_partner", fj}, {"made_at", now_iso()}};
    Stmt up(out, "UPDATE cand_set SET orbits = ?2, one_by_one = ?3, blocks = ?4, blocks_sha256 = ?5, provenance = ?6 WHERE id = ?1");
    up.bind(1, set_id).bind(2, orbits);
    if (one_by_one < 0) up.bind_null(3);
    else up.bind(3, one_by_one);
    up.bind(4, nblocks).bind(5, voa::core::sha256_hex(blocks_hashes)).bind(6, prov.dump()).run();
    tx.commit();
    return rep;
}

// the records of the data of these spaces (db/mtc.json is ~270 MB: parsed with a filter, one record at a time)
std::map<std::string, json> read_records(Db& rc, const std::vector<std::string>& keys, const std::string& mtc) {
    std::map<std::string, json> records;
    std::set<std::string> want;
    Stmt q(rc, "SELECT m.content_key FROM character_space s JOIN modular_data m ON m.id = s.md_id WHERE s.content_key = ?1");
    for (const auto& k : keys) {
        q.reset();
        q.bind(1, k);
        if (q.step()) want.insert(q.col_text(0));
    }
    std::ifstream in(mtc);
    if (!in) throw std::runtime_error("cannot read " + mtc);
    json::parser_callback_t keep = [&](int depth, json::parse_event_t ev, json& parsed) {
        if (depth == 2 && ev == json::parse_event_t::object_end) {
            const auto it = parsed.find("content_key");
            if (it == parsed.end() || !it->is_string() || !want.count(it->get<std::string>())) return false;
            records[it->get<std::string>()] = parsed;
            return false;
        }
        return true;
    };
    const json rest = json::parse(in, keep);  // the records were taken by the callback
    (void)rest;
    return records;
}

// ours: SELECT s.label, s.c, s.a_to_p, m.content_key, m.n_selfdual, m.n_pairs, y.automorphisms ... WHERE s.content_key = ?1
GlueSpace glue_space_of(Stmt& ours, const std::string& key, const std::string& rcft) {
    ours.reset();
    ours.bind(1, key);
    if (!ours.step()) throw std::runtime_error(key + ": space not in " + rcft);
    GlueSpace gs;
    gs.key = key;
    gs.label = ours.col_text(0);
    gs.c = ours.col_text(1);
    const json ap = json::parse(ours.col_text(2));
    for (const auto& x : ap.at("coords")) gs.coords.push_back({x[0].get<int>(), x[1].get<int>()});
    gs.md_key = ours.col_text(3);
    gs.nsd = static_cast<int>(ours.col_int(4));
    gs.npr = static_cast<int>(ours.col_int(5));
    if (!ours.col_null(6))
        for (const auto& p : json::parse(ours.col_text(6))) gs.autos.push_back(p.get<std::vector<int>>());
    return gs;
}

int glue_command(int argc, char** argv) {
    const std::string dbp = opt(argc, argv, "--db"), rcft = opt(argc, argv, "--rcft"), mtc = opt(argc, argv, "--mtc"),
                      catp = opt(argc, argv, "--catalogue");
    if (dbp.empty() || rcft.empty() || mtc.empty() || catp.empty()) throw std::invalid_argument("--db, --rcft, --mtc and --catalogue are required");
    GlueOpts o;
    o.depth = std::stoi(opt(argc, argv, "--depth", "30"));
    o.jobs = std::stoi(opt(argc, argv, "--jobs", "3"));
    o.verify = std::stoll(opt(argc, argv, "--verify", "0"));
    o.codec = opt(argc, argv, "--codec", "bz2");
    o.self_gluing = opt(argc, argv, "--self-gluing", "1") == "1";
    {
        const auto sk = opts(argc, argv, "--skip-family");
        if (!sk.empty()) o.skip_families = sk == std::vector<std::string>{"none"} ? std::vector<std::string>{} : sk;
    }
    const auto only = opts(argc, argv, "--space");
    const std::string cmin = opt(argc, argv, "--cmin"), cmax = opt(argc, argv, "--cmax");
    const bool redo = opt(argc, argv, "--redo", "0") == "1";
    int shard_k = 0, shard_n = 1;  // --shard K/N: the spaces with index % N == K (several processes on one file)
    {
        const std::string sh = opt(argc, argv, "--shard");
        if (!sh.empty()) {
            shard_k = std::stoi(sh.substr(0, sh.find('/')));
            shard_n = std::stoi(sh.substr(sh.find('/') + 1));
        }
    }
    Db out(dbp, Db::Mode::read_write, 4 * 3600 * 1000);  // other shards may hold the write lock for a large space
    Db rc(rcft, Db::Mode::read_only);
    Db cat(catp, Db::Mode::read_only);
    std::vector<std::string> keys;
    {
        Stmt q(out, "SELECT space_key FROM cand_set WHERE population = 'candidates' ORDER BY orbits, space_key");
        for (int i = 0; q.step(); ++i)
            if (i % shard_n == shard_k) keys.push_back(q.col_text(0));
    }
    std::map<std::string, json> records = read_records(rc, keys, mtc);
    Stmt ours(rc, "SELECT s.label, s.c, s.a_to_p, m.content_key, m.n_selfdual, m.n_pairs, y.automorphisms FROM character_space s "
                  "JOIN modular_data m ON m.id = s.md_id LEFT JOIN md_symmetry y ON y.md_id = m.id WHERE s.content_key = ?1");
    Stmt have(out, "SELECT 1 FROM cand_set WHERE space_key = ?1 AND population = 'viable'");
    int failed = 0;
    for (const auto& key : keys) {
        GlueSpace gs = glue_space_of(ours, key, rcft);
        if (!only.empty() && std::find(only.begin(), only.end(), gs.label) == only.end()) continue;
        const voa::core::Fmpq cq(gs.c);
        if (!cmin.empty() && !(voa::core::Fmpq(cmin) < cq)) continue;
        if (!cmax.empty() && !(cq < voa::core::Fmpq(cmax))) continue;
        if (!redo) {
            have.reset();
            have.bind(1, key);
            if (have.step()) continue;
        }
        const auto it = records.find(gs.md_key);
        if (it == records.end()) throw std::runtime_error(gs.label + ": modular datum not in " + mtc);
        const json r = glue_space(out, dbp, gs, it->second, cat, o);
        if (!r.at("ok").get<bool>()) ++failed;
        std::printf("%s\n", r.dump().c_str());
        std::fflush(stdout);
    }
    return failed ? 3 : 0;
}


// ---- reverse identification (blocks identify; lib/ident)
// The forward identification of a vector v (ident::identify) succeeds only when some construction k of the datum
// has the multiset of (h mod 1, characters on the grid) of v's primaries. So v is one of the points obtained by
// assigning k's module classes to the datum's reduced rows (row j takes w2_j equal entries with its h mod 1) and
// reading the coordinates a_i = coefficient of row j at q^{Λ_j + s_j + t} off the assigned characters. Every such
// point that lies in the candidate set is then identified by the forward code itself (same verdicts).
json identify_space(Db& candb, const GlueSpace& gs, const json& rec, Db& cat, std::int64_t max_assign) {
    using voa::core::Fmpq;
    using voa::core::Fmpz;
    const auto t0 = std::chrono::steady_clock::now();
    json rep = {{"space", gs.label}, {"c", gs.c}};
    const auto md = voa::core::modular_data_from_normalised(rec);
    const Fmpq c(gs.c);
    const auto R = voa::vvmf::reduced_from_modular(md, gs.nsd, gs.npr, c);
    const auto fm = voa::vvmf::fundamental_matrix(R);
    if (!fm.ok()) throw std::runtime_error(gs.label + ": no fundamental matrix: " + fm.failure);
    voa::mlde::VectorOptions vo;
    vo.ladder = {};
    const auto cs = voa::vvmf::character_space(fm, R.Delta(), voa::mlde::required_space_depth(vo));
    if (cs.coords != gs.coords) throw std::runtime_error(gs.label + ": the character space's coordinates differ from a_to_p");
    const int na = static_cast<int>(cs.coords.size());
    json log = json::object();
    // VOA_IDENT_PROGRESS=1: progress and a time split on stderr (for slow spaces; the result is unchanged)
    const bool prog = std::getenv("VOA_IDENT_PROGRESS") != nullptr;
    using clk = std::chrono::steady_clock;
    auto secs = [](clk::duration x) { return std::chrono::duration<double>(x).count(); };
    clk::duration t_lookup{}, t_forward{};
    std::int64_t nodes = 0;
    auto t_last = clk::now();
    if (prog) std::fprintf(stderr, "[%s] start; character space ready after %.1f s\n", gs.label.c_str(), secs(clk::now() - t0));
    auto ks = voa::ident::candidates(&cat, md, rec, c, {}, &log);
    const size_t n_constructions = ks.size();
    if (prog) std::fprintf(stderr, "[%s] %zu constructions after %.1f s\n", gs.label.c_str(), n_constructions, secs(clk::now() - t0));
    auto ix = voa::ident::make_index(std::move(ks), 30);
    if (prog) std::fprintf(stderr, "[%s] index built after %.1f s\n", gs.label.c_str(), secs(clk::now() - t0));
    rep["constructions"] = n_constructions;
    rep["constructions_s"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    Canon canon;
    canon.d = na;
    {
        const auto om = voa::vvmf::orbit_maps(gs.autos, gs.nsd, gs.npr, gs.coords);
        for (size_t i = 1; i < om.maps.size(); ++i) canon.maps.push_back(om.maps[i]);
    }
    const SetInfo cand = set_of(candb, gs.key, "candidates");
    auto idx = block_index(candb, cand);
    std::map<size_t, std::vector<Row>> block_cache;
    auto rows_cached = [&](size_t i) -> const std::vector<Row>& {  // a reference: valid until the next call
        auto it = block_cache.find(i);
        if (it == block_cache.end()) {
            if (block_cache.size() > 8) block_cache.clear();
            it = block_cache.emplace(i, rows_of_copy(candb, cand, idx[i], i)).first;
        }
        return it->second;
    };
    std::int64_t cand_orbits = 0;
    {
        Stmt q(candb, "SELECT orbits FROM cand_set WHERE id = ?1");
        q.bind(1, cand.id);
        q.step();
        cand_orbits = q.col_int(0);
    }
    // the datum's rows: h mod 1 and multiplicity
    const int d = R.d();
    std::vector<std::string> row_key(static_cast<size_t>(d));
    for (int j = 0; j < d; ++j) row_key[static_cast<size_t>(j)] = R.h[static_cast<size_t>(j)].mod(Fmpq(1)).str();
    // the grid index of each coordinate: n_i = Λ_j + s_j + t - (h_j mod 1) + c/24
    std::vector<long> coord_n(static_cast<size_t>(na));
    for (int i = 0; i < na; ++i) {
        const auto [j, t] = cs.coords[static_cast<size_t>(i)];
        const Fmpq e = cs.Lam[static_cast<size_t>(j)] + Fmpq(cs.s[static_cast<size_t>(j)] + t) - R.h[static_cast<size_t>(j)].mod(Fmpq(1)) + c / Fmpq(24);
        if (!fmpz_is_one(fmpq_denref(e.get()))) throw std::runtime_error(gs.label + ": a coordinate is off the grid of its row");
        coord_n[static_cast<size_t>(i)] = fmpz_get_si(fmpq_numref(e.get()));
    }
    std::set<P> points;  // canonical points of the candidate set to identify
    std::int64_t assignments = 0, off_set = 0, capped = 0;
    size_t k_no = 0;
    if (prog) std::fprintf(stderr, "[%s] orbits and blocks ready after %.1f s; %d coordinates, %d rows\n", gs.label.c_str(),
                           secs(clk::now() - t0), na, d);
    for (const auto& k : ix.ks) {
        ++k_no;
        if (prog && clk::now() - t_last > std::chrono::seconds(60)) {
            t_last = clk::now();
            std::fprintf(stderr, "[%s] %.0f s: construction %zu/%zu (%zu modules), nodes %lld, assignments %lld (not candidates "
                         "%lld), points %zu, lookups %.1f s\n", gs.label.c_str(), secs(t_last - t0), k_no, ix.ks.size(),
                         k.rows.size(), static_cast<long long>(nodes), static_cast<long long>(assignments),
                         static_cast<long long>(off_set), points.size(), secs(t_lookup));
        }
        // the classes of k's modules: (h mod 1, characters on the grid) with their counts
        std::map<std::pair<std::string, std::vector<std::string>>, int> cnt;
        std::vector<std::pair<std::string, std::vector<Fmpz>>> cls;
        std::map<std::pair<std::string, std::vector<std::string>>, size_t> cls_of;
        for (size_t m = 0; m < k.rows.size(); ++m) {
            const Fmpq g = k.h[m].mod(Fmpq(1));
            const Fmpq sh = k.h[m] - g;
            std::vector<Fmpz> grid(static_cast<size_t>(fmpz_get_si(fmpq_numref(sh.get()))), Fmpz(0));
            grid.insert(grid.end(), k.rows[m].begin(), k.rows[m].end());
            std::vector<std::string> sk;
            for (const auto& x : grid) sk.push_back(x.str());
            const auto key = std::make_pair(g.str(), sk);
            if (!cls_of.count(key)) {
                cls_of[key] = cls.size();
                cls.push_back({g.str(), grid});
            }
            ++cnt[key];
        }
        std::vector<int> left(cls.size());
        for (const auto& [key, n] : cnt) left[cls_of[key]] = n;
        // backtracking: row j -> class
        std::vector<int> pick(static_cast<size_t>(d), -1);
        std::int64_t local = 0;
        std::function<void(int)> go = [&](int j) {
            if (local >= max_assign) return;
            if (j == d) {
                ++local;
                for (int x : left)
                    if (x) return;
                P a{};
                for (int i = 0; i < na; ++i) {
                    const int row = cs.coords[static_cast<size_t>(i)].first;
                    const auto& grid = cls[static_cast<size_t>(pick[static_cast<size_t>(row)])].second;
                    const long n = coord_n[static_cast<size_t>(i)];
                    if (n < 0) {
                        a[static_cast<size_t>(i)] = 0;
                        continue;
                    }
                    if (static_cast<size_t>(n) >= grid.size() || !fmpz_fits_si(grid[static_cast<size_t>(n)].get())) return;
                    a[static_cast<size_t>(i)] = fmpz_get_si(grid[static_cast<size_t>(n)].get());
                }
                ++assignments;
                std::int64_t sz = 1;
                const P r = canon.rep(a, sz);
                if (na > 0) {
                    Vec v(r.begin(), r.begin() + na);
                    const auto tl = clk::now();
                    const bool in = voa::blocks::index_of_ref(v, idx, na, rows_cached) >= 0;
                    t_lookup += clk::now() - tl;
                    if (!in) {
                        ++off_set;
                        return;
                    }
                }
                points.insert(r);
                return;
            }
            ++nodes;
            if (prog && (nodes & 0xFFFFF) == 0 && clk::now() - t_last > std::chrono::seconds(60)) {
                t_last = clk::now();
                std::fprintf(stderr, "[%s] %.0f s: construction %zu/%zu, nodes %lld, assignments %lld (not candidates %lld), "
                             "points %zu, lookups %.1f s\n", gs.label.c_str(), secs(t_last - t0), k_no, ix.ks.size(),
                             static_cast<long long>(nodes), static_cast<long long>(assignments), static_cast<long long>(off_set),
                             points.size(), secs(t_lookup));
            }
            const int w = R.w2[static_cast<size_t>(j)];
            for (size_t q = 0; q < cls.size(); ++q) {
                if (cls[q].first != row_key[static_cast<size_t>(j)] || left[q] < w) continue;
                left[q] -= w;
                pick[static_cast<size_t>(j)] = static_cast<int>(q);
                go(j + 1);
                left[q] += w;
            }
        };
        if (static_cast<int>(k.rows.size()) == md.rank) go(0);
        if (local >= max_assign) ++capped;
    }
    if (na == 0 && cand_orbits == 0) points.clear();
    if (prog)
        std::fprintf(stderr, "[%s] assignments done after %.1f s: nodes %lld, assignments %lld, not candidates %lld, points %zu, "
                     "lookups %.1f s\n", gs.label.c_str(), secs(clk::now() - t0), static_cast<long long>(nodes),
                     static_cast<long long>(assignments), static_cast<long long>(off_set), points.size(), secs(t_lookup));
    // the forward identification of each point found
    json found = json::array();
    std::int64_t n_ident = 0;
    for (const auto& p : points) {
        voa::vvmf::QVec qa;
        for (int i = 0; i < na; ++i) qa.push_back(Fmpq(static_cast<long>(p[static_cast<size_t>(i)])));
        const auto st = voa::mlde::check_vector(cs, R, qa, vo).states;
        voa::ident::Target t;
        t.h = R.h;
        t.w2 = R.w2;
        bool integral = true;
        for (size_t r = 0; r < st.size() && integral; ++r) {
            Fmpz s;
            fmpz_fdiv_q(s.get(), fmpq_numref(R.h[r].get()), fmpq_denref(R.h[r].get()));
            std::vector<Fmpz> row;
            for (size_t n = static_cast<size_t>(fmpz_get_si(s.get())); n < st[r].size(); ++n) {
                if (!fmpz_is_one(fmpq_denref(st[r][n].get()))) integral = false;
                row.emplace_back(fmpq_numref(st[r][n].get()));
            }
            t.rows.push_back(row);
        }
        if (!integral) continue;
        const auto tf = clk::now();
        const json id = voa::ident::identify(ix, t, rec, c);
        t_forward += clk::now() - tf;
        const bool ok = id.value("identified", false);
        n_ident += ok;
        Vec v(p.begin(), p.begin() + na);
        json names = json::array();
        for (const auto& m : id.value("matches", json::array())) names.push_back(m.value("name", ""));
        found.push_back({{"a", v}, {"index", na ? voa::blocks::index_of_ref(v, idx, na, rows_cached) : 0}, {"identified", ok},
                         {"n_matches", id.value("n_matches", 0)}, {"names", names}, {"ident", id}});
    }
    if (prog)
        std::fprintf(stderr, "[%s] done after %.1f s: forward identification %.1f s for %zu points, lookups %.1f s\n",
                     gs.label.c_str(), secs(clk::now() - t0), secs(t_forward), points.size(), secs(t_lookup));
    rep["assignments"] = assignments;
    rep["assignments_not_candidates"] = off_set;
    rep["constructions_capped"] = capped;
    rep["points"] = found.size();
    rep["identified"] = n_ident;
    rep["found"] = found;
    rep["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return rep;
}

int identify_command(int argc, char** argv) {
    const std::string dbp = opt(argc, argv, "--db"), rcft = opt(argc, argv, "--rcft"), mtc = opt(argc, argv, "--mtc"),
                      catp = opt(argc, argv, "--catalogue"), outp = opt(argc, argv, "--out");
    if (dbp.empty() || rcft.empty() || mtc.empty() || catp.empty() || outp.empty())
        throw std::invalid_argument("--db, --rcft, --mtc, --catalogue and --out are required");
    const std::int64_t max_assign = std::stoll(opt(argc, argv, "--max-assignments", "100000"));
    const auto only = opts(argc, argv, "--space");
    int shard_k = 0, shard_n = 1;
    {
        const std::string sh = opt(argc, argv, "--shard");
        if (!sh.empty()) {
            shard_k = std::stoi(sh.substr(0, sh.find('/')));
            shard_n = std::stoi(sh.substr(sh.find('/') + 1));
        }
    }
    std::set<std::string> done;  // resumable: spaces already in --out (and in --also-done, another process's --out)
    const auto also = opts(argc, argv, "--also-done");
    auto read_done = [&](const std::string& f) {
        std::ifstream in(f);
        std::string line;
        while (std::getline(in, line))
            if (!line.empty() && line.back() == '}') done.insert(json::parse(line).at("space").get<std::string>());
    };
    read_done(outp);
    for (const auto& f : also) read_done(f);
    Db candb(dbp, Db::Mode::read_only);
    Db rc(rcft, Db::Mode::read_only);
    Db cat(catp, Db::Mode::read_only);
    std::vector<std::string> keys;
    {
        Stmt q(candb, "SELECT space_key FROM cand_set WHERE population = 'candidates' ORDER BY orbits, space_key");
        for (int i = 0; q.step(); ++i)
            if (i % shard_n == shard_k) keys.push_back(q.col_text(0));
    }
    if (opt(argc, argv, "--order", "asc") == "desc") std::reverse(keys.begin(), keys.end());
    std::map<std::string, json> records = read_records(rc, keys, mtc);
    Stmt ours(rc, "SELECT s.label, s.c, s.a_to_p, m.content_key, m.n_selfdual, m.n_pairs, y.automorphisms FROM character_space s "
                  "JOIN modular_data m ON m.id = s.md_id LEFT JOIN md_symmetry y ON y.md_id = m.id WHERE s.content_key = ?1");
    std::ofstream out(outp, std::ios::app);
    for (const auto& key : keys) {
        GlueSpace gs = glue_space_of(ours, key, rcft);
        if (!only.empty() && std::find(only.begin(), only.end(), gs.label) == only.end()) continue;
        for (const auto& f : also) read_done(f);  // another process may have done it meanwhile
        if (done.count(gs.label)) continue;
        const auto it = records.find(gs.md_key);
        if (it == records.end()) throw std::runtime_error(gs.label + ": modular datum not in " + mtc);
        const json r = identify_space(candb, gs, it->second, cat, max_assign);
        out << r.dump() << "\n";
        out.flush();
        json brief = r;
        brief.erase("found");
        std::printf("%s\n", brief.dump().c_str());
        std::fflush(stdout);
    }
    return 0;
}


// ---- archive.db 2 -> 3 (blocks migrate-archive; schema/archive.sql, doc/db-schema.md "Schema versions")
// One statement of the embedded DDL, from its first words to the ';' that ends it.
std::string ddl_statement(const std::string& kind, const std::string& head) {
    const std::string sql(voa::engine::schema_sql(kind));
    const auto p = sql.find(head);
    if (p == std::string::npos) throw std::runtime_error("schema " + kind + ": no statement " + head);
    if (head.rfind("CREATE TABLE", 0) == 0) {  // up to the closing parenthesis at the start of a line (comments may hold ';')
        const auto e = sql.find("\n)", p);
        const auto semi = sql.find(';', e);
        return sql.substr(p, semi - p + 1);
    }
    const auto e = sql.find(";\n", p);
    return sql.substr(p, e - p + 1);
}

bool table_exists(Db& db, const std::string& name) {
    Stmt q(db, "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ?1");
    q.bind(1, name);
    return q.step();
}

struct ExRow {
    Vec a;
    std::string reason;
    std::optional<std::string> cert, host, job;
    std::optional<std::int64_t> algo;
    std::int64_t at = 0;
};

template <class T, class F>
T most_common(const std::vector<ExRow>& rows, F get) {
    std::map<T, std::int64_t> n;
    for (const auto& r : rows) ++n[get(r)];
    return std::max_element(n.begin(), n.end(), [](const auto& x, const auto& y) { return x.second < y.second; })->first;
}

json opt_json(const std::optional<std::string>& s) { return s ? json(*s) : json(); }
json opt_json(const std::optional<std::int64_t>& s) { return s ? json(*s) : json(); }

// An excluded set of one (space, test) in archive.db 3: blocks of the points, the certificate line of each point,
// read back and compared with the rows before the caller commits. Returns the set id.
std::int64_t write_excluded_set(Db& ar, const std::string& key, const std::string& test, std::vector<ExRow>& rows,
                                const std::string& codec, const json& provenance, std::int64_t& raw_cert_bytes,
                                std::int64_t& stored_bytes, const std::function<std::int64_t(const std::string&)>& reason_id) {
    std::sort(rows.begin(), rows.end(), [](const ExRow& x, const ExRow& y) { return x.a < y.a; });
    const int d = static_cast<int>(rows[0].a.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        if (static_cast<int>(rows[i].a.size()) != d) throw std::runtime_error(key + " " + test + ": vectors of different lengths");
        if (i && !(rows[i - 1].a < rows[i].a)) throw std::runtime_error(key + " " + test + ": a vector twice");
    }
    if (d == 0 && rows.size() != 1) throw std::runtime_error(key + " " + test + ": more than one empty vector");
    const std::string s_reason = most_common<std::string>(rows, [](const ExRow& r) { return r.reason; });
    const auto s_host = most_common<std::optional<std::string>>(rows, [](const ExRow& r) { return r.host; });
    const auto s_job = most_common<std::optional<std::string>>(rows, [](const ExRow& r) { return r.job; });
    const auto s_algo = most_common<std::optional<std::int64_t>>(rows, [](const ExRow& r) { return r.algo; });
    const auto s_at = most_common<std::int64_t>(rows, [](const ExRow& r) { return r.at; });
    // the line of a point: its certificate (the stored text, as a JSON string) and what differs from the set
    auto line_of = [&](const ExRow& r) {
        json l = json::object();
        if (r.cert) l["certificate"] = *r.cert;
        if (r.reason != s_reason) l["reason"] = r.reason;
        if (r.host != s_host) l["host"] = opt_json(r.host);
        if (r.job != s_job) l["job_ref"] = opt_json(r.job);
        if (r.algo != s_algo) l["algo_version"] = opt_json(r.algo);
        if (r.at != s_at) l["excluded_at"] = r.at;
        return l.empty() ? std::string() : l.dump();
    };
    Stmt ins(ar, "INSERT INTO excluded_set (space_key, test, reason_id, d, orbits, codec, blocks, blocks_sha256, algo_version, host, "
                 "job_ref, excluded_at, provenance) VALUES (?1, ?2, ?3, ?4, ?5, ?6, 0, '', ?7, ?8, ?9, ?10, ?11)");
    ins.bind(1, key).bind(2, test).bind(3, reason_id(s_reason)).bind(4, d).bind(5, static_cast<std::int64_t>(rows.size())).bind(6, codec);
    if (s_algo) ins.bind(7, *s_algo);
    else ins.bind_null(7);
    ins.bind(8, s_host).bind(9, s_job).bind(10, s_at)
        .bind(11, provenance.dump()).run();
    const std::int64_t set_id = ar.last_insert_rowid();
    Stmt bi(ar, "INSERT INTO excluded_block (set_id, block, first, points, rows, width, first_row, data, certificates, certificates_bytes) "
                "VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10)");
    std::int64_t nblocks = 0;
    std::string hashes;
    size_t next_line = 0;
    auto put = [&](const Block& b) {
        std::string lines;
        for (std::int64_t i = 0; i < b.points; ++i) {
            if (i) lines += '\n';
            lines += line_of(rows[next_line++]);
        }
        const std::string cz = voa::blocks::compress(lines, codec);
        raw_cert_bytes += static_cast<std::int64_t>(lines.size());
        stored_bytes += static_cast<std::int64_t>(cz.size() + b.data.size());
        bi.reset();
        bi.bind(1, set_id).bind(2, nblocks).bind(3, b.first).bind(4, b.points).bind(5, b.rows).bind(6, b.width)
            .bind(7, json(b.first_row).dump()).bind_blob(8, b.data).bind_blob(9, cz).bind(10, static_cast<std::int64_t>(lines.size())).run();
        hashes += voa::core::sha256_hex(b.data);
        ++nblocks;
    };
    if (d == 0) {
        Block b;
        b.first = 0;
        b.points = 1;
        b.rows = 0;
        b.width = 2;
        b.data = voa::blocks::compress("", codec);
        put(b);
    } else {
        voa::blocks::Writer w(d, [&](Block&& b) { put(b); }, voa::blocks::kMaxRows, codec);
        for (const auto& r : rows) w.add(r.a);
        w.finish();
    }
    Stmt up(ar, "UPDATE excluded_set SET blocks = ?2, blocks_sha256 = ?3 WHERE id = ?1");
    up.bind(1, set_id).bind(2, nblocks).bind(3, voa::core::sha256_hex(hashes)).run();
    // read back: every point in order, with the line that rebuilds its row exactly
    Stmt rb(ar, "SELECT first, points, rows, width, first_row, data, certificates, certificates_bytes FROM excluded_block WHERE set_id = ?1 ORDER BY block");
    rb.bind(1, set_id);
    size_t k = 0;
    while (rb.step()) {
        Block b;
        b.first = rb.col_int(0);
        b.points = rb.col_int(1);
        b.rows = static_cast<int>(rb.col_int(2));
        b.width = static_cast<int>(rb.col_int(3));
        b.data = rb.col_blob(5);
        b.codec = codec;
        const std::string lines = voa::blocks::decompress(rb.col_blob(6), static_cast<size_t>(rb.col_int(7)), codec);
        std::vector<std::string> ls;
        for (size_t p = 0;;) {
            const auto e = lines.find('\n', p);
            ls.push_back(lines.substr(p, e == std::string::npos ? std::string::npos : e - p));
            if (e == std::string::npos) break;
            p = e + 1;
        }
        if (static_cast<std::int64_t>(ls.size()) != b.points) throw std::runtime_error(key + " " + test + ": certificate lines != points");
        std::vector<Vec> pts;
        if (d == 0) pts.push_back(Vec{});
        else voa::blocks::for_each_point(voa::blocks::decode_block(b, d), [&](const Vec& p) { pts.push_back(p); });
        for (size_t i = 0; i < pts.size(); ++i, ++k) {
            if (k >= rows.size()) throw std::runtime_error(key + " " + test + ": more points read back than written");
            const ExRow& r = rows[k];
            const json l = ls[i].empty() ? json::object() : json::parse(ls[i]);
            auto str_or = [&](const char* m, const std::optional<std::string>& dflt) -> std::optional<std::string> {
                if (!l.contains(m)) return dflt;
                return l.at(m).is_null() ? std::nullopt : std::optional<std::string>(l.at(m).get<std::string>());
            };
            const bool same = pts[i] == r.a && str_or("certificate", std::nullopt) == r.cert &&
                              l.value("reason", s_reason) == r.reason && str_or("host", s_host) == r.host &&
                              str_or("job_ref", s_job) == r.job && l.value("excluded_at", s_at) == r.at &&
                              (l.contains("algo_version") ? (l.at("algo_version").is_null() ? std::optional<std::int64_t>() : std::optional<std::int64_t>(l.at("algo_version").get<std::int64_t>())) : s_algo) == r.algo;
            if (!same) throw std::runtime_error(key + " " + test + ": point " + std::to_string(k) + " does not read back as written");
        }
    }
    if (k != rows.size()) throw std::runtime_error(key + " " + test + ": fewer points read back than written");
    return set_id;
}

int migrate_archive(int argc, char** argv) {
    const std::string path = opt(argc, argv, "--archive"), codec = opt(argc, argv, "--codec", "bz2");
    const bool drop = opt(argc, argv, "--drop", "0") == "1";
    if (path.empty()) throw std::invalid_argument("--archive is required");
    Db ar(path, Db::Mode::read_write);
    if (!table_exists(ar, "xi_certificate") || !table_exists(ar, "merge_log")) throw std::runtime_error(path + " is not an archive.db");
    for (const auto& [t, head] : std::vector<std::pair<std::string, std::string>>{
             {"reason", "CREATE TABLE reason ("}, {"excluded_set", "CREATE TABLE excluded_set ("},
             {"excluded_block", "CREATE TABLE excluded_block ("}})
        if (!table_exists(ar, t)) ar.exec(ddl_statement("archive", head));
    ar.exec("CREATE INDEX IF NOT EXISTS excluded_set_space ON excluded_set(space_key)");
    json rep = {{"archive", path}};
    if (!table_exists(ar, "excluded_vector")) {
        rep["note"] = "no excluded_vector table: already converted";
    } else {
        std::vector<std::string> keys;
        {
            Stmt q(ar, "SELECT DISTINCT space_key FROM excluded_vector ORDER BY space_key");
            while (q.step()) keys.push_back(q.col_text(0));
        }
        auto have_p = std::make_unique<Stmt>(ar, "SELECT 1 FROM excluded_set WHERE space_key = ?1");
        auto rows_p = std::make_unique<Stmt>(ar, "SELECT a, test, reason, certificate, algo_version, host, job_ref, excluded_at FROM excluded_vector WHERE space_key = ?1");
        Stmt& have = *have_p;
        Stmt& rows_q = *rows_p;
        Stmt reason_get(ar, "SELECT id FROM reason WHERE text = ?1");
        Stmt reason_put(ar, "INSERT INTO reason (text) VALUES (?1)");
        auto reason_id = [&](const std::string& text) -> std::int64_t {
            reason_get.reset();
            reason_get.bind(1, text);
            if (reason_get.step()) {
                const std::int64_t id = reason_get.col_int(0);
                reason_get.reset();  // no statement may stay active: the DROP TABLE below fails on any
                return id;
            }
            reason_get.reset();
            reason_put.reset();
            reason_put.bind(1, text).run();
            reason_put.reset();
            return ar.last_insert_rowid();
        };
        std::int64_t n_sets = 0, n_rows = 0, n_spaces = 0, skipped = 0, raw_cert_bytes = 0, stored_bytes = 0;
        const auto t0 = std::chrono::steady_clock::now();
        for (const auto& key : keys) {
            have.reset();
            have.bind(1, key);
            if (have.step()) {
                ++skipped;
                continue;
            }
            std::map<std::string, std::vector<ExRow>> by_test;
            rows_q.reset();
            rows_q.bind(1, key);
            while (rows_q.step()) {
                ExRow r;
                r.a = json::parse(rows_q.col_text(0)).get<Vec>();
                r.reason = rows_q.col_text(2);
                if (!rows_q.col_null(3)) r.cert = rows_q.col_text(3);
                if (!rows_q.col_null(4)) r.algo = rows_q.col_int(4);
                if (!rows_q.col_null(5)) r.host = rows_q.col_text(5);
                if (!rows_q.col_null(6)) r.job = rows_q.col_text(6);
                r.at = rows_q.col_int(7);
                by_test[rows_q.col_text(1)].push_back(std::move(r));
            }
            Transaction tx(ar);
            for (auto& [test, rows] : by_test) {
                write_excluded_set(ar, key, test, rows, codec,
                                   json{{"converted_from", "excluded_vector"}, {"rows", rows.size()}, {"converted_at", now_iso()}},
                                   raw_cert_bytes, stored_bytes, reason_id);
                ++n_sets;
                n_rows += static_cast<std::int64_t>(rows.size());
            }
            tx.commit();
            ++n_spaces;
        }
        rows_p.reset();  // no statement on excluded_vector may stay open (DROP below)
        have_p.reset();
        rep["spaces_converted"] = n_spaces;
        rep["spaces_skipped"] = skipped;
        rep["sets"] = n_sets;
        rep["rows"] = n_rows;
        rep["certificate_bytes_raw"] = raw_cert_bytes;
        rep["stored_bytes"] = stored_bytes;
        rep["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        {
            std::int64_t n_old = 0, n_new = 0;
            {  // finished before the DROP: an open statement on the table locks it
                Stmt a(ar, "SELECT COUNT(*) FROM excluded_vector");
                a.step();
                n_old = a.col_int(0);
                Stmt b(ar, "SELECT COALESCE(SUM(orbits), 0) FROM excluded_set");
                b.step();
                n_new = b.col_int(0);
            }
            rep["excluded_vector_rows"] = n_old;
            rep["excluded_set_points"] = n_new;
            const bool all = n_old == n_new;
            rep["complete"] = all;
            if (drop) {
                if (!all) throw std::runtime_error("not every row is converted: excluded_vector is kept");
                Transaction tx(ar);
                ar.exec("DROP TABLE excluded_vector");
                ar.exec("UPDATE meta SET value = '3' WHERE key = 'schema_version' AND CAST(value AS INTEGER) < 3");
                tx.commit();
                rep["dropped"] = true;
            }
        }
    }  // excluded_vector
    // provenance: per-vector rows of vectors that are not identified or classified become one row per
    // (result, merge): object_kind 'vectors', content_key = sha256 of the sorted content keys (concatenated hex),
    // algo_versions = the rows' JSON with "n_vectors" added
    const std::string rcft = opt(argc, argv, "--rcft");
    if (!rcft.empty()) {
        Db rc(rcft, Db::Mode::read_only);
        std::set<std::string> keep;
        {
            Stmt q(rc, "SELECT content_key FROM character_vector WHERE status != 'open'");
            while (q.step()) keep.insert(q.col_text(0));
        }
        struct Group {
            std::string host, job, method, versions, params, code;
            std::int64_t at = 0, n = 0;
            std::string keys;
        };
        std::map<std::string, Group> groups;
        std::int64_t kept = 0, folded = 0;
        {
            Stmt q(ar, "SELECT content_key, host, job_ref, method, algo_versions, params_hash, code_version, merged_at FROM provenance "
                       "WHERE object_kind = 'vector' ORDER BY content_key");
            while (q.step()) {
                const std::string key = q.col_text(0);
                if (keep.count(key)) {
                    ++kept;
                    continue;
                }
                auto txt = [&](int i) { return q.col_null(i) ? std::string("\x01null") : q.col_text(i); };
                const std::string gk = txt(1) + '\x00' + txt(2) + '\x00' + txt(3) + '\x00' + txt(4) + '\x00' + txt(5) + '\x00' + txt(6) + '\x00' +
                                       std::to_string(q.col_int(7));
                auto& g = groups[gk];
                if (g.n == 0) {
                    g.host = txt(1);
                    g.job = txt(2);
                    g.method = txt(3);
                    g.versions = txt(4);
                    g.params = txt(5);
                    g.code = txt(6);
                    g.at = q.col_int(7);
                }
                ++g.n;
                g.keys += key;
                ++folded;
            }
        }
        Transaction tx(ar);
        Stmt ins(ar, "INSERT INTO provenance (object_kind, content_key, host, job_ref, method, algo_versions, params_hash, code_version, merged_at) "
                     "VALUES ('vectors', ?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)");
        auto bind_txt = [&](int i, const std::string& v) {
            if (v == "\x01null") ins.bind_null(i);
            else ins.bind(i, v);
        };
        for (const auto& [gk, g] : groups) {
            json v = g.versions == "\x01null" ? json::object() : json::parse(g.versions);
            v["n_vectors"] = g.n;
            ins.reset();
            ins.bind(1, voa::core::sha256_hex(g.keys));
            bind_txt(2, g.host);
            bind_txt(3, g.job);
            bind_txt(4, g.method);
            ins.bind(5, v.dump());
            bind_txt(6, g.params);
            bind_txt(7, g.code);
            ins.bind(8, g.at);
            ins.run();
        }
        ar.exec("CREATE TEMP TABLE keep_vector (content_key TEXT PRIMARY KEY)");
        {
            Stmt k(ar, "INSERT INTO keep_vector (content_key) VALUES (?1)");
            for (const auto& x : keep) {
                k.reset();
                k.bind(1, x).run();
            }
        }
        ar.exec("DELETE FROM provenance WHERE object_kind = 'vector' AND content_key NOT IN (SELECT content_key FROM keep_vector)");
        Stmt left(ar, "SELECT COUNT(*) FROM provenance WHERE object_kind = 'vector'");
        left.step();
        if (left.col_int(0) != kept) throw std::runtime_error("provenance: kept rows do not add up");
        tx.commit();
        rep["provenance"] = {{"vector_rows_kept", kept}, {"vector_rows_folded", folded}, {"group_rows", groups.size()}};
    }
    std::printf("%s\n", rep.dump().c_str());
    return 0;
}


bool column_exists(Db& db, const std::string& table, const std::string& col) {
    Stmt q(db, "SELECT 1 FROM pragma_table_info('" + table + "') WHERE name = ?1");
    q.bind(1, col);
    return q.step();
}

// A candidate set from sorted, distinct points (one per orbit) with the sum of their orbit sizes.
void write_cand_set(Db& out, const std::string& key, const std::string& population, const std::string& source, int d,
                    const std::vector<Vec>& pts, std::int64_t one_by_one, const std::string& codec, const json& provenance) {
    Stmt ins(out, "INSERT INTO cand_set (space_key, population, source, d, orbits, one_by_one, codec, blocks, blocks_sha256, provenance, made_at) "
                  "VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, 0, '', ?8, ?9)");
    ins.bind(1, key).bind(2, population).bind(3, source).bind(4, d).bind(5, static_cast<std::int64_t>(pts.size())).bind(6, one_by_one)
        .bind(7, codec).bind(8, provenance.dump()).bind(9, now_iso()).run();
    const std::int64_t set_id = out.last_insert_rowid();
    std::int64_t nblocks = 0;
    std::string hashes;
    if (d > 0) {
        Stmt bi(out, "INSERT INTO cand_block (set_id, block, first, points, rows, width, first_row, data) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)");
        voa::blocks::Writer w(d, [&](Block&& b) {
            bi.reset();
            bi.bind(1, set_id).bind(2, nblocks).bind(3, b.first).bind(4, b.points).bind(5, b.rows).bind(6, b.width)
                .bind(7, json(b.first_row).dump()).bind_blob(8, b.data).run();
            hashes += voa::core::sha256_hex(b.data);
            ++nblocks;
        }, voa::blocks::kMaxRows, codec);
        for (const auto& p : pts) w.add(p);
        w.finish();
        // read back
        const SetInfo si{set_id, d, codec};
        auto idx = block_index(out, si);
        size_t k = 0;
        for (size_t i = 0; i < idx.size(); ++i)
            voa::blocks::for_each_point(rows_of(out, si, idx, i), [&](const Vec& p) {
                if (k >= pts.size() || p != pts[k]) throw std::runtime_error(key + ": the set does not read back as written");
                ++k;
            });
        if (k != pts.size()) throw std::runtime_error(key + ": the set reads back short");
    }
    Stmt up(out, "UPDATE cand_set SET blocks = ?2, blocks_sha256 = ?3 WHERE id = ?1");
    up.bind(1, set_id).bind(2, nblocks).bind(3, voa::core::sha256_hex(hashes)).run();
}

// ---- writing sets from the scripts (blocks put-set, blocks add-excluded)
// stdin: {"space_key", "population", "source", "d", "points": [[a...], ...], "orbit_sizes": [...], "provenance": {...}}
int put_set(int argc, char** argv) {
    const std::string dbp = opt(argc, argv, "--db"), codec = opt(argc, argv, "--codec", "bz2");
    if (dbp.empty()) throw std::invalid_argument("--db is required");
    const json in = json::parse(std::cin);
    const std::string key = in.at("space_key"), pop = in.at("population"), src = in.at("source");
    const int d = in.at("d").get<int>();
    std::vector<Vec> pts;
    for (const auto& p : in.at("points")) pts.push_back(p.get<Vec>());
    std::int64_t obo = 0;
    if (in.contains("one_by_one")) {  // the total, when the caller knows it but not every point's orbit size
        obo = in.at("one_by_one").get<std::int64_t>();
    } else if (in.contains("orbit_sizes")) {
        if (in.at("orbit_sizes").size() != pts.size()) throw std::invalid_argument("orbit_sizes: one per point");
        for (const auto& x : in.at("orbit_sizes")) obo += x.get<std::int64_t>();
    } else {
        obo = static_cast<std::int64_t>(pts.size());
    }
    std::sort(pts.begin(), pts.end());
    for (size_t i = 0; i < pts.size(); ++i) {
        if (static_cast<int>(pts[i].size()) != d) throw std::invalid_argument("a point of the wrong length");
        if (i && pts[i] == pts[i - 1]) throw std::invalid_argument("a point twice");
    }
    Db out(dbp);
    ensure_schema(out);
    Transaction tx(out);
    Stmt(out, "DELETE FROM cand_block WHERE set_id IN (SELECT id FROM cand_set WHERE space_key = ?1 AND population = ?2)").bind(1, key).bind(2, pop).run();
    Stmt(out, "DELETE FROM cand_set WHERE space_key = ?1 AND population = ?2").bind(1, key).bind(2, pop).run();
    write_cand_set(out, key, pop, src, d, d == 0 ? std::vector<Vec>{} : pts, obo, codec, in.value("provenance", json::object()));
    if (d == 0) Stmt(out, "UPDATE cand_set SET orbits = ?3 WHERE space_key = ?1 AND population = ?2").bind(1, key).bind(2, pop)
                    .bind(3, static_cast<std::int64_t>(pts.size())).run();
    tx.commit();
    std::printf("%s\n", json{{"space_key", key}, {"population", pop}, {"orbits", pts.size()}, {"one_by_one", obo}}.dump().c_str());
    return 0;
}

// stdin: {"space_key", "test", "provenance": {...}, "rows": [{"a", "reason", "certificate" (text or null),
//         "algo_version", "host", "job_ref", "excluded_at"}, ...]}: one new excluded set
int add_excluded(int argc, char** argv) {
    const std::string arp = opt(argc, argv, "--archive"), codec = opt(argc, argv, "--codec", "bz2");
    if (arp.empty()) throw std::invalid_argument("--archive is required");
    const json in = json::parse(std::cin);
    Db ar(arp);
    if (!table_exists(ar, "excluded_set")) throw std::runtime_error(arp + ": not at archive schema 3");
    std::vector<ExRow> rows;
    for (const auto& r : in.at("rows")) {
        ExRow x;
        x.a = r.at("a").get<Vec>();
        x.reason = r.value("reason", "");
        if (r.contains("certificate") && !r.at("certificate").is_null()) x.cert = r.at("certificate").get<std::string>();
        if (r.contains("algo_version") && !r.at("algo_version").is_null()) x.algo = r.at("algo_version").get<std::int64_t>();
        if (r.contains("host") && !r.at("host").is_null()) x.host = r.at("host").get<std::string>();
        if (r.contains("job_ref") && !r.at("job_ref").is_null()) x.job = r.at("job_ref").get<std::string>();
        x.at = r.at("excluded_at").get<std::int64_t>();
        rows.push_back(std::move(x));
    }
    if (rows.empty()) throw std::invalid_argument("no rows");
    Stmt reason_get(ar, "SELECT id FROM reason WHERE text = ?1");
    Stmt reason_put(ar, "INSERT INTO reason (text) VALUES (?1)");
    auto reason_id = [&](const std::string& text) -> std::int64_t {
        reason_get.reset();
        reason_get.bind(1, text);
        if (reason_get.step()) {
            const std::int64_t id = reason_get.col_int(0);
            reason_get.reset();  // no statement may stay open (a DROP TABLE later on this connection)
            return id;
        }
        reason_get.reset();
        reason_put.reset();
        reason_put.bind(1, text).run();
        reason_put.reset();
        return ar.last_insert_rowid();
    };
    std::int64_t raw = 0, stored = 0;
    Transaction tx(ar);
    const auto id = write_excluded_set(ar, in.at("space_key"), in.at("test"), rows, codec, in.value("provenance", json::object()), raw, stored, reason_id);
    tx.commit();
    std::printf("%s\n", json{{"set_id", id}, {"points", rows.size()}, {"stored_bytes", stored}}.dump().c_str());
    return 0;
}


// ---- exclusions on block sets (blocks exclude)
// Rewrites one set without the given points (streaming), keeping its id, source and provenance; the orbit sizes of the
// removed points are subtracted from one_by_one when given. Returns the points removed.
// A set that is an alias of the candidate set gets its own copy of the blocks (before one of the two changes).
void materialize(Db& out, const std::string& key, const std::string& pop) {
    Stmt q(out, "SELECT id, same_as FROM cand_set WHERE space_key = ?1 AND population = ?2");
    q.bind(1, key).bind(2, pop);
    if (!q.step() || q.col_null(1)) return;
    const std::int64_t id = q.col_int(0);
    const SetInfo c = set_of(out, key, q.col_text(1));
    Stmt(out, "INSERT INTO cand_block (set_id, block, first, points, rows, width, first_row, data) "
              "SELECT ?1, block, first, points, rows, width, first_row, data FROM cand_block WHERE set_id = ?2").bind(1, id).bind(2, c.id).run();
    Stmt(out, "UPDATE cand_set SET same_as = NULL, codec = (SELECT codec FROM cand_set WHERE id = ?2), "
              "blocks = (SELECT blocks FROM cand_set WHERE id = ?2), blocks_sha256 = (SELECT blocks_sha256 FROM cand_set WHERE id = ?2), "
              "orbits = (SELECT orbits FROM cand_set WHERE id = ?2), one_by_one = (SELECT one_by_one FROM cand_set WHERE id = ?2) "
              "WHERE id = ?1").bind(1, id).bind(2, c.id).run();
}

// the orbit action of a space's datum on its coordinates (md_symmetry, as glue / identify)
Canon canon_of_space(const std::string& rcft, const std::string& key) {
    Db rc(rcft, Db::Mode::read_only);
    Stmt ours(rc, "SELECT s.label, s.c, s.a_to_p, m.content_key, m.n_selfdual, m.n_pairs, y.automorphisms FROM character_space s "
                  "JOIN modular_data m ON m.id = s.md_id LEFT JOIN md_symmetry y ON y.md_id = m.id WHERE s.content_key = ?1");
    const GlueSpace gs = glue_space_of(ours, key, rcft);
    Canon canon;
    canon.d = static_cast<int>(gs.coords.size());
    if (canon.d > static_cast<int>(kMaxD)) throw std::runtime_error(key + ": too many coordinates");
    const auto om = voa::vvmf::orbit_maps(gs.autos, gs.nsd, gs.npr, gs.coords);
    for (size_t i = 1; i < om.maps.size(); ++i) canon.maps.push_back(om.maps[i]);
    return canon;
}

P to_p(const Vec& a) {
    if (a.size() > kMaxD) throw std::invalid_argument("a point with too many coordinates");
    P p{};
    std::copy(a.begin(), a.end(), p.begin());
    return p;
}

std::int64_t remove_points(Db& out, const std::string& key, const std::string& pop, const std::set<Vec>& drop,
                           const std::map<Vec, std::int64_t>& sizes, const std::string& codec) {
    Stmt q(out, "SELECT id, d, codec, orbits, one_by_one FROM cand_set WHERE space_key = ?1 AND population = ?2 AND same_as IS NULL");
    q.bind(1, key).bind(2, pop);
    if (!q.step()) return 0;  // no such set, or an alias (it follows the candidate set)
    const SetInfo old{q.col_int(0), static_cast<int>(q.col_int(1)), q.col_text(2)};
    const std::int64_t orbits = q.col_int(3);
    const bool has_obo = !q.col_null(4);
    std::int64_t obo = has_obo ? q.col_int(4) : 0;
    if (old.d == 0) throw std::runtime_error(key + ": exclusion in a set without coordinates (use put-set)");
    auto idx = block_index(out, old);
    // the new blocks are written with block numbers from kNew on, then replace the old ones
    constexpr std::int64_t kNew = std::int64_t{1} << 40;
    const std::int64_t nid = old.id;
    Stmt bi(out, "INSERT INTO cand_block (set_id, block, first, points, rows, width, first_row, data) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)");
    std::int64_t nblocks = 0, kept = 0, removed = 0;
    std::string hashes;
    voa::blocks::Writer w(old.d, [&](Block&& b) {
        bi.reset();
        bi.bind(1, nid).bind(2, kNew + nblocks).bind(3, b.first).bind(4, b.points).bind(5, b.rows).bind(6, b.width)
            .bind(7, json(b.first_row).dump()).bind_blob(8, b.data).run();
        hashes += voa::core::sha256_hex(b.data);
        ++nblocks;
    }, voa::blocks::kMaxRows, codec);
    for (size_t i = 0; i < idx.size(); ++i)
        voa::blocks::for_each_point(rows_of(out, old, idx, i), [&](const Vec& p) {
            if (drop.count(p)) {
                ++removed;
                const auto it = sizes.find(p);
                if (has_obo) {
                    if (it == sizes.end()) throw std::runtime_error(key + " " + pop + ": no orbit size for a removed point (one_by_one would be wrong)");
                    obo -= it->second;
                }
            } else {
                w.add(p);
                ++kept;
            }
        });
    w.finish();
    if (kept + removed != orbits) throw std::runtime_error(key + " " + pop + ": the set does not add up");
    Stmt(out, "DELETE FROM cand_block WHERE set_id = ?1 AND block < ?2").bind(1, old.id).bind(2, kNew).run();
    Stmt(out, "UPDATE cand_block SET block = block - ?2 WHERE set_id = ?1").bind(1, old.id).bind(2, kNew).run();
    Stmt up(out, "UPDATE cand_set SET orbits = ?2, one_by_one = ?3, codec = ?4, blocks = ?5, blocks_sha256 = ?6 WHERE id = ?1");
    up.bind(1, old.id).bind(2, kept);
    if (has_obo) up.bind(3, obo);
    else up.bind_null(3);
    up.bind(4, codec).bind(5, nblocks).bind(6, voa::core::sha256_hex(hashes)).run();
    return removed;
}

// blocks recount --db candidates.db --rcft rcft.db --space-key K [--population candidates|viable] [--write 1]
// one_by_one of a set recomputed from its points: the sum of their orbit sizes under the datum's automorphisms. An alias
// follows its candidate set and is not recounted. Without --write 1 only reported (stored, computed); with it the
// stored count is replaced when they differ.
int recount_set(int argc, char** argv) {
    const std::string dbp = opt(argc, argv, "--db"), rcft = opt(argc, argv, "--rcft"), key = opt(argc, argv, "--space-key");
    if (dbp.empty() || rcft.empty() || key.empty()) throw std::invalid_argument("--db, --rcft and --space-key are required");
    const auto popv = opts(argc, argv, "--population");
    const std::vector<std::string> pops = popv.empty() ? std::vector<std::string>{"candidates", "viable"} : popv;
    const bool write = opt(argc, argv, "--write", "0") == "1";
    Db out(dbp, write ? Db::Mode::read_write : Db::Mode::read_only);
    const Canon canon = canon_of_space(rcft, key);
    json rep = {{"space_key", key}, {"sets", json::array()}};
    for (const auto& pop : pops) {
        Stmt q(out, "SELECT id, d, orbits, one_by_one, same_as FROM cand_set WHERE space_key = ?1 AND population = ?2");
        q.bind(1, key).bind(2, pop);
        if (!q.step()) continue;
        json r = {{"population", pop}};
        if (!q.col_null(4)) {
            r["alias_of"] = q.col_text(4);
            rep["sets"].push_back(r);
            continue;
        }
        const std::int64_t id = q.col_int(0), orbits = q.col_int(2);
        const bool has = !q.col_null(3);
        const std::int64_t stored = has ? q.col_int(3) : -1;
        const int d = static_cast<int>(q.col_int(1));
        q.reset();
        std::int64_t computed = 0, points = 0;
        if (d == 0) {
            computed = orbits;  // the one point without coordinates is its own orbit
            points = orbits;
        } else {
            const SetInfo s = set_of(out, key, pop);
            auto idx = block_index(out, s);
            for (size_t i = 0; i < idx.size(); ++i)
                voa::blocks::for_each_point(rows_of_copy(out, s, idx[i], i), [&](const Vec& a) {
                    std::int64_t sz = 0;
                    canon.rep(to_p(a), sz);
                    computed += sz;
                    ++points;
                });
        }
        if (points != orbits) throw std::runtime_error(key + " " + pop + ": decoded " + std::to_string(points) + " points, orbits " + std::to_string(orbits));
        r["orbits"] = orbits;
        r["one_by_one_stored"] = has ? json(stored) : json(nullptr);
        r["one_by_one_computed"] = computed;
        r["differs"] = has && stored != computed;
        if (write && has && stored != computed) {
            Stmt(out, "UPDATE cand_set SET one_by_one = ?2 WHERE id = ?1").bind(1, id).bind(2, computed).run();
            r["written"] = true;
        }
        rep["sets"].push_back(r);
    }
    std::printf("%s\n", rep.dump().c_str());
    return 0;
}

// stdin: as add-excluded ({"space_key", "test", "provenance", "rows": [...]}, each row may carry "orbit_size"):
// the points leave the space's candidate and/or viable set in candidates.db and become one excluded set in archive.db.
// archive.db first; a rerun with the same (space, test, job_ref) adds no second set.
int exclude_points(int argc, char** argv) {
    const std::string dbp = opt(argc, argv, "--db"), arp = opt(argc, argv, "--archive"), codec = opt(argc, argv, "--codec", "bz2");
    if (dbp.empty() || arp.empty()) throw std::invalid_argument("--db and --archive are required");
    const json in = json::parse(std::cin);
    const std::string key = in.at("space_key"), test = in.at("test");
    std::vector<ExRow> rows;
    std::set<Vec> drop;
    std::map<Vec, std::int64_t> sizes;
    for (const auto& r : in.at("rows")) {
        ExRow x;
        x.a = r.at("a").get<Vec>();
        x.reason = r.value("reason", "");
        if (r.contains("certificate") && !r.at("certificate").is_null()) x.cert = r.at("certificate").get<std::string>();
        if (r.contains("algo_version") && !r.at("algo_version").is_null()) x.algo = r.at("algo_version").get<std::int64_t>();
        if (r.contains("host") && !r.at("host").is_null()) x.host = r.at("host").get<std::string>();
        if (r.contains("job_ref") && !r.at("job_ref").is_null()) x.job = r.at("job_ref").get<std::string>();
        x.at = r.at("excluded_at").get<std::int64_t>();
        if (!drop.insert(x.a).second) throw std::invalid_argument("a point twice");
        if (r.contains("orbit_size") && !r.at("orbit_size").is_null()) sizes[x.a] = r.at("orbit_size").get<std::int64_t>();
        rows.push_back(std::move(x));
    }
    if (rows.empty()) throw std::invalid_argument("no rows");
    // the orbit sizes: from the datum's automorphisms (--rcft), checked against any size given in the input; without
    // --rcft every row must carry its orbit_size (a missing size would make one_by_one wrong)
    const std::string rcft = opt(argc, argv, "--rcft");
    if (!rcft.empty()) {
        const Canon canon = canon_of_space(rcft, key);
        for (const auto& a : drop) {
            std::int64_t sz = 0;
            const P r = canon.rep(to_p(a), sz);
            if (r != to_p(a)) throw std::invalid_argument(key + ": a point to exclude is not its orbit's representative (lexmin)");
            const auto it = sizes.find(a);
            if (it != sizes.end() && it->second != sz)
                throw std::invalid_argument(key + ": orbit_size " + std::to_string(it->second) + " given, " + std::to_string(sz) + " computed");
            sizes[a] = sz;
        }
    } else if (sizes.size() != drop.size()) {
        throw std::invalid_argument(key + ": give --rcft (orbit sizes from the datum) or an orbit_size on every row");
    }
    Db out(dbp);
    Db ar(arp);
    if (!table_exists(ar, "excluded_set")) throw std::runtime_error(arp + ": not at archive schema 3");
    // every point must be a candidate of the space
    {
        const SetInfo s = set_of(out, key, "candidates");
        auto idx = block_index(out, s);
        std::vector<Vec> sorted_drop(drop.begin(), drop.end());
        std::sort(sorted_drop.begin(), sorted_drop.end());
        const auto member = s.d == 0 ? std::vector<bool>(sorted_drop.size(), s.orbits > 0)
                                     : voa::blocks::contains_sorted(sorted_drop, idx, s.d, [&](size_t i) { return rows_of_copy(out, s, idx[i], i); });
        size_t absent = 0;
        for (const bool m : member) absent += !m;
        if (absent == drop.size()) {  // a rerun of an exclusion that went through: nothing to do if it is archived
            const std::string job = rows[0].job.value_or("");
            Stmt h(ar, "SELECT id FROM excluded_set WHERE space_key = ?1 AND test = ?2 AND job_ref IS ?3");
            h.bind(1, key).bind(2, test);
            if (job.empty()) h.bind_null(3);
            else h.bind(3, job);
            if (h.step()) {
                std::printf("%s\n", json{{"space_key", key}, {"test", test}, {"points", rows.size()}, {"note", "already applied"}}.dump().c_str());
                return 0;
            }
        }
        if (absent) throw std::runtime_error(key + ": " + std::to_string(absent) + " points to exclude are not candidates");
    }
    json rep = {{"space_key", key}, {"test", test}, {"points", rows.size()}};
    {
        const std::string job = rows[0].job.value_or("");
        Stmt h(ar, "SELECT id FROM excluded_set WHERE space_key = ?1 AND test = ?2 AND job_ref IS ?3");
        h.bind(1, key).bind(2, test);
        if (job.empty()) h.bind_null(3);
        else h.bind(3, job);
        if (h.step()) {
            rep["archive"] = "already there (set " + std::to_string(h.col_int(0)) + ")";
        } else {
            Stmt reason_get(ar, "SELECT id FROM reason WHERE text = ?1");
            Stmt reason_put(ar, "INSERT INTO reason (text) VALUES (?1)");
            auto reason_id = [&](const std::string& text) -> std::int64_t {
                reason_get.reset();
                reason_get.bind(1, text);
                if (reason_get.step()) {
                    const std::int64_t id = reason_get.col_int(0);
                    reason_get.reset();
                    return id;
                }
                reason_get.reset();
                reason_put.reset();
                reason_put.bind(1, text).run();
                reason_put.reset();
                return ar.last_insert_rowid();
            };
            std::int64_t raw = 0, stored = 0;
            Transaction tx(ar);
            rep["archive_set"] = write_excluded_set(ar, key, test, rows, codec, in.value("provenance", json::object()), raw, stored, reason_id);
            tx.commit();
        }
    }
    // --populations: candidates and viable by default; 'viable' alone takes the points out of the viable set only
    // (e.g. the commutant test); an alias of the candidate set gets its own blocks first whenever only one side changes
    const auto pops = opts(argc, argv, "--populations");
    const bool from_cand = pops.empty() || std::find(pops.begin(), pops.end(), "candidates") != pops.end();
    const bool from_viable = pops.empty() || std::find(pops.begin(), pops.end(), "viable") != pops.end();
    Transaction tx(out);
    if (from_cand != from_viable) materialize(out, key, "viable");
    if (from_cand) rep["removed_candidates"] = remove_points(out, key, "candidates", drop, sizes, codec);
    if (from_viable) rep["removed_viable"] = remove_points(out, key, "viable", drop, sizes, codec);
    tx.commit();
    std::printf("%s\n", rep.dump().c_str());
    return 0;
}


// ---- reading excluded sets (blocks excluded): one JSON line per point {space_key, test, a, host, job_ref[, certificate]}
int excluded_points(int argc, char** argv) {
    const std::string arp = opt(argc, argv, "--archive"), test = opt(argc, argv, "--test"), host = opt(argc, argv, "--host"),
                      key = opt(argc, argv, "--space-key");
    const bool with_cert = opt(argc, argv, "--certificates", "0") == "1";
    if (arp.empty()) throw std::invalid_argument("--archive is required");
    Db ar(arp, Db::Mode::read_only);
    std::string sql = "SELECT id, space_key, test, d, codec, host, job_ref FROM excluded_set WHERE 1";
    if (!test.empty()) sql += " AND test = ?1";
    if (!key.empty()) sql += " AND space_key = ?2";
    sql += " ORDER BY id";
    Stmt q(ar, sql);
    if (!test.empty()) q.bind(1, test);
    if (!key.empty()) q.bind(2, key);
    Stmt bq(ar, "SELECT points, rows, width, first_row, data, certificates, certificates_bytes FROM excluded_block WHERE set_id = ?1 ORDER BY block");
    while (q.step()) {
        const std::int64_t sid = q.col_int(0);
        const std::string skey = q.col_text(1), stest = q.col_text(2), codec = q.col_text(4);
        const int d = static_cast<int>(q.col_int(3));
        const json shost = q.col_null(5) ? json() : json(q.col_text(5)), sjob = q.col_null(6) ? json() : json(q.col_text(6));
        bq.reset();
        bq.bind(1, sid);
        while (bq.step()) {
            Block b;
            b.points = bq.col_int(0);
            b.rows = static_cast<int>(bq.col_int(1));
            b.width = static_cast<int>(bq.col_int(2));
            b.data = bq.col_blob(4);
            b.codec = codec;
            const std::string lines = voa::blocks::decompress(bq.col_blob(5), static_cast<size_t>(bq.col_int(6)), codec);
            size_t pos = 0;
            auto next_line = [&]() {
                const auto e = lines.find('\n', pos);
                std::string l = lines.substr(pos, e == std::string::npos ? std::string::npos : e - pos);
                pos = e == std::string::npos ? lines.size() + 1 : e + 1;
                return l;
            };
            auto emit = [&](const Vec& p) {
                const std::string l = next_line();
                const json lj = l.empty() ? json::object() : json::parse(l);
                const json h = lj.contains("host") ? lj.at("host") : shost;
                if (!host.empty() && (h.is_null() || h.get<std::string>() != host)) return;
                json o = {{"space_key", skey}, {"test", stest}, {"a", p}, {"host", h}, {"job_ref", lj.contains("job_ref") ? lj.at("job_ref") : sjob}};
                if (with_cert) o["certificate"] = lj.contains("certificate") ? lj.at("certificate") : json();
                std::printf("%s\n", o.dump().c_str());
            };
            if (d == 0) emit(Vec{});
            else voa::blocks::for_each_point(voa::blocks::decode_block(b, d), emit);
        }
    }
    return 0;
}


// ---- aliases and the schema-2 upgrade (blocks alias, blocks upgrade)
// The viable set of a space = its candidate set: one row with same_as = 'candidates' and no blocks.
int alias_viable(int argc, char** argv) {
    const std::string dbp = opt(argc, argv, "--db"), key = opt(argc, argv, "--space-key");
    if (dbp.empty() || key.empty()) throw std::invalid_argument("--db and --space-key are required");
    Db out(dbp);
    Transaction tx(out);
    Stmt c(out, "SELECT source, d, orbits, one_by_one, codec FROM cand_set WHERE space_key = ?1 AND population = 'candidates'");
    c.bind(1, key);
    if (!c.step()) throw std::runtime_error(key + ": no candidate set");
    Stmt(out, "DELETE FROM cand_block WHERE set_id IN (SELECT id FROM cand_set WHERE space_key = ?1 AND population = 'viable')").bind(1, key).run();
    Stmt(out, "DELETE FROM cand_set WHERE space_key = ?1 AND population = 'viable'").bind(1, key).run();
    Stmt ins(out, "INSERT INTO cand_set (space_key, population, same_as, source, d, orbits, one_by_one, codec, blocks, blocks_sha256, provenance, made_at) "
                  "VALUES (?1, 'viable', 'candidates', ?2, ?3, ?4, ?5, ?6, 0, '', ?7, ?8)");
    ins.bind(1, key).bind(2, c.col_text(0)).bind(3, c.col_int(1)).bind(4, c.col_int(2));
    if (c.col_null(3)) ins.bind_null(5);
    else ins.bind(5, c.col_int(3));
    ins.bind(6, c.col_text(4)).bind(7, json{{"alias", "candidates"}, {"tool", "voa-admin blocks alias"}}.dump()).bind(8, now_iso()).run();
    tx.commit();
    std::printf("%s\n", json{{"space_key", key}, {"viable", "alias of candidates"}}.dump().c_str());
    return 0;
}

// candidates.db 1 -> 2: cand_set rebuilt with the populations ('candidates', 'viable') and same_as; a 'gluable' set
// becomes 'viable'; a viable set with the same blocks as the candidate set becomes an alias (its blocks are deleted).
int upgrade_candidates(int argc, char** argv) {
    const std::string dbp = opt(argc, argv, "--db");
    if (dbp.empty()) throw std::invalid_argument("--db is required");
    Db out(dbp);
    json rep = {{"db", dbp}};
    if (!column_exists(out, "cand_set", "same_as")) {
        out.exec("PRAGMA foreign_keys = OFF");
        Transaction tx(out);
        out.exec(ddl_statement("candidates", "CREATE TABLE cand_set (").replace(0, std::string("CREATE TABLE cand_set (").size(),
                                                                               "CREATE TABLE cand_set_v2 ("));
        out.exec("INSERT INTO cand_set_v2 (id, space_key, population, same_as, source, d, orbits, one_by_one, codec, blocks, blocks_sha256, "
                 "provenance, made_at) SELECT id, space_key, CASE population WHEN 'gluable' THEN 'viable' ELSE population END, NULL, source, d, "
                 "orbits, one_by_one, codec, blocks, blocks_sha256, provenance, made_at FROM cand_set ORDER BY id");
        out.exec("DROP TABLE cand_set");
        out.exec("ALTER TABLE cand_set_v2 RENAME TO cand_set");
        out.exec("UPDATE meta SET value = '2' WHERE key = 'schema_version'");
        tx.commit();
        out.exec("PRAGMA foreign_keys = ON");
        rep["rebuilt"] = true;
    }
    // copies of the candidate set -> aliases
    std::int64_t aliased = 0, freed_blocks = 0;
    {
        Transaction tx(out);
        Stmt q(out, "SELECT v.id, v.blocks FROM cand_set v JOIN cand_set c ON c.space_key = v.space_key AND c.population = 'candidates' "
                    "WHERE v.population = 'viable' AND v.same_as IS NULL AND v.blocks_sha256 = c.blocks_sha256 AND v.orbits = c.orbits AND v.blocks > 0");
        std::vector<std::pair<std::int64_t, std::int64_t>> ids;
        while (q.step()) ids.emplace_back(q.col_int(0), q.col_int(1));
        for (const auto& [id, nb] : ids) {
            Stmt(out, "DELETE FROM cand_block WHERE set_id = ?1").bind(1, id).run();
            Stmt(out, "UPDATE cand_set SET same_as = 'candidates', blocks = 0, blocks_sha256 = '' WHERE id = ?1").bind(1, id).run();
            ++aliased;
            freed_blocks += nb;
        }
        tx.commit();
    }
    rep["viable_sets_made_aliases"] = aliased;
    rep["blocks_freed"] = freed_blocks;
    std::printf("%s\n", rep.dump().c_str());
    return 0;
}


// ---- why a candidate is not viable (blocks why)
// stdin: [[a...], ...] (points of the space, any member of an orbit). Per point: candidate?, viable?, and if it is a
// candidate but not viable: every catalogue partner it fails to glue with (recomputed as in `blocks glue`: the same
// partners, forms and depth), and the archived excluded sets that hold it (e.g. the commutant test) with --archive.
int why_not_viable(int argc, char** argv) {
    using voa::core::Fmpq;
    const std::string dbp = opt(argc, argv, "--db"), rcft = opt(argc, argv, "--rcft"), mtc = opt(argc, argv, "--mtc"),
                      catp = opt(argc, argv, "--catalogue"), key = opt(argc, argv, "--space-key"), arp = opt(argc, argv, "--archive");
    if (dbp.empty() || rcft.empty() || mtc.empty() || catp.empty() || key.empty())
        throw std::invalid_argument("--db, --rcft, --mtc, --catalogue and --space-key are required");
    const int depth = std::stoi(opt(argc, argv, "--depth", "30"));
    std::vector<std::string> skip{"exotic"};
    const json pts = json::parse(std::cin);
    Db db(dbp, Db::Mode::read_only);
    Db rc(rcft, Db::Mode::read_only);
    Db cat(catp, Db::Mode::read_only);
    Stmt ours(rc, "SELECT s.label, s.c, s.a_to_p, m.content_key, m.n_selfdual, m.n_pairs, y.automorphisms FROM character_space s "
                  "JOIN modular_data m ON m.id = s.md_id LEFT JOIN md_symmetry y ON y.md_id = m.id WHERE s.content_key = ?1");
    GlueSpace gs = glue_space_of(ours, key, rcft);
    const auto records = read_records(rc, {key}, mtc);
    const json& rec = records.at(gs.md_key);
    const auto md = voa::core::modular_data_from_normalised(rec);
    const Fmpq c(gs.c);
    voa::catalogue::PartnerOptions po;
    po.skip_families = skip;
    const auto partners = voa::catalogue::find_partners(cat, md, c, po);
    const auto R = voa::vvmf::reduced_from_modular(md, gs.nsd, gs.npr, c);
    std::vector<voa::catalogue::GlueForms> forms;
    if (!partners.empty()) {
        const auto fm = voa::vvmf::fundamental_matrix(R);
        if (!fm.ok()) throw std::runtime_error("no fundamental matrix: " + fm.failure);
        const auto cs = voa::vvmf::character_space(fm, R.Delta(), depth);
        voa::catalogue::GlueTarget shape;
        shape.h = R.h;
        shape.n_selfdual = gs.nsd;
        shape.n_pairs = gs.npr;
        if (rec.contains("automorphisms") && rec.at("automorphisms").is_array())
            for (const auto& s : rec.at("automorphisms")) shape.automorphisms.push_back(s.get<std::vector<int>>());
        else
            shape.automorphisms = gs.autos;
        const auto S = voa::catalogue::state_forms(cs, depth);
        for (const auto& p : partners) forms.push_back(voa::catalogue::glue_forms(S, shape, p));
    }
    Canon canon;
    canon.d = static_cast<int>(gs.coords.size());
    {
        const auto om = voa::vvmf::orbit_maps(gs.autos, gs.nsd, gs.npr, gs.coords);
        for (size_t i = 1; i < om.maps.size(); ++i) canon.maps.push_back(om.maps[i]);
    }
    auto member = [&](const std::string& pop, const Vec& v) -> bool {
        Stmt q(db, "SELECT 1 FROM cand_set WHERE space_key = ?1 AND population = ?2");
        q.bind(1, key).bind(2, pop);
        if (!q.step()) return false;
        const SetInfo s = set_of(db, key, pop);
        if (s.d == 0) return true;
        auto idx = block_index(db, s);
        return voa::blocks::index_of(v, idx, s.d, [&](size_t i) { return rows_of_copy(db, s, idx[i], i); }) >= 0;
    };
    std::map<std::string, std::set<std::string>> archived;  // canonical point -> tests
    if (!arp.empty()) {
        Db ar(arp, Db::Mode::read_only);
        Stmt q(ar, "SELECT id, test, d, codec FROM excluded_set WHERE space_key = ?1");
        q.bind(1, key);
        Stmt bq(ar, "SELECT points, rows, width, data FROM excluded_block WHERE set_id = ?1 ORDER BY block");
        while (q.step()) {
            const int d = static_cast<int>(q.col_int(2));
            bq.reset();
            bq.bind(1, q.col_int(0));
            while (bq.step()) {
                Block b;
                b.points = bq.col_int(0);
                b.rows = static_cast<int>(bq.col_int(1));
                b.width = static_cast<int>(bq.col_int(2));
                b.data = bq.col_blob(3);
                b.codec = q.col_text(3);
                if (d == 0) archived["[]"].insert(q.col_text(1));
                else voa::blocks::for_each_point(voa::blocks::decode_block(b, d), [&](const Vec& p) {
                    P a{};
                    std::copy(p.begin(), p.end(), a.begin());
                    std::int64_t sz = 1;
                    const P r = canon.rep(a, sz);
                    archived[json(Vec(r.begin(), r.begin() + d)).dump()].insert(q.col_text(1));
                });
            }
        }
    }
    json out = json::array();
    for (const auto& p : pts) {
        const Vec a0 = p.get<Vec>();
        P a{};
        std::copy(a0.begin(), a0.end(), a.begin());
        std::int64_t sz = 1;
        const P r = canon.rep(a, sz);
        const Vec v(r.begin(), r.begin() + canon.d);
        json o = {{"a", a0}, {"representative", v}, {"candidate", member("candidates", v)}, {"viable", member("viable", v)}};
        json fails = json::array();
        for (size_t i = 0; i < forms.size(); ++i)
            if (!voa::catalogue::glues(forms[i], r.data())) fails.push_back({{"partner", forms[i].name}, {"total", forms[i].total}});
        o["fails_gluing_with"] = fails;
        const auto it = archived.find(json(v).dump());
        if (it != archived.end()) o["archived_exclusions"] = std::vector<std::string>(it->second.begin(), it->second.end());
        out.push_back(o);
    }
    std::printf("%s\n", json{{"space", gs.label}, {"c", gs.c}, {"partners", partners.size()}, {"depth", depth}, {"points", out}}.dump().c_str());
    return 0;
}

}  // namespace

int blocks_command(int argc, char** argv) {
    try {
        if (argc < 1) {
            std::fprintf(stderr, "usage: voa-admin blocks init|glue|identify|migrate-archive|put-set|add-excluded|exclude|excluded|alias|upgrade|why|list|dump|contains ... (src/voa-admin/blocks.cpp)\n");
            return 2;
        }
        const std::string sub = argv[0];
        if (sub == "glue") return glue_command(argc, argv);
        if (sub == "identify") return identify_command(argc, argv);
        if (sub == "migrate-archive") return migrate_archive(argc, argv);
        if (sub == "put-set") return put_set(argc, argv);
        if (sub == "add-excluded") return add_excluded(argc, argv);
        if (sub == "exclude") return exclude_points(argc, argv);
        if (sub == "excluded") return excluded_points(argc, argv);
        if (sub == "alias") return alias_viable(argc, argv);
        if (sub == "why") return why_not_viable(argc, argv);
        if (sub == "upgrade") return upgrade_candidates(argc, argv);
        if (sub == "recount") return recount_set(argc, argv);
        const std::string dbp = opt(argc, argv, "--db");
        if (dbp.empty()) throw std::invalid_argument("--db is required");
        if (sub == "init") {
            Db db(dbp);
            ensure_schema(db);
            std::printf("%s\n", json{{"db", dbp}, {"schema_version", db.meta("schema_version").value_or("?")}}.dump().c_str());
            return 0;
        }
        Db db(dbp, Db::Mode::read_only);
        const std::string key = opt(argc, argv, "--space-key"), pop = opt(argc, argv, "--population", "candidates");
        if (sub == "list") {
            Stmt q(db, key.empty() ? "SELECT space_key, population, source, d, orbits, one_by_one, codec, blocks, made_at FROM cand_set ORDER BY id"
                                   : "SELECT space_key, population, source, d, orbits, one_by_one, codec, blocks, made_at FROM cand_set WHERE space_key = ?1");
            if (!key.empty()) q.bind(1, key);
            while (q.step())
                std::printf("%s\n", json{{"space_key", q.col_text(0)}, {"population", q.col_text(1)}, {"source", q.col_text(2)},
                                         {"d", q.col_int(3)}, {"orbits", q.col_int(4)}, {"one_by_one", q.col_null(5) ? json() : json(q.col_int(5))},
                                         {"codec", q.col_text(6)}, {"blocks", q.col_int(7)}, {"made_at", q.col_text(8)}}.dump().c_str());
            return 0;
        }
        const SetInfo s = set_of(db, key, pop);
        auto idx = block_index(db, s);
        if (sub == "dump") {
            std::int64_t from = std::stoll(opt(argc, argv, "--from", "0")), n = std::stoll(opt(argc, argv, "--n", "10"));
            json out = json::array();
            for (size_t i = 0; i < idx.size() && n > 0; ++i) {
                if (idx[i].first + idx[i].points <= from) continue;
                std::int64_t pos = idx[i].first;
                voa::blocks::for_each_point(rows_of(db, s, idx, i), [&](const Vec& p) {
                    if (pos >= from && n > 0) {
                        out.push_back(p);
                        --n;
                    }
                    ++pos;
                });
            }
            std::printf("%s\n", out.dump().c_str());
            return 0;
        }
        if (sub == "contains") {
            const json pts = json::parse(std::cin);
            json out = json::array();
            for (const auto& p : pts) {
                const Vec v = p.get<Vec>();
                if (s.d == 0) {  // no coordinates: the set is its one point (orbits = 1, stored without blocks) or empty
                    out.push_back(v.empty() && s.orbits > 0 ? 0 : -1);
                    continue;
                }
                out.push_back(voa::blocks::index_of(v, idx, s.d, [&](size_t i) { return rows_of(db, s, idx, i); }));
            }
            std::printf("%s\n", out.dump().c_str());
            return 0;
        }
        std::fprintf(stderr, "voa-admin blocks: unknown subcommand '%s'\n", sub.c_str());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "voa-admin blocks: %s\n", e.what());
        return 1;
    }
}
