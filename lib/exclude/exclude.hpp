#pragma once
// character-exclude: the exclusion tests of one vector, in the order of Part I, Sec. 2.7 —
// 0 modularity, 0b Lemma G, 1 gluing (catalogue partners at c + c~ = 24 and the vector with itself at c = 12),
// 2 current algebra (L_{-1}, empty rows, candidates: vacuum and top-space tests), 4 Lagrangian algebra,
// 3 second moment. Every exclusion names its test and carries an exact certificate; otherwise the vector is
// consistent, with the second-moment algebra list as data.
#include <optional>
#include <string>
#include <vector>

#include "catalogue/glue.hpp"
#include "core/modular_data.hpp"
#include "exclude/current_cheap.hpp"
#include "exclude/second_moment.hpp"
#include "nlohmann/json.hpp"

namespace voa::exclude {

// A Lagrangian algebra A = sum n_a a of a datum (canonical labels), validated exactly: n_0 = 1, n_a >= 0,
// n_a = n_conj(a), h_a = 0 mod 1 on the support, (sum n_a d_a)^2 = D^2. Returns the reason it fails ("" = valid).
std::string validate_lagrangian(const core::ModularData& md, const std::vector<int>& dual, const std::vector<long>& n);

struct TestInput {
    core::Fmpq c;
    std::vector<core::Fmpq> h_grid;            // h_r mod 1 per reduced row
    Rows states;                                // state counts in the grid h_r mod 1 (depth >= 10)
    catalogue::GlueTarget shape;                // true weights, rows in the true grid, Aut(target)
    std::vector<int> label_row;                 // canonical label -> reduced row
    std::optional<bool> in_space;               // test 0 (nullopt: not applicable)
    std::string space_relation;                 // the failed relation (certificate of test 0)
    const std::vector<catalogue::Partner>* partners = nullptr;  // test 1 (the catalogue partners)
    std::optional<catalogue::Partner> self;     // test 1 (the vector with itself, c = 12)
    std::vector<std::vector<long>> lagrangian;  // test 4 (validated multiplicities per canonical label)
    const Basis* w2 = nullptr;                  // test 3 (the weight-2 basis to `levels` levels)
};

struct TestOptions {
    int levels = 10;  // levels of the current-algebra tests (2 and 3)
    bool lazy_sl2 = true;  // the second moment's sl2 tests only on the factors its search tries (same verdict)
    // the second moment's algebra search stops after this many algebras for V_1: one decides the verdict (an
    // algebra exists: not excluded); the list is diagnostic only. 50 = the list of the Python original (current_trace).
    size_t second_moment_list = 1;
    CheapOptions cheap;
    // schema 6 (Lemma G re-analysis): stop after test 0b. The vectors of rcft.db have passed every other test
    // already; this re-checks them against Lemma G alone (verdict consistent = Lemma G does not exclude it)
    bool only_lemma_g = false;
};

struct Verdict {
    std::string verdict;  // consistent | excluded
    std::string test;     // modularity | lemma-g | gluing | current-algebra | lagrangian | second-moment
    std::string reason;
    nlohmann::json certificate;
    nlohmann::json data;  // per-test summaries (second-moment algebras, candidate counts, gluing statuses)
    nlohmann::json to_json() const;
};

Verdict run_tests(const TestInput& in, const TestOptions& opt = {});

// The stored form of a test output or certificate. An enumeration lists everything it ruled out (current
// algebra: up to ~5,000 algebras, 0.8 MB; second moment: the factor list, up to 2 MB, also on vectors that pass):
// 7 GB of a 14 GB working database after the ranks <= 12, c <= 16 run. Every member of an object (at any depth)
// that is not itself an object and whose JSON text is longer than `limit` bytes is replaced by
// {"omitted": true, "bytes", "sha256", "items"}: its size, the sha256 of its canonical JSON (sorted keys, no spaces,
// UTF-8) and, for a list, its length. The omitted member is a deterministic function of (space, a, algo_version):
// `voa-admin exclude vectors` recomputes it. Small members, and so every small certificate, are unchanged; the
// compact form of a compact form is itself. character-exclude stores this form, and the merge check
// (voa-admin rcft check) applies it to what older images stored in full.
nlohmann::json compact(const nlohmann::json& x, size_t limit = 1024);

// The partner for gluing a vector with itself (c = 12, a self-conjugate datum), or nullopt.
std::optional<catalogue::Partner> self_partner(const core::ModularData& md, const catalogue::GlueTarget& shape, const core::Fmpq& c);

}  // namespace voa::exclude
