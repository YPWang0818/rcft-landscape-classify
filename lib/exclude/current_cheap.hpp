#pragma once
// The cheap current-algebra tests (Part I, Sec. 2.7; after an earlier Python implementation: affine_branching.py
// enumerate_candidates, resolve_open_tail, commutant_kind, vacuum_test and top_space_test, and the L_{-1} / empty-row
// checks of sdp_postanalysis.current_algebra). The branching LP is not ported. Rows are state counts in
// the table grid h_r mod 1, vacuum row 0.
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "core/flint.hpp"
#include "nlohmann/json.hpp"

namespace voa::exclude {

struct AffFactor {
    std::string series;  // A B C D (with n) or G2 F4 E6 E7 E8
    long n = 0, k = 0, dim = 0, h_dual = 0;
    bool open = false;   // stands for every level >= k
    core::Fmpq c() const { return core::Fmpq(k * dim, k + h_dual); }
    std::string lie() const;    // charlib root-data name: A3, G2, ...
    std::string label() const;  // su(2)_1, so(9)_2+, g2_1, ... (Python original: Factor.label)
};

struct AffCandidate {
    std::vector<AffFactor> factors;
    long n_u1 = 0;
    core::Fmpq c_sug() const;
    bool open() const;
    std::string label() const;  // Python original: Candidate.label
};

// Every reductive algebra with dim n1 and c_Sugawara <= c (levels 1..level_cap, one open entry above); the bool says
// whether the list is complete (limit not hit).
std::pair<std::vector<AffCandidate>, bool> enumerate_candidates(long n1, const core::Fmpq& c, long level_cap = 64, size_t limit = 20000);

// The same list, remembered per (n1, c, level_cap, limit): it depends on nothing else, and the vectors of a space
// share c and a few hundred values of n1 (at c = 20 the enumeration was nearly all of the 0.5 s a vector cost; a cut
// list, which excludes nothing, cost a full enumeration of `limit` candidates each time). A cut list is remembered
// by its size only (`cands` empty). The cache is emptied when it holds more than 2,000,000 candidates (under 1 GB;
// at 400,000 it was emptied every few dozen lists at c = 19: a complete list has thousands of candidates).
struct CandidateList {
    std::vector<AffCandidate> cands;  // empty when not complete
    bool complete = false;
    size_t n = 0;  // the number of candidates enumerated (= limit when cut)
};
std::shared_ptr<const CandidateList> candidate_list(long n1, const core::Fmpq& c, long level_cap = 64, size_t limit = 20000);

struct CheapVerdict {
    std::string algebra;
    core::Fmpq c_prime;
    std::string status;  // ok | untested | central-charge | vacuum | top
    std::string detail;
};

struct CheapOptions {
    int levels = 10;              // levels of each row used
    size_t max_modules = 100000;  // integrable weights of the product; above: untested
    size_t max_candidates = 20000;
};

struct CheapResult {
    long n1 = 0;
    std::vector<std::string> reasons;  // non-empty: excluded
    std::vector<int> empty_rows;       // rows with no state on the known levels (a note, never an exclusion)
    std::vector<CheapVerdict> verdicts;
    bool complete = true;
    int n_candidates = 0;
    bool excluded() const { return !reasons.empty(); }
    nlohmann::json to_json() const;  // candidates sampled (the failing ones first)
};

CheapResult cheap_current_tests(const core::Fmpq& c, const std::vector<core::Fmpq>& h, const std::vector<std::vector<core::Fmpq>>& rows,
                                const CheapOptions& opt = {});

}  // namespace voa::exclude
