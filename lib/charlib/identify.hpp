#pragma once
// Numeric identification of the modular data of a construction (for catalogue md_content_key/row_map).
// From the characters alone: the classes of identical characters (conjugate pairs,
// fixed-point copies) are seen only through the class sums M_kl = Σ_{j in class l} S_kj, fitted from
// χ(-1/τ) = S χ(τ) on the arc |τ| = 1; an Atlas datum (normalised record of db/mtc.json) of the same rank,
// twists and c mod 8 matches when a row map reproduces M. NUMERIC: the residual is reported, and a match is
// evidence (to ~1e-30 with exact characters to depth 40), not a proof.
#include <string>
#include <vector>

#include "charlib/charlib.hpp"

namespace voa::charlib {

struct MdMatch {
    std::string content_key, atlas_id;
    std::vector<int> row_map;  // module index -> canonical position in the Atlas datum
    double fit_residual = 0;   // of the class S-matrix fit (characters are modular to this accuracy)
    double match_residual = 0; // max |Σ S - M| of the accepted row map
};

struct IdentifyResult {
    std::vector<MdMatch> matches;  // one per matching Atlas datum (first row map found for each)
    double fit_residual = 0;
    std::string error;             // non-empty: the characters do not fit a modular representation
};

// candidates: normalised records with this table's rank (the caller filters by rank, twists, c mod 8).
IdentifyResult identify_modular_data(const CharTable& t, const std::vector<const json*>& candidates, long prec = 320);

// The lookup key of a table or a record: "rank|sorted h mod 1|c mod 8".
std::string md_lookup_key(const CharTable& t);
std::string md_lookup_key(const json& normalised_record);

}  // namespace voa::charlib
