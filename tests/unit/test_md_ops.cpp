#include <cstdlib>
#include <fstream>

#include "core/md_ops.hpp"
#include "doctest/doctest.h"

using namespace voa::core;
using nlohmann::json;

namespace {
json record(const std::string& id) {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/atlas/normalised-sample.json");
    const json doc = json::parse(in);  // a local: the range-for must not run over a temporary's member
    for (const auto& r : doc.at("records"))
        if (r.at("atlas_id") == id) return r;
    FAIL("no record " << id);
    return {};
}
}  // namespace

TEST_CASE("md ops: content keys of normalised records, conjugates and products") {
    for (const char* id : {"B02-00007", "B03-00000", "B03-00019", "B07-00067", "B12-00715"}) {
        CAPTURE(id);
        const json r = record(id);
        const ModularData md = modular_data_from_normalised(r);
        CHECK(canonical_after_descent(md).key == r.at("content_key").get<std::string>());
        CHECK(canonical_after_descent(conjugate(conjugate(md))).key == r.at("content_key").get<std::string>());
        // the product with the trivial datum of c = 8 (E8)_1 is the datum itself
        const ModularData e8 = modular_data_from_normalised(record("B01-00000"));
        CHECK(canonical_after_descent(deligne_product(md, e8)).key == r.at("content_key").get<std::string>());
    }
    // SU(2)_1 (h = 1/4) is not self-conjugate: its conjugate has h = 3/4, c = 7 mod 8
    const ModularData su2 = modular_data_from_normalised(record("B02-00007"));
    const ModularData cj = conjugate(su2);
    CHECK(cj.h[1] == Fmpq(3, 4));
    CHECK(cj.c_mod8 == Fmpq(7));
    CHECK(canonical_after_descent(cj).key != record("B02-00007").at("content_key").get<std::string>());
    // the product of SU(2)_1 with itself has rank 4 and twists 0, 1/4, 1/4, 1/2
    const ModularData p = deligne_product(su2, su2);
    CHECK(p.rank == 4);
    CHECK(p.c_mod8 == Fmpq(2));
}
