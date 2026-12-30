#include <cstdlib>
#include <fstream>
#include <set>

#include "doctest/doctest.h"
#include "rh/rh.hpp"

using namespace voa::rh;
using nlohmann::json;

TEST_CASE("rh select: 3.2.1@33/2 without partners has the 67 positive points; stop/resume loses and repeats none") {
    const char* dir = std::getenv("VOA_GOLDEN_DIR");
    std::ifstream in(std::string(dir ? dir : "tests/golden") + "/vvmf/rh-xi.json");
    const json g = json::parse(in);
    json e;
    for (const auto& x : g.at("data"))
        if (x.at("name").get<std::string>().find("B03-00019@33/2") != std::string::npos) e = x;
    REQUIRE_FALSE(e.is_null());
    const auto R = voa::vvmf::reduced_from_spec(e.at("reduced"));
    const auto fm = voa::vvmf::fundamental_matrix(R);
    REQUIRE(fm.ok());
    const auto cs = voa::vvmf::character_space(fm, R.Delta(), 30);
    REQUIRE(cs.coords.size() == 2);
    // reference rows (0, 1/2, 1/16): the box [0, 33] on the h = 1/2 row, [0, 1] on the h = 1/16 row
    Box box;
    for (const auto& c : cs.coords) box[c] = {0, R.h[static_cast<size_t>(c.first)] == voa::core::Fmpq(1, 2) ? 33L : 1L};
    voa::catalogue::GlueTarget shape;
    shape.h = R.h;
    shape.n_selfdual = 2;
    SelectOptions o;
    const Selection full = select(cs, box, {}, shape, o);
    CHECK(full.complete);
    CHECK(full.points.size() == 67);
    // the same enumeration stopped every 7 nodes and resumed each time
    std::vector<std::vector<long>> got;
    std::vector<long> resume;
    int rounds = 0;
    for (;;) {
        long calls = 0;
        SelectOptions o2;
        o2.resume = resume;
        o2.should_stop = [&] { return ++calls > 7; };
        const Selection s = select(cs, box, {}, shape, o2);
        got.insert(got.end(), s.points.begin(), s.points.end());
        ++rounds;
        if (s.complete) break;
        REQUIRE(s.stopped == "stopped");
        resume = s.next;
        REQUIRE(rounds < 1000);
    }
    CHECK(rounds > 3);
    CHECK(got == full.points);  // same points, same order, none twice

    // skip_prefix: the points are those of the full enumeration that have no skipped prefix, in the same order;
    // skipped prefixes cost no node and no exact check, and stop/resume still loses and repeats nothing, also from
    // a resume point that is itself skipped (a checkpoint written without the hook).
    auto skip = [](const std::vector<long>& f) { return (f.size() >= 1 && f[0] % 3 == 1) || (f.size() == 2 && f[1] == 0 && f[0] % 2 == 0); };
    std::vector<std::vector<long>> want;
    for (const auto& a : full.points)
        if (!skip({a[0]}) && !skip(a)) want.push_back(a);
    REQUIRE(want.size() < full.points.size());
    REQUIRE_FALSE(want.empty());
    SelectOptions o3;
    o3.skip_prefix = skip;
    const Selection pruned = select(cs, box, {}, shape, o3);
    CHECK(pruned.complete);
    CHECK(pruned.points == want);
    CHECK(pruned.skipped_prefixes > 0);
    CHECK(pruned.lp_nodes < full.lp_nodes);
    CHECK(pruned.exact_calls < full.exact_calls);
    got.clear();
    resume.clear();
    for (rounds = 0;; ++rounds) {
        long calls = 0;
        SelectOptions o4;
        o4.resume = resume;
        o4.skip_prefix = skip;
        o4.should_stop = [&] { return ++calls > 5; };
        const Selection s = select(cs, box, {}, shape, o4);
        got.insert(got.end(), s.points.begin(), s.points.end());
        if (s.complete) break;
        resume = s.next;
        REQUIRE(rounds < 1000);
    }
    CHECK(got == want);
    for (const auto& from : full.points) {  // resume from every point of the unpruned enumeration, skipped or not
        SelectOptions o5;
        o5.resume = from;
        o5.skip_prefix = skip;
        const Selection s = select(cs, box, {}, shape, o5);
        std::vector<std::vector<long>> tail;
        for (const auto& a : want)
            if (!(a < from)) tail.push_back(a);
        CHECK(s.points == tail);
    }
}
