// The charlib build cache (lib/charlib/charlib.hpp, doc/charlib.md "Build cache").
#include <unistd.h>

#include <filesystem>

#include "charlib/charlib.hpp"
#include "doctest/doctest.h"

using namespace voa::charlib;

namespace {
bool same(const CharTable& a, const CharTable& b) {
    if (!(a.c == b.c) || a.depth != b.depth || a.spec_id != b.spec_id || a.modules.size() != b.modules.size()) return false;
    for (size_t i = 0; i < a.modules.size(); ++i) {
        const auto &x = a.modules[i], &y = b.modules[i];
        if (!(x.h == y.h) || x.label != y.label || x.conj != y.conj || x.coeffs.size() != y.coeffs.size()) return false;
        for (size_t t = 0; t < x.coeffs.size(); ++t)
            if (!(x.coeffs[t] == y.coeffs[t])) return false;
    }
    return true;
}
}  // namespace

TEST_CASE("charlib: the build cache returns exactly what a build returns") {
    const auto dir = std::filesystem::temp_directory_path() / ("voa-charlib-cache-test-" + std::to_string(::getpid()));
    std::filesystem::remove_all(dir);
    const json a13 = {{"kind", "affine"}, {"g", "A1"}, {"k", 3}};
    const json prod = {{"kind", "product"}, {"factors", {a13, {{"kind", "affine"}, {"g", "G2"}, {"k", 1}}}}};
    // reference builds, cache off
    set_cache_dir("");
    const auto ref12 = build(prod, 12), ref20 = build(prod, 20), ref25 = build(prod, 25);
    const auto refa = build_in_kind_order(a13, 12);

    set_cache_dir(dir.string(), 0.0);  // cache every build
    REQUIRE(!cache_dir().empty());
    const auto s0 = cache_stats();
    CHECK(same(build(prod, 20), ref20));  // built and written (the product and its two factors)
    const auto s1 = cache_stats();
    CHECK(s1.writes - s0.writes == 3);
    CHECK(s1.hits == s0.hits);
    CHECK(same(build(prod, 12), ref12));  // read back, truncated
    CHECK(cache_stats().hits == s1.hits + 1);
    CHECK(same(build_in_kind_order(a13, 12), refa));  // a nested part is cached on its own
    CHECK(same(build(prod, 25), ref25));  // deeper than the cached entry: rebuilt and rewritten

    // a fresh process (memory cleared) reads the files
    set_cache_dir(dir.string(), 0.0);
    const auto s2 = cache_stats();
    CHECK(same(build(prod, 25), ref25));
    CHECK(cache_stats().hits == s2.hits + 1);
    CHECK(cache_stats().misses == s2.misses);

    // a damaged entry is rebuilt, not trusted
    for (const auto& e : std::filesystem::recursive_directory_iterator(dir))
        if (e.is_regular_file()) std::filesystem::resize_file(e.path(), 10);
    set_cache_dir(dir.string(), 0.0);
    CHECK(same(build(prod, 25), ref25));

    set_cache_dir("");
    std::filesystem::remove_all(dir);
}
