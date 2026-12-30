// Candidate blocks (lib/blocks/blocks.hpp, doc/candidate-blocks.md).
#include <random>
#include <set>
#include <stdexcept>

#include "blocks/blocks.hpp"
#include "doctest/doctest.h"

using namespace voa::blocks;

namespace {
std::vector<Block> write_all(int d, const std::set<Vec>& pts, int max_rows) {
    std::vector<Block> out;
    Writer w(d, [&](Block&& b) { out.push_back(std::move(b)); }, max_rows);
    for (const auto& p : pts) w.add(p);
    w.finish();
    return out;
}
}  // namespace

TEST_CASE("blocks: columns round-trip at every width") {
    for (std::int64_t big : {std::int64_t{7}, std::int64_t{40000}, std::int64_t{1} << 40}) {
        std::vector<Row> rows = {{{-3, big, 0}, 1}, {{-3, big, 5}, 2}, {{2, -big, 1}, 7}};
        int w = 0;
        const auto raw = encode_columns(rows, 3, w);
        CHECK(w == (big == 7 ? 2 : big == 40000 ? 4 : 8));
        const auto back = decode_columns(raw, 3, 3, w);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            CHECK(back[i].a == rows[i].a);
            CHECK(back[i].n == rows[i].n);
        }
    }
}

TEST_CASE("blocks: writer runs, block boundaries, iteration and index_of") {
    std::mt19937_64 rng(7);
    std::set<Vec> pts;
    for (int i = 0; i < 3000; ++i) {
        Vec p = {static_cast<std::int64_t>(rng() % 5), static_cast<std::int64_t>(rng() % 7) - 3, static_cast<std::int64_t>(rng() % 40)};
        pts.insert(p);
    }
    for (std::int64_t t = 100; t < 160; ++t) pts.insert(Vec{9, 9, t});  // one long run
    const auto blocks = write_all(3, pts, 64);
    CHECK(blocks.size() > 2);
    std::int64_t total = 0;
    std::vector<Vec> seen;
    for (const auto& b : blocks) {
        CHECK(b.first == total);
        const auto rows = decode_block(b, 3);
        CHECK(static_cast<int>(rows.size()) == b.rows);
        CHECK(rows.size() <= 64);
        for_each_point(rows, [&](const Vec& p) { seen.push_back(p); });
        total += b.points;
    }
    CHECK(total == static_cast<std::int64_t>(pts.size()));
    CHECK(seen == std::vector<Vec>(pts.begin(), pts.end()));  // same points, same order
    auto dec = [&](std::size_t i) { return decode_block(blocks[i], 3); };
    std::int64_t k = 0;
    for (const auto& p : pts) CHECK(index_of(p, blocks, 3, dec) == k++);
    CHECK(index_of(Vec{9, 9, 160}, blocks, 3, dec) == -1);
    CHECK(index_of(Vec{-1, 0, 0}, blocks, 3, dec) == -1);
    CHECK(index_of(Vec{9, 10, 0}, blocks, 3, dec) == -1);
}

TEST_CASE("blocks: contains_sorted agrees with index_of") {
    std::mt19937_64 rng(11);
    std::set<Vec> pts;
    for (int i = 0; i < 4000; ++i)
        pts.insert(Vec{static_cast<std::int64_t>(rng() % 4), static_cast<std::int64_t>(rng() % 5) - 2, static_cast<std::int64_t>(rng() % 30)});
    for (std::int64_t t = 50; t < 400; ++t) pts.insert(Vec{2, 0, t});  // a run across blocks
    const auto blocks = write_all(3, pts, 32);
    auto dec = [&](std::size_t i) { return decode_block(blocks[i], 3); };
    std::vector<Vec> q;  // members, non-members, out of range, duplicates
    for (int i = 0; i < 6000; ++i)
        q.push_back(Vec{static_cast<std::int64_t>(rng() % 6) - 1, static_cast<std::int64_t>(rng() % 7) - 3, static_cast<std::int64_t>(rng() % 420) - 5});
    q.push_back(Vec{2, 0, 399});
    q.push_back(Vec{2, 0, 399});
    std::sort(q.begin(), q.end());
    const auto m = contains_sorted(q, blocks, 3, dec);
    REQUIRE(m.size() == q.size());
    size_t hits = 0;
    for (size_t i = 0; i < q.size(); ++i) {
        CHECK(m[i] == (index_of(q[i], blocks, 3, dec) >= 0));
        CHECK(m[i] == (pts.count(q[i]) > 0));
        hits += m[i];
    }
    CHECK(hits > 100);
    std::vector<std::vector<Row>> decoded;
    for (std::size_t i = 0; i < blocks.size(); ++i) decoded.push_back(dec(i));
    auto ref = [&](std::size_t i) -> const std::vector<Row>& { return decoded[i]; };
    for (const auto& x : q) CHECK(index_of_ref(x, blocks, 3, ref) == index_of(x, blocks, 3, dec));
        std::vector<Vec> unsorted = {Vec{1, 0, 0}, Vec{0, 0, 0}};
    CHECK_THROWS(contains_sorted(unsorted, blocks, 3, dec));
}

TEST_CASE("blocks: the writer refuses points out of order") {
    Writer w(2, [](Block&&) {});
    w.add(Vec{1, 2});
    CHECK_THROWS_AS(w.add(Vec{1, 2}), std::invalid_argument);
    CHECK_THROWS_AS(w.add(Vec{0, 9}), std::invalid_argument);
    CHECK_THROWS_AS(w.add(Vec{1, 2, 3}), std::invalid_argument);
}

TEST_CASE("blocks: zstd, zstd:N and bz2 round-trip the same block") {
    std::vector<Row> rows;
    for (std::int64_t i = 0; i < 500; ++i) rows.push_back(Row{{i / 7, -i % 5, 3 * i}, 1 + i % 3});
    for (const char* codec : {"zstd", "zstd:1", "bz2"}) {
        const Block b = encode_block(rows, 3, 10, codec);
        CHECK(b.codec == codec);
        const auto back = decode_block(b, 3);
        REQUIRE(back.size() == rows.size());
        for (std::size_t i = 0; i < rows.size(); ++i) CHECK((back[i].a == rows[i].a && back[i].n == rows[i].n));
    }
    CHECK_THROWS_AS(compress("x", "lz4"), std::invalid_argument);
}
