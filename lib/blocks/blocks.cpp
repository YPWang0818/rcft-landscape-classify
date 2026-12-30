// Candidate blocks: doc/candidate-blocks.md.
#include "blocks/blocks.hpp"

#include <bzlib.h>
#include <zstd.h>

#include <algorithm>
#include <cstdlib>
#include <limits>
#include <stdexcept>

namespace voa::blocks {

namespace {

int width_for(std::int64_t lo, std::int64_t hi) {
    if (lo >= std::numeric_limits<std::int16_t>::min() && hi <= std::numeric_limits<std::int16_t>::max()) return 2;
    if (lo >= std::numeric_limits<std::int32_t>::min() && hi <= std::numeric_limits<std::int32_t>::max()) return 4;
    return 8;
}

void put(std::string& out, std::int64_t v, int w) {
    const auto u = static_cast<std::uint64_t>(v);
    for (int i = 0; i < w; ++i) out.push_back(static_cast<char>((u >> (8 * i)) & 0xff));
}

std::int64_t get(const std::string& in, std::size_t pos, int w) {
    std::uint64_t u = 0;
    for (int i = 0; i < w; ++i) u |= static_cast<std::uint64_t>(static_cast<unsigned char>(in[pos + static_cast<std::size_t>(i)])) << (8 * i);
    if (w < 8 && (u >> (8 * w - 1)) & 1) u |= ~std::uint64_t{0} << (8 * w);  // sign-extend
    return static_cast<std::int64_t>(u);
}

bool lex_less(const Vec& x, const Vec& y, std::size_t d) {
    for (std::size_t i = 0; i < d; ++i)
        if (x[i] != y[i]) return x[i] < y[i];
    return false;
}

}  // namespace

std::string encode_columns(const std::vector<Row>& rows, int d, int& width) {
    const std::size_t r = rows.size();
    auto value = [&](std::size_t i, int c) { return c < d ? rows[i].a[static_cast<std::size_t>(c)] : rows[i].n; };
    std::int64_t lo = 0, hi = 0;
    for (int c = 0; c <= d; ++c)
        for (std::size_t i = 0; i < r; ++i) {
            const std::int64_t x = i == 0 ? value(i, c) : value(i, c) - value(i - 1, c);
            lo = std::min(lo, x);
            hi = std::max(hi, x);
        }
    width = width_for(lo, hi);
    std::string out;
    out.reserve(r * static_cast<std::size_t>(d + 1) * static_cast<std::size_t>(width));
    for (int c = 0; c <= d; ++c)
        for (std::size_t i = 0; i < r; ++i) put(out, i == 0 ? value(i, c) : value(i, c) - value(i - 1, c), width);
    return out;
}

std::vector<Row> decode_columns(const std::string& raw, int rows, int d, int width) {
    const auto r = static_cast<std::size_t>(rows);
    if (raw.size() != r * static_cast<std::size_t>(d + 1) * static_cast<std::size_t>(width))
        throw std::runtime_error("blocks: column data of the wrong size");
    std::vector<Row> out(r);
    for (auto& row : out) row.a.resize(static_cast<std::size_t>(d));
    std::size_t pos = 0;
    for (int c = 0; c <= d; ++c) {
        std::int64_t acc = 0;
        for (std::size_t i = 0; i < r; ++i, pos += static_cast<std::size_t>(width)) {
            acc += get(raw, pos, width);
            if (c < d) out[i].a[static_cast<std::size_t>(c)] = acc;
            else out[i].n = acc;
        }
    }
    return out;
}

namespace {
// "zstd" (level 12), "zstd:N" (level N) or "bz2" (level 9)
int zstd_level(const std::string& codec) {
    if (codec == "zstd") return 12;
    if (codec.rfind("zstd:", 0) == 0) return std::stoi(codec.substr(5));
    return 0;
}
}  // namespace

std::string compress(const std::string& raw, const std::string& codec) {
    if (const int level = zstd_level(codec)) {
        std::string out(ZSTD_compressBound(raw.size()), '\0');
        const std::size_t n = ZSTD_compress(out.data(), out.size(), raw.data(), raw.size(), level);
        if (ZSTD_isError(n)) throw std::runtime_error(std::string("blocks: zstd compression failed: ") + ZSTD_getErrorName(n));
        out.resize(n);
        return out;
    }
    if (codec != "bz2") throw std::invalid_argument("blocks: unknown codec " + codec);
    unsigned int len = static_cast<unsigned int>(raw.size() + raw.size() / 100 + 600);
    std::string out(len, '\0');
    const int rc = BZ2_bzBuffToBuffCompress(out.data(), &len, const_cast<char*>(raw.data()),
                                            static_cast<unsigned int>(raw.size()), 9, 0, 0);
    if (rc != BZ_OK) throw std::runtime_error("blocks: bz2 compression failed (" + std::to_string(rc) + ")");
    out.resize(len);
    return out;
}

std::string decompress(const std::string& data, std::size_t raw_size, const std::string& codec) {
    std::string out(raw_size, '\0');
    if (zstd_level(codec)) {
        const std::size_t n = ZSTD_decompress(out.data(), out.size(), data.data(), data.size());
        if (ZSTD_isError(n) || n != raw_size) throw std::runtime_error("blocks: zstd data does not decompress to the expected size");
        return out;
    }
    if (codec != "bz2") throw std::invalid_argument("blocks: unknown codec " + codec);
    unsigned int len = static_cast<unsigned int>(raw_size);
    const int rc = BZ2_bzBuffToBuffDecompress(out.data(), &len, const_cast<char*>(data.data()),
                                              static_cast<unsigned int>(data.size()), 0, 0);
    if (rc != BZ_OK || len != raw_size) throw std::runtime_error("blocks: bz2 data does not decompress to the expected size");
    return out;
}

Block encode_block(const std::vector<Row>& rows, int d, std::int64_t first, const std::string& codec) {
    if (rows.empty()) throw std::invalid_argument("blocks: an empty block");
    Block b;
    b.first = first;
    b.rows = static_cast<int>(rows.size());
    for (const auto& r : rows) b.points += r.n;
    b.first_row = rows[0].a;
    b.first_row.push_back(rows[0].n);
    b.codec = codec;
    b.data = compress(encode_columns(rows, d, b.width), codec);
    return b;
}

std::vector<Row> decode_block(const Block& b, int d) {
    const std::size_t raw = static_cast<std::size_t>(b.rows) * static_cast<std::size_t>(d + 1) * static_cast<std::size_t>(b.width);
    return decode_columns(decompress(b.data, raw, b.codec), b.rows, d, b.width);
}

Writer::Writer(int d, std::function<void(Block&&)> sink, int max_rows, std::string codec)
    : d_(d), sink_(std::move(sink)), max_rows_(max_rows), codec_(std::move(codec)) {
    if (d_ < 1) throw std::invalid_argument("blocks: dimension must be at least 1");
}

void Writer::add(const Vec& a) {
    if (finished_) throw std::logic_error("blocks: add() after finish()");
    if (static_cast<int>(a.size()) != d_) throw std::invalid_argument("blocks: point of the wrong dimension");
    if (have_last_ && !lex_less(last_, a, static_cast<std::size_t>(d_)))
        throw std::invalid_argument("blocks: points must be added in strictly increasing order");
    const auto last = static_cast<std::size_t>(d_ - 1);
    bool extends = false;
    if (!rows_.empty()) {
        const Row& r = rows_.back();
        extends = a[last] == r.a[last] + r.n && std::equal(a.begin(), a.begin() + d_ - 1, r.a.begin());
    }
    if (extends) {
        ++rows_.back().n;
    } else {
        if (static_cast<int>(rows_.size()) == max_rows_) flush();
        rows_.push_back(Row{a, 1});
    }
    last_ = a;
    have_last_ = true;
    ++points_;
}

void Writer::flush() {
    if (rows_.empty()) return;
    Block b = encode_block(rows_, d_, block_first_, codec_);
    block_first_ += b.points;
    rows_.clear();
    ++blocks_;
    sink_(std::move(b));
}

void Writer::finish() {
    if (finished_) return;
    flush();
    finished_ = true;
}

void for_each_point(const std::vector<Row>& rows, const std::function<void(const Vec&)>& f) {
    for (const auto& r : rows) {
        Vec p = r.a;
        for (std::int64_t j = 0; j < r.n; ++j, ++p.back()) f(p);
    }
}

std::int64_t index_of(const Vec& a, const std::vector<Block>& blocks, int d,
                      const std::function<std::vector<Row>(std::size_t)>& rows_of_block) {
    const auto du = static_cast<std::size_t>(d);
    // the last block whose first point is <= a
    std::size_t lo = 0, hi = blocks.size();
    while (lo < hi) {
        const std::size_t mid = (lo + hi) / 2;
        if (lex_less(a, blocks[mid].first_row, du)) hi = mid;
        else lo = mid + 1;
    }
    if (lo == 0) return -1;
    const std::size_t bi = lo - 1;
    const auto rows = rows_of_block(bi);
    std::int64_t before = 0;
    for (const auto& r : rows) {
        if (lex_less(a, r.a, du)) break;  // rows are sorted: a is before this row
        const bool same_line = std::equal(a.begin(), a.begin() + d - 1, r.a.begin());
        const std::int64_t j = a[du - 1] - r.a[du - 1];
        if (same_line && j >= 0 && j < r.n) return blocks[bi].first + before + j;
        before += r.n;
    }
    return -1;
}

std::vector<bool> contains_sorted(const std::vector<Vec>& pts, const std::vector<Block>& blocks, int d,
                                  const std::function<std::vector<Row>(std::size_t)>& rows_of_block) {
    const auto du = static_cast<std::size_t>(d);
    std::vector<bool> out(pts.size(), false);
    if (d == 0) throw std::invalid_argument("contains_sorted: d = 0 (such a set has no blocks; the caller decides from its count)");
    std::size_t cur = blocks.size();  // the block whose rows are loaded
    std::vector<Row> rows;
    std::size_t r = 0;
    for (std::size_t p = 0; p < pts.size(); ++p) {
        const Vec& a = pts[p];
        if (p > 0 && lex_less(a, pts[p - 1], du)) throw std::invalid_argument("contains_sorted: points not sorted");
        std::size_t lo = 0, hi = blocks.size();
        while (lo < hi) {
            const std::size_t mid = (lo + hi) / 2;
            if (lex_less(a, blocks[mid].first_row, du)) hi = mid;
            else lo = mid + 1;
        }
        if (lo == 0) continue;
        const std::size_t bi = lo - 1;
        if (bi != cur) {
            rows = rows_of_block(bi);
            cur = bi;
            r = 0;
        }
        // the last row whose first point is <= a (rows sorted; the pointer only moves forward)
        while (r + 1 < rows.size() && !lex_less(a, rows[r + 1].a, du)) ++r;
        if (rows.empty() || lex_less(a, rows[r].a, du)) continue;
        const Row& w = rows[r];
        const bool same_line = std::equal(a.begin(), a.begin() + d - 1, w.a.begin());
        const std::int64_t j = a[du - 1] - w.a[du - 1];
        out[p] = same_line && j >= 0 && j < w.n;
    }
    return out;
}

std::int64_t index_of_ref(const Vec& a, const std::vector<Block>& blocks, int d,
                          const std::function<const std::vector<Row>&(std::size_t)>& rows_of_block) {
    const auto du = static_cast<std::size_t>(d);
    std::size_t lo = 0, hi = blocks.size();
    while (lo < hi) {
        const std::size_t mid = (lo + hi) / 2;
        if (lex_less(a, blocks[mid].first_row, du)) hi = mid;
        else lo = mid + 1;
    }
    if (lo == 0) return -1;
    const std::size_t bi = lo - 1;
    const std::vector<Row>& rows = rows_of_block(bi);
    // the last row whose first point is <= a
    std::size_t rlo = 0, rhi = rows.size();
    while (rlo < rhi) {
        const std::size_t mid = (rlo + rhi) / 2;
        if (lex_less(a, rows[mid].a, du)) rhi = mid;
        else rlo = mid + 1;
    }
    if (rlo == 0) return -1;
    const Row& w = rows[rlo - 1];
    const bool same_line = std::equal(a.begin(), a.begin() + d - 1, w.a.begin());
    const std::int64_t j = a[du - 1] - w.a[du - 1];
    if (!same_line || j < 0 || j >= w.n) return -1;
    // the index: the points of the rows before it in the block (a prefix sum, computed once per block by the caller would
    // be faster; rows of a block are at most 131,072, and a hit is rare in identify)
    std::int64_t before = 0;
    for (std::size_t r = 0; r + 1 < rlo; ++r) before += rows[r].n;
    return blocks[bi].first + before + j;
}

}  // namespace voa::blocks
