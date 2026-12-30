#pragma once
// Candidate blocks (doc/candidate-blocks.md): a set of coordinate vectors of one character space, stored as rows
// [a_1..a_d, n] (the n points a, a + e_d, ..., a + (n-1) e_d) in lexicographic order, at most kMaxRows rows per
// block, each block the d + 1 columns delta-encoded as little-endian integers of one width (2, 4 or 8) and compressed
// (codec: bz2 level 9 by default; zstd / zstd:N also).
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace voa::blocks {

using Vec = std::vector<std::int64_t>;
constexpr int kMaxRows = 131072;

struct Row {
    Vec a;              // first point
    std::int64_t n = 0; // number of points a, a + e_d, ...
};

struct Block {
    std::int64_t first = 0;   // points of the set before this block
    std::int64_t points = 0;  // points in this block
    int rows = 0;
    int width = 0;            // 2, 4 or 8
    Vec first_row;            // [a_1..a_d, n] of the first row
    std::string data;         // compressed bytes
    std::string codec = "bz2";
};

// Raw column encoding (no compression): rows -> bytes of width w; decode is its inverse.
std::string encode_columns(const std::vector<Row>& rows, int d, int& width);
std::vector<Row> decode_columns(const std::string& raw, int rows, int d, int width);

// Compression of a byte string by codec ("zstd", "zstd:N", "bz2"), and its inverse for a known output size.
std::string compress(const std::string& raw, const std::string& codec = "bz2");
std::string decompress(const std::string& data, std::size_t raw_size, const std::string& codec = "bz2");

Block encode_block(const std::vector<Row>& rows, int d, std::int64_t first, const std::string& codec = "bz2");
std::vector<Row> decode_block(const Block& b, int d);

// Builds blocks from points given in strictly increasing lexicographic order; consecutive points that differ by 1
// in the last coordinate (and agree elsewhere) share a row. Each finished block goes to `sink`.
class Writer {
public:
    Writer(int d, std::function<void(Block&&)> sink, int max_rows = kMaxRows, std::string codec = "bz2");
    void add(const Vec& a);  // throws std::invalid_argument unless a > the previous point
    void finish();           // flushes the last block; no add() after it
    std::int64_t points() const { return points_; }
    std::int64_t blocks() const { return blocks_; }

private:
    void flush();
    int d_;
    std::function<void(Block&&)> sink_;
    int max_rows_;
    std::string codec_;
    std::vector<Row> rows_;
    Vec last_;
    bool have_last_ = false, finished_ = false;
    std::int64_t points_ = 0, block_first_ = 0, blocks_ = 0;
};

// Every point of the rows of one decoded block, in order.
void for_each_point(const std::vector<Row>& rows, const std::function<void(const Vec&)>& f);

// Position of a in a set given by its blocks' first rows (sorted) and a decoder for one block: the index of a in
// the set, or -1 when a is not in it.
std::int64_t index_of(const Vec& a, const std::vector<Block>& blocks, int d,
                      const std::function<std::vector<Row>(std::size_t)>& rows_of_block);

// Membership of many points in one pass: pts must be sorted lexicographically (duplicates allowed). Each block is
// decoded at most once and walked forward, so the cost is O(points + rows of the blocks touched), not one block
// decode and scan per point as with index_of. Returns, per point, whether it is a point of the set. d >= 1.
// index_of without copies: rows_of_block returns a reference (valid until its next call) to the decoded rows of a
// block, typically from a cache; the rows are binary-searched (they are sorted by their first point). For many
// lookups in one set (identify): about a microsecond each instead of a block copy and a linear scan.
std::int64_t index_of_ref(const Vec& a, const std::vector<Block>& blocks, int d,
                          const std::function<const std::vector<Row>&(std::size_t)>& rows_of_block);

std::vector<bool> contains_sorted(const std::vector<Vec>& pts, const std::vector<Block>& blocks, int d,
                                  const std::function<std::vector<Row>(std::size_t)>& rows_of_block);

}  // namespace voa::blocks
